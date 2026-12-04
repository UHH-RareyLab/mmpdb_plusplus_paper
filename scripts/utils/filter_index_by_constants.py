#!/usr/bin/env python3
"""
Filter mmpdb index databases by removing pairs whose constant is not in an
allowed-constants list (e.g. the combined_constants.tsv.gz produced by
`mmpdb fragdb_constants` during the extend_chembl workflow).

Background: an mmpdb `--extend` run starts from a base index that was built
with its own constant frequency cap (`--max-count`). If a constant's
occurrence count grows past that cap in the larger, extended dataset, a
from-scratch build correctly excludes it - but the base index already has
its pairs baked in, and extension never retroactively removes them. This
script removes those leaked pairs (and everything that becomes orphaned as
a result) so the extended index matches what a from-scratch build with the
same constant list would contain.

This script:
1. Reads an allowed-constants TSV(.gz) file (column 1 = constant SMILES in
   bare '*' attachment-point notation, as produced by `mmpdb fragdb_constants`)
2. Creates filtered copies of input mmpdb index files at the specified output paths
3. Deletes pairs whose constant is not in the allowed set, and all dependent
   records (rule_environments, rule_environment_statistics, rules,
   rule_smiles, environment_fingerprints, constant_smiles) that become
   orphaned as a result

Compounds are intentionally left untouched, including compounds that end up
with zero pairs after filtering - the extend workflow already keeps 0-pair
compounds by design.
"""

import argparse
import shutil
import sqlite3
import sys
from pathlib import Path
from typing import Dict, List, Set, Tuple

from mmpdb_iterative_experiments.utils.constants_utils import (
    labeled_to_bare_star,
    read_allowed_constants,
)


# ============================================================================
# INTEGRATORS: Functions that handle I/O and orchestrate operators
# ============================================================================


def find_disallowed_constant_ids(db_path: Path, allowed_constants: Set[str]) -> List[int]:
    """
    Find constant_smiles ids in the index database whose bare-star form is
    not in the allowed set (integrator).

    Args:
        db_path: Path to the SQLite mmpdb index database
        allowed_constants: Set of allowed constant SMILES (bare '*' notation)

    Returns:
        List of constant_smiles.id values to remove
    """
    conn = sqlite3.connect(db_path)
    try:
        cursor = conn.execute("SELECT id, smiles FROM constant_smiles")
        disallowed_ids = [
            const_id
            for const_id, smiles in cursor
            if labeled_to_bare_star(smiles) not in allowed_constants
        ]
    finally:
        conn.close()

    print(f"  Found {len(disallowed_ids)} disallowed constants in {db_path.name}")
    return disallowed_ids


def delete_pairs_by_constants(db_path: Path, disallowed_constant_ids: List[int]) -> Dict[str, int]:
    """
    Delete pairs referencing disallowed constants and all dependent records
    from an mmpdb index database (integrator).

    Executes a carefully ordered multi-step transaction that:
      - deletes pairs whose constant_id is in the disallowed set
      - removes rule_environments, rule_environment_statistics, rules,
        rule_smiles, and environment_fingerprints that become orphaned
      - deletes the disallowed constant_smiles rows themselves
      - updates aggregate counts in the dataset table
      - runs VACUUM to reclaim space

    Compounds and compound_property rows are never touched, including
    compounds that end up with zero pairs.

    Args:
        db_path: Path to the SQLite mmpdb index database
        disallowed_constant_ids: List of constant_smiles.id values to remove

    Returns:
        Dictionary with counts of deleted rows per table
    """
    conn = sqlite3.connect(db_path)
    cursor = conn.cursor()

    try:
        # ==================================================================
        # Performance PRAGMAs - safe because we operate on a fresh copy.
        # ==================================================================
        cursor.execute("PRAGMA journal_mode = OFF")
        cursor.execute("PRAGMA synchronous = OFF")
        cursor.execute("PRAGMA cache_size = -2000000")   # ~2 GB page cache
        cursor.execute("PRAGMA temp_store = MEMORY")
        cursor.execute("PRAGMA mmap_size = 4294967296")  # 4 GB mmap window
        cursor.execute("PRAGMA foreign_keys = OFF")

        # No index is built on pair(constant_id): this is a single bulk
        # classification pass, not a repeated point-query workload, so
        # SQLite's planner already does the right thing without one - a
        # single sequential SCAN of pair with a cheap rowid probe into the
        # small disallowed_const temp table. Building a B-tree over the
        # (typically ~100M+ row) pair table just to query it once and drop
        # it again would cost strictly more I/O than the scan it replaces.

        cursor.execute("BEGIN TRANSACTION")

        # ------------------------------------------------------------------
        # Populate an indexed temp table with the disallowed constant ids.
        # ------------------------------------------------------------------
        cursor.execute(
            "CREATE TEMP TABLE disallowed_const (id INTEGER PRIMARY KEY)"
        )
        cursor.executemany(
            "INSERT OR IGNORE INTO disallowed_const VALUES (?)",
            [(cid,) for cid in disallowed_constant_ids],
        )

        # ==================================================================
        # 1. Collect pairs to delete into a temp table
        # ==================================================================
        cursor.execute("""
            CREATE TEMP TABLE del_pairs (
                id INTEGER PRIMARY KEY,
                rule_environment_id INTEGER NOT NULL
            )
        """)
        cursor.execute("""
            INSERT INTO del_pairs (id, rule_environment_id)
            SELECT p.id, p.rule_environment_id
              FROM pair p
             WHERE p.constant_id IN (SELECT id FROM disallowed_const)
        """)
        print(f"  Matched {cursor.rowcount} pairs to delete")

        cursor.execute(
            "CREATE INDEX idx_dp_re ON del_pairs (rule_environment_id)"
        )

        # ==================================================================
        # 2. Derive affected rule_environments from del_pairs
        # ==================================================================
        cursor.execute(
            "CREATE TEMP TABLE affected_re (id INTEGER PRIMARY KEY)"
        )
        cursor.execute("""
            INSERT OR IGNORE INTO affected_re
            SELECT DISTINCT rule_environment_id FROM del_pairs
        """)

        # ==================================================================
        # 3. Delete pairs by primary key
        # ==================================================================
        cursor.execute(
            "DELETE FROM pair WHERE id IN (SELECT id FROM del_pairs)"
        )
        pairs_deleted = cursor.rowcount
        print(f"  Deleted {pairs_deleted} pairs")

        # ==================================================================
        # 4. Identify orphaned rule_environments via num_pairs
        # ==================================================================
        cursor.execute(
            "CREATE TEMP TABLE del_re (id INTEGER PRIMARY KEY)"
        )
        cursor.execute("""
            INSERT INTO del_re
            SELECT a.id
              FROM affected_re a
              JOIN rule_environment re ON re.id = a.id
             WHERE re.num_pairs = (
                     SELECT COUNT(*) FROM del_pairs dp
                      WHERE dp.rule_environment_id = a.id
                   )
        """)

        # ==================================================================
        # 5. Delete rule_environment_statistics for orphaned REs
        # ==================================================================
        cursor.execute("""
            DELETE FROM rule_environment_statistics
             WHERE rule_environment_id IN (SELECT id FROM del_re)
        """)
        rule_env_stats_deleted = cursor.rowcount
        print(f"  Deleted {rule_env_stats_deleted} rule environments statistics")

        # ==================================================================
        # 6. Collect rule_ids + fingerprint_ids BEFORE deleting rule_envs
        # ==================================================================
        cursor.execute(
            "CREATE TEMP TABLE affected_rules (id INTEGER PRIMARY KEY)"
        )
        cursor.execute("""
            INSERT OR IGNORE INTO affected_rules
            SELECT rule_id FROM rule_environment
             WHERE id IN (SELECT id FROM del_re)
        """)

        cursor.execute(
            "CREATE TEMP TABLE affected_fp (id INTEGER PRIMARY KEY)"
        )
        cursor.execute("""
            INSERT OR IGNORE INTO affected_fp
            SELECT environment_fingerprint_id FROM rule_environment
             WHERE id IN (SELECT id FROM del_re)
        """)

        # ==================================================================
        # 7. Delete orphaned rule_environments
        # ==================================================================
        cursor.execute("""
            DELETE FROM rule_environment
             WHERE id IN (SELECT id FROM del_re)
        """)
        rule_environments_deleted = cursor.rowcount
        print(f"  Deleted {rule_environments_deleted} rule environments")

        # ==================================================================
        # 8. Update num_pairs for surviving affected REs
        # ==================================================================
        cursor.execute("""
            UPDATE rule_environment
               SET num_pairs = num_pairs - (
                     SELECT COUNT(*) FROM del_pairs dp
                      WHERE dp.rule_environment_id = rule_environment.id
                   )
             WHERE id IN (
                     SELECT id FROM affected_re
                      WHERE id NOT IN (SELECT id FROM del_re)
                   )
        """)
        rule_envs_updated = cursor.rowcount
        print(f"  Updated {rule_envs_updated} rule environments pair counts")

        # ==================================================================
        # 9. Orphaned rules (affected rules with no remaining rule_envs)
        # ==================================================================
        cursor.execute(
            "CREATE TEMP TABLE del_rules (id INTEGER PRIMARY KEY)"
        )
        cursor.execute("""
            INSERT INTO del_rules
            SELECT a.id FROM affected_rules a
             WHERE NOT EXISTS (
                     SELECT 1 FROM rule_environment re
                      WHERE re.rule_id = a.id
                   )
        """)

        cursor.execute(
            "CREATE TEMP TABLE affected_rs (id INTEGER PRIMARY KEY)"
        )
        cursor.execute("""
            INSERT OR IGNORE INTO affected_rs
            SELECT from_smiles_id FROM rule
             WHERE id IN (SELECT id FROM del_rules)
        """)
        cursor.execute("""
            INSERT OR IGNORE INTO affected_rs
            SELECT to_smiles_id FROM rule
             WHERE id IN (SELECT id FROM del_rules)
        """)

        cursor.execute("""
            DELETE FROM rule
             WHERE id IN (SELECT id FROM del_rules)
        """)
        rules_deleted = cursor.rowcount
        print(f"  Deleted {rules_deleted} rules")

        # ==================================================================
        # 10. Orphaned rule_smiles
        # ==================================================================
        cursor.execute("""
            DELETE FROM rule_smiles
             WHERE id IN (
                SELECT a.id FROM affected_rs a
                 WHERE NOT EXISTS (
                         SELECT 1 FROM rule r
                          WHERE r.from_smiles_id = a.id
                       )
                   AND NOT EXISTS (
                         SELECT 1 FROM rule r
                          WHERE r.to_smiles_id = a.id
                       )
              )
        """)
        rule_smiles_deleted = cursor.rowcount
        print(f"  Deleted {rule_smiles_deleted} rule smiles")

        # ==================================================================
        # 11. Orphaned environment_fingerprints
        # ==================================================================
        cursor.execute("""
            DELETE FROM environment_fingerprint
             WHERE id IN (
                SELECT a.id FROM affected_fp a
                 WHERE NOT EXISTS (
                         SELECT 1 FROM rule_environment re
                          WHERE re.environment_fingerprint_id = a.id
                       )
              )
        """)
        environment_fingerprints_deleted = cursor.rowcount
        print(f"  Deleted {environment_fingerprints_deleted} environment fingerprints")

        # ==================================================================
        # 12. Delete the disallowed constant_smiles rows themselves
        # ==================================================================
        cursor.execute("""
            DELETE FROM constant_smiles
             WHERE id IN (SELECT id FROM disallowed_const)
        """)
        constant_smiles_deleted = cursor.rowcount
        print(f"  Deleted {constant_smiles_deleted} constant smiles")

        # ==================================================================
        # 13. Update dataset counts incrementally. Compounds are untouched.
        # ==================================================================
        cursor.execute("""
            UPDATE dataset SET
              num_rules                  = num_rules                  - ?,
              num_pairs                  = num_pairs                  - ?,
              num_rule_environments      = num_rule_environments      - ?,
              num_rule_environment_stats = num_rule_environment_stats - ?
        """, (
            rules_deleted,
            pairs_deleted,
            rule_environments_deleted,
            rule_env_stats_deleted,
        ))
        print("  Updated dataset counts")

        # ==================================================================
        # 14. Cleanup temp tables
        # ==================================================================
        for tbl in (
            "disallowed_const", "del_pairs", "affected_re", "del_re",
            "affected_rules", "affected_fp", "del_rules", "affected_rs",
        ):
            cursor.execute(f"DROP TABLE IF EXISTS {tbl}")
        print("  Dropped temporary tables")

        conn.commit()

    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()

    # VACUUM must run outside a transaction
    conn = sqlite3.connect(db_path)
    try:
        conn.execute("VACUUM")
    finally:
        conn.close()

    return {
        "pairs": pairs_deleted,
        "rule_environments": rule_environments_deleted,
        "rule_environment_statistics": rule_env_stats_deleted,
        "rules": rules_deleted,
        "rule_smiles": rule_smiles_deleted,
        "environment_fingerprints": environment_fingerprints_deleted,
        "constant_smiles": constant_smiles_deleted,
    }


def filter_index_databases(
    index_files: List[Path],
    output_paths: List[Path],
    allowed_constants: Set[str],
) -> List[Dict[str, int]]:
    """
    Filter mmpdb index databases by removing pairs whose constant is not
    allowed (integrator).

    Args:
        index_files: List of input mmpdb index file paths
        output_paths: List of output mmpdb index file paths (same length as index_files)
        allowed_constants: Set of allowed constant SMILES (bare '*' notation)

    Returns:
        List of per-database deletion count dictionaries

    Raises:
        ValueError: If input and output lists have different lengths or are empty
    """
    if len(index_files) != len(output_paths):
        raise ValueError(
            f"Number of input files ({len(index_files)}) must match "
            f"number of output files ({len(output_paths)})"
        )

    if len(index_files) == 0:
        raise ValueError("No index files provided")

    print(f"\nProcessing {len(index_files)} index file(s):")
    for input_file, output_file in zip(index_files, output_paths):
        print(f"  - {input_file.name} -> {output_file.name}")

    print("\nFiltering databases...")
    all_stats: List[Dict[str, int]] = []

    for input_file, output_file in zip(index_files, output_paths):
        print(f"\nProcessing {input_file.name}...")

        print("\nCopying input file to output location...")
        output_file.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(input_file, output_file)

        print("\nFinding constants not in the allowed set...")
        disallowed_ids = find_disallowed_constant_ids(output_file, allowed_constants)

        print("\nDeleting pairs referencing disallowed constants...")
        stats = delete_pairs_by_constants(output_file, disallowed_ids)
        all_stats.append(stats)

        print(f"  Pairs deleted:                    {stats['pairs']}")
        print(f"  Rule environments deleted:        {stats['rule_environments']}")
        print(f"  Rule env. statistics deleted:     {stats['rule_environment_statistics']}")
        print(f"  Rules deleted:                    {stats['rules']}")
        print(f"  Rule smiles deleted:              {stats['rule_smiles']}")
        print(f"  Environment fingerprints deleted: {stats['environment_fingerprints']}")
        print(f"  Constant smiles deleted:          {stats['constant_smiles']}")

    return all_stats


def validate_inputs(
    index_files: List[Path], output_paths: List[Path], constants_file: Path
) -> None:
    """
    Validate input paths (integrator).

    Raises:
        FileNotFoundError: If input files or constants file don't exist
        ValueError: If list lengths don't match
    """
    if len(index_files) != len(output_paths):
        raise ValueError(
            f"Number of input files ({len(index_files)}) must match "
            f"number of output files ({len(output_paths)})"
        )

    for index_file in index_files:
        if not index_file.exists():
            raise FileNotFoundError(f"Index file not found: {index_file}")

    if not constants_file.exists():
        raise FileNotFoundError(f"Constants file not found: {constants_file}")


def print_summary(all_stats: List[Dict[str, int]], output_paths: List[Path]) -> None:
    """
    Print summary of filtering results (integrator).

    Args:
        all_stats: List of per-database deletion count dictionaries
        output_paths: List of output index file paths
    """
    keys = [
        "pairs", "rule_environments", "rule_environment_statistics",
        "rules", "rule_smiles", "environment_fingerprints", "constant_smiles",
    ]
    totals = {k: sum(s[k] for s in all_stats) for k in keys}

    print("\n" + "=" * 60)
    print("Summary:")
    print(f"  Total pairs deleted:                    {totals['pairs']}")
    print(f"  Total rule environments deleted:        {totals['rule_environments']}")
    print(f"  Total rule env. statistics deleted:     {totals['rule_environment_statistics']}")
    print(f"  Total rules deleted:                    {totals['rules']}")
    print(f"  Total rule smiles deleted:              {totals['rule_smiles']}")
    print(f"  Total environment fingerprints deleted: {totals['environment_fingerprints']}")
    print(f"  Total constant smiles deleted:          {totals['constant_smiles']}")
    print(f"  Filtered index files created: {len(output_paths)}")
    for output_path in output_paths:
        print(f"    - {output_path}")
    print("=" * 60)


def parse_arguments() -> argparse.Namespace:
    """
    Parse command-line arguments (integrator).

    Returns:
        Parsed arguments namespace
    """
    parser = argparse.ArgumentParser(
        description=(
            "Filter mmpdb index databases by removing pairs whose constant "
            "is not in an allowed-constants list."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  %(prog)s --input radius-0.mmpdb --output radius-0_filtered.mmpdb --allowed-constants combined_constants.tsv.gz

The allowed-constants file should be the TSV(.gz) produced by
`mmpdb fragdb_constants` (column 1 = constant SMILES in bare '*' notation,
column 2 = occurrence count).

The script creates filtered copies of the input index files at the output
paths. Compounds are never deleted, including compounds left with zero
pairs after filtering.
        """,
    )

    parser.add_argument(
        "--input",
        type=Path,
        nargs='+',
        required=True,
        help="Input mmpdb index file(s) to filter",
    )

    parser.add_argument(
        "--output",
        type=Path,
        nargs='+',
        required=True,
        help=(
            "Output mmpdb index file path(s) for filtered databases "
            "(must match number of inputs)"
        ),
    )

    parser.add_argument(
        "--allowed-constants",
        type=Path,
        required=True,
        help="TSV(.gz) file of allowed constant SMILES (as produced by mmpdb fragdb_constants)",
    )

    return parser.parse_args()


def main() -> None:
    """Main function orchestrating the workflow (integrator)."""
    args = parse_arguments()

    validate_inputs(args.input, args.output, args.allowed_constants)

    print(f"Reading allowed constants from {args.allowed_constants}...")
    allowed_constants = read_allowed_constants(args.allowed_constants)

    if not allowed_constants:
        print(
            "WARNING: No allowed constants found. Not creating output files.",
            file=sys.stderr,
        )
        sys.exit(1)

    print(f"\nFiltering {len(args.input)} index file(s)...")
    all_stats = filter_index_databases(args.input, args.output, allowed_constants)

    print_summary(all_stats, args.output)


if __name__ == "__main__":
    main()
