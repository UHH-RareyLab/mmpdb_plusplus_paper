#!/usr/bin/env python3
"""
Filter mmpdb index databases by removing entries based on SMILES from a TSV file.

This script:
1. Reads a TSV file containing SMILES and CHEMBL_ID (first and second columns)
2. Creates filtered copies of input mmpdb index files at the specified output paths
3. Deletes matching compound entries and all dependent records (pairs, rule_environments,
   rules, rule_smiles, environment_fingerprints, constant_smiles) from the output files
"""

import argparse
import shutil
import sqlite3
import sys
from pathlib import Path
from typing import Dict, List, Set, Tuple


# ============================================================================
# OPERATORS: Pure functions with no I/O or side effects
# ============================================================================


def parse_tsv_line(line: str) -> Tuple[str, str] | None:
    """
    Parse a TSV line to extract SMILES and CHEMBL_ID (operator).

    Args:
        line: TSV line to parse

    Returns:
        Tuple of (smiles, chembl_id) or None if line should be skipped
    """
    line = line.strip()
    if not line or line.startswith('#'):
        return None

    parts = line.split('\t')
    if len(parts) < 2:
        return None

    return parts[0].strip(), parts[1].strip()


def process_tsv_lines(lines: List[str]) -> Tuple[Set[str], List[str]]:
    """
    Process TSV lines to extract SMILES (operator).

    Args:
        lines: List of raw TSV line strings

    Returns:
        Tuple of (smiles_set, error_messages_list)
    """
    smiles_set = set()
    errors = []

    for line in lines:
        parsed = parse_tsv_line(line)
        if parsed is None:
            continue

        smiles, _ = parsed
        smiles_set.add(smiles)

    return smiles_set, errors


# ============================================================================
# INTEGRATORS: Functions that handle I/O and orchestrate operators
# ============================================================================


def read_smiles_from_tsv(tsv_file: Path) -> Set[str]:
    """
    Read SMILES from a TSV file (integrator).

    Args:
        tsv_file: Path to TSV file with SMILES in first column, CHEMBL_ID in second

    Returns:
        Set of SMILES strings
    """
    with open(tsv_file, 'r') as f:
        lines = f.readlines()

    smiles_set, errors = process_tsv_lines(lines)

    for error in errors:
        print(f"Warning: {error}")

    print(f"Read {len(smiles_set)} unique SMILES from {tsv_file}")
    if errors:
        print(f"Skipped {len(errors)} invalid or unparseable entries")

    return smiles_set


def delete_entries_from_index(db_path: Path, smiles_set: Set[str], vacuum: bool) -> Dict[str, int]:
    """
    Delete compound entries and all dependent records from an mmpdb index database (integrator).

    Executes a carefully ordered multi-step transaction that:
      - removes pairs, rule_environments, rule_environment_statistics,
        rules, rule_smiles, environment_fingerprints, and constant_smiles
        that become orphaned after deleting the target compounds
      - updates aggregate counts in the dataset table
      - runs VACUUM to reclaim space, unless vacuum is False

    The condition used to identify compounds to delete is:
      compound.input_smiles IN <smiles_set>

    Args:
        db_path: Path to the SQLite mmpdb index database
        smiles_set: Set of input_smiles values identifying compounds to remove
        vacuum: Whether to VACUUM the database afterwards. VACUUM rewrites the
            whole file and needs about the file's size in SQLite's temp
            directory; for a few deleted molecules it reclaims almost nothing.

    Returns:
        Dictionary with counts of deleted rows per table
    """
    conn = sqlite3.connect(db_path)
    cursor = conn.cursor()

    try:
        # ==================================================================
        # Performance PRAGMAs – safe because we operate on a fresh copy.
        # ==================================================================
        cursor.execute("PRAGMA journal_mode = OFF")
        cursor.execute("PRAGMA synchronous = OFF")
        cursor.execute("PRAGMA cache_size = -2000000")   # ~2 GB page cache
        cursor.execute("PRAGMA temp_store = MEMORY")
        cursor.execute("PRAGMA mmap_size = 4294967296")  # 4 GB mmap window
        cursor.execute("PRAGMA foreign_keys = OFF")

        # ------------------------------------------------------------------
        # Pre-transaction: ensure compound2_id index exists so that the
        # compound2_id lookups below can use an index.  Building it outside
        # the transaction avoids holding a long write-lock.
        # ------------------------------------------------------------------
        print("  Ensuring pair(compound2_id) and pair(constant_id) indexes exist ...")
        cursor.execute(
            "CREATE INDEX IF NOT EXISTS pair_compound2_id ON pair(compound2_id)"
        )
        cursor.execute(
            "CREATE INDEX IF NOT EXISTS pair_constant_id ON pair(constant_id)"
        )

        cursor.execute("BEGIN TRANSACTION")

        # ------------------------------------------------------------------
        # Populate an *indexed* temp table with the SMILES to filter.
        # PRIMARY KEY gives a B-tree, turning the IN sub-select into seeks.
        # ------------------------------------------------------------------
        cursor.execute(
            "CREATE TEMP TABLE filter_smiles (smiles TEXT PRIMARY KEY)"
        )
        cursor.executemany(
            "INSERT OR IGNORE INTO filter_smiles VALUES (?)",
            [(s,) for s in smiles_set],
        )

        # ==================================================================
        # 1. Compounds to delete
        # ==================================================================
        cursor.execute(
            "CREATE TEMP TABLE del_compounds (id INTEGER PRIMARY KEY)"
        )
        cursor.execute("""
            INSERT INTO del_compounds
            SELECT c.id FROM compound c
             WHERE c.input_smiles IN (SELECT smiles FROM filter_smiles)
        """)
        print(f"  Matched {cursor.rowcount} compounds to delete")

        # ==================================================================
        # 2. Delete compound_property (direct FK, indexed)
        # ==================================================================
        cursor.execute("""
            DELETE FROM compound_property
             WHERE compound_id IN (SELECT id FROM del_compounds)
        """)
        compound_properties_deleted = cursor.rowcount

        # ==================================================================
        # 3. Collect affected pairs into a temp table (2 indexed scans
        #    instead of the previous 6 pair-table scans).  We then derive
        #    affected_re / affected_const from this small temp table.
        # ==================================================================
        cursor.execute("""
            CREATE TEMP TABLE del_pairs (
                id INTEGER PRIMARY KEY,
                rule_environment_id INTEGER NOT NULL,
                constant_id INTEGER
            )
        """)

        # First create a temporary tabel with the pairs to delete containg the relevant
        # ids for related table row deletion
        cursor.execute("""
            INSERT OR IGNORE INTO del_pairs (id, rule_environment_id, constant_id)
            SELECT p.id, p.rule_environment_id, p.constant_id
              FROM pair p
             WHERE p.compound1_id IN (SELECT id FROM del_compounds)
        """)
        cursor.execute("""
            INSERT OR IGNORE INTO del_pairs (id, rule_environment_id, constant_id)
            SELECT p.id, p.rule_environment_id, p.constant_id
              FROM pair p
             WHERE p.compound2_id IN (SELECT id FROM del_compounds)
        """)

        # Index the temp table for the GROUP BY / lookups that follow
        cursor.execute(
            "CREATE INDEX idx_dp_re ON del_pairs (rule_environment_id)"
        )

        # ==================================================================
        # 4. Derive affected rule_environment + constant sets from del_pairs
        #    (reads from the small temp table, no additional pair scans)
        # ==================================================================
        cursor.execute(
            "CREATE TEMP TABLE affected_re (id INTEGER PRIMARY KEY)"
        )
        cursor.execute("""
            INSERT OR IGNORE INTO affected_re
            SELECT DISTINCT rule_environment_id FROM del_pairs
        """)

        cursor.execute(
            "CREATE TEMP TABLE affected_const (id INTEGER PRIMARY KEY)"
        )
        cursor.execute("""
            INSERT OR IGNORE INTO affected_const
            SELECT DISTINCT constant_id FROM del_pairs
             WHERE constant_id IS NOT NULL
        """)

        # Pre-compute total pair count per affected constant BEFORE deletion.
        # There is no stored count on constant_smiles (unlike rule_environment.
        # num_pairs), so we must read pair here.  With pair_constant_id indexed
        # this is a fast GROUP BY index scan over only the affected constants.
        cursor.execute("""
            CREATE TEMP TABLE const_total_pairs (
                constant_id INTEGER PRIMARY KEY,
                total       INTEGER NOT NULL
            )
        """)
        cursor.execute("""
            INSERT INTO const_total_pairs
            SELECT p.constant_id, COUNT(*)
              FROM pair p
             WHERE p.constant_id IN (SELECT id FROM affected_const)
             GROUP BY p.constant_id
        """)

        # ==================================================================
        # 5. Delete pairs by primary key (single efficient delete)
        # ==================================================================
        cursor.execute(
            "DELETE FROM pair WHERE id IN (SELECT id FROM del_pairs)"
        )
        pairs_deleted = cursor.rowcount
        print(f"  Deleted {pairs_deleted} pairs")

        # ==================================================================
        # 6. Identify orphaned rule_environments via num_pairs
        #    An RE is orphaned iff every one of its pairs was deleted.
        #    Comparing the deleted-pair count (from del_pairs) with the
        #    stored num_pairs avoids a costly NOT EXISTS scan of the pair
        #    table.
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
        # 7. Delete rule_environment_statistics for orphaned REs
        # ==================================================================
        cursor.execute("""
            DELETE FROM rule_environment_statistics
             WHERE rule_environment_id IN (SELECT id FROM del_re)
        """)
        rule_env_stats_deleted = cursor.rowcount
        print(f"  Deleted {rule_env_stats_deleted} rule environments statistics")

        # ==================================================================
        # 8. Collect rule_ids + fingerprint_ids BEFORE deleting rule_envs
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
        # 9. Delete orphaned rule_environments
        # ==================================================================
        cursor.execute("""
            DELETE FROM rule_environment
             WHERE id IN (SELECT id FROM del_re)
        """)
        rule_environments_deleted = cursor.rowcount
        print(f"  Deleted {rule_environments_deleted} rule environments")

        # ==================================================================
        # 10. Update num_pairs for surviving (not deleted) affected REs.
        #     Subtract the deleted-pair count instead of a correlated
        #     COUNT(*) on the (huge) pair table.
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
        # 11. Orphaned rules (affected rules with no remaining rule_envs)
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

        # Collect rule_smiles refs BEFORE deleting rules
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
        # 12. Orphaned rule_smiles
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
        # 13. Orphaned environment_fingerprints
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
        # 14. Orphaned constant_smiles
        #     A constant is orphaned iff every pair referencing it was deleted,
        #     i.e. the pre-computed total equals the count in del_pairs.
        #     This avoids a NOT EXISTS scan on the (now-modified) pair table.
        # ==================================================================
        cursor.execute("""
            DELETE FROM constant_smiles
             WHERE id IN (
                SELECT a.id
                  FROM affected_const a
                  JOIN const_total_pairs ctp ON ctp.constant_id = a.id
                 WHERE ctp.total = (
                         SELECT COUNT(*) FROM del_pairs dp
                          WHERE dp.constant_id = a.id
                       )
              )
        """)
        constant_smiles_deleted = cursor.rowcount
        print(f"  Deleted {constant_smiles_deleted} constant smiles")

        # ==================================================================
        # 15. Delete the compounds themselves
        # ==================================================================
        cursor.execute("""
            DELETE FROM compound
             WHERE id IN (SELECT id FROM del_compounds)
        """)
        compounds_deleted = cursor.rowcount
        print(f"  Deleted {compounds_deleted} compounds")

        # ==================================================================
        # 16. Update dataset counts incrementally (avoids 5 full COUNT(*)s)
        # ==================================================================
        cursor.execute("""
            UPDATE dataset SET
              num_compounds              = num_compounds              - ?,
              num_rules                  = num_rules                  - ?,
              num_pairs                  = num_pairs                  - ?,
              num_rule_environments      = num_rule_environments      - ?,
              num_rule_environment_stats = num_rule_environment_stats - ?
        """, (
            compounds_deleted,
            rules_deleted,
            pairs_deleted,
            rule_environments_deleted,
            rule_env_stats_deleted,
        ))
        print("  Updated dataset counts")

        # ==================================================================
        # 17. Cleanup temp tables
        # ==================================================================
        for tbl in (
            "del_compounds", "del_pairs", "affected_re", "affected_const",
            "const_total_pairs", "del_re", "affected_rules", "affected_fp",
            "del_rules", "affected_rs", "filter_smiles",
        ):
            cursor.execute(f"DROP TABLE IF EXISTS {tbl}")
        print("  Dropped temporary tables")

        # ==================================================================
        # 18. Cleanup indexes we created 
        # ==================================================================
        cursor.execute(
            "DROP INDEX IF EXISTS pair_compound2_id"
        )
        cursor.execute(
            "DROP INDEX IF EXISTS pair_constant_id"
        )
        print("  Dropped temporary indexes")

        conn.commit()

    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()

    # VACUUM must run outside a transaction
    if vacuum:
        print("  Running VACUUM ...")
        conn = sqlite3.connect(db_path)
        try:
            conn.execute("VACUUM")
        finally:
            conn.close()
    else:
        print("  Skipping VACUUM (--no-vacuum)")

    return {
        "compounds": compounds_deleted,
        "compound_properties": compound_properties_deleted,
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
    smiles_to_remove: Set[str],
    vacuum: bool,
) -> List[Dict[str, int]]:
    """
    Filter mmpdb index databases by removing entries matching SMILES (integrator).

    Args:
        index_files: List of input mmpdb index file paths
        output_paths: List of output mmpdb index file paths (same length as index_files)
        smiles_to_remove: Set of SMILES (matching compound.input_smiles) to remove
        vacuum: Whether to VACUUM each output database after deletion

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
        shutil.copy2(input_file, output_file)

        print("\nDeleting entries matching SMILES...")
        stats = delete_entries_from_index(output_file, smiles_to_remove, vacuum)
        all_stats.append(stats)

        print(f"  Compounds deleted:               {stats['compounds']}")
        print(f"  Compound properties deleted:     {stats['compound_properties']}")
        print(f"  Pairs deleted:                   {stats['pairs']}")
        print(f"  Rule environments deleted:       {stats['rule_environments']}")
        print(f"  Rule env. statistics deleted:    {stats['rule_environment_statistics']}")
        print(f"  Rules deleted:                   {stats['rules']}")
        print(f"  Rule smiles deleted:             {stats['rule_smiles']}")
        print(f"  Environment fingerprints deleted: {stats['environment_fingerprints']}")
        print(f"  Constant smiles deleted:         {stats['constant_smiles']}")

    return all_stats


def validate_inputs(
    index_files: List[Path], output_paths: List[Path], tsv_file: Path
) -> None:
    """
    Validate input paths (integrator).

    Raises:
        FileNotFoundError: If input files or TSV don't exist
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

    if not tsv_file.exists():
        raise FileNotFoundError(f"TSV file not found: {tsv_file}")


def print_summary(all_stats: List[Dict[str, int]], output_paths: List[Path]) -> None:
    """
    Print summary of filtering results (integrator).

    Args:
        all_stats: List of per-database deletion count dictionaries
        output_paths: List of output index file paths
    """
    keys = [
        "compounds", "compound_properties", "pairs",
        "rule_environments", "rule_environment_statistics",
        "rules", "rule_smiles",
        "environment_fingerprints", "constant_smiles",
    ]
    totals = {k: sum(s[k] for s in all_stats) for k in keys}

    print("\n" + "=" * 60)
    print("Summary:")
    print(f"  Total compounds deleted:               {totals['compounds']}")
    print(f"  Total compound properties deleted:     {totals['compound_properties']}")
    print(f"  Total pairs deleted:                   {totals['pairs']}")
    print(f"  Total rule environments deleted:       {totals['rule_environments']}")
    print(f"  Total rule env. statistics deleted:    {totals['rule_environment_statistics']}")
    print(f"  Total rules deleted:                   {totals['rules']}")
    print(f"  Total rule smiles deleted:             {totals['rule_smiles']}")
    print(f"  Total environment fingerprints deleted: {totals['environment_fingerprints']}")
    print(f"  Total constant smiles deleted:         {totals['constant_smiles']}")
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
            "Filter mmpdb index databases by removing entries based on "
            "SMILES from a TSV file."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  %(prog)s --input db1.mmpdb db2.mmpdb --output filtered_db1.mmpdb filtered_db2.mmpdb --tsv molecules_to_remove.tsv

The TSV file should have SMILES in the first column and CHEMBL_ID in the second column.
SMILES are matched against the input_smiles column of the compound table.

The script creates filtered copies of the input index files at the output paths.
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
        "--tsv",
        type=Path,
        required=True,
        help="TSV file with SMILES (column 1) and CHEMBL_ID (column 2) to remove",
    )

    parser.add_argument(
        "--no-vacuum",
        action="store_true",
        help=(
            "Skip the final VACUUM. By default the output databases are vacuumed, "
            "which rewrites the whole file and needs about its size in SQLite's "
            "temp directory."
        ),
    )

    return parser.parse_args()


def main() -> None:
    """Main function orchestrating the workflow (integrator)."""
    args = parse_arguments()

    validate_inputs(args.input, args.output, args.tsv)

    print(f"Reading SMILES from {args.tsv}...")
    smiles_to_remove = read_smiles_from_tsv(args.tsv)

    if not smiles_to_remove:
        print(
            "WARNING: No valid SMILES found in TSV file. Not creating output files.",
            file=sys.stderr,
        )
        sys.exit(1)

    print(f"\nFiltering {len(args.input)} index file(s)...")
    all_stats = filter_index_databases(args.input, args.output, smiles_to_remove, vacuum=not args.no_vacuum)

    print_summary(all_stats, args.output)


if __name__ == "__main__":
    main()
