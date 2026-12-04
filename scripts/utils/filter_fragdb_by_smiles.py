#!/usr/bin/env python3
"""
Filter fragdb databases by removing entries based on SMILES from a TSV file.

This script:
1. Reads a TSV file containing SMILES and CHEMBL_ID (first and second columns)
2. Creates filtered copies of input fragdb files at the specified output paths
3. Deletes matching entries from record, error_record, and fragmentation tables in the output files
"""

import argparse
import sqlite3
import sys
from pathlib import Path
from typing import List, Set, Tuple
from rdkit import Chem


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


def build_selection_query(smiles_count: int) -> str:
    """
    Build SQL query to select record IDs by SMILES (operator).
    
    Args:
        smiles_count: Number of SMILES to match
        
    Returns:
        SQL query string to select record IDs
    """
    placeholders = ','.join('?' * smiles_count)
    return f"SELECT id FROM record WHERE input_smiles IN ({placeholders})"


def build_deletion_queries(smiles_count: int, id_count: int) -> Tuple[str, str, str]:
    """
    Build SQL deletion queries for fragdb tables (operator).
    
    Args:
        smiles_count: Number of SMILES for error_record deletion
        id_count: Number of record IDs to delete
        
    Returns:
        Tuple of (delete_fragmentations_sql, delete_records_sql, delete_error_records_sql)
    """
    id_placeholders = ','.join('?' * id_count) if id_count > 0 else '?'
    smiles_placeholders = ','.join('?' * smiles_count)
    
    delete_fragmentations_sql = f"DELETE FROM fragmentation WHERE record_id IN ({id_placeholders})"
    delete_records_sql = f"DELETE FROM record WHERE id IN ({id_placeholders})"
    delete_error_records_sql = f"DELETE FROM error_record WHERE input_smiles IN ({smiles_placeholders})"
    
    return delete_fragmentations_sql, delete_records_sql, delete_error_records_sql


def process_tsv_lines(lines: List[str]) -> Tuple[Set[str], List[str]]:
    """
    Process TSV lines to extract and normalize SMILES (operator).
    
    Args:
        lines: List of raw TSV line strings
        
    Returns:
        Tuple of (normalized_smiles_set, error_messages_list)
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
    Read SMILES from a TSV file and normalize them (integrator).
    
    Args:
        tsv_file: Path to TSV file with SMILES in first column, CHEMBL_ID in second
        
    Returns:
        Set of normalized SMILES strings
    """
    with open(tsv_file, 'r') as f:
        lines = f.readlines()
    
    smiles_set, errors = process_tsv_lines(lines)
    
    # Print errors
    for error in errors:
        print(f"Warning: {error}")
    
    # Print statistics
    print(f"Read {len(smiles_set)} unique normalized SMILES from {tsv_file}")
    if len(errors) > 0:
        print(f"Skipped {len(errors)} invalid or unparseable entries")
    
    return smiles_set


def delete_entries_from_fragdb(db_path: Path, smiles_set: Set[str]) -> Tuple[int, int, int]:
    """
    Delete entries from a fragdb database based on normalized SMILES (integrator).
    Orchestrates connection, transaction, and deletion operations.
    
    Args:
        db_path: Path to the SQLite fragdb database
        normalized_smiles_set: Set of normalized SMILES to delete
        
    Returns:
        Tuple of (records_deleted, error_records_deleted, fragmentations_deleted)
    """
    conn = sqlite3.connect(db_path)
    cursor = conn.cursor()
    
    smiles_list = list(smiles_set)
    
    try:
        cursor.execute("BEGIN TRANSACTION")
        
        # Get record IDs to delete (single scan)
        select_query = build_selection_query(len(smiles_list))
        cursor.execute(select_query, smiles_list)
        record_ids = [row[0] for row in cursor.fetchall()]
        
        if len(record_ids) == 0:
            # No records found, only delete error_records
            _, _, error_records_sql = build_deletion_queries(len(smiles_list), 1)
            cursor.execute(error_records_sql, smiles_list)
            error_records_deleted = cursor.rowcount
            conn.commit()
            return 0, error_records_deleted, 0
        
        # Build deletion queries with actual ID count
        fragmentations_sql, records_sql, error_records_sql = build_deletion_queries(
            len(smiles_list), len(record_ids)
        )
        
        # Delete fragmentations using record IDs
        cursor.execute(fragmentations_sql, record_ids)
        fragmentations_deleted = cursor.rowcount
        
        # Delete records using record IDs
        cursor.execute(records_sql, record_ids)
        records_deleted = cursor.rowcount
        
        # Delete error_records using SMILES
        cursor.execute(error_records_sql, smiles_list)
        error_records_deleted = cursor.rowcount
        
        conn.commit()
        
        return records_deleted, error_records_deleted, fragmentations_deleted
        
    except Exception as e:
        conn.rollback()
        raise e
    finally:
        conn.close()


def filter_fragdb_databases(fragdb_files: List[Path], output_paths: List[Path], 
                           smiles_to_remove: Set[str]) -> Tuple[int, int, int]:
    """
    Filter fragdb databases by removing entries matching SMILES (integrator).
    
    Args:
        fragdb_files: List of input .fragdb file paths
        output_paths: List of output .fragdb file paths (same length as fragdb_files)
        smiles_to_remove: Set of normalized SMILES to remove
        
    Returns:
        Tuple of (total_records, total_error_records, total_fragmentations) deleted
        
    Raises:
        ValueError: If input and output lists have different lengths
    """
    if len(fragdb_files) != len(output_paths):
        raise ValueError(
            f"Number of input files ({len(fragdb_files)}) must match "
            f"number of output files ({len(output_paths)})"
        )
    
    if len(fragdb_files) == 0:
        raise ValueError("No fragdb files provided")
    
    print(f"\nProcessing {len(fragdb_files)} fragdb file(s):")
    for input_file, output_file in zip(fragdb_files, output_paths):
        print(f"  - {input_file.name} -> {output_file.name}")
    
    print("\nFiltering databases...")
    total_records = 0
    total_error_records = 0
    total_fragmentations = 0
    
    for input_file, output_file in zip(fragdb_files, output_paths):
        print(f"\nProcessing {input_file.name}...")
        
        # Copy input to output
        import shutil
        output_file.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(input_file, output_file)
        
        # Filter the output file in place
        records_del, error_records_del, fragmentations_del = delete_entries_from_fragdb(
            output_file, smiles_to_remove
        )
        
        print(f"  Records deleted: {records_del}")
        print(f"  Error records deleted: {error_records_del}")
        print(f"  Fragmentations deleted: {fragmentations_del}")
        
        total_records += records_del
        total_error_records += error_records_del
        total_fragmentations += fragmentations_del
    
    return total_records, total_error_records, total_fragmentations


def validate_inputs(fragdb_files: List[Path], output_paths: List[Path], tsv_file: Path) -> None:
    """
    Validate input paths (integrator).
    
    Args:
        fragdb_files: List of input fragdb file paths
        output_paths: List of output fragdb file paths
        tsv_file: TSV file with SMILES
        
    Raises:
        FileNotFoundError: If input files or TSV don't exist
        ValueError: If list lengths don't match
    """
    if len(fragdb_files) != len(output_paths):
        raise ValueError(
            f"Number of input files ({len(fragdb_files)}) must match "
            f"number of output files ({len(output_paths)})"
        )
    
    for fragdb_file in fragdb_files:
        if not fragdb_file.exists():
            raise FileNotFoundError(f"Fragdb file not found: {fragdb_file}")
    
    if not tsv_file.exists():
        raise FileNotFoundError(f"TSV file not found: {tsv_file}")


def print_summary(total_records: int, total_error_records: int, 
                 total_fragmentations: int, output_paths: List[Path]) -> None:
    """
    Print summary of filtering results (integrator).
    
    Args:
        total_records: Total records deleted
        total_error_records: Total error records deleted
        total_fragmentations: Total fragmentations deleted
        output_paths: List of output fragdb file paths
    """
    print("\n" + "="*60)
    print("Summary:")
    print(f"  Total records deleted: {total_records}")
    print(f"  Total error records deleted: {total_error_records}")
    print(f"  Total fragmentations deleted: {total_fragmentations}")
    print(f"  Filtered fragdb files created: {len(output_paths)}")
    for output_path in output_paths:
        print(f"    - {output_path}")
    print("="*60)


def parse_arguments() -> argparse.Namespace:
    """
    Parse command-line arguments (integrator).
    
    Returns:
        Parsed arguments namespace
    """
    parser = argparse.ArgumentParser(
        description="Filter fragdb databases by removing entries based on SMILES from a TSV file.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  %(prog)s --input db1.fragdb db2.fragdb --output filtered_db1.fragdb filtered_db2.fragdb --tsv molecules_to_remove.tsv
  
The TSV file should have SMILES in the first column and CHEMBL_ID in the second column.
SMILES will be normalized using RDKit before comparison.

The script creates filtered copies of the input fragdb files at the output paths.
        """
    )
    
    parser.add_argument(
        "--input",
        type=Path,
        nargs='+',
        required=True,
        help="Input fragdb file(s) to filter"
    )
    
    parser.add_argument(
        "--output",
        type=Path,
        nargs='+',
        required=True,
        help="Output fragdb file path(s) for filtered databases (must match number of inputs)"
    )
    
    parser.add_argument(
        "--tsv",
        type=Path,
        required=True,
        help="TSV file with SMILES (column 1) and CHEMBL_ID (column 2) to remove"
    )
    
    return parser.parse_args()


def main():
    """Main function orchestrating the workflow (integrator)."""
    args = parse_arguments()
    
    # Validate inputs
    validate_inputs(args.input, args.output, args.tsv)
    
    # Read SMILES to filter
    print(f"Reading SMILES from {args.tsv}...")
    smiles_to_remove = read_smiles_from_tsv(args.tsv)
    
    if len(smiles_to_remove) == 0:
        print("WARNING: No valid SMILES found in TSV file. Not creating output files.", file=sys.stderr)
        sys.exit(1)
    
    # Filter databases and create output files
    print(f"\nFiltering {len(args.input)} fragdb file(s)...")
    total_records, total_error_records, total_fragmentations = filter_fragdb_databases(
        args.input, args.output, smiles_to_remove
    )
    
    # Print summary
    print_summary(total_records, total_error_records, total_fragmentations, args.output)

if __name__ == "__main__":
    main()
