#!/usr/bin/env python3
"""
MMPA Database Complexity Analyzer

This script analyzes an existing MMPDB database to assess the complexity
and connectivity of the molecular pair network.

Key metrics:
- Total molecules and pairs
- Unique molecular pairs (accounting for symmetry)
- Theoretical maximum pairs: n * (n - 1) / 2
- Complexity ratio: actual pairs / theoretical maximum pairs
- Pairs per molecule (fragdb level and index level)
"""

import argparse
import sqlite3
import sys
from pathlib import Path
from typing import Dict, Any, Optional
import pandas as pd


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments for the complexity analysis."""
    parser = argparse.ArgumentParser(
        description="Analyze MMPA database complexity and connectivity",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s data.mmpdb results/summary.csv --fragdb data.fragdb
  %(prog)s data.mmpdb results/summary.csv --fragdb data.fragdb --detailed-output results/detailed.csv
        """
    )
    parser.add_argument(
        "mmpdb_path",
        type=str,
        help="Path to the input MMPDB database file (.mmpdb)"
    )
    parser.add_argument(
        "output_file_path",
        type=str,
        help="Path to the output summary CSV file"
    )
    parser.add_argument(
        "--fragdb",
        type=str,
        default=None,
        required=True,
        help="Path to the fragment database file (.fragdb) to get total molecules after fragmentation"
    )
    parser.add_argument(
        "--detailed-output",
        type=str,
        default=None,
        help="Path to save detailed per-molecule pair count statistics CSV file"
    )
    return parser.parse_args()


def get_fragdb_molecule_sets(fragdb_con: sqlite3.Connection) -> tuple[set, set]:
    """
    Get sets of molecule IDs from the fragment database.
    
    Args:
        fragdb_con: SQLite database connection to fragdb
        
    Returns:
        Tuple of (successful_mol_ids, error_mol_ids)
    """
    # Get successfully fragmented molecule IDs
    cursor = fragdb_con.execute("SELECT title FROM record")
    successful_ids = {row[0] for row in cursor.fetchall()}
    
    # Get error molecule IDs
    cursor = fragdb_con.execute("SELECT title FROM error_record")
    error_ids = {row[0] for row in cursor.fetchall()}
    
    return successful_ids, error_ids


def get_index_molecule_set(con: sqlite3.Connection) -> set:
    """
    Get set of molecule IDs from the index (molecules with pairs).
    
    Args:
        con: SQLite database connection
        
    Returns:
        Set of compound public_ids in the index
    """
    cursor = con.execute("SELECT public_id FROM compound")
    return {row[0] for row in cursor.fetchall()}


def get_pair_count(con: sqlite3.Connection) -> int:
    """
    Get total number of pair records in the database.
    
    Args:
        con: SQLite database connection
        
    Returns:
        Total number of pair records
    """
    cursor = con.execute("SELECT COUNT(*) as count FROM pair")
    return cursor.fetchone()[0]


def get_unique_pairs_count(con: sqlite3.Connection) -> int:
    """
    Count unique molecular pairs, treating (A,B) and (B,A) as the same pair.
    
    Args:
        con: SQLite database connection
        
    Returns:
        Number of unique molecular pairs
    """
    query = """
    SELECT COUNT(*) as count FROM (
        SELECT DISTINCT 
            MIN(compound1_id, compound2_id) as pair_id_1,
            MAX(compound1_id, compound2_id) as pair_id_2
        FROM pair
    )
    """
    cursor = con.execute(query)
    return cursor.fetchone()[0]


def get_pairs_per_molecule(con: sqlite3.Connection) -> pd.DataFrame:
    """
    Calculate the number of pairs for each molecule in the database.
    
    Args:
        con: SQLite database connection
        
    Returns:
        DataFrame with columns: compound_id, public_id, clean_smiles, num_pairs
    """
    query = """
    SELECT 
        c.id as compound_id,
        c.public_id,
        c.clean_smiles,
        COUNT(p.compound_id) as num_pairs
    FROM (
        SELECT compound1_id as compound_id FROM pair
        UNION ALL
        SELECT compound2_id as compound_id FROM pair
    ) p
    JOIN compound c ON c.id = p.compound_id
    GROUP BY c.id, c.public_id, c.clean_smiles
    ORDER BY num_pairs DESC
    """
    return pd.read_sql_query(query, con)


def calculate_molecule_sets(successful_ids: set, error_ids: set, index_ids: set) -> Dict[str, Any]:
    """
    Calculate statistics from molecule ID sets.
    
    Args:
        successful_ids: Set of successfully fragmented molecule IDs
        error_ids: Set of error molecule IDs
        index_ids: Set of molecule IDs in the index (with pairs)
        
    Returns:
        Dictionary with calculated statistics
    """
    stats = {}
    
    # Fragdb level counts
    stats['fragdb_successful_molecules'] = len(successful_ids)
    stats['fragdb_error_molecules'] = len(error_ids)
    stats['fragdb_total_molecules'] = len(successful_ids) + len(error_ids)
    
    # Index level counts
    stats['index_total_compounds'] = len(index_ids)
    
    # Molecules with and without pairs (from successful fragmentations)
    molecules_without_pairs = successful_ids - index_ids
    stats['molecules_without_pairs_count'] = len(molecules_without_pairs)
    stats['molecules_with_pairs_count'] = len(index_ids)
    
    return stats


def calculate_complexity_metrics(
    mol_stats: Dict[str, Any],
    unique_pairs: int,
    total_pair_records: int,
) -> Dict[str, Any]:
    """
    Calculate complexity metrics for the MMPA database.
    
    This function calculates metrics at two levels:
    1. Fragmentation level: Based on all molecules that were fragmented (fragdb)
    2. Index level: Based only on molecules that have pairs (mmpdb)
    
    Args:
        mol_stats: Dictionary with molecule counts from sets
        unique_pairs: Number of unique molecular pairs
        total_pair_records: Total number of pair records
        
    Returns:
        Dictionary with complexity metrics at both levels
    """
    metrics = {}
    
    # Store basic counts
    metrics['unique_pairs'] = unique_pairs
    metrics['total_pair_records'] = total_pair_records
    
    # === FRAGMENTATION-LEVEL METRICS (based on all fragmented molecules) ===
    fragdb_total = mol_stats['fragdb_total_molecules']
    fragdb_max_possible_pairs = (fragdb_total * (fragdb_total - 1)) / 2
    metrics['fragdb_max_possible_pairs'] = int(fragdb_max_possible_pairs)
    
    # Complexity ratio at fragmentation level
    if fragdb_max_possible_pairs > 0:
        metrics['fragdb_MMP_density'] = unique_pairs / fragdb_max_possible_pairs
        metrics['fragdb_connectivity_percentage'] = metrics['fragdb_MMP_density'] * 100
        metrics['fragdb_connectivity_promille'] = metrics['fragdb_MMP_density'] * 1000
    else:
        metrics['fragdb_MMP_density'] = 0.0
        metrics['fragdb_connectivity_percentage'] = 0.0
        metrics['fragdb_connectivity_promille'] = 0.0

    # Pairs per molecule at fragmentation level
    metrics['fragdb_pairs_per_molecule'] = unique_pairs / fragdb_total if fragdb_total > 0 else 0.0

    # === INDEX-LEVEL METRICS (based only on molecules with pairs) ===
    index_total = mol_stats['index_total_compounds']
    index_max_possible_pairs = (index_total * (index_total - 1)) / 2
    metrics['index_max_possible_pairs'] = int(index_max_possible_pairs)
    
    # Complexity ratio at index level
    if index_max_possible_pairs > 0:
        metrics['index_MMP_density'] = unique_pairs / index_max_possible_pairs
        metrics['index_connectivity_percentage'] = metrics['index_MMP_density'] * 100
        metrics['index_connectivity_promille'] = metrics['index_MMP_density'] * 1000
    else:
        metrics['index_MMP_density'] = 0.0
        metrics['index_connectivity_percentage'] = 0.0
        metrics['index_connectivity_promille'] = 0.0

    # Pairs per molecule at index level
    metrics['index_pairs_per_molecule'] = unique_pairs / index_total if index_total > 0 else 0.0

    return metrics


def save_results(
    output_file_path: Path,
    mol_stats: Dict[str, Any],
    metrics: Dict[str, Any],
    pairs_per_molecule_df: pd.DataFrame,
    molecules_without_pairs_ids: set,
    fragdb_con: sqlite3.Connection,
    detailed_output_path: Optional[Path] = None
) -> None:
    """
    Save analysis results to CSV files.
    
    Args:
        output_file_path: Path to the output summary CSV file
        mol_stats: Molecule statistics from sets
        metrics: Calculated complexity metrics
        pairs_per_molecule_df: Per-molecule pair counts
        molecules_without_pairs_ids: Set of molecule IDs without pairs
        fragdb_con: SQLite connection to fragdb for detailed output
        detailed_output_path: Optional path to save detailed per-molecule data
    """
    # Create parent directory if it doesn't exist
    output_file_path.parent.mkdir(parents=True, exist_ok=True)
    
    # Summary statistics with clear distinction between fragdb and index levels
    summary_data = {
        'Metric': [
            'Fragdb_Total_Molecules',
            'Fragdb_Successful_Molecules',
            'Fragdb_Error_Molecules',
            'Fragdb_Molecules_With_Pairs',
            'Fragdb_Molecules_Without_Pairs',
            'Fragdb_Max_Possible_Pairs',
            'Fragdb_MMP_Density',
            'Fragdb_Connectivity_Percentage',
            'Fragdb_Connectivity_Promille',
            'Fragdb_Pairs_Per_Molecule',
            'Index_Total_Compounds',
            'Index_Max_Possible_Pairs',
            'Index_MMP_Density',
            'Index_Connectivity_Percentage',
            'Index_Connectivity_Promille',
            'Index_Pairs_Per_Molecule',
            'Total_Pair_Records',
            'Unique_Molecular_Pairs',
        ],
        'Value': [
            mol_stats['fragdb_total_molecules'],
            mol_stats['fragdb_successful_molecules'],
            mol_stats['fragdb_error_molecules'],
            mol_stats['molecules_with_pairs_count'],
            mol_stats['molecules_without_pairs_count'],
            metrics['fragdb_max_possible_pairs'],
            metrics['fragdb_MMP_density'],
            metrics['fragdb_connectivity_percentage'],
            metrics['fragdb_connectivity_promille'],
            metrics['fragdb_pairs_per_molecule'],
            mol_stats['index_total_compounds'],
            metrics['index_max_possible_pairs'],
            metrics['index_MMP_density'],
            metrics['index_connectivity_percentage'],
            metrics['index_connectivity_promille'],
            metrics['index_pairs_per_molecule'],
            metrics['total_pair_records'],
            metrics.get('unique_pairs', 0),
        ]
    }
    summary_df = pd.DataFrame(summary_data)
    summary_df.to_csv(output_file_path, index=False)
    
    # Detailed per-molecule data (optional)
    if detailed_output_path:
        detailed_output_path.parent.mkdir(parents=True, exist_ok=True)
        
        # Start with molecules that have pairs
        if len(pairs_per_molecule_df) > 0:
            with_pairs_df = pairs_per_molecule_df[['public_id', 'clean_smiles', 'num_pairs']].copy()
            with_pairs_df.rename(columns={'public_id': 'molecule_id', 'clean_smiles': 'smiles'}, inplace=True)
        else:
            with_pairs_df = pd.DataFrame(columns=['molecule_id', 'smiles', 'num_pairs'])
        
        # Add molecules without pairs if any exist
        if len(molecules_without_pairs_ids) > 0:
            # Only fetch SMILES for molecules without pairs if detailed output is requested
            placeholders = ','.join('?' * len(molecules_without_pairs_ids))
            query = f"SELECT title, normalized_smiles FROM record WHERE title IN ({placeholders})"
            cursor = fragdb_con.execute(query, list(molecules_without_pairs_ids))
            without_pairs_data = cursor.fetchall()
            
            without_pairs_df = pd.DataFrame(without_pairs_data, columns=['molecule_id', 'smiles'])
            without_pairs_df['num_pairs'] = 0
        else:
            without_pairs_df = pd.DataFrame(columns=['molecule_id', 'smiles', 'num_pairs'])
        
        # Combine and sort by num_pairs descending
        detailed_df = pd.concat([with_pairs_df, without_pairs_df], ignore_index=True)
        detailed_df = detailed_df.sort_values('num_pairs', ascending=False)
        detailed_df.to_csv(detailed_output_path, index=False)


def main():
    """Main function to analyze MMPA database complexity."""
    args = parse_args()
    
    # Validate input files
    mmpdb_path = Path(args.mmpdb_path)
    if not mmpdb_path.exists():
        print(f"Error: MMPDB file does not exist: {mmpdb_path}", file=sys.stderr)
        sys.exit(1)
    
    fragdb_path = Path(args.fragdb)
    if not fragdb_path.exists():
        print(f"Error: Fragdb file does not exist: {fragdb_path}", file=sys.stderr)
        sys.exit(1)
    
    # Get output paths
    output_file_path = Path(args.output_file_path)
    detailed_output_path = Path(args.detailed_output) if args.detailed_output else None
    
    # Connect to databases
    try:
        mmpdb_con = sqlite3.connect(mmpdb_path)
        fragdb_con = sqlite3.connect(fragdb_path)
    except sqlite3.Error as e:
        print(f"Error: Failed to connect to database: {e}", file=sys.stderr)
        sys.exit(1)
    
    try:
        # 1. Get molecule ID sets from fragdb (successful and error records)
        successful_ids, error_ids = get_fragdb_molecule_sets(fragdb_con)
        
        # 2. Get molecule ID set from index (molecules with pairs)
        index_ids = get_index_molecule_set(mmpdb_con)
        
        # === SANITY CHECKS ===
        # Check that index molecules are a subset of successfully fragmented molecules
        if not index_ids.issubset(successful_ids):
            orphan_ids = index_ids - successful_ids
            print(f"WARNING: Found {len(orphan_ids)} molecules in index that are not in fragdb successful records!", file=sys.stderr)
            print(f"Example orphan IDs: {list(orphan_ids)[:5]}", file=sys.stderr)
        
        # 3. Calculate statistics from sets
        mol_stats = calculate_molecule_sets(successful_ids, error_ids, index_ids)
        
        # 4. Get pair count
        total_pair_records = get_pair_count(mmpdb_con)
        
        # 5. Count unique molecular pairs
        unique_pairs = get_unique_pairs_count(mmpdb_con)
        
        # 6. Get pairs per molecule (for molecules with pairs) - only query needed for detailed stats
        pairs_per_molecule_df = get_pairs_per_molecule(mmpdb_con)
        
        # === SANITY CHECK: pairs_per_molecule_df should match index_ids ===
        pairs_df_ids = set(pairs_per_molecule_df['public_id'].values)
        if pairs_df_ids != index_ids:
            print("WARNING: Mismatch between pairs_per_molecule_df and index_ids!", file=sys.stderr)
            print(f"  pairs_per_molecule_df count: {len(pairs_df_ids)}", file=sys.stderr)
            print(f"  index_ids count: {len(index_ids)}", file=sys.stderr)
            missing_in_pairs_df = index_ids - pairs_df_ids
            missing_in_index = pairs_df_ids - index_ids
            if missing_in_pairs_df:
                print(f"  Molecules in index but not in pairs_per_molecule_df: {len(missing_in_pairs_df)}", file=sys.stderr)
            if missing_in_index:
                print(f"  Molecules in pairs_per_molecule_df but not in index: {len(missing_in_index)}", file=sys.stderr)
        
        # Verify mol_stats counts match our sets
        if mol_stats['index_total_compounds'] != len(index_ids):
            print(f"WARNING: mol_stats index count mismatch! mol_stats={mol_stats['index_total_compounds']}, index_ids={len(index_ids)}", file=sys.stderr)
        
        if mol_stats['molecules_with_pairs_count'] != len(index_ids):
            print(f"WARNING: molecules_with_pairs_count mismatch! mol_stats={mol_stats['molecules_with_pairs_count']}, index_ids={len(index_ids)}", file=sys.stderr)
        
        # 7. Calculate complexity metrics at both levels
        metrics = calculate_complexity_metrics(
            mol_stats,
            unique_pairs,
            total_pair_records,
        )
        
        # 8. Get molecules without pairs (set difference)
        molecules_without_pairs_ids = successful_ids - index_ids
        
        # 9. Save results
        save_results(
            output_file_path,
            mol_stats,
            metrics,
            pairs_per_molecule_df,
            molecules_without_pairs_ids,
            fragdb_con,
            detailed_output_path
        )
        
    except Exception as e:
        print(f"Error during analysis: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)
    finally:
        mmpdb_con.close()
        fragdb_con.close()


if __name__ == "__main__":
    main()
