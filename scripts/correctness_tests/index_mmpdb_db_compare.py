#!/usr/bin/env python3
"""
MMPDB Database Comparison Tool

This script creates output databases and compares them based on the logic from the Jupyter notebook.
"""

import argparse
import sqlite3
import pathlib
from mmpdb_iterative_experiments.utils.mmpdb_compare_utils import (
    write_stats_comparison,
    compare_datasets,
    get_compound_differences_and_write
)
from datetime import datetime


def main():
    """Main entry point with command line argument parsing."""
    parser = argparse.ArgumentParser(
        description="Compare two MMPDB databases",
    )

    parser.add_argument(
        "output_file",
        type=str,
        help="Output file where all generated files will be stored"
    )
    
    parser.add_argument(
        "--db-a-filename",
        type=str,
        required=True,
        help="Filename for database A"
    )
    
    parser.add_argument(
        "--db-b-filename",
        type=str,
        required=True,
        help="Filename for database B"
    )
    
    parser.add_argument(
        "--output-smiles-file",
        type=str,
        required=False,
        help="Optional output file for SMILES of different molecules"
    )

    args = parser.parse_args()

    db_a_filename = args.db_a_filename
    db_b_filename = args.db_b_filename

    with open(args.output_file, 'w', encoding='utf-8') as compare_results_file:
        compare_results_file.write("MMPDB Database Comparison Results\n")
        compare_results_file.write("=" * 50 + "\n\n")
        compare_results_file.write(f"Comparison performed on: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n\n")

        write_stats_comparison(
            db_a_path=db_a_filename,
            db_b_path=db_b_filename,
            compare_results_file=compare_results_file
        )

        # Ensure db_a_con and db_b_con are defined before calling compare_datasets
        db_a_con = sqlite3.connect(db_a_filename)
        db_b_con = sqlite3.connect(db_b_filename)

        # Add datasets comparison
        compare_datasets(db_a_con, db_b_con, compare_results_file)

        db_a_con.close()
        db_b_con.close()
    
    # Identify compound differences and write SMILES file if output path is specified
    if args.output_smiles_file:
        get_compound_differences_and_write(
            db_a_path=pathlib.Path(db_a_filename),
            db_b_path=pathlib.Path(db_b_filename),
            output_file=pathlib.Path(args.output_smiles_file),
            label_a="A",
            label_b="B"
        )
        
        print(f"SMILES differences written to: {args.output_smiles_file}")

    print(f"Comparison complete! Results written to: {args.output_file}")


if __name__ == "__main__":
    main()
