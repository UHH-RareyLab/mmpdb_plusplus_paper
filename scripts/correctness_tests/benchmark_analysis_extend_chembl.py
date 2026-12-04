#!/usr/bin/env python3
"""
Benchmark Analysis Script for extend_chembl Workflow

Parses benchmark files from the extend_chembl workflow and generates summary reports.

Usage:
    python benchmark_analysis_extend_chembl.py file1.tsv file2.tsv [file3.tsv ...] [--output-dir OUTPUT_DIR]

Arguments:
    benchmark_files: One or more benchmark files to process
    --output-dir: Directory to save output files (default: current directory)

Outputs:
    - overview_table.csv: Aggregated resources by workflow step
    - extension_summary.csv: Summary for the extension workflow
    - raw_benchmarks.csv: Raw concatenation of all benchmark files
"""

import pandas as pd
import pathlib
import argparse
import sys

from mmpdb_iterative_experiments.utils.benchmark_analysis_utils import (
    aggregate_benchmarks,
    calculate_workflow_resources,
    concatenate_raw_benchmarks
)


def calculate_extension_resources(final_resource_df: pd.DataFrame) -> pd.Series:
    """
    Calculate total resources for extension workflow in extend_chembl.
    
    Args:
        final_resource_df: Aggregated resource DataFrame
        
    Returns:
        Series with total resources for extension workflow
    """
    # Define workflow steps for extend_chembl
    # Adjust these based on the actual workflow steps in extend_chembl
    extension_workflow_steps = [
        "create_combined",
        "extend_radius",
        "fragment_new",
        "limit_small",
        "merge_base",
    ]
    
    return calculate_workflow_resources(final_resource_df, extension_workflow_steps)


def main():
    """Main execution function."""
    parser = argparse.ArgumentParser(
        description="Analyze benchmark files from extend_chembl workflow and generate summary reports.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )
    parser.add_argument(
        "benchmark_files",
        type=pathlib.Path,
        nargs="+",
        help="One or more benchmark files to process"
    )
    parser.add_argument(
        "--output-dir",
        type=pathlib.Path,
        default=pathlib.Path("."),
        help="Directory to save output files (default: current directory)"
    )
    
    args = parser.parse_args()
    
    # Validate input files
    missing_files = [f for f in args.benchmark_files if not f.exists()]
    if missing_files:
        print(f"Error: The following files do not exist:", file=sys.stderr)
        for f in missing_files:
            print(f"  - {f}", file=sys.stderr)
        sys.exit(1)
    
    # Create output directory if it doesn't exist
    args.output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"Processing {len(args.benchmark_files)} benchmark file(s)")
    
    # Aggregate benchmarks
    try:
        final_resource_df = aggregate_benchmarks(args.benchmark_files)
    except Exception as e:
        print(f"Error: Failed to aggregate benchmarks: {e}", file=sys.stderr)
        sys.exit(1)
    
    # Concatenate raw benchmarks
    try:
        raw_benchmarks_df = concatenate_raw_benchmarks(args.benchmark_files)
    except Exception as e:
        print(f"Error: Failed to concatenate raw benchmarks: {e}", file=sys.stderr)
        sys.exit(1)
    
    # Calculate summary
    extension_summary = calculate_extension_resources(final_resource_df, )
    
    # Define output paths
    overview_path = args.output_dir / "overview_table.csv"
    extension_path = args.output_dir / "extension_summary.csv"
    raw_benchmarks_path = args.output_dir / "raw_benchmarks.csv"
    
    # Save outputs
    final_resource_df.to_csv(overview_path, index=False)
    print(f"✓ Saved overview table to: {overview_path}")
    
    extension_summary.to_csv(extension_path, header=["value"])
    print(f"✓ Saved extension summary to: {extension_path}")
    
    raw_benchmarks_df.to_csv(raw_benchmarks_path, index=False)
    print(f"✓ Saved raw benchmarks to: {raw_benchmarks_path}")
    
    print("\nAnalysis complete!")


if __name__ == "__main__":
    main()
