#!/usr/bin/env python3
"""
Benchmark Analysis Script for calc_chembl Workflow

Parses benchmark files from the calc_chembl workflow and generates summary reports.

Usage:
    python benchmark_analysis_calc_chembl.py file1.tsv file2.tsv [file3.tsv ...] [--output-dir OUTPUT_DIR]

Arguments:
    benchmark_files: One or more benchmark files to process
    --output-dir: Directory to save output files (default: current directory)

Outputs:
    - overview_table.csv: Aggregated resources by workflow step
    - all_radii_summary.csv: Summary for all radii workflow
    - separate_radii_summary.csv: Summary for separate radii workflow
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


def calculate_separate_radii_resources(final_resource_df: pd.DataFrame) -> pd.Series:
    """
    Calculate total resources for separate radii workflow in calc_chembl.
    
    Args:
        final_resource_df: Aggregated resource DataFrame
        
    Returns:
        Series with total resources for separate radii workflow
    """
    separate_radii_workflow_steps = [
        "frag_calc", "frag_constants", "frag_partition", 
        "index_radius", "merge_radius", "smi_split"
    ]
    
    return calculate_workflow_resources(final_resource_df, separate_radii_workflow_steps)


def calculate_all_radii_resources(final_resource_df: pd.DataFrame) -> pd.Series:
    """
    Calculate total resources for all radii workflow in calc_chembl.
    
    Args:
        final_resource_df: Aggregated resource DataFrame
        
    Returns:
        Series with total resources for all radii workflow
    """
    all_radii_workflow_steps = [
        "frag_calc", "frag_constants", "frag_partition", 
        "index_all", "merge_all", "smi_split"
    ]
    
    return calculate_workflow_resources(final_resource_df, all_radii_workflow_steps)



def main():
    """Main execution function."""
    parser = argparse.ArgumentParser(
        description="Analyze benchmark files and generate summary reports.",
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
    
    # Calculate summaries
    separate_radii_summary = calculate_separate_radii_resources(final_resource_df)
    all_radii_summary = calculate_all_radii_resources(final_resource_df)
    
    # Define output paths
    overview_path = args.output_dir / "overview_table.csv"
    all_radii_path = args.output_dir / "all_radii_summary.csv"
    separate_radii_path = args.output_dir / "separate_radii_summary.csv"
    raw_benchmarks_path = args.output_dir / "raw_benchmarks.csv"
    
    # Save outputs
    final_resource_df.to_csv(overview_path, index=False)
    print(f"✓ Saved overview table to: {overview_path}")
    
    all_radii_summary.to_csv(all_radii_path, header=["value"])
    print(f"✓ Saved all radii summary to: {all_radii_path}")
    
    separate_radii_summary.to_csv(separate_radii_path, header=["value"])
    print(f"✓ Saved separate radii summary to: {separate_radii_path}")
    
    raw_benchmarks_df.to_csv(raw_benchmarks_path, index=False)
    print(f"✓ Saved raw benchmarks to: {raw_benchmarks_path}")
    
    print("\nAnalysis complete!")


if __name__ == "__main__":
    main()
