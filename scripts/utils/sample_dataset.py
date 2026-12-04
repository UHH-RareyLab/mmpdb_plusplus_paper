#!/usr/bin/env python3
"""
Randomly sample a dataset to a specified size.

This script is used in the complexity analysis workflow to create
smaller subsets of large datasets for faster analysis.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


def sample_dataset(
    input_path: str,
    output_path: str,
    sample_size: int,
    seed: int = 42
) -> None:
    """
    Randomly sample a dataset to a specified size.
    
    Args:
        input_path: Path to the input CSV file
        output_path: Path to write the sampled CSV file
        sample_size: Number of molecules to sample
        seed: Random seed for reproducibility
    """
    # Read the preprocessed dataset
    df = pd.read_csv(input_path, sep='\t')
    
    if sample_size < len(df):
        # Sample the dataset
        df_sampled = df.sample(n=sample_size, random_state=seed)
        print(f'Sampled {sample_size} molecules from {len(df)} total')
    else:
        print("Sample size must be smaller than dataset size, cannot sample.", file=sys.stderr)
        print(f"Size of dataset: {len(df)}, requested sample size: {sample_size}", file=sys.stderr)
        sys.exit(1)

    # Write sampled dataset
    df_sampled.to_csv(output_path, sep='\t', index=False)
    print(f'Wrote sampled dataset to {output_path}')


def main() -> None:
    parser = argparse.ArgumentParser(
        description='Randomly sample a dataset to a specified size'
    )
    parser.add_argument(
        'input_file',
        help='Path to input preprocessed CSV file'
    )
    parser.add_argument(
        'output_file',
        help='Path to output sampled CSV file'
    )
    parser.add_argument(
        '--sample-size',
        type=int,
        required=True,
        help='Number of molecules to randomly sample'
    )
    parser.add_argument(
        '--seed',
        type=int,
        default=42,
        help='Random seed for reproducibility (default: 42)'
    )
    
    args = parser.parse_args()
    
    sample_dataset(
        args.input_file,
        args.output_file,
        args.sample_size,
        args.seed
    )


if __name__ == '__main__':
    main()
