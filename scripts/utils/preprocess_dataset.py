#!/usr/bin/env python3
"""
Preprocess a single dataset for runtime experiments.

This script reads a raw CSV/TSV dataset and converts it to a standardised
tab-separated format with the following column layout:

    SMILES  ID  [Property]

The Property column is optional and only included when ``--properties-col``
is specified.  When ``--drop-missing-properties`` is also given, every row
that contains a missing (NaN) value in the property column is silently
discarded before writing the output file.

Duplicate molecule IDs (``ID`` column) are removed, keeping the first
occurrence.  Removed duplicates can optionally be saved to a separate file
via ``--duplicates-output``.
"""

import argparse
import pathlib
import sys
import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description="Preprocess a dataset to standardized format (SMILES, ID)"
    )
    parser.add_argument(
        "input_file",
        type=pathlib.Path,
        help="Path to the raw dataset CSV file",
    )
    parser.add_argument(
        "output_file",
        type=pathlib.Path,
        help="Path where the processed dataset will be saved",
    )
    parser.add_argument(
        "--smiles-col",
        type=str,
        required=True,
        help="Name of the column containing SMILES strings",
    )
    parser.add_argument(
        "--id-col",
        type=str,
        required=True,
        help="Name of the column containing molecule IDs",
    )
    parser.add_argument(
        "--sep",
        type=str,
        default=",",
        help="Separator used in the input file (default: ','). Use '\\t' for tab.",
    )
    parser.add_argument(
        "--dataset-name",
        type=str,
        help="Name of the dataset (for logging purposes)",
    )
    parser.add_argument(
        "--properties-col",
        type=str,
        default=None,
        help="Name of an optional column containing property values to include as a third output column.",
    )
    parser.add_argument(
        "--drop-missing-properties",
        action="store_true",
        help=(
            "When set, rows where the property column contains a missing value (NaN) "
            "are dropped before writing the output. Only has an effect when "
            "--properties-col is also specified."
        ),
    )
    parser.add_argument(
        "--duplicates-output",
        type=pathlib.Path,
        default=None,
        help="Path where duplicated entries will be saved (optional)",
    )
    
    args = parser.parse_args()
    
    # Check if input file exists
    if not args.input_file.exists():
        print(f"ERROR: Input file not found: {args.input_file}", file=sys.stderr)
        sys.exit(1)
    
    # Log processing info
    dataset_name = args.dataset_name or args.input_file.stem
    print(f"Processing dataset: {dataset_name}")
    print(f"  Input: {args.input_file}")
    print(f"  Output: {args.output_file}")
    print(f"  Input separator: {repr(args.sep)}")
    
    try:
        # Read the dataset with specified separator
        df = pd.read_csv(args.input_file, sep=args.sep)
        
        # Check if required columns exist
        if args.smiles_col not in df.columns:
            raise ValueError(
                f"Column '{args.smiles_col}' not found in dataset. "
                f"Available columns: {list(df.columns)}"
            )
        if args.id_col not in df.columns:
            raise ValueError(
                f"Column '{args.id_col}' not found in dataset. "
                f"Available columns: {list(df.columns)}"
            )
        if args.properties_col is not None and args.properties_col not in df.columns:
            raise ValueError(
                f"Properties column '{args.properties_col}' not found in dataset. "
                f"Available columns: {list(df.columns)}"
            )
        
        # Select and rename columns to standardized format
        cols = [args.smiles_col, args.id_col]
        rename_map = {args.smiles_col: "SMILES", args.id_col: "ID"}
        if args.properties_col is not None:
            cols.append(args.properties_col)
            rename_map[args.properties_col] = "Property"
            print(f"  Including property column: '{args.properties_col}'")
        df_processed = df[cols].rename(columns=rename_map)

        # Drop rows with missing property values if requested
        if args.properties_col is not None and args.drop_missing_properties:
            n_before = len(df_processed)
            df_processed = df_processed.dropna(subset=["Property"])
            n_dropped = n_before - len(df_processed)
            if n_dropped > 0:
                print(f"  Dropped {n_dropped} rows with missing property values")

        # Identify and remove duplicates
        duplicates = df_processed[df_processed.duplicated(subset=['ID'], keep=False)]
        df_unique = df_processed.drop_duplicates(subset=['ID'], keep='first')
        
        # Save duplicates to output file if specified
        if args.duplicates_output:
            args.duplicates_output.parent.mkdir(parents=True, exist_ok=True)
            duplicates.to_csv(args.duplicates_output, index=False, sep='\t')
            print(f"  Found and saved {len(duplicates)} duplicate entries to {args.duplicates_output}")
        elif len(duplicates) > 0:
            print(f"  Found {len(duplicates)} duplicate entries (not saved)")
        
        # Create output directory if it doesn't exist
        args.output_file.parent.mkdir(parents=True, exist_ok=True)
        
        # Save as tab-separated file
        df_unique.to_csv(args.output_file, index=False, sep='\t')
        
        print(f"  Successfully processed {len(df_unique)} unique records")
        
    except Exception as e:
        print(f"ERROR: Failed to process dataset: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
