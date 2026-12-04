#!/usr/bin/env python3
"""
Find molecules present in the first smi.gz file but not in the second.

This script:
1. Reads two .smi.gz files
2. Compares SMILES strings from both files (no normalization)
3. Outputs molecules (SMILES and ID) from the first file that are not in the second file
"""

import argparse
import gzip
from pathlib import Path
from typing import Set, Tuple, List, Optional


# ============================================================================
# OPERATORS: Pure functions with no I/O or side effects
# ============================================================================

def parse_smi_line(line: str) -> Optional[Tuple[str, str]]:
    """
    Parse a SMILES line to extract SMILES and ID (operator).
    
    Args:
        line: SMI line to parse
        
    Returns:
        Tuple of (smiles, identifier) or None if line should be skipped
    """
    line = line.strip()
    if not line or line.startswith('#'):
        return None
    
    parts = line.split()
    if len(parts) < 1:
        return None
    
    smiles = parts[0].strip()
    # ID is optional - use second column if present, else use smiles as identifier
    identifier = parts[1].strip() if len(parts) >= 2 else smiles
    
    return smiles, identifier


def process_smi_lines(lines: List[str]) -> Tuple[Set[str], dict, List[str]]:
    """
    Process SMI lines to extract SMILES and track entries (operator).
    
    Args:
        lines: List of raw SMI line strings
        
    Returns:
        Tuple of (smiles_set, smiles_to_entries_dict, error_messages_list)
        where smiles_to_entries_dict maps SMILES to list of (smiles, identifier) tuples
    """
    smiles_set = set()
    smiles_to_entries = {}
    errors = []
    
    for line_num, line in enumerate(lines, 1):
        parsed = parse_smi_line(line)
        if parsed is None:
            continue
        
        smiles, identifier = parsed
        smiles_set.add(smiles)
        if smiles not in smiles_to_entries:
            smiles_to_entries[smiles] = []
        smiles_to_entries[smiles].append((smiles, identifier))
    
    return smiles_set, smiles_to_entries, errors


def find_difference(first_smiles: Set[str], second_smiles: Set[str]) -> Set[str]:
    """
    Find SMILES present in first but not in second (operator).
    
    Args:
        first_smiles: Set of SMILES from first file
        second_smiles: Set of SMILES from second file
        
    Returns:
        Set of SMILES in first but not in second
    """
    return first_smiles - second_smiles


# ============================================================================
# INTEGRATORS: Functions that handle I/O and orchestrate operators
# ============================================================================

def read_smi_gz_file(smi_gz_file: Path) -> Tuple[Set[str], dict, List[str]]:
    """
    Read and process a .smi.gz file (integrator).
    
    Args:
        smi_gz_file: Path to .smi.gz file
        
    Returns:
        Tuple of (smiles_set, smiles_to_entries_dict, error_messages_list)
    """
    if not smi_gz_file.exists():
        raise FileNotFoundError(f"File not found: {smi_gz_file}")
    
    try:
        with gzip.open(smi_gz_file, 'rt') as f:
            lines = f.readlines()
    except Exception as e:
        raise IOError(f"Error reading {smi_gz_file}: {e}")
    
    smiles_set, smiles_to_entries, errors = process_smi_lines(lines)
    
    # Print statistics
    print(f"Read {len(lines)} lines from {smi_gz_file.name}")
    print(f"  Unique SMILES: {len(smiles_set)}")
    if errors:
        print(f"  Skipped {len(errors)} invalid or unparseable entries")
    
    return smiles_set, smiles_to_entries, errors


def write_difference_to_file(output_file: Path, difference_smiles: Set[str], 
                             first_smiles_to_entries: dict) -> int:
    """
    Write difference SMILES to output file (integrator).
    
    Args:
        output_file: Path to output file
        difference_smiles: Set of SMILES to write
        first_smiles_to_entries: Dictionary mapping SMILES to entries from first file
        
    Returns:
        Number of entries written
    """
    count = 0
    with open(output_file, 'w') as f:
        for smiles in sorted(difference_smiles):
            # Write all entries for this SMILES
            for original_smiles, identifier in first_smiles_to_entries[smiles]:
                f.write(f"{original_smiles}\t{identifier}\n")
                count += 1
    
    return count


def validate_inputs(first_file: Path, second_file: Path) -> None:
    """
    Validate input paths (integrator).
    
    Args:
        first_file: Path to first smi.gz file
        second_file: Path to second smi.gz file
        
    Raises:
        FileNotFoundError: If input files don't exist
    """
    if not first_file.exists():
        raise FileNotFoundError(f"First file not found: {first_file}")
    
    if not second_file.exists():
        raise FileNotFoundError(f"Second file not found: {second_file}")


def parse_arguments() -> argparse.Namespace:
    """
    Parse command-line arguments (integrator).
    
    Returns:
        Parsed arguments namespace
    """
    parser = argparse.ArgumentParser(
        description="Find molecules present in the first smi.gz file but not in the second.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  %(prog)s first.smi.gz second.smi.gz -o difference.smi
  
The script reads both .smi.gz files and outputs molecules from the
first file that are not present in the second file to the specified output file.
        """
    )
    
    parser.add_argument(
        "first_file",
        type=Path,
        help="First .smi.gz file"
    )
    
    parser.add_argument(
        "second_file",
        type=Path,
        help="Second .smi.gz file"
    )
    
    parser.add_argument(
        "-o", "--output",
        type=Path,
        required=True,
        help="Output file path for results"
    )
    
    return parser.parse_args()


def main():
    """Main function orchestrating the workflow (integrator)."""
    args = parse_arguments()
    
    # Validate inputs
    print("Validating inputs...")
    validate_inputs(args.first_file, args.second_file)
    
    # Read first file
    print(f"\nReading first file: {args.first_file}")
    first_smiles, first_smiles_to_entries, first_errors = read_smi_gz_file(args.first_file)
    
    # Read second file
    print(f"\nReading second file: {args.second_file}")
    second_smiles, _, second_errors = read_smi_gz_file(args.second_file)
    
    # Find difference
    print("\nFinding difference...")
    difference = find_difference(first_smiles, second_smiles)
    
    print(f"  SMILES in first file: {len(first_smiles)}")
    print(f"  SMILES in second file: {len(second_smiles)}")
    print(f"  SMILES in first but not in second: {len(difference)}")
    
    # Write output
    if len(difference) == 0:
        print("\nNo differences found.")
        return
    
    print(f"\nWriting output to {args.output}...")
    count = write_difference_to_file(args.output, difference, first_smiles_to_entries)
    print(f"Wrote {count} entries to {args.output}")


if __name__ == "__main__":
    main()
