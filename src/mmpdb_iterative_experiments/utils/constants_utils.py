"""
Utilities for working with mmpdb constant SMILES and fragdb_constants TSV output.

Shared between scripts that need to compare or filter mmpdb index/fragment
databases against a `mmpdb fragdb_constants`-style allowed-constants list
(e.g. the constant-frequency filtering and diagnostic scripts under
scripts/utils and scripts/correctness_tests).
"""

import gzip
import re
from pathlib import Path
from typing import Set


ATTACHMENT_POINT_RE = re.compile(r"\[\*:\d+\]")


def labeled_to_bare_star(smiles: str) -> str:
    """
    Convert a labeled constant SMILES (e.g. "[*:1]CC.[*:2]c1ccccc1") to the
    bare '*' notation used in fragdb_constants TSV output (operator).

    Args:
        smiles: Constant SMILES with numbered attachment points

    Returns:
        Constant SMILES with attachment points replaced by bare '*'
    """
    return ATTACHMENT_POINT_RE.sub("*", smiles)


def parse_constants_tsv_line(line: str) -> str | None:
    """
    Parse a constants TSV line to extract the constant SMILES (operator).

    Args:
        line: TSV line to parse ("constant<TAB>N" format)

    Returns:
        Constant SMILES, or None if line should be skipped
    """
    line = line.strip()
    if not line or line.startswith('#') or line.startswith('constant\t'):
        return None

    parts = line.split('\t')
    if len(parts) < 1:
        return None

    return parts[0].strip()


def read_allowed_constants(constants_file: Path) -> Set[str]:
    """
    Read the set of allowed constant SMILES from a TSV(.gz) file (integrator).

    Args:
        constants_file: Path to constants TSV or TSV.gz file with constant
            SMILES (bare '*' notation) in the first column

    Returns:
        Set of allowed constant SMILES strings
    """
    opener = gzip.open if constants_file.suffix == '.gz' else open
    with opener(constants_file, 'rt') as f:
        lines = f.readlines()

    allowed = set()
    for line in lines:
        constant = parse_constants_tsv_line(line)
        if constant is not None:
            allowed.add(constant)

    print(f"Read {len(allowed)} allowed constants from {constants_file}")
    return allowed
