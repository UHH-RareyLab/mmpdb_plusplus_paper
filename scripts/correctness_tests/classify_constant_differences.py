#!/usr/bin/env python3
"""
Classify pair-count differences between an extended mmpdb index database
and the corresponding full/reference build by whether they are explained by
the chembl34-vs-chembl35 constant frequency cap (`--max-count`) difference.

Background: an mmpdb `--extend` run starts from a base index built with its
own constant frequency cap. Two effects follow from the base (chembl34) and
target (chembl35) caps differing:
  - forward leak: a constant allowed under the chembl34 cap but excluded
    under the chembl35 cap still has its base pairs baked into the
    extended index, because extension never retroactively removes them.
  - reverse missing: a constant excluded under the chembl34 cap but allowed
    under the chembl35 cap never had its base-only (old x old) pairs
    generated in the first place, and extension only adds pairs that touch
    a newly-added compound, so it cannot retroactively add them either.

This script does not modify any database. For one extended/full database
pair (typically one radius), it:
1. Finds every constant whose per-constant pair count differs between the
   extended and full databases (via
   mmpdb_compare_utils.get_constant_pair_count_differences - the aggregation
   and diffing happen in SQL, so only the actually differing constants are
   ever handled in Python)
2. Classifies each differing constant as forward_leak, reverse_missing, or
   unexplained, based on whether it was allowed under the chembl34 and
   chembl35 constants-file caps
3. Cross-checks the classification against an independently measured total
   pair-count difference (sum of per-constant deltas must equal it exactly)
4. Traces the same differences down the derived tables that build on the
   pair table - rule_environment, rule, rule_smiles - attributing every
   changed row's pair count back to constants (see the derived-table section)
5. Writes a human-readable report, and optionally a TSV dump of the
   unexplained constants for follow-up inspection
"""

import argparse
import re
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Set, Tuple

import pandas as pd

from mmpdb_iterative_experiments.utils.constants_utils import (
    labeled_to_bare_star,
    read_allowed_constants,
)
from mmpdb_iterative_experiments.utils.mmpdb_compare_utils import (
    diff_pair_counts,
    get_constant_pair_count_differences,
    get_constant_pairs_with_table_keys,
    get_total_pair_count,
    load_table_rows_to_pair_counts,
    validate_mmpdb_index_database,
    validate_ruleenv_numpairs_to_tablecount_consistency,
)

CATEGORIES = ("forward_leak", "reverse_missing", "unexplained")

CATEGORY_LABELS = {
    "forward_leak": "Forward leak (explained: allowed in chembl34, excluded in chembl35)",
    "reverse_missing": "Reverse missing (explained: excluded in chembl34, allowed in chembl35)",
    "unexplained": "Unexplained",
}


# The derived tables validated below the per-constant analysis, in the order they
# build on the pair table: constant -> pair -> rule_environment -> rule ->
# rule_smiles. Each has its own dedicated classifier (_classify_rule_*_differences)
# rather than a generic dispatch; this tuple only fixes their display order.
DERIVED_TABLE_ORDER = ("rule_environment", "rule", "rule_smiles")


# ============================================================================
# OPERATORS: Pure functions with no I/O or side effects
# ============================================================================


RADIUS_LABEL_RE = re.compile(r"radius-(\d+)")


def _extract_radius_label(path: Path) -> str:
    """
    Extract a human-readable radius label from an mmpdb filename (operator).

    Args:
        path: Path to an mmpdb index file, expected to contain "radius-N"

    Returns:
        The radius number as a string, or the file stem if no such pattern
        is found
    """
    match = RADIUS_LABEL_RE.search(path.name)
    if match:
        return match.group(1)
    # Note: printing is acceptable here as this is called during CLI workflow setup,
    # not in a reusable operator context
    print(f"Warning: Could not find 'radius-N' pattern in '{path.name}', using stem '{path.stem}' instead")
    return path.stem


def _classify_constant_difference(delta: int, in_chembl34: bool, in_chembl35: bool) -> str:
    """
    Classify a single differing constant based on the sign of its
    pair-count delta and whether it was allowed under each build's own
    constants cap (operator).

    Args:
        delta: pairs_ext - pairs_full for this constant
        in_chembl34: whether the constant was allowed under the chembl34
            (base index) frequency cap
        in_chembl35: whether the constant was allowed under the chembl35
            (full/target build) frequency cap

    Returns:
        "forward_leak" if the constant was allowed in the base but not the
        target and extend has more pairs than full; "reverse_missing" if
        the reverse holds; "unexplained" otherwise
    """
    if delta > 0 and in_chembl34 and not in_chembl35:
        return "forward_leak"
    if delta < 0 and not in_chembl34 and in_chembl35:
        return "reverse_missing"
    return "unexplained"


def _classify_constant_differences(
    diff_df: pd.DataFrame,
    chembl34_constants: Set[str],
    chembl35_constants: Set[str],
) -> pd.DataFrame:
    """
    Classify every differing constant in a pair-count diff table (operator).

    Args:
        diff_df: DataFrame with columns [constant_smiles, pairs_a, pairs_b],
            as returned by get_constant_pair_count_differences, where "a" is
            the extended database and "b" is the full/reference database
        chembl34_constants: Constants allowed under the chembl34 cap, bare
            '*' notation
        chembl35_constants: Constants allowed under the chembl35 cap, bare
            '*' notation

    Returns:
        Copy of diff_df with added columns: bare_smiles, in_chembl34,
        in_chembl35, delta, category
    """
    classified = diff_df.copy()
    classified["bare_smiles"] = classified["constant_smiles"].map(labeled_to_bare_star)
    classified["in_chembl34"] = classified["bare_smiles"].isin(chembl34_constants)
    classified["in_chembl35"] = classified["bare_smiles"].isin(chembl35_constants)
    classified["delta"] = classified["pairs_a"] - classified["pairs_b"]
    classified["category"] = [
        _classify_constant_difference(delta, in34, in35)
        for delta, in34, in35 in zip(
            classified["delta"], classified["in_chembl34"], classified["in_chembl35"]
        )
    ]
    return classified


def _summarize_constant_classification(classified_df: pd.DataFrame) -> Dict[str, Dict[str, int]]:
    """
    Aggregate per-category constant counts and net pair deltas (operator).

    Args:
        classified_df: Output of classify_differences

    Returns:
        Dict keyed by category with "constants" and "pairs_delta" sub-keys;
        all three categories are always present, even if empty
    """
    summary = {cat: {"constants": 0, "pairs_delta": 0} for cat in CATEGORIES}
    for category, group in classified_df.groupby("category"):
        summary[str(category)] = {
            "constants": len(group),
            "pairs_delta": int(group["delta"].sum()),
        }
    return summary


def _constant_explained_fraction(classified_df: pd.DataFrame) -> float:
    """
    Compute the fraction of differing pairs explained by forward_leak or
    reverse_missing, measured by absolute pair-count delta (operator).

    Args:
        classified_df: Output of classify_differences

    Returns:
        Percentage (0-100) of total |delta| accounted for by explained
        categories; 100.0 if there are no differences at all
    """
    abs_deltas = classified_df["delta"].abs()
    total_abs_delta = int(abs_deltas.sum())
    if total_abs_delta == 0:
        return 100.0

    explained_mask = classified_df["category"].isin(("forward_leak", "reverse_missing"))
    explained_abs_delta = int(abs_deltas[explained_mask].sum())
    return 100.0 * explained_abs_delta / total_abs_delta


def _format_constant_section(result: Dict) -> str:
    """
    Format a single radius's analysis result as a human-readable report
    section (operator).

    Args:
        result: Per-radius result dict, as built by analyze_radius

    Returns:
        Multi-line report section as a single string
    """
    lines = [
        f"Radius {result['radius_label']}",
        "-" * 60,
        f"  Extended db: {result['extended_db']}",
        f"  Full db:     {result['full_db']}",
        f"  Total pairs: extended={result['pairs_ext_total']:,}  "
        f"full={result['pairs_full_total']:,}  "
        f"net diff={result['net_diff_direct']:+,}",
        "",
    ]

    for category in CATEGORIES:
        stats = result["constant_summary"][category]
        lines.append(
            f"  {CATEGORY_LABELS[category]}: "
            f"{stats['constants']} constants, {stats['pairs_delta']:+,} pairs"
        )

    lines.extend([
        "",
        f"  Explained: {result['constant_explained_pct']:.2f}% of differing pairs",
        f"  Invariant check (sum(delta) == direct total diff): "
        f"{'OK' if result['constant_invariant_ok'] else 'MISMATCH - see warning above'}",
        "",
    ])
    return "\n".join(lines)


# ----------------------------------------------------------------------------
# Derived-table attribution
#
# Below the per-constant analysis the same differences are traced through the
# three tables that build on the pair table: rule_environment, rule and
# rule_smiles. Each has its own classifier (kept separate on purpose, so each
# reads top-to-bottom against its own schema), but they share the same
# arithmetic: a changed row is "explained" only if every constant contributing
# to it is cap-explained AND those constants account for the row's whole
# pair-count delta (residual == 0). A nonzero residual means part of the change
# comes from a constant that is NOT in the differing-constants set - a zero-net
# constant that merely redistributed its pairs - which the per-constant analysis
# cannot see.
#
# A "cell" is one (row_key, constant_smiles) bucket holding the pair count that
# the constant contributes to that row. The three classifiers differ ONLY in how
# a pair is projected onto its row key; the cell diffing and attribution below
# are identical, so they are shared.
# ----------------------------------------------------------------------------


# Columns every derived-table classification carries after its key columns.
_ATTRIBUTION_COLUMNS = [
    "pairs_ext",
    "pairs_full",
    "delta",
    "attributed_delta",
    "residual",
    "n_differing_constants",
    "classification",
]


def _diff_constant_cells(
    cells_ext: Dict[Tuple, int], cells_full: Dict[Tuple, int]
) -> Dict[Tuple, int]:
    """Return the (row_key, constant) cells whose pair count differs (operator).

    Args:
        cells_ext: Per-cell pair counts for the extended database
        cells_full: Per-cell pair counts for the full/reference database

    Returns:
        Dict mapping (row_key, constant_smiles) to its nonzero
        pairs_ext - pairs_full delta.
    """

    deltas: Dict[Tuple, int] = {}
    for cell in cells_ext.keys() | cells_full.keys():
        delta = cells_ext.get(cell, 0) - cells_full.get(cell, 0)
        if delta != 0:
            deltas[cell] = delta
    return deltas


def _group_cells_by_row(
    cell_deltas: Dict[Tuple, int],
) -> Dict[object, List[Tuple[str, int]]]:
    """Group (row_key, constant) cell deltas by their row key (operator).

    Args:
        cell_deltas: Output of _diff_constant_cells

    Returns:
        Dict mapping row_key to a list of (constant_smiles, delta) contributions.
    """
    grouped: Dict[object, List[Tuple[str, int]]] = defaultdict(list)
    for (row_key, constant), delta in cell_deltas.items():
        grouped[row_key].append((constant, delta))
    return grouped


def _attribute_row_delta(
    row_delta: int,
    constant_cells: List[Tuple[str, int]],
    membership: Dict[str, Tuple[bool, bool]],
) -> Tuple[int, int, str]:
    """Attribute one changed row's pair-count delta to its constants (operator).

    Args:
        row_delta: pairs_ext - pairs_full for this row
        constant_cells: [(constant_smiles, delta), ...] the differing constants
            contribute to this row
        membership: {constant_smiles: (in_chembl34, in_chembl35)}

    Returns:
        (attributed_delta, residual, classification), where classification is
        "explained" iff every contributing constant is cap-explained for its
        delta's sign AND residual == 0 (no unexplained redistribution).
    """
    attributed_delta = sum(delta for _, delta in constant_cells)
    residual = row_delta - attributed_delta
    all_constants_explained = all(
        _classify_constant_difference(delta, *membership.get(constant, (False, False)))
        != "unexplained"
        for constant, delta in constant_cells
    )
    classification = (
        "explained" if all_constants_explained and residual == 0 else "unexplained"
    )
    return attributed_delta, residual, classification


def _rule_environment_constant_cells(constant_pairs: pd.DataFrame) -> Dict[Tuple, int]:
    """Bucket differing-constant pairs into rule_environment cells (operator).

    A rule_environment row is keyed by (from_smiles, to_smiles, smarts, radius).

    Args:
        constant_pairs: Output of get_constant_pairs_with_table_keys for one db

    Returns:
        Dict mapping ((from, to, smarts, radius), constant_smiles) to pair count.
    """
    cells: Dict[Tuple, int] = {}
    for from_smiles, to_smiles, smarts, radius, constant in zip(
        constant_pairs["from_smiles"],
        constant_pairs["to_smiles"],
        constant_pairs["smarts"],
        constant_pairs["radius"],
        constant_pairs["constant_smiles"],
    ):
        cell = ((from_smiles, to_smiles, smarts, int(radius)), constant)
        cells[cell] = cells.get(cell, 0) + 1
    return cells


def _rule_constant_cells(constant_pairs: pd.DataFrame) -> Dict[Tuple, int]:
    """Bucket differing-constant pairs into rule cells (operator).

    A rule row is keyed by (from_smiles, to_smiles).

    Args:
        constant_pairs: Output of get_constant_pairs_with_table_keys for one db

    Returns:
        Dict mapping ((from, to), constant_smiles) to pair count.
    """
    cells: Dict[Tuple, int] = {}
    for from_smiles, to_smiles, constant in zip(
        constant_pairs["from_smiles"],
        constant_pairs["to_smiles"],
        constant_pairs["constant_smiles"],
    ):
        cell = ((from_smiles, to_smiles), constant)
        cells[cell] = cells.get(cell, 0) + 1
    return cells


def _rule_smiles_constant_cells(constant_pairs: pd.DataFrame) -> Dict[Tuple, int]:
    """Bucket differing-constant pairs into rule_smiles (fragment) cells (operator).

    A rule_smiles row is keyed by the fragment smiles alone. Each pair is counted
    for BOTH its from- and to-fragment, matching the double-count in
    load_table_pair_counts so the residual against those counts stays consistent.

    Args:
        constant_pairs: Output of get_constant_pairs_with_table_keys for one db

    Returns:
        Dict mapping (fragment_smiles, constant_smiles) to pair count.
    """
    cells: Dict[Tuple, int] = {}
    for from_smiles, to_smiles, constant in zip(
        constant_pairs["from_smiles"],
        constant_pairs["to_smiles"],
        constant_pairs["constant_smiles"],
    ):
        for fragment in (from_smiles, to_smiles):
            cell = (fragment, constant)
            cells[cell] = cells.get(cell, 0) + 1
    return cells


def _classify_rule_environment_differences(
    re_counts_ext: dict,
    re_counts_full: dict,
    constant_pairs_ext: pd.DataFrame,
    constant_pairs_full: pd.DataFrame,
    membership: Dict[str, Tuple[bool, bool]],
) -> pd.DataFrame:
    """Classify every rule_environment row whose pair count changed (operator).

    Args:
        re_counts_ext/re_counts_full: {(from, to, smarts, radius): pairs} from
            load_table_pair_counts for the extended and full databases
        constant_pairs_ext/constant_pairs_full: differing-constant pairs from
            get_constant_pairs_with_table_keys for each database
        membership: {constant_smiles: (in_chembl34, in_chembl35)}

    Returns:
        DataFrame with columns from_smiles, to_smiles, smarts, radius, plus
        _ATTRIBUTION_COLUMNS.
    """

    differing_rows = diff_pair_counts(re_counts_ext, re_counts_full)

    cells_ext = _rule_environment_constant_cells(constant_pairs_ext)
    cells_full = _rule_environment_constant_cells(constant_pairs_full)
    cell_deltas = _diff_constant_cells(cells_ext, cells_full)
    cells_by_row = _group_cells_by_row(cell_deltas)

    rows = []
    for (
        (from_smiles, to_smiles, smarts, radius),
        pairs_ext,
        pairs_full,
    ) in differing_rows:
        constant_cells = cells_by_row.get((from_smiles, to_smiles, smarts, radius), [])
        attributed, residual, classification = _attribute_row_delta(
            pairs_ext - pairs_full, constant_cells, membership
        )
        rows.append(
            {
                "from_smiles": from_smiles,
                "to_smiles": to_smiles,
                "smarts": smarts,
                "radius": radius,
                "pairs_ext": pairs_ext,
                "pairs_full": pairs_full,
                "delta": pairs_ext - pairs_full,
                "attributed_delta": attributed,
                "residual": residual,
                "n_differing_constants": len(constant_cells),
                "classification": classification,
            }
        )

    columns = ["from_smiles", "to_smiles", "smarts", "radius"] + _ATTRIBUTION_COLUMNS
    return pd.DataFrame(rows, columns=columns)


def _classify_rule_differences(
    rule_counts_ext: dict,
    rule_counts_full: dict,
    constant_pairs_ext: pd.DataFrame,
    constant_pairs_full: pd.DataFrame,
    membership: Dict[str, Tuple[bool, bool]],
) -> pd.DataFrame:
    """Classify every rule row whose pair count changed (operator).

    A rule's pair count is the sum of num_pairs over its rule_environments.

    Args:
        rule_counts_ext/rule_counts_full: {(from, to): pairs} from
            load_table_pair_counts for the extended and full databases
        constant_pairs_ext/constant_pairs_full: differing-constant pairs from
            get_constant_pairs_with_table_keys for each database
        membership: {constant_smiles: (in_chembl34, in_chembl35)}

    Returns:
        DataFrame with columns from_smiles, to_smiles, plus _ATTRIBUTION_COLUMNS.
    """

    differing_rows = diff_pair_counts(rule_counts_ext, rule_counts_full)

    cells_ext = _rule_constant_cells(constant_pairs_ext)
    cells_full = _rule_constant_cells(constant_pairs_full)
    cell_deltas = _diff_constant_cells(cells_ext, cells_full)
    cells_by_row = _group_cells_by_row(cell_deltas)

    rows = []
    for (from_smiles, to_smiles), pairs_ext, pairs_full in differing_rows:
        constant_cells = cells_by_row.get((from_smiles, to_smiles), [])
        attributed, residual, classification = _attribute_row_delta(
            pairs_ext - pairs_full, constant_cells, membership
        )
        rows.append(
            {
                "from_smiles": from_smiles,
                "to_smiles": to_smiles,
                "pairs_ext": pairs_ext,
                "pairs_full": pairs_full,
                "delta": pairs_ext - pairs_full,
                "attributed_delta": attributed,
                "residual": residual,
                "n_differing_constants": len(constant_cells),
                "classification": classification,
            }
        )

    columns = ["from_smiles", "to_smiles"] + _ATTRIBUTION_COLUMNS
    return pd.DataFrame(rows, columns=columns)


def _classify_rule_smiles_differences(
    rule_smiles_counts_ext: dict,
    rule_smiles_counts_full: dict,
    constant_pairs_ext: pd.DataFrame,
    constant_pairs_full: pd.DataFrame,
    membership: Dict[str, Tuple[bool, bool]],
) -> pd.DataFrame:
    """Classify every rule_smiles (fragment) row whose pair count changed (operator).

    Each pair contributes to two fragments (its from- and to-side), so the net
    delta over rule_smiles rows is twice the net pair diff.

    Args:
        rule_smiles_counts_ext/rule_smiles_counts_full: {fragment: pairs} from
            load_table_pair_counts for the extended and full databases
        constant_pairs_ext/constant_pairs_full: differing-constant pairs from
            get_constant_pairs_with_table_keys for each database
        membership: {constant_smiles: (in_chembl34, in_chembl35)}

    Returns:
        DataFrame with column smiles, plus _ATTRIBUTION_COLUMNS.
    """

    differing_rows = diff_pair_counts(rule_smiles_counts_ext, rule_smiles_counts_full)

    cells_ext = _rule_smiles_constant_cells(constant_pairs_ext)
    cells_full = _rule_smiles_constant_cells(constant_pairs_full)
    cell_deltas = _diff_constant_cells(cells_ext, cells_full)
    cells_by_row = _group_cells_by_row(cell_deltas)

    rows = []
    for fragment, pairs_ext, pairs_full in differing_rows:
        constant_cells = cells_by_row.get(fragment, [])
        attributed, residual, classification = _attribute_row_delta(
            pairs_ext - pairs_full, constant_cells, membership
        )
        rows.append(
            {
                "smiles": fragment,
                "pairs_ext": pairs_ext,
                "pairs_full": pairs_full,
                "delta": pairs_ext - pairs_full,
                "attributed_delta": attributed,
                "residual": residual,
                "n_differing_constants": len(constant_cells),
                "classification": classification,
            }
        )

    columns = ["smiles"] + _ATTRIBUTION_COLUMNS
    return pd.DataFrame(rows, columns=columns)


def _summarize_table_classification(classified_df: pd.DataFrame) -> Dict:
    """Aggregate a derived table's changed-row counts, explained fraction and net
    delta (operator).

    Args:
        classified_df: Output of a _classify_rule_*_differences function

    Returns:
        Dict with rows, explained, unexplained, explained_pct, net_delta.
    """

    n_rows = len(classified_df)
    if n_rows == 0:
        return {
            "rows": 0,
            "explained": 0,
            "unexplained": 0,
            "explained_pct": 100.0,
            "net_delta": 0,
        }

    explained_mask = classified_df["classification"] == "explained"
    n_explained = int(explained_mask.sum())

    abs_delta = classified_df["delta"].abs()
    total_abs = int(abs_delta.sum())
    explained_abs = int(abs_delta[explained_mask].sum())
    explained_pct = 100.0 if total_abs == 0 else 100.0 * explained_abs / total_abs

    return {
        "rows": n_rows,
        "explained": n_explained,
        "unexplained": n_rows - n_explained,
        "explained_pct": explained_pct,
        "net_delta": int(classified_df["delta"].sum()),
    }


def _format_table_section(table_result: Dict) -> str:
    """Format one derived table's count-based validation section (operator).

    Args:
        table_result: One entry of result["tables"], as built by
            _finalize_table_result

    Returns:
        Multi-line report section as a single string
    """

    summary = table_result["summary"]
    multiplier = table_result["multiplier"]
    expected = table_result["expected_delta"]

    lines = [
        f"{table_result['label']} Differences (count-based)",
        "-" * 60,
        f"  Differing rows: {summary['rows']:,}  "
        f"({summary['explained']:,} explained, {summary['unexplained']:,} unexplained)",
        f"  Net pair delta over rows: {summary['net_delta']:+,}  "
        f"(expected {expected:+,} = net pair diff x{multiplier})",
        f"  Explained: {summary['explained_pct']:.2f}% of differing pairs",
        f"  Table invariant (sum(row delta) == net pair diff x{multiplier}): "
        f"{'OK' if table_result['invariant_ok'] else 'MISMATCH - see warning above'}",
        "",
    ]
    return "\n".join(lines)


# ============================================================================
# INTEGRATORS: Functions that handle I/O and orchestrate operators
# ============================================================================


def _analyze_radius(
    radius_label: str,
    extended_db: Path,
    full_db: Path,
    chembl34_constants: Set[str],
    chembl35_constants: Set[str],
) -> Dict:
    """
    Run the full constants-difference diagnostic for one radius (integrator).

    Args:
        radius_label: Human-readable radius identifier for logging/report
        extended_db: Path to the extended mmpdb index database
        full_db: Path to the full/reference mmpdb index database
        chembl34_constants: Constants allowed under the chembl34 cap
        chembl35_constants: Constants allowed under the chembl35 cap

    Returns:
        Dict with per-radius results: radius_label, extended_db, full_db,
        pairs_ext_total, pairs_full_total, net_diff_direct, constant_invariant_ok,
        constant_summary, constant_explained_pct, classified_constant_df,
        num_pairs_consistent, and tables (per-derived-table count-based results
        keyed by table name, each with label, multiplier, expected_delta,
        summary, invariant_ok, classified_df)
    """

    print(
        f"\n[radius {radius_label}] Fetching per-constant pair count "
        f"differences ({extended_db.name} vs {full_db.name})..."
    )
    diff_df = get_constant_pair_count_differences(extended_db, full_db)
    print(f"[radius {radius_label}]   {len(diff_df)} constants differ")

    print(f"[radius {radius_label}] Classifying differences against chembl34/chembl35 constant caps...")
    classified_df = _classify_constant_differences(diff_df, chembl34_constants, chembl35_constants)
    summary = _summarize_constant_classification(classified_df)
    for category in CATEGORIES:
        stats = summary[category]
        print(
            f"[radius {radius_label}]   {category}: {stats['constants']} constants, "
            f"{stats['pairs_delta']:+d} pairs"
        )

    print(f"[radius {radius_label}] Cross-checking against independently measured total pair counts...")
    pairs_ext_total = get_total_pair_count(extended_db)
    pairs_full_total = get_total_pair_count(full_db)
    net_diff_direct = pairs_ext_total - pairs_full_total
    net_diff_from_classification = int(classified_df["delta"].sum())
    invariant_ok = net_diff_direct == net_diff_from_classification
    print(
        f"[radius {radius_label}]   direct total diff = {net_diff_direct:+d}, "
        f"sum of classified deltas = {net_diff_from_classification:+d}  "
        f"[{'OK' if invariant_ok else 'MISMATCH'}]"
    )
    if not invariant_ok:
        print(
            f"[radius {radius_label}]   WARNING: invariant violated - the diff table may be "
            f"incomplete, or a constant_smiles labeling mismatch exists between the databases",
            file=sys.stderr,
        )
    explained_frac = _constant_explained_fraction(classified_df)

    # Map each differing constant (labeled SMILES) to its cap membership, so the
    # derived-table attribution can reuse _classify_constant_difference per cell.
    membership: Dict[str, Tuple[bool, bool]] = {
        row["constant_smiles"]: (bool(row["in_chembl34"]), bool(row["in_chembl35"]))
        for _, row in classified_df.iterrows()
    }
    differing_constants = set(classified_df["constant_smiles"])

    derived = _analyze_derived_tables(
        radius_label,
        extended_db,
        full_db,
        net_diff_direct,
        differing_constants,
        membership,
    )

    return {
        "radius_label": radius_label,
        "extended_db": extended_db,
        "full_db": full_db,
        "pairs_ext_total": pairs_ext_total,
        "pairs_full_total": pairs_full_total,
        "net_diff_direct": net_diff_direct,
        "constant_invariant_ok": invariant_ok,
        "constant_summary": summary,
        "constant_explained_pct": explained_frac,
        "classified_constant_df": classified_df,
        "num_pairs_consistent": derived["num_pairs_consistent"],
        "tables": derived["tables"],
    }


def _finalize_table_result(
    radius_label: str,
    table_label: str,
    multiplier: int,
    net_pair_diff: int,
    classified_df: pd.DataFrame,
) -> Dict:
    """Summarize one derived table's classification and check its level invariant
    (integrator).

    The level invariant is that the changed rows' pair deltas sum to the net pair
    diff times the table's multiplier (1 for rule_environment/rule, 2 for
    rule_smiles because each pair is counted for both fragments).

    Args:
        radius_label: Human-readable radius identifier for logging
        table_label: Display label for the table (e.g. "Rule Environment")
        multiplier: How many rows each pair contributes to at this table
        net_pair_diff: pairs_ext_total - pairs_full_total
        classified_df: Output of a _classify_rule_*_differences function

    Returns:
        Dict with label, multiplier, expected_delta, summary, invariant_ok,
        classified_df.
    """
    summary = _summarize_table_classification(classified_df)
    expected_delta = net_pair_diff * multiplier
    invariant_ok = summary["net_delta"] == expected_delta
    print(
        f"[radius {radius_label}]   {table_label}: {summary['rows']:,} differing "
        f"({summary['explained']:,} explained, {summary['unexplained']:,} unexplained); "
        f"net delta={summary['net_delta']:+d} expected={expected_delta:+d} "
        f"[{'OK' if invariant_ok else 'MISMATCH'}]"
    )
    if not invariant_ok:
        print(
            f"[radius {radius_label}]   WARNING: {table_label} level invariant violated",
            file=sys.stderr,
        )

    return {
        "label": table_label,
        "multiplier": multiplier,
        "expected_delta": expected_delta,
        "summary": summary,
        "invariant_ok": invariant_ok,
        "classified_df": classified_df,
    }


def _analyze_derived_tables(
    radius_label: str,
    extended_db: Path,
    full_db: Path,
    net_pair_diff: int,
    differing_constants: Set[str],
    membership: Dict[str, Tuple[bool, bool]],
) -> Dict:
    """Trace the pair differences through the rule_environment, rule and
    rule_smiles tables (integrator).

    It (1) confirms rule_environment.num_pairs is a faithful rollup of the pair
    table, then trusts it instead of scanning ~10^8 pairs, (2) loads each table's
    per-row pair counts, (3) fetches only the pairs of the differing constants for
    attribution, and (4) runs each table's dedicated classifier, which flags
    unexplained rows including zero-net redistribution via the residual guard.

    Args:
        radius_label: Human-readable radius identifier
        extended_db: Path to the extended mmpdb index database
        full_db: Path to the full/reference mmpdb index database
        net_pair_diff: pairs_ext_total - pairs_full_total
        differing_constants: Labeled SMILES of every differing constant
        membership: {constant_smiles: (in_chembl34, in_chembl35)}

    Returns:
        Dict with num_pairs_consistent (bool) and tables (per-table result dicts
        keyed by table name, in DERIVED_TABLE_ORDER).
    """

    print(f"[radius {radius_label}] Validating rule_environment.num_pairs == COUNT(pair)...")
    ext_consistent, sum_ext, count_ext = (
        validate_ruleenv_numpairs_to_tablecount_consistency(extended_db)
    )
    full_consistent, sum_full, count_full = (
        validate_ruleenv_numpairs_to_tablecount_consistency(full_db)
    )
    num_pairs_consistent = ext_consistent and full_consistent
    print(
        f"[radius {radius_label}]   extended: sum(num_pairs)={sum_ext:,} vs COUNT(pair)={count_ext:,}; "
        f"full: sum(num_pairs)={sum_full:,} vs COUNT(pair)={count_full:,}  "
        f"[{'OK' if num_pairs_consistent else 'MISMATCH'}]"
    )
    if not num_pairs_consistent:
        print(
            f"[radius {radius_label}]   WARNING: num_pairs inconsistent with pair table",
            file=sys.stderr,
        )

    print(
        f"[radius {radius_label}] Loading per-row pair counts (rule_environment/rule/rule_smiles)..."
    )
    re_counts_ext, rule_counts_ext, rule_smiles_counts_ext = (
        load_table_rows_to_pair_counts(extended_db)
    )
    re_counts_full, rule_counts_full, rule_smiles_counts_full = (
        load_table_rows_to_pair_counts(full_db)
    )

    print(
        f"[radius {radius_label}] Fetching pairs of the {len(differing_constants):,} differing constants for attribution..."
    )
    constant_pairs_ext = get_constant_pairs_with_table_keys(
        extended_db, differing_constants
    )
    constant_pairs_full = get_constant_pairs_with_table_keys(
        full_db, differing_constants
    )

    re_classified = _classify_rule_environment_differences(
        re_counts_ext,
        re_counts_full,
        constant_pairs_ext,
        constant_pairs_full,
        membership,
    )
    rule_classified = _classify_rule_differences(
        rule_counts_ext,
        rule_counts_full,
        constant_pairs_ext,
        constant_pairs_full,
        membership,
    )
    rule_smiles_classified = _classify_rule_smiles_differences(
        rule_smiles_counts_ext,
        rule_smiles_counts_full,
        constant_pairs_ext,
        constant_pairs_full,
        membership,
    )

    tables = {
        "rule_environment": _finalize_table_result(
            radius_label, "Rule Environment", 1, net_pair_diff, re_classified,
        ),
        "rule": _finalize_table_result(
            radius_label, "Rule", 1, net_pair_diff, rule_classified,
        ),
        "rule_smiles": _finalize_table_result(
            radius_label, "Rule SMILES", 2, net_pair_diff, rule_smiles_classified,
        ),
    }

    return {"num_pairs_consistent": num_pairs_consistent, "tables": tables}


def _write_unexplained_tsv(output_path: Path, classified_df: pd.DataFrame) -> Path:
    """
    Write unexplained constants to a TSV file (integrator).

    Always creates output_path, even if there are no unexplained constants,
    so that callers (e.g. a Snakemake rule declaring this as an output) can
    rely on the file existing unconditionally. In that case the file
    contains only the header row.

    Args:
        output_path: Exact path for the output TSV file
        classified_df: Output of classify_differences

    Returns:
        output_path
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    columns = [
        "constant_smiles", "bare_smiles", "pairs_a", "pairs_b",
        "delta", "in_chembl34", "in_chembl35",
    ]
    unexplained = classified_df[classified_df["category"] == "unexplained"]
    unexplained[columns].sort_values(
        by="delta", key=lambda s: s.abs(), ascending=False
    ).to_csv(output_path, sep="\t", index=False)
    return output_path


def _write_report(output_path: Path, result: Dict) -> None:
    """
    Write the classification report to disk (integrator).

    Args:
        output_path: Path to the report file
        result: Result dict, as built by analyze_radius
    """

    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w", encoding="utf-8") as f:
        f.write("Constant-Cap Threshold Difference Classification\n")
        f.write("=" * 60 + "\n")
        f.write(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n\n")
        f.write(
            "Classifies every differing per-constant pair count between an "
            "extended index and the corresponding full/reference build by "
            "whether it is explained by the chembl34-vs-chembl35 constant "
            "frequency cap (--max-count) difference.\n\n"
        )
        f.write(_format_constant_section(result))
        f.write(
            "  num_pairs consistent (sum(num_pairs) == COUNT(pair), both dbs): "
            f"{'OK' if result['num_pairs_consistent'] else 'MISMATCH - see warning above'}\n"
        )
        for table in DERIVED_TABLE_ORDER:
            f.write("\n")
            f.write(_format_table_section(result["tables"][table]))


def _validate_inputs(
    extended_db: Path,
    full_db: Path,
    chembl34_constants_file: Path,
    chembl35_constants_file: Path,
) -> None:
    """
    Validate input paths and database file integrity (integrator).

    Args:
        extended_db: Extended mmpdb index database path
        full_db: Full/reference mmpdb index database path
        chembl34_constants_file: Path to the chembl34 constants TSV(.gz)
        chembl35_constants_file: Path to the chembl35 constants TSV(.gz)

    Raises:
        ValueError: If a database path is not a valid SQLite database
            containing the pair/constant_smiles tables this script depends on
        FileNotFoundError: If any input file doesn't exist
    """

    for path in (
        extended_db,
        full_db,
        chembl34_constants_file,
        chembl35_constants_file,
    ):
        if not path.exists():
            raise FileNotFoundError(f"Input file not found: {path}")

    for db_path in (extended_db, full_db):
        validate_mmpdb_index_database(db_path)


def parse_arguments() -> argparse.Namespace:
    """
    Parse command-line arguments (integrator).

    Returns:
        Parsed arguments namespace
    """
    parser = argparse.ArgumentParser(
        description=(
            "Classify pair-count differences between extended and full "
            "mmpdb index databases by whether they are explained by the "
            "chembl34-vs-chembl35 constant frequency cap difference."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  %(prog)s \\
      --extended-db radius-0.mmpdb \\
      --full-db chembl35/radius-0.mmpdb \\
      --chembl34-constants chembl34/constants.tsv.gz \\
      --chembl35-constants chembl35/constants.tsv.gz \\
      --output constant_diff_report.txt

Differences are classified as:
  forward_leak     - allowed under the chembl34 cap but not chembl35;
                      extend kept base pairs a from-scratch build excludes.
  reverse_missing   - excluded under the chembl34 cap but allowed in
                      chembl35; base-only pairs were never generated and
                      extension cannot retroactively add them.
  unexplained       - any other differing constant.

This script never modifies the input databases.
        """,
    )

    parser.add_argument(
        "--extended-db",
        type=Path,
        required=True,
        help="Extended mmpdb index database to check",
    )
    parser.add_argument(
        "--full-db",
        type=Path,
        required=True,
        help="Full/reference mmpdb index database",
    )
    parser.add_argument(
        "--unexplained-tsv-path",
        type=Path,
        required=True,
        help="Explicit file path for an unexplained-constant TSV output",
    )
    parser.add_argument(
        "--chembl34-constants",
        type=Path,
        required=True,
        help="TSV(.gz) of constants allowed under the chembl34 (base index) frequency cap",
    )
    parser.add_argument(
        "--chembl35-constants",
        type=Path,
        required=True,
        help="TSV(.gz) of constants allowed under the chembl35 (full/target build) frequency cap",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Output path for the classification report",
    )

    return parser.parse_args()


def main() -> None:
    """Main function orchestrating the workflow (integrator)."""
    args = parse_arguments()

    _validate_inputs(args.extended_db, args.full_db, args.chembl34_constants, args.chembl35_constants)

    print(f"Reading chembl34 constants cap list from {args.chembl34_constants}...")
    chembl34_constants = read_allowed_constants(args.chembl34_constants)
    print(f"Reading chembl35 constants cap list from {args.chembl35_constants}...")
    chembl35_constants = read_allowed_constants(args.chembl35_constants)

    print(
        f"  allowed in chembl35 but not chembl34 (candidates for reverse_missing): "
        f"{len(chembl35_constants - chembl34_constants):,}"
    )
    print(
        f"  allowed in chembl34 but not chembl35 (candidates for forward_leak):    "
        f"{len(chembl34_constants - chembl35_constants):,}"
    )

    radius_label = _extract_radius_label(args.extended_db)
    result = _analyze_radius(
        radius_label,
        args.extended_db,
        args.full_db,
        chembl34_constants,
        chembl35_constants,
    )

    if args.unexplained_tsv_path:
        written = _write_unexplained_tsv(
            args.unexplained_tsv_path, result["classified_constant_df"]
        )
        n_unexplained = (result["classified_constant_df"]["category"] == "unexplained").sum()
        print(
            f"[radius {radius_label}] Wrote {n_unexplained} unexplained constants to {written}"
        )

    print(f"\nWriting report to {args.output}...")
    _write_report(args.output, result)

    constant_summary = result["constant_summary"]
    print("\n" + "=" * 60)
    print("Summary:")
    for category in CATEGORIES:
        stats = constant_summary[category]
        print(f"  {category}: {stats['constants']} constants, {stats['pairs_delta']:+,} pairs")
    print(f"  Explained: {result['constant_explained_pct']:.2f}% of differing pairs")
    print("=" * 60)

    print("\n" + "=" * 60)
    print("Derived-table Summary (count-based):")
    for table in DERIVED_TABLE_ORDER:
        table_result = result["tables"][table]
        summary = table_result["summary"]
        print(
            f"  {table_result['label']}: {summary['rows']:,} differing "
            f"({summary['explained']:,} explained, {summary['unexplained']:,} unexplained), "
            f"{summary['explained_pct']:.2f}% of pairs explained"
        )
    print(f"  num_pairs consistent: {'OK' if result['num_pairs_consistent'] else 'MISMATCH'}")
    print("=" * 60)

    invariant_failures = []
    if not result["constant_invariant_ok"]:
        invariant_failures.append("constant")
    if not result["num_pairs_consistent"]:
        invariant_failures.append("num_pairs consistency")
    invariant_failures += [
        f"{table} table"
        for table in DERIVED_TABLE_ORDER
        if not result["tables"][table]["invariant_ok"]
    ]

    if invariant_failures:
        print(
            f"\nWARNING: invariant check(s) failed ({', '.join(invariant_failures)}) "
            "- see report for details.",
            file=sys.stderr,
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
