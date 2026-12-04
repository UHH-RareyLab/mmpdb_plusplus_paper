#!/usr/bin/env python3
"""Fast-extend comparison analyzer for the runtime_vardataset experiments.

The three runtime_vardataset analysis scripts each emit a ``*_raw.csv`` of filtered,
manuscript-labelled experiment measurements for one (fast_extend, with_properties)
setting. This script consumes the already-computed raw CSVs of matching
with-/without-fast-extend runs and reports the *relative improvement in speed-up*
introduced by enabling the fast-extend option,

    (speed-up_with_FE - speed-up_without_FE) / speed-up_without_FE * 100,

for two experiments: the ratio-of-molecules-added experiment (without and with
property statistics) and the varying-base-set-size experiment (single-molecule
addition, without property statistics).

It produces the three half-width comparison figures placed in the manuscript
(``paper/main.tex``, SI section "Influence of the fast-extend option") plus grouped
summary-statistics CSVs, following the same style-dict/legend-band conventions as
its sibling analysis scripts so the figures render consistently in the paper.
"""

import argparse
import pathlib
import sys
from typing import Any, Dict, Sequence

import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib import pyplot as plt

from mmpdb_iterative_experiments.utils.experiment_analysis_utils import (
    calculate_runtime_and_memory_ratios,
    load_colour_config,
)
from mmpdb_iterative_experiments.utils.experiment_plotting_utils import (
    save_figure,
    place_bottom_legend_centered_in_reserved_band,
)
from mmpdb_iterative_experiments.utils.plot_style import apply_style, load_plot_style

# ============================================================================
# Configuration Constants
# ============================================================================

# Calculation step names used in the experiments
CALC_STEP_INDEX_FULL = "index full"
CALC_STEP_INDEX_SMALL = "index small (with iterative method)"
CALC_STEP_FRAGMENT_SMALL = "fragment small"
CALC_STEP_MERGE_FRAGMENTS = "merge fragments"

# Column names
TIMING_COLUMN = "Wallclock time (s)"
MEMORY_COLUMN = "Max RSS (GB)"
CALCULATION_STEP_COLUMN = "Calculation step"
DATASET_NAME_COLUMN = "Dataset"
MOLS_INTEGRATED_COLUMN = "Mols Integrated Value"
DATASET_SIZE_COLUMN = "Large Set Size"
ITERATIVE_RATIO_COLUMN = "iterative_ratio"
PERCENT_DIFF_COLUMN = "percent_fastextend_diff"

REQUIRED_RAW_COLUMNS = [
    CALCULATION_STEP_COLUMN,
    TIMING_COLUMN,
    MEMORY_COLUMN,
    DATASET_NAME_COLUMN,
    MOLS_INTEGRATED_COLUMN,
    DATASET_SIZE_COLUMN,
]

# Experiments are written in execution order within each experimental setting, so a
# stable sort on these columns realigns matching runs between the with-/without-FE
# frames. The sort key differs by experiment (ratio varies molecules added; varying
# varies base-set size); the alignment check below compares all shared keys.
RATIO_SORT_COLUMNS = [DATASET_NAME_COLUMN, MOLS_INTEGRATED_COLUMN]
VARYING_SORT_COLUMNS = [DATASET_NAME_COLUMN, DATASET_SIZE_COLUMN]
ALIGNMENT_KEY_COLUMNS = [DATASET_NAME_COLUMN, MOLS_INTEGRATED_COLUMN, DATASET_SIZE_COLUMN]

RATIO_SUMMARY_GROUPBY_COLUMNS = [
    [DATASET_NAME_COLUMN],
    [DATASET_NAME_COLUMN, MOLS_INTEGRATED_COLUMN],
]
VARYING_SUMMARY_GROUPBY_COLUMNS = [
    [DATASET_NAME_COLUMN, MOLS_INTEGRATED_COLUMN],
    [DATASET_NAME_COLUMN, DATASET_SIZE_COLUMN, MOLS_INTEGRATED_COLUMN],
]

# The varying-base-set-size experiment integrates a single molecule; the plot shows
# only that slice so its x-axis is base-set size alone.
SINGLE_MOLECULE_INTEGRATED_VALUE = 1.0


# ============================================================================
# Operators
# ============================================================================


def _compute_fastextend_diff(
    nofe_ratio_df: pd.DataFrame,
    fe_ratio_df: pd.DataFrame,
    sort_columns: Sequence[str],
    ratio_column: str,
) -> pd.DataFrame:
    """Return per-run relative speed-up improvement from enabling fast-extend.

    ``nofe_ratio_df`` and ``fe_ratio_df`` hold the same experiment runs with the
    fast-extend option disabled and enabled respectively. A stable sort on
    ``sort_columns`` realigns matching runs between the two frames.

    That alignment is an assumption, so it is verified independently before use: the
    frames must have equal length and their ``ALIGNMENT_KEY_COLUMNS`` must match
    row-for-row after sorting. The check is printed every call and fails loudly on a
    mismatch, so a dropped or extra measurement cannot silently pair one run's
    speed-up with another's.

    Raises:
        ValueError: if the two frames differ in length or their key columns do not
            align row-for-row after sorting.
    """
    nofe_sorted = nofe_ratio_df.sort_values(by=list(sort_columns), kind="stable").reset_index(drop=True)
    fe_sorted = fe_ratio_df.sort_values(by=list(sort_columns), kind="stable").reset_index(drop=True)

    if len(nofe_sorted) != len(fe_sorted):
        raise ValueError(
            "Fast-extend and no-fast-extend frames describe a different number of runs "
            f"({len(fe_sorted)} vs {len(nofe_sorted)}); cannot pair them element-wise."
        )

    nofe_keys = nofe_sorted[ALIGNMENT_KEY_COLUMNS]
    fe_keys = fe_sorted[ALIGNMENT_KEY_COLUMNS]
    misaligned = ~nofe_keys.eq(fe_keys).all(axis=1)
    n_misaligned = int(misaligned.sum())
    if n_misaligned:
        raise ValueError(
            f"{n_misaligned} of {len(nofe_sorted)} run pairs disagree on "
            f"{ALIGNMENT_KEY_COLUMNS} after a stable sort on {list(sort_columns)}; "
            "the with-/without-fast-extend runs are not aligned."
        )
    print(
        f"  [invariant] aligned {len(nofe_sorted)} run pairs; "
        f"all {ALIGNMENT_KEY_COLUMNS} match row-for-row after sorting on {list(sort_columns)}."
    )

    diff_df = nofe_sorted[ALIGNMENT_KEY_COLUMNS].copy()
    diff_df["fastextend_diff"] = fe_sorted[ratio_column] - nofe_sorted[ratio_column]
    diff_df[PERCENT_DIFF_COLUMN] = diff_df["fastextend_diff"] / nofe_sorted[ratio_column] * 100
    return diff_df


# ============================================================================
# Integrators: data loading
# ============================================================================


def _load_ratio_from_raw(raw_csv: pathlib.Path, include_fragmentation: bool) -> pd.DataFrame:
    """Read one ``*_raw.csv`` and return its per-run speed-up (iterative_ratio) frame.

    Validates that the file carries the calculation-step and metadata columns the
    ratio computation needs before handing it to
    ``calculate_runtime_and_memory_ratios``.

    Raises:
        ValueError: if required columns are missing from the raw CSV.
    """
    df = pd.read_csv(raw_csv)

    missing = [column for column in REQUIRED_RAW_COLUMNS if column not in df.columns]
    if missing:
        raise ValueError(
            f"{raw_csv} is missing required columns {missing}. "
            f"Available columns: {df.columns.tolist()}"
        )

    return calculate_runtime_and_memory_ratios(
        df,
        include_fragmentation=include_fragmentation,
        calc_step_index_full=CALC_STEP_INDEX_FULL,
        calc_step_index_small=CALC_STEP_INDEX_SMALL,
        calc_step_fragment_small=CALC_STEP_FRAGMENT_SMALL,
        calc_step_merge_fragments=CALC_STEP_MERGE_FRAGMENTS,
        timing_column=TIMING_COLUMN,
        memory_column=MEMORY_COLUMN,
    )


def _write_grouped_summary(
    df: pd.DataFrame,
    groupby_columns: Sequence[str],
    value_column: str,
    output_path: pathlib.Path,
) -> None:
    """Write ``describe()`` statistics of ``value_column`` grouped by ``groupby_columns``.

    This produces the same per-group summary content as the shared
    ``create_summary_statistics`` util, but to a single explicit ``output_path``
    rather than a template-derived name: this script runs once and emits a fixed set
    of files, so no template expansion is needed.

    Raises:
        ValueError: if any grouping column or ``value_column`` is missing.
    """
    missing = [column for column in [*groupby_columns, value_column] if column not in df.columns]
    if missing:
        raise ValueError(
            f"Cannot summarise: missing columns {missing}. Available: {df.columns.tolist()}"
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.groupby(list(groupby_columns))[value_column].describe().to_csv(output_path)


# ============================================================================
# Integrators: plotting
# ============================================================================


def plot_fastextend_diff_ratio(
    df: pd.DataFrame,
    output_path: pathlib.Path,
    x_column: str,
    dataset_name_column: str,
    dataset_colour_map: Dict[str, str],
    value_column: str,
    style: Dict[str, Any],
) -> None:
    """Build and save the ratio-experiment fast-extend comparison plot.

    Line plot of the relative speed-up improvement (%) vs the ratio of molecules
    added, one line per dataset. Fixed x/y limits come from ``style``; a fixed
    bottom legend band keeps the axes dimensions identical across the with-/without-
    property variants.

    Args:
        df: Per-run diff data (dataset, x value, and ``value_column``).
        output_path: Path to save the plot.
        x_column: Column for the numeric x-axis (ratio of molecules added).
        dataset_name_column: Column distinguishing datasets (hue).
        dataset_colour_map: Mapping of dataset name to colour.
        value_column: Column holding the relative-improvement percentage to plot.
        style: Plot-style dict (geometry, fonts, lineplot, legend, axes).
    """
    lineplot_style = style["lineplot"]
    legend = style["legend"]

    apply_style(style)
    fig, ax = plt.subplots(figsize=style["save"]["figsize"], dpi=style["save"]["dpi"])

    x_min = style["x_lower_limit"]
    x_max = style["x_upper_limit"]

    sns.lineplot(
        data=df,
        x=x_column,
        y=value_column,
        hue=dataset_name_column,
        palette=dataset_colour_map,
        ax=ax,
        err_style=lineplot_style["err_style"],
        errorbar=lineplot_style["errorbar"],
        linewidth=lineplot_style["linewidth"],
        err_kws={"linewidth": lineplot_style["errorbar_linewidth"]},
        marker=lineplot_style["marker"],
        markersize=lineplot_style["markersize"],
        markeredgewidth=lineplot_style["markeredgewidth"],
    )

    handles, labels = ax.get_legend_handles_labels()

    # Drop seaborn's auto axis legend; a shared figure legend is added below.
    axis_legend = ax.get_legend()
    if axis_legend is not None:
        axis_legend.remove()

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(style["y_lower_limit"], style["y_upper_limit"])

    # Keep only non-negative x-ticks (x_min may be negative for a visual margin).
    non_negative_xticks = [loc for loc in ax.get_xticks() if loc >= 0]
    ax.set_xticks(non_negative_xticks)
    ax.set_xticklabels([style["x_tick_format"].format(loc) for loc in non_negative_xticks])

    yticks = ax.get_yticks()
    ax.set_yticks(yticks)
    ax.set_yticklabels([style["y_tick_format"].format(loc) for loc in yticks])

    # set_ticks can nudge the view limits; re-assert them.
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(style["y_lower_limit"], style["y_upper_limit"])

    ax.set_xlabel(style["x_label"])
    ax.set_ylabel(style["y_label"])

    place_bottom_legend_centered_in_reserved_band(
        fig,
        handles,
        labels,
        legend,
        style["font"]["legend"],
    )

    save_figure(fig, output_path, style, style["save"]["figsize"][0])
    plt.close(fig)


def plot_fastextend_diff_varying_dataset(
    df: pd.DataFrame,
    output_path: pathlib.Path,
    x_column: str,
    dataset_name_column: str,
    dataset_colour_map: Dict[str, str],
    value_column: str,
    style: Dict[str, Any],
) -> None:
    """Build and save the varying-base-set-size fast-extend comparison plot.

    Line plot of the relative speed-up improvement (%) vs base-set size, one line per
    dataset. The x-axis starts at zero (with an explicit 0 tick) and extends a small
    margin past the largest base-set size; a fixed bottom legend band keeps the axes
    dimensions identical to the ratio comparison figures.

    Args:
        df: Per-run diff data for the single-molecule slice.
        output_path: Path to save the plot.
        x_column: Column for the numeric x-axis (base-set size).
        dataset_name_column: Column distinguishing datasets (hue).
        dataset_colour_map: Mapping of dataset name to colour.
        value_column: Column holding the relative-improvement percentage to plot.
        style: Plot-style dict (geometry, fonts, lineplot, legend, axes).
    """
    lineplot_style = style["lineplot"]
    legend = style["legend"]

    apply_style(style)
    fig, ax = plt.subplots(figsize=style["save"]["figsize"], dpi=style["save"]["dpi"])

    x_min = 0
    x_max = df[x_column].max() * style["x_upper_margin_factor"]

    sns.lineplot(
        data=df,
        x=x_column,
        y=value_column,
        hue=dataset_name_column,
        palette=dataset_colour_map,
        ax=ax,
        err_style=lineplot_style["err_style"],
        errorbar=lineplot_style["errorbar"],
        linewidth=lineplot_style["linewidth"],
        err_kws={"linewidth": lineplot_style["errorbar_linewidth"]},
        marker=lineplot_style["marker"],
        markersize=lineplot_style["markersize"],
        markeredgewidth=lineplot_style["markeredgewidth"],
    )

    handles, labels = ax.get_legend_handles_labels()

    axis_legend = ax.get_legend()
    if axis_legend is not None:
        axis_legend.remove()

    # Add a 0 tick and keep only non-negative ticks (never sensible for a size axis).
    new_xticks = [loc for loc in sorted(np.append(ax.get_xticks(), x_min)) if loc >= 0]
    ax.set_xticks(new_xticks)
    ax.set_xticklabels([style["x_tick_format"].format(loc) for loc in new_xticks])

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(style["y_lower_limit"], style["y_upper_limit"])

    yticks = ax.get_yticks()
    ax.set_yticks(yticks)
    ax.set_yticklabels([style["y_tick_format"].format(loc) for loc in yticks])

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(style["y_lower_limit"], style["y_upper_limit"])

    ax.set_xlabel(style["x_label"])
    ax.set_ylabel(style["y_label"])

    place_bottom_legend_centered_in_reserved_band(
        fig,
        handles,
        labels,
        legend,
        style["font"]["legend"],
    )

    save_figure(fig, output_path, style, style["save"]["figsize"][0])
    plt.close(fig)


# ============================================================================
# Argument Parsing and Main
# ============================================================================


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments for the fast-extend comparison analysis."""
    parser = argparse.ArgumentParser(
        description="Compare speed-up with and without the fast-extend option across "
        "the ratio-of-molecules-added and varying-base-set-size experiments.",
    )
    parser.add_argument("--ratio-noprop-nofe", type=pathlib.Path, required=True,
                        help="ratio_percent_to_percent raw CSV, no properties, no fast-extend.")
    parser.add_argument("--ratio-noprop-fe", type=pathlib.Path, required=True,
                        help="ratio_percent_to_percent raw CSV, no properties, with fast-extend.")
    parser.add_argument("--ratio-wprop-nofe", type=pathlib.Path, required=True,
                        help="ratio_percent_to_percent raw CSV, with properties, no fast-extend.")
    parser.add_argument("--ratio-wprop-fe", type=pathlib.Path, required=True,
                        help="ratio_percent_to_percent raw CSV, with properties, with fast-extend.")
    parser.add_argument("--varying-nofe", type=pathlib.Path, required=True,
                        help="varying_dataset_size raw CSV, no properties, no fast-extend.")
    parser.add_argument("--varying-fe", type=pathlib.Path, required=True,
                        help="varying_dataset_size raw CSV, no properties, with fast-extend.")
    parser.add_argument("--ratio-noprop-plot", type=pathlib.Path, required=True,
                        help="Output path for the no-properties ratio comparison plot.")
    parser.add_argument("--ratio-wprop-plot", type=pathlib.Path, required=True,
                        help="Output path for the with-properties ratio comparison plot.")
    parser.add_argument("--varying-plot", type=pathlib.Path, required=True,
                        help="Output path for the varying-base-set-size comparison plot.")
    parser.add_argument("--ratio-noprop-summary-per-dataset", type=pathlib.Path, required=True,
                        help="Output CSV: no-properties ratio summary grouped by dataset.")
    parser.add_argument("--ratio-noprop-summary-per-dataset-mols", type=pathlib.Path, required=True,
                        help="Output CSV: no-properties ratio summary grouped by dataset and molecules added.")
    parser.add_argument("--ratio-wprop-summary-per-dataset", type=pathlib.Path, required=True,
                        help="Output CSV: with-properties ratio summary grouped by dataset.")
    parser.add_argument("--ratio-wprop-summary-per-dataset-mols", type=pathlib.Path, required=True,
                        help="Output CSV: with-properties ratio summary grouped by dataset and molecules added.")
    parser.add_argument("--varying-summary-per-dataset-mols", type=pathlib.Path, required=True,
                        help="Output CSV: varying-base-set-size summary grouped by dataset and molecules added.")
    parser.add_argument("--varying-summary-per-dataset-size-mols", type=pathlib.Path, required=True,
                        help="Output CSV: varying-base-set-size summary grouped by dataset, base-set size and molecules added.")
    parser.add_argument("--colour-config", type=pathlib.Path, required=True,
                        help="Path to dataset_renaming_and_colouring.yaml; contains the colouring section.")
    parser.add_argument("--plot-style-config", type=pathlib.Path, required=True,
                        help="Path to plot_style.yaml; contains one visual-style section per figure.")
    parser.add_argument("--include-fragmentation", action="store_true", default=False,
                        help="Include fragmentation time (fragment small + merge) in the speed-up ratio.")
    return parser.parse_args()


def main() -> None:
    """Main entry point for the fast-extend comparison analysis."""
    args = parse_args()

    input_paths = [
        args.ratio_noprop_nofe, args.ratio_noprop_fe,
        args.ratio_wprop_nofe, args.ratio_wprop_fe,
        args.varying_nofe, args.varying_fe,
    ]
    for path in input_paths:
        if not path.is_file():
            print(f"Error: input CSV {path} does not exist", file=sys.stderr)
            sys.exit(1)

    print("\nLoading speed-up ratios from raw experiment CSVs...")
    ratio_noprop_nofe = _load_ratio_from_raw(args.ratio_noprop_nofe, args.include_fragmentation)
    ratio_noprop_fe = _load_ratio_from_raw(args.ratio_noprop_fe, args.include_fragmentation)
    ratio_wprop_nofe = _load_ratio_from_raw(args.ratio_wprop_nofe, args.include_fragmentation)
    ratio_wprop_fe = _load_ratio_from_raw(args.ratio_wprop_fe, args.include_fragmentation)
    varying_nofe = _load_ratio_from_raw(args.varying_nofe, args.include_fragmentation)
    varying_fe = _load_ratio_from_raw(args.varying_fe, args.include_fragmentation)

    print("\nComputing fast-extend relative-improvement differences...")
    print(" ratio, no properties:")
    diff_ratio_noprop = _compute_fastextend_diff(
        ratio_noprop_nofe, ratio_noprop_fe, RATIO_SORT_COLUMNS, ITERATIVE_RATIO_COLUMN
    )
    print(" ratio, with properties:")
    diff_ratio_wprop = _compute_fastextend_diff(
        ratio_wprop_nofe, ratio_wprop_fe, RATIO_SORT_COLUMNS, ITERATIVE_RATIO_COLUMN
    )
    print(" varying base-set size:")
    diff_varying = _compute_fastextend_diff(
        varying_nofe, varying_fe, VARYING_SORT_COLUMNS, ITERATIVE_RATIO_COLUMN
    )

    print("\nWriting grouped summary statistics...")
    # Each grouping is paired with an explicit output path, in the same coarse->detail
    # order as the *_SUMMARY_GROUPBY_COLUMNS constants.
    for groupby_columns, output_path in zip(
        RATIO_SUMMARY_GROUPBY_COLUMNS,
        [args.ratio_noprop_summary_per_dataset, args.ratio_noprop_summary_per_dataset_mols],
    ):
        _write_grouped_summary(diff_ratio_noprop, groupby_columns, PERCENT_DIFF_COLUMN, output_path)
    for groupby_columns, output_path in zip(
        RATIO_SUMMARY_GROUPBY_COLUMNS,
        [args.ratio_wprop_summary_per_dataset, args.ratio_wprop_summary_per_dataset_mols],
    ):
        _write_grouped_summary(diff_ratio_wprop, groupby_columns, PERCENT_DIFF_COLUMN, output_path)
    for groupby_columns, output_path in zip(
        VARYING_SUMMARY_GROUPBY_COLUMNS,
        [args.varying_summary_per_dataset_mols, args.varying_summary_per_dataset_size_mols],
    ):
        _write_grouped_summary(diff_varying, groupby_columns, PERCENT_DIFF_COLUMN, output_path)

    print("\nLoading dataset colour configuration...")
    dataset_colour_map = load_colour_config(args.colour_config)
    print(f"Loaded colour mapping for {len(dataset_colour_map)} datasets")

    ratio_noprop_style = load_plot_style(args.plot_style_config, "fastextend_comparison_ratio_noproperties")
    ratio_wprop_style = load_plot_style(args.plot_style_config, "fastextend_comparison_ratio_withproperties")
    varying_style = load_plot_style(args.plot_style_config, "fastextend_comparison_varying_dataset")

    print("\nGenerating fast-extend comparison plots...")
    print(f"  [style] fastextend_comparison_ratio_noproperties -> {args.ratio_noprop_plot}")
    plot_fastextend_diff_ratio(
        diff_ratio_noprop, args.ratio_noprop_plot,
        x_column=MOLS_INTEGRATED_COLUMN, dataset_name_column=DATASET_NAME_COLUMN,
        dataset_colour_map=dataset_colour_map, value_column=PERCENT_DIFF_COLUMN,
        style=ratio_noprop_style,
    )
    print(f"  [style] fastextend_comparison_ratio_withproperties -> {args.ratio_wprop_plot}")
    plot_fastextend_diff_ratio(
        diff_ratio_wprop, args.ratio_wprop_plot,
        x_column=MOLS_INTEGRATED_COLUMN, dataset_name_column=DATASET_NAME_COLUMN,
        dataset_colour_map=dataset_colour_map, value_column=PERCENT_DIFF_COLUMN,
        style=ratio_wprop_style,
    )

    # The varying experiment integrates a single molecule; plot only that slice so the
    # x-axis is base-set size alone.
    diff_varying_single = diff_varying[
        diff_varying[MOLS_INTEGRATED_COLUMN] == SINGLE_MOLECULE_INTEGRATED_VALUE
    ]
    if diff_varying_single.empty:
        raise ValueError(
            f"No rows with {MOLS_INTEGRATED_COLUMN} == {SINGLE_MOLECULE_INTEGRATED_VALUE} "
            "in the varying-base-set-size comparison; nothing to plot."
        )
    print(f"  [style] fastextend_comparison_varying_dataset -> {args.varying_plot}")
    plot_fastextend_diff_varying_dataset(
        diff_varying_single, args.varying_plot,
        x_column=DATASET_SIZE_COLUMN, dataset_name_column=DATASET_NAME_COLUMN,
        dataset_colour_map=dataset_colour_map, value_column=PERCENT_DIFF_COLUMN,
        style=varying_style,
    )

    print("\nAnalysis complete!")


if __name__ == "__main__":
    main()
