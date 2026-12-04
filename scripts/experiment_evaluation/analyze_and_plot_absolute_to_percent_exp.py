#!/usr/bin/env python3
"""Runtime Experiments Analyzer.

This script analyzes runtime experiment results from MMPDB benchmark runs.
It processes CSV files containing timing and memory measurements, and their
corresponding summary files with dataset configuration information.

The script:
  - Reads all experiment CSV files in a results folder
  - Parses corresponding summary CSV files for dataset information
  - Aggregates and analyzes runtime and memory statistics
  - Generates summary statistics and visualizations
"""

import argparse
import sys
import pathlib
from typing import Any, Dict, Sequence
import pandas as pd
import numpy as np
import seaborn as sns
from matplotlib import pyplot as plt

# Import utilities from the new utils module
from mmpdb_iterative_experiments.utils.experiment_analysis_utils import (
    load_all_experiments,
    build_absolute_runtime_long_df,
    calculate_runtime_and_memory_ratios,
    apply_experiment_filters,
    save_ratio_results,
    save_concatenated_experiments,
    create_summary_statistics,
    load_absolute_runtime_plot_config,
    load_colour_config,
    load_dataset_label_mapping,
    load_calculation_step_presentation,
    map_dataset_name,
)
from mmpdb_iterative_experiments.utils.experiment_plotting_utils import (
    save_figure,
    build_plot_path,
    place_bottom_legend_centered_in_reserved_band,
    plot_plot_grid,
    plot_grouped_step_bars,
    plot_stacked,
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
MOLS_INTEGRATED_COLUMN = "Mols Integrated Value"
DATASET_NAME_COLUMN = "Dataset"
ITERATIVE_RATIO_COLUMN = "iterative_ratio"
MEMORY_RATIO_COLUMN = "memory_ratio"
WITH_PROPERTIES_COLUMN = "With Properties"
FAST_EXTEND_COLUMN = "Fast extend"

METADATA_COLUMNS = [
    "Dataset",
    "MMPDB Version",
    "Mols Integrated Type",
    "Mols Integrated Value",
    "Base Dataset Type",
    "Base Dataset Value",
    "Small Set Size",
    "Large Set Size",
    "Repeats",
    "Output Format",
    "With Properties",
    "Fast extend",
]

CALCULATION_STEP_COLUMN = "Calculation step"
GROUPED_MAX_RSS_STEPS = [
    CALC_STEP_FRAGMENT_SMALL,
    CALC_STEP_MERGE_FRAGMENTS,
    CALC_STEP_INDEX_FULL,
    CALC_STEP_INDEX_SMALL,
]

steps_dict = {
    "full": [CALC_STEP_FRAGMENT_SMALL, CALC_STEP_MERGE_FRAGMENTS, CALC_STEP_INDEX_FULL],
    "iterative": [
        CALC_STEP_FRAGMENT_SMALL,
        CALC_STEP_MERGE_FRAGMENTS,
        CALC_STEP_INDEX_SMALL,
    ],
}

SUMMARY_GROUPBY_COLUMNS = [
    [DATASET_NAME_COLUMN],
    [DATASET_NAME_COLUMN, MOLS_INTEGRATED_COLUMN],
]

# Absolute runtime comparison plots: the two calculation modes are compared directly
# instead of as a ratio, so they reuse the display names and colours of the stacked
# plots to stay recognisable across figures.
MODE_COLUMN = "Calculation mode"
RUNTIME_COLUMN = "Runtime (s)"

ABSOLUTE_RUNTIME_SUMMARY_GROUPBY_COLUMNS = [
    [DATASET_NAME_COLUMN, MODE_COLUMN],
    [DATASET_NAME_COLUMN, MODE_COLUMN, MOLS_INTEGRATED_COLUMN],
]

# ============================================================================
# Plotting Functions
# ============================================================================


def plot_ratio(
    df: pd.DataFrame,
    mols_integrated_column: str,
    dataset_name_column: str,
    dataset_colour_map: Dict[str, str],
    ratio_column: str,
    output_path: pathlib.Path,
    style: Dict[str, Any],
) -> None:
    """Build and save a ratio plot.

    Creates a line plot showing a ratio (full calculation / extension mode) vs molecules integrated,
    with different lines for different datasets.

    Args:
        df: DataFrame containing ratio data
        mols_integrated_column: Name of column containing molecules integrated value
        dataset_name_column: Name of column containing dataset name
        dataset_colour_map: Dict mapping dataset names to colours
        ratio_column: Name of the ratio column to plot
        output_path: Path to save the plot
        style: Plot-style dict for the figure (geometry, fonts, lineplot, legend, axes)
    """
    reference_line = style["reference_line"]
    lineplot_style = style["lineplot"]
    legend = style["legend"]
    max_x_limit = style["max_x_limit"]

    apply_style(style)
    fig, ax = plt.subplots(figsize=style["save"]["figsize"], dpi=style["save"]["dpi"])

    # Apply x-limit filter if configured
    if max_x_limit is not None:
        df = df[df[mols_integrated_column] <= max_x_limit]

    # Add reference line at y=1 (where extension = full)
    x_range = df[mols_integrated_column].max() - 0

    x_min = 0 - x_range * style["x_margin_fraction"]
    x_max = df[mols_integrated_column].max() + x_range * style["x_margin_fraction"]

    # Cap x_max at the limit if set
    if max_x_limit is not None:
        x_max = min(x_max, max_x_limit)
    ax.hlines(
        y=1,
        xmin=x_min,
        xmax=x_max,
        color=reference_line["color"],
        linestyle=reference_line["linestyle"],
        linewidth=reference_line["linewidth"],
        label=reference_line["label"],
        zorder=reference_line["zorder"],
    )

    # Create line plot
    sns.lineplot(
        data=df,
        x=mols_integrated_column,
        y=ratio_column,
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

    # Reorder legend so "extension = full" comes first, then datasets
    handles, labels = ax.get_legend_handles_labels()

    reordered_handles = []
    reordered_labels = []
    dataset_handles = []
    dataset_labels = []

    for handle, label in zip(handles, labels):
        if label == reference_line["label"]:
            reordered_handles.insert(0, handle)
            reordered_labels.insert(0, label)
        else:
            dataset_handles.append(handle)
            dataset_labels.append(label)

    reordered_handles.extend(dataset_handles)
    reordered_labels.extend(dataset_labels)

    # Drop seaborn's auto axis legend; a shared figure legend is added at the end
    # once all axes content is finalized (see place_bottom_legend_* call below).
    axis_legend = ax.get_legend()
    if axis_legend is not None:
        axis_legend.remove()

    # Filter x-ticks to non-negative values only (x_min may be negative for visual margin)
    locs = ax.get_xticks()
    non_negative_locs = [loc for loc in locs if loc >= 0]
    ax.set_xticks(non_negative_locs)
    ax.set_xticklabels(
        [style["x_tick_format"].format(loc) for loc in non_negative_locs]
    )

    # Add y-tick at 1
    locs = ax.get_yticks()
    new_locs = sorted(np.append(locs, 1))
    ax.set_yticks(new_locs)
    ax.set_yticklabels([style["y_tick_format"].format(loc) for loc in new_locs])

    # Set axis limits
    ax.set_ylim(style["y_lower_limit"], ax.get_ylim()[1])
    ax.set_xlim(x_min, x_max)

    # Set labels
    ax.set_xlabel(style["x_label"])
    ax.set_ylabel(style["y_label"])

    # Reserve a fixed whitespace band at the bottom and center the legend within
    # it, so all plots keep identical dimensions regardless of dataset count.
    place_bottom_legend_centered_in_reserved_band(
        fig,
        reordered_handles,
        reordered_labels,
        legend,
        style["font"]["legend"],
    )
    save_figure(fig, output_path, style, style["save"]["figsize"][0])
    plt.close(fig)


def generate_all_plots(
    ratio_df: pd.DataFrame,
    filtered_data: pd.DataFrame,
    absolute_runtime_df: pd.DataFrame,
    dataset_colour_map: Dict[str, str],
    step_display_names: Dict[str, str],
    step_color_map: Dict[str, str],
    mols_added_values: Sequence[int],
    runtime_ratio_plot_file: pathlib.Path,
    memory_ratio_plot_file: pathlib.Path,
    runtime_dataset_plot_template: pathlib.Path,
    memory_dataset_plot_template: pathlib.Path,
    absolute_runtime_plot_template: pathlib.Path,
    absolute_runtime_x_limits: Sequence[float],
    absolute_runtime_log_x: bool,
    plot_style_config: pathlib.Path,
) -> None:
    """Operator function to coordinate all plotting."""

    runtime_ratio_style = load_plot_style(plot_style_config, "absolute_to_percent_runtime_ratio")
    memory_ratio_style = load_plot_style(plot_style_config, "absolute_to_percent_memory_ratio")
    runtime_stacked_style = load_plot_style(plot_style_config, "absolute_to_percent_runtime_stacked")
    memory_grouped_style = load_plot_style(plot_style_config, "absolute_to_percent_memory_grouped")
    abs_runtime_grid_style = load_plot_style(plot_style_config, "absolute_to_percent_abs_runtime_grid")

    # Mode display names/colours for the absolute runtime comparison figure are
    # derived from the same shared calculation-step presentation config.
    mode_full_label = step_display_names[CALC_STEP_INDEX_FULL]
    mode_extension_label = step_display_names[CALC_STEP_INDEX_SMALL]
    mode_order = [mode_full_label, mode_extension_label]
    mode_color_map = {
        mode_full_label: step_color_map[CALC_STEP_INDEX_FULL],
        mode_extension_label: step_color_map[CALC_STEP_INDEX_SMALL],
    }

    # Generate runtime ratio plot
    print("\nGenerating runtime ratio plot...")
    print(f"  [style] absolute_to_percent_runtime_ratio -> {runtime_ratio_plot_file}")
    plot_ratio(
        df=ratio_df,
        mols_integrated_column=MOLS_INTEGRATED_COLUMN,
        dataset_name_column=DATASET_NAME_COLUMN,
        dataset_colour_map=dataset_colour_map,
        ratio_column=ITERATIVE_RATIO_COLUMN,
        output_path=runtime_ratio_plot_file,
        style=runtime_ratio_style,
    )

    # Generate memory ratio plot
    print("Generating Max RSS ratio plot...")
    print(f"  [style] absolute_to_percent_memory_ratio -> {memory_ratio_plot_file}")
    plot_ratio(
        df=ratio_df,
        mols_integrated_column=MOLS_INTEGRATED_COLUMN,
        dataset_name_column=DATASET_NAME_COLUMN,
        dataset_colour_map=dataset_colour_map,
        ratio_column=MEMORY_RATIO_COLUMN,
        output_path=memory_ratio_plot_file,
        style=memory_ratio_style,
    )

    # Generate stacked plots for each dataset
    datasets = sorted(filtered_data[DATASET_NAME_COLUMN].unique())
    print(f"\nGenerating stacked plots for {len(datasets)} datasets...")
    for dataset in datasets:
        print(f"  Generating stacked plots for {dataset}...")
        runtime_dataset_plot_file = build_plot_path(
            runtime_dataset_plot_template, dataset, format=runtime_stacked_style["save"]["format"]
        )
        memory_dataset_plot_file = build_plot_path(
            memory_dataset_plot_template, dataset, format=memory_grouped_style["save"]["format"]
        )

        # Wallclock time stacked plot
        plot_stacked(
            all_data=filtered_data,
            dataset_name=dataset,
            steps_dict=steps_dict,
            color_map=step_color_map,
            time_col=TIMING_COLUMN,
            dataset_col=DATASET_NAME_COLUMN,
            x_col=MOLS_INTEGRATED_COLUMN,
            step_col=CALCULATION_STEP_COLUMN,
            step_names=step_display_names,
            output_path=runtime_dataset_plot_file,
            style=runtime_stacked_style,
            max_x_limit=runtime_ratio_style["max_x_limit"],
        )

        # Max RSS grouped step bar plot
        plot_grouped_step_bars(
            all_data=filtered_data,
            dataset_name=dataset,
            steps=GROUPED_MAX_RSS_STEPS,
            dataset_col=DATASET_NAME_COLUMN,
            metric_col=MEMORY_COLUMN,
            x_col=MOLS_INTEGRATED_COLUMN,
            step_col=CALCULATION_STEP_COLUMN,
            step_names=step_display_names,
            color_map=step_color_map,
            output_path=memory_dataset_plot_file,
            style=memory_grouped_style,
        )

    # Generate the absolute runtime comparison figure: one stacked panel per
    # molecules-added level, sharing an x-axis and a single bottom legend.
    print(
        f"\nGenerating absolute runtime figure with {len(mols_added_values)} "
        f"molecules-added panels..."
    )

    dataset_order = list(dataset_colour_map)
    sorted_mols_added = sorted(mols_added_values)
    panels = [
        (
            f"{mols_added} {'molecule' if mols_added == 1 else 'molecules'} added",
            absolute_runtime_df[
                absolute_runtime_df[MOLS_INTEGRATED_COLUMN] == mols_added
            ],
        )
        for mols_added in sorted_mols_added
    ]
    output_path = build_plot_path(absolute_runtime_plot_template, format=abs_runtime_grid_style["save"]["format"])
    print(f"  [style] absolute_to_percent_abs_runtime_grid -> {output_path}")

    plot_plot_grid(
        panels=panels,
        y_col=DATASET_NAME_COLUMN,
        x_col=RUNTIME_COLUMN,
        hue_col=MODE_COLUMN,
        output_path=output_path,
        style=abs_runtime_grid_style,
        log_x=absolute_runtime_log_x,
        x_limits=tuple(absolute_runtime_x_limits),
        hue_order=mode_order,
        y_order=dataset_order,
        palette=mode_color_map,
    )


# ============================================================================
# Argument Parsing and Main
# ============================================================================

def parse_args() -> argparse.Namespace:
    """Parse command-line arguments for the runtime analysis script."""
    parser = argparse.ArgumentParser(
        description="Analyze runtime experiment results from MMPDB benchmark runs",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # All experiments (no filter)
  %(prog)s results/ ratios.csv raw.csv plot.png memory_plot.png

  # With fragmentation time included
  %(prog)s results/ ratios.csv raw.csv plot.png memory_plot.png --include-fragmentation

  # Only experiments with properties and with fastextend enabled
  %(prog)s results/ ratios.csv raw.csv plot.png memory_plot.png --withprop --fastextend

  # Only experiments WITHOUT properties and WITHOUT fastextend enabled
  %(prog)s results/ ratios.csv raw.csv plot.png memory_plot.png
        """
    )
    parser.add_argument(
        "results_folder",
        type=pathlib.Path,
        help="Path to folder containing the experiment results CSV files and their corresponding summary files"
    )
    parser.add_argument(
        "ratio_output_file",
        type=pathlib.Path,
        help="Path to the output CSV file for runtime ratio results"
    )
    parser.add_argument(
        "raw_output_file",
        type=pathlib.Path,
        help="Path to the output CSV file for concatenated (raw) experiment data"
    )
    parser.add_argument(
        "plot_file",
        type=pathlib.Path,
        help="Path to save the runtime ratio plot"
    )
    parser.add_argument(
        "memory_plot_file",
        type=pathlib.Path,
        help="Path to save the Max RSS (memory) ratio plot"
    )
    parser.add_argument(
        "--runtime-dataset-plot-template",
        type=pathlib.Path,
        required=True,
        help=(
            "File template for per-dataset runtime plots. "
            "Each dataset plot is saved as <stub>_<dataset>.<format>. "
            "Template must be provided without file suffix."
        ),
    )
    parser.add_argument(
        "--memory-dataset-plot-template",
        type=pathlib.Path,
        required=True,
        help=(
            "File template for per-dataset memory plots. "
            "Each dataset plot is saved as <stub>_<dataset>.<format>. "
            "Template must be provided without file suffix."
        ),
    )
    parser.add_argument(
        "--absolute-runtime-plot-template",
        type=pathlib.Path,
        required=True,
        help=(
            "File template for the absolute runtime comparison figure. "
            "All molecules-added levels are stacked into one figure saved as "
            "<stub>.<format>. Template must be provided without file suffix."
        ),
    )
    parser.add_argument(
        "--absolute-runtime-plot-config",
        type=pathlib.Path,
        required=True,
        help=(
            "Path to absolute_runtime_plot.yaml; contains the axis-break band per "
            "filter combination and the molecules-added levels to plot"
        ),
    )
    parser.add_argument(
        "--include-fragmentation",
        action="store_true",
        default=False,
        help="Include fragmentation time (fragment small + merge) in ratio calculation and plotting",
    )
    parser.add_argument(
        "--withprop",
        action="store_true",
        default=False,
        help="Filter to include only experiments with properties (With Properties=True)"
    )
    parser.add_argument(
        "--fastextend",
        action="store_true",
        default=False,
        help="Filter to include only experiments with fast extend enabled (Fast extend=True)"
    )
    parser.add_argument(
        "--colour-config",
        type=pathlib.Path,
        required=True,
        help="Path to dataset_renaming_and_colouring.yaml; contains renaming and colouring sections"
    )
    parser.add_argument(
        "--plot-style-config",
        type=pathlib.Path,
        required=True,
        help="Path to plot_style.yaml; contains one visual-style section per figure plus calculation_steps"
    )
    parser.add_argument(
        "--summary-stats-output-template",
        type=pathlib.Path,
        required=True,
        help=(
            "Output path template prefix for grouped iterative_ratio summary CSV files. "
            "One file is generated per grouping combination."
        ),
    )
    return parser.parse_args()


def main():
    """Main entry point for the runtime analysis script."""
    args = parse_args()

    # Validate inputs
    if not args.results_folder.exists():
        print(f"Error: Results folder {args.results_folder} does not exist", file=sys.stderr)
        sys.exit(1)

    if not args.results_folder.is_dir():
        print(f"Error: {args.results_folder} is not a directory", file=sys.stderr)
        sys.exit(1)

    # Load all experiment data
    print(f"\nLoading experiments from {args.results_folder}...")
    all_data = load_all_experiments(args.results_folder, required_metadata_columns=METADATA_COLUMNS)

    if all_data.empty:
        print("No data to analyze", file=sys.stderr)
        sys.exit(1)

    # Apply experiment filters BEFORE calculating ratios
    print("\nApplying filters...")
    true_filter_columns = []
    false_filter_columns = []
    if args.withprop:
        true_filter_columns.append(WITH_PROPERTIES_COLUMN)
    else:
        false_filter_columns.append(WITH_PROPERTIES_COLUMN)
    if args.fastextend:
        true_filter_columns.append(FAST_EXTEND_COLUMN)
    else:
        false_filter_columns.append(FAST_EXTEND_COLUMN)

    filtered_data = apply_experiment_filters(all_data, true_filter_columns=true_filter_columns, false_filter_columns=false_filter_columns)

    # Normalize internal dataset keys to manuscript labels for downstream CSV/plot outputs.
    dataset_label_mapping = load_dataset_label_mapping(args.colour_config)
    filtered_data = filtered_data.copy()
    filtered_data[DATASET_NAME_COLUMN] = filtered_data[DATASET_NAME_COLUMN].map(
        lambda name: map_dataset_name(name, dataset_label_mapping)
    )

    wp_state = "True" if args.withprop else "False"
    fe_state = "True" if args.fastextend else "False"
    print(f"Filter settings applied: with_properties={wp_state}, with_fastextend={fe_state}")

    if filtered_data.empty:
        print("No data remaining after filtering", file=sys.stderr)
        sys.exit(1)

    # Save concatenated experiments (raw filtered data)
    save_concatenated_experiments(filtered_data, args.raw_output_file)
    print(f"\nConcatenated experiments saved to {args.raw_output_file}")

    # Calculate runtime ratios
    print("\nCalculating runtime ratios...")
    try:
        ratio_df = calculate_runtime_and_memory_ratios(
            filtered_data,
            include_fragmentation=args.include_fragmentation,
            calc_step_index_full=CALC_STEP_INDEX_FULL,
            calc_step_index_small=CALC_STEP_INDEX_SMALL,
            calc_step_fragment_small=CALC_STEP_FRAGMENT_SMALL,
            calc_step_merge_fragments=CALC_STEP_MERGE_FRAGMENTS,
            timing_column=TIMING_COLUMN,
            memory_column=MEMORY_COLUMN
        )
    except ValueError as e:
        print(f"Error calculating ratios: {e}", file=sys.stderr)
        sys.exit(1)

    # Save ratio results
    save_ratio_results(ratio_df, args.ratio_output_file, METADATA_COLUMNS, [ITERATIVE_RATIO_COLUMN, MEMORY_RATIO_COLUMN])
    print(f"Runtime and memory ratios saved to {args.ratio_output_file}")

    create_summary_statistics(
        ratio_df,
        groupby_col_list=SUMMARY_GROUPBY_COLUMNS,
        output_path_template=args.summary_stats_output_template,
        col_to_analyze=ITERATIVE_RATIO_COLUMN,
    )
    print(f"Summary statistics for {ITERATIVE_RATIO_COLUMN} saved with template {args.summary_stats_output_template}")

    create_summary_statistics(
        ratio_df,
        groupby_col_list=SUMMARY_GROUPBY_COLUMNS,
        output_path_template=args.summary_stats_output_template,
        col_to_analyze=MEMORY_RATIO_COLUMN,
    )
    print(f"Summary statistics for {MEMORY_RATIO_COLUMN} saved with template {args.summary_stats_output_template}")

    # Load calculation-step display names and colours (shared by the stacked/grouped
    # plots and the absolute-runtime comparison figure's mode labels/colours).
    print("Loading calculation-step presentation configuration...")
    step_display_names, step_color_map = load_calculation_step_presentation(args.plot_style_config)

    # Reshape the same measurements into absolute per-mode runtimes for the
    # comparison plots, which show what the ratios above divide away.
    print("\nBuilding absolute runtime comparison data...")
    try:
        absolute_runtime_df = build_absolute_runtime_long_df(
            filtered_data,
            include_fragmentation=args.include_fragmentation,
            calc_step_index_full=CALC_STEP_INDEX_FULL,
            calc_step_index_small=CALC_STEP_INDEX_SMALL,
            calc_step_fragment_small=CALC_STEP_FRAGMENT_SMALL,
            calc_step_merge_fragments=CALC_STEP_MERGE_FRAGMENTS,
            timing_column=TIMING_COLUMN,
            dataset_column=DATASET_NAME_COLUMN,
            mols_integrated_column=MOLS_INTEGRATED_COLUMN,
            mode_column=MODE_COLUMN,
            runtime_column=RUNTIME_COLUMN,
            full_mode_label=step_display_names[CALC_STEP_INDEX_FULL],
            extension_mode_label=step_display_names[CALC_STEP_INDEX_SMALL],
        )
    except ValueError as e:
        print(f"Error building absolute runtime data: {e}", file=sys.stderr)
        sys.exit(1)

    create_summary_statistics(
        absolute_runtime_df,
        groupby_col_list=ABSOLUTE_RUNTIME_SUMMARY_GROUPBY_COLUMNS,
        output_path_template=args.summary_stats_output_template,
        col_to_analyze=RUNTIME_COLUMN,
    )
    print(f"Summary statistics for {RUNTIME_COLUMN} saved with template {args.summary_stats_output_template}")

    # Load dataset colour mapping (alphabetical assignment for cross-plot consistency)
    print("\nLoading dataset colour configuration...")
    dataset_colour_map = load_colour_config(args.colour_config)
    print(f"Loaded colour mapping for {len(dataset_colour_map)} datasets")

    print("Loading absolute runtime plot configuration...")
    try:
        mols_added_values, x_limits_by_combination, absolute_runtime_log_x = (
            load_absolute_runtime_plot_config(args.absolute_runtime_plot_config)
        )
    except ValueError as e:
        print(f"Error loading absolute runtime plot config: {e}", file=sys.stderr)
        sys.exit(1)
    print(f"Loaded molecules-added levels: {mols_added_values}")

    # Resolve the x-axis limits for this run's filter combination. The key mirrors
    # the "<fastextend>_<properties>" naming used across the analysis outputs.
    fast_extend_key = "withfastextend" if args.fastextend else "nofastextend"
    properties_key = "withproperties" if args.withprop else "noproperties"
    combination_key = f"{fast_extend_key}_{properties_key}"
    if combination_key not in x_limits_by_combination:
        print(
            f"Error: x_limits for combination '{combination_key}' not found in "
            f"{args.absolute_runtime_plot_config}. "
            f"Available: {sorted(x_limits_by_combination)}",
            file=sys.stderr,
        )
        sys.exit(1)
    absolute_runtime_x_limits = x_limits_by_combination[combination_key]
    print(f"Absolute runtime x-limits for '{combination_key}': {absolute_runtime_x_limits}")

    # Generate plots
    generate_all_plots(
        ratio_df=ratio_df,
        filtered_data=filtered_data,
        absolute_runtime_df=absolute_runtime_df,
        dataset_colour_map=dataset_colour_map,
        step_display_names=step_display_names,
        step_color_map=step_color_map,
        mols_added_values=mols_added_values,
        runtime_ratio_plot_file=args.plot_file,
        memory_ratio_plot_file=args.memory_plot_file,
        runtime_dataset_plot_template=args.runtime_dataset_plot_template,
        memory_dataset_plot_template=args.memory_dataset_plot_template,
        absolute_runtime_plot_template=args.absolute_runtime_plot_template,
        absolute_runtime_x_limits=absolute_runtime_x_limits,
        absolute_runtime_log_x=absolute_runtime_log_x,
        plot_style_config=args.plot_style_config,
    )

    print("\nAnalysis complete!")

if __name__ == "__main__":
    main()
