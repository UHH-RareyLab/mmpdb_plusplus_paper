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
from typing import Any, Dict, Optional
import pandas as pd
import numpy as np
import seaborn as sns
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

# Import utilities from the new utils module
from mmpdb_iterative_experiments.utils.experiment_analysis_utils import (
    load_all_experiments,
    calculate_runtime_and_memory_ratios,
    apply_experiment_filters,
    save_ratio_results,
    save_concatenated_experiments,
    create_summary_statistics,
    load_colour_config,
    load_dataset_label_mapping,
    load_calculation_step_presentation,
    map_dataset_name,
)
from mmpdb_iterative_experiments.utils.experiment_plotting_utils import (
    save_figure,
    build_plot_path,
    place_bottom_legend_centered_in_reserved_band,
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
DATASET_SIZE_COLUMN = "Large Set Size"
ADDED_MOLECULES_COLUMN = "Small Set Size"
DATASET_NAME_COLUMN = "Dataset"
ITERATIVE_RATIO_COLUMN = "iterative_ratio"
MEMORY_RATIO_COLUMN = "memory_ratio"
WITH_PROPERTIES_COLUMN = "With Properties"
FAST_EXTEND_COLUMN = "Fast extend"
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

# Metadata columns (from summary file)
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

SUMMARY_GROUPBY_COLUMNS = [
    [DATASET_NAME_COLUMN],
    [DATASET_NAME_COLUMN, DATASET_SIZE_COLUMN, "Mols Integrated Value"],
]

# ============================================================================
# Plotting Functions
# ============================================================================

def build_ratio_plot(
    df: pd.DataFrame,
    output_path: pathlib.Path,
    style: Dict[str, Any],
    dataset_size_column: str,
    dataset_name_column: str,
    dataset_colour_map: Dict[str, str],
    ratio_column: str,
    title: Optional[str] = None,
) -> None:
    """Build and save a ratio plot.

    Creates a line plot showing a ratio (full calculation / extension mode) vs dataset size,
    with different lines for different datasets.

    Args:
        df: DataFrame containing ratio data
        output_path: Path to save the plot
        style: Plot-style dict for the figure (geometry, fonts, lineplot, legend, axes)
        dataset_size_column: Name of column containing dataset size
        dataset_name_column: Name of column containing dataset name
        dataset_colour_map: Dict mapping dataset names to colours
        ratio_column: Name of the ratio column to plot
        title: Plot title (optional)
    """
    reference_line = style["reference_line"]
    lineplot_style = style["lineplot"]
    legend = style["legend"]

    apply_style(style)
    fig, ax = plt.subplots(figsize=style["save"]["figsize"], dpi=style["save"]["dpi"])

    # Add reference line at y=1 (where extension = full)
    x_min = 0
    x_max = df[dataset_size_column].max() * style["x_upper_margin_factor"]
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
        x=dataset_size_column,
        y=ratio_column,
        hue=dataset_name_column,
        palette=dataset_colour_map,
        err_style=lineplot_style["err_style"],
        errorbar=lineplot_style["errorbar"],
        linewidth=lineplot_style["linewidth"],
        err_kws={"linewidth": lineplot_style["errorbar_linewidth"]},
        ax=ax,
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

    # Combine: extension = full first, then add empty placeholder, then datasets
    reordered_handles.append(Line2D([0], [0], color="none"))  # invisible placeholder
    reordered_labels.append("")
    reordered_handles.extend(dataset_handles)
    reordered_labels.extend(dataset_labels)

    # Drop seaborn's auto axis legend; a shared figure legend is added at the end
    # once all axes content is finalized (see place_bottom_legend_* call below).
    axis_legend = ax.get_legend()
    if axis_legend is not None:
        axis_legend.remove()

    # Filter x-ticks to non-negative values only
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

    # Set labels and title
    if title:
        ax.set_title(title)
    ax.set_xlabel(style["x_label"])
    ax.set_ylabel(style["y_label"])

    # Reserve a fixed whitespace band at the bottom and center the legend within
    # it, so all ratio plots keep identical dimensions regardless of dataset count.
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
    dataset_colour_map: Dict[str, str],
    step_display_names: Dict[str, str],
    step_color_map: Dict[str, str],
    runtime_ratio_plot_template: pathlib.Path,
    memory_ratio_plot_template: pathlib.Path,
    runtime_dataset_plot_template: Optional[pathlib.Path],
    memory_dataset_plot_template: Optional[pathlib.Path],
    plot_style_config: pathlib.Path,
) -> None:
    """Generate aggregate ratio plots and optional per-dataset side plots."""

    runtime_ratio_style = load_plot_style(plot_style_config, "varying_dataset_size_runtime_ratio")
    memory_ratio_style = load_plot_style(plot_style_config, "varying_dataset_size_memory_ratio")
    runtime_stacked_style = load_plot_style(plot_style_config, "varying_dataset_size_runtime_stacked")
    memory_grouped_style = load_plot_style(plot_style_config, "varying_dataset_size_memory_grouped")

    for added_mols, sub_df in ratio_df.groupby(ADDED_MOLECULES_COLUMN):

        runtime_ratio_file_path = build_plot_path(
            runtime_ratio_plot_template, additional_suffix=f"{added_mols}c", format=runtime_ratio_style["save"]["format"]
        )
        memory_ratio_file_path = build_plot_path(
            memory_ratio_plot_template, additional_suffix=f"{added_mols}c", format=memory_ratio_style["save"]["format"]
        )

        print(f"\nGenerating runtime ratio plot for {added_mols} added molecules...")
        print(f"  [style] varying_dataset_size_runtime_ratio -> {runtime_ratio_file_path}")
        build_ratio_plot(
            sub_df,
            output_path=runtime_ratio_file_path,
            style=runtime_ratio_style,
            dataset_size_column=DATASET_SIZE_COLUMN,
            dataset_name_column=DATASET_NAME_COLUMN,
            dataset_colour_map=dataset_colour_map,
            ratio_column=ITERATIVE_RATIO_COLUMN,
        )

        print(f"Generating Max RSS ratio plot for {added_mols} added molecules...")
        print(f"  [style] varying_dataset_size_memory_ratio -> {memory_ratio_file_path}")
        build_ratio_plot(
            sub_df,
            output_path=memory_ratio_file_path,
            style=memory_ratio_style,
            dataset_size_column=DATASET_SIZE_COLUMN,
            dataset_name_column=DATASET_NAME_COLUMN,
            dataset_colour_map=dataset_colour_map,
            ratio_column=MEMORY_RATIO_COLUMN,
        )

    if runtime_dataset_plot_template and memory_dataset_plot_template:
        for added_mols, sub_df in filtered_data.groupby(ADDED_MOLECULES_COLUMN):
            # Limit side plots to the current added_mols subset

            datasets = sorted(sub_df[DATASET_NAME_COLUMN].dropna().unique())
            print(
                f"\nGenerating stacked/grouped plots for {len(datasets)} datasets "
                f"(added_mols={added_mols})..."
            )

            for dataset in datasets:
                print(
                    f"  Generating stacked/grouped plots for {dataset} "
                    f"(added_mols={added_mols})..."
                )
                runtime_dataset_plot_file = build_plot_path(
                    runtime_dataset_plot_template,
                    dataset_name=dataset,
                    additional_suffix=f"{added_mols}c",
                    format=runtime_stacked_style["save"]["format"],
                )
                memory_dataset_plot_file = build_plot_path(
                    memory_dataset_plot_template,
                    dataset_name=dataset,
                    additional_suffix=f"{added_mols}c",
                    format=memory_grouped_style["save"]["format"],
                )

                plot_stacked(
                    all_data=sub_df,
                    dataset_name=dataset,
                    steps_dict=steps_dict,
                    color_map=step_color_map,
                    time_col=TIMING_COLUMN,
                    dataset_col=DATASET_NAME_COLUMN,
                    x_col=DATASET_SIZE_COLUMN,
                    step_col=CALCULATION_STEP_COLUMN,
                    step_names=step_display_names,
                    output_path=runtime_dataset_plot_file,
                    style=runtime_stacked_style,
                )

                plot_grouped_step_bars(
                    all_data=sub_df,
                    dataset_name=dataset,
                    steps=GROUPED_MAX_RSS_STEPS,
                    dataset_col=DATASET_NAME_COLUMN,
                    metric_col=MEMORY_COLUMN,
                    x_col=DATASET_SIZE_COLUMN,
                    step_col=CALCULATION_STEP_COLUMN,
                    step_names=step_display_names,
                    color_map=step_color_map,
                    output_path=memory_dataset_plot_file,
                    style=memory_grouped_style,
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
        "runtime_plot_template",
        type=pathlib.Path,
        help="Path to save the runtime ratio plot"
    )
    parser.add_argument(
        "memory_plot_template",
        type=pathlib.Path,
        help="Path to save the Max RSS (memory) ratio plot"
    )
    parser.add_argument(
        "--include-fragmentation",
        action="store_true",
        default=False,
        help="Include fragmentation time (fragment small + merge) in ratio calculation and plotting"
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
    parser.add_argument(
        "--runtime-dataset-plot-template",
        type=pathlib.Path,
        default=None,
        help="Template path prefix for per-dataset runtime stacked plots"
    )
    parser.add_argument(
        "--memory-dataset-plot-template",
        type=pathlib.Path,
        default=None,
        help="Template path prefix for per-dataset memory grouped plots"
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

    # Load dataset colour mapping (alphabetical assignment for cross-plot consistency)
    print("\nLoading dataset colour configuration...")
    dataset_colour_map = load_colour_config(args.colour_config)
    print(f"Loaded colour mapping for {len(dataset_colour_map)} datasets")

    # Load calculation-step display names and colours (shared by the stacked/grouped plots).
    print("Loading calculation-step presentation configuration...")
    step_display_names, step_color_map = load_calculation_step_presentation(args.plot_style_config)

    # Generate aggregate ratio plots and optional dataset-specific side plots.
    generate_all_plots(
        ratio_df=ratio_df,
        filtered_data=filtered_data,
        dataset_colour_map=dataset_colour_map,
        step_display_names=step_display_names,
        step_color_map=step_color_map,
        runtime_ratio_plot_template=args.runtime_plot_template,
        memory_ratio_plot_template=args.memory_plot_template,
        runtime_dataset_plot_template=args.runtime_dataset_plot_template,
        memory_dataset_plot_template=args.memory_dataset_plot_template,
        plot_style_config=args.plot_style_config,
    )

    print("\nAnalysis complete!")

if __name__ == "__main__":
    main()
