#!/usr/bin/env python3
"""
Benchmark Comparison Script for calculate_chembl vs. extend_chembl

Compares the aggregated per-step runtime and peak memory usage of a full
ChEMBL calculation (calculate_chembl workflow) against an extension of an
older ChEMBL calculation (extend_chembl workflow), grouping raw workflow
steps into a handful of comparable calculation-stage categories (e.g.
"Fragmentation", "Indexing") and plotting both benchmarks side by side.

Usage:
    python analyze_and_plot_benchmark_comparison.py \\
        --full-overview-table FULL.csv \\
        --extend-overview-table EXTEND.csv \\
        --plot-config CONFIG.yaml \\
        --wallclock-plot wallclock.png \\
        --memory-plot memory.png \\
        --full-step-summary full_steps.csv \\
        --extend-step-summary extend_steps.csv \\
        --calc-step-aggregates calc_step_aggregates.csv \\
        --comparison-summary comparison_summary.csv

Outputs:
    - wallclock plot: stacked vertical bar chart of wallclock time by calc_step
    - memory plot: grouped bar chart of peak RSS by calc_step
    - full/extend step summaries: row-level overview tables annotated with
      calc_step, unmapped/excluded rows dropped
    - calc_step_aggregates: per-benchmark, per-calc_step aggregated
      runtime (s, h) and peak RSS (GB)
    - comparison_summary: headline wallclock/peak-RSS totals for both
      benchmarks and their ratio
"""

import argparse
import math
import pathlib
import sys
from typing import Any, Dict, Iterable, Mapping, Sequence, Tuple

import pandas as pd
import seaborn as sns
import yaml
from matplotlib import pyplot as plt

from mmpdb_iterative_experiments.utils.experiment_plotting_utils import save_figure
from mmpdb_iterative_experiments.utils.plot_style import apply_style, load_plot_style

_REQUIRED_OVERVIEW_COLUMNS = {"workflow_step", "s", "max_rss", "cpu_time", "count"}
# snakemake's `benchmark:` directive reports max_rss in MiB despite the "MB" label
# (it derives the value as bytes / 1024 / 1024); convert MiB -> bytes -> GB (decimal).
_MIB_TO_GB = 2**20 / 1e9
_SPLIT_SUFFIX_PATTERN = r"_\d+"


def _validate_overview_table(df: pd.DataFrame, path: pathlib.Path) -> None:
    """Confirm an overview table has the expected columns."""
    missing = _REQUIRED_OVERVIEW_COLUMNS - set(df.columns)
    if missing:
        raise ValueError(f"{path}: overview table is missing required columns: {sorted(missing)}")


def _prune_split_suffix(steps: pd.Series) -> pd.Series:
    """Strip the `_<index>` suffix used to fan a step out across parallel splits/partitions."""
    return steps.str.replace(_SPLIT_SUFFIX_PATTERN, "", regex=True)


def _map_calc_steps(
    df: pd.DataFrame,
    step_col: str,
    step_groups: Mapping[str, str],
    excluded_steps: Iterable[str],
) -> pd.DataFrame:
    """Attach a calc_step column; drop excluded rows; fail on unmapped ones."""
    mapped_keys = set(step_groups)
    excluded = set(excluded_steps)
    unmapped = sorted(set(df[step_col]) - mapped_keys - excluded)
    if unmapped:
        raise ValueError(
            "Unmapped workflow steps found; add each to the plot config's step_groups "
            f"(if it should be counted) or excluded_steps (if it should be deliberately dropped): {unmapped}"
        )

    excluded_present = sorted(set(df[step_col]) & excluded)
    if excluded_present:
        excluded_rows = df[df[step_col].isin(excluded_present)]
        print(
            f"  Excluding {len(excluded_rows)} row(s) for steps {excluded_present}: "
            f"{excluded_rows['s'].sum():.2f}s ({excluded_rows['s'].sum() / df['s'].sum():.1%} of raw total)"
        )

    mapped_df = df[~df[step_col].isin(excluded)].copy()
    mapped_df["calc_step"] = mapped_df[step_col].map(step_groups)
    return mapped_df


def _aggregate_by_calc_step(df: pd.DataFrame) -> pd.DataFrame:
    """Sum wallclock time and take the peak RSS per calc_step; add hour/GB columns."""
    agg_df = df.groupby("calc_step").agg(s=("s", "sum"), max_rss=("max_rss", "max")).reset_index()
    agg_df["h"] = agg_df["s"] / 3600
    agg_df["max_rss_gb"] = agg_df["max_rss"] * _MIB_TO_GB
    return agg_df.drop(columns=["max_rss"])


def _check_runtime_invariant(mapped_df: pd.DataFrame, agg_df: pd.DataFrame, label: str) -> None:
    """Independent check: aggregated group totals must reproduce the retained row total."""
    row_total = mapped_df["s"].sum()
    agg_total = agg_df["s"].sum()
    print(f"  [{label}] sum(retained rows) = {row_total:.2f}s, sum(calc_step groups) = {agg_total:.2f}s")
    if not math.isclose(row_total, agg_total, rel_tol=1e-9):
        raise ValueError(
            f"{label}: aggregated calc_step total ({agg_total:.2f}s) does not match "
            f"the sum of retained rows ({row_total:.2f}s)."
        )


def _validate_colouring_config(observed_steps: Iterable[str], configured_steps: Iterable[str]) -> None:
    """Confirm every calc_step produced by step_groups has a configured colour."""
    missing_from_config = sorted(set(observed_steps) - set(configured_steps))
    if missing_from_config:
        raise ValueError(
            "calc_step(s) produced by step_groups but missing from the plot config's "
            f"colouring.calc_steps (each needs a colour assigned): {missing_from_config}"
        )


def _build_step_color_map(
    calc_steps: Sequence[str], palette: str
) -> Mapping[str, Tuple[float, float, float]]:
    """Assign a stable colour per calc_step, shared across both figures.

    calc_steps are sorted before assignment so the mapping (and therefore the
    legend order) is independent of the order they're listed in the config.
    """
    ordered_steps = sorted(calc_steps)
    colours = sns.color_palette(palette, len(ordered_steps))
    return dict(zip(ordered_steps, colours))


def _build_comparison_summary(
    full_agg: pd.DataFrame,
    ext_agg: pd.DataFrame,
) -> pd.DataFrame:
    """Build the headline wallclock/peak-RSS comparison table."""
    full_h = full_agg["h"].sum()
    ext_h = ext_agg["h"].sum()
    full_peak_gb = full_agg["max_rss_gb"].max()
    ext_peak_gb = ext_agg["max_rss_gb"].max()

    return pd.DataFrame(
        [
            {
                "metric": "wallclock_h",
                "full_calculation": full_h,
                "extension": ext_h,
                "ratio": full_h / ext_h,
                "ratio_definition": "full_calculation / extension (speed-up factor, >1 favours extension)",
            },
            {
                "metric": "peak_rss_gb",
                "full_calculation": full_peak_gb,
                "extension": ext_peak_gb,
                "ratio": ext_peak_gb / full_peak_gb,
                "ratio_definition": "extension / full_calculation (fraction, <1 favours extension)",
            },
        ]
    )


def _build_runtime_compare_plot(
    full_agg: pd.DataFrame,
    ext_agg: pd.DataFrame,
    full_label: str,
    ext_label: str,
    color_map: Mapping[str, Tuple[float, float, float]],
    output_path: pathlib.Path,
    style: Dict[str, Any],
) -> None:
    """Stacked vertical bar chart of wallclock time (hours) per calc_step."""

    bar = style["bar"]
    legend = style["legend"]

    apply_style(style)
    full_lookup = full_agg.set_index("calc_step")["h"]
    ext_lookup = ext_agg.set_index("calc_step")["h"]
    all_steps = sorted(color_map)

    benchmarks = {full_label: full_lookup, ext_label: ext_lookup}
    benchmark_labels = list(benchmarks.keys())

    fig, ax = plt.subplots(figsize=style["save"]["figsize"], dpi=style["save"]["dpi"])

    for x_pos, (label, lookup) in enumerate(benchmarks.items()):
        bottom = 0.0
        for step in all_steps:
            val = float(lookup.get(step, 0.0))
            ax.bar(
                x_pos,
                val,
                bottom=bottom,
                width=bar.get("width", 0.4),
                color=color_map[step],
                label=step if x_pos == 0 else "_nolegend_",
                edgecolor=bar["edgecolor"],
                linewidth=bar["linewidth"],
            )
            bottom += val

    ax.set_ylabel(style.get("y_label", style["x_label"]))
    ax.set_xlabel("")
    ax.set_xticks(range(len(benchmarks)))
    ax.set_xticklabels(benchmark_labels)
    ax.set_xlim(-0.5, len(benchmarks) - 0.5)
    # Remove vertical grid lines; keep horizontal grid for reading bar heights
    for line in ax.get_xgridlines():
        line.set_visible(False)

    fig.legend(
        title=None,
        fontsize=style["font"]["legend"],
        loc=legend["loc"],
        bbox_to_anchor=legend["bbox_to_anchor"],
        ncols=math.ceil(len(all_steps) / legend["max_rows"]),
        frameon=legend["frameon"],
    )
    ax.legend().remove()

    # Reserve vertical room for the bottom legend while keeping the fixed figsize.
    fig.tight_layout(rect=(0, legend["bottom_margin"], 1, 1))
    save_figure(fig, output_path, style, style["save"]["figsize"][0])
    plt.close(fig)


def _build_memory_grouped_plot(
    full_agg: pd.DataFrame,
    ext_agg: pd.DataFrame,
    full_label: str,
    ext_label: str,
    color_map: Mapping[str, Tuple[float, float, float]],
    output_path: pathlib.Path,
    style: Dict[str, Any],
) -> None:
    """Grouped bar chart of peak RSS (GB) per calc_step."""
    legend = style["legend"]

    apply_style(style)
    all_steps = sorted(color_map)

    full_long = full_agg[["calc_step", "max_rss_gb"]].copy()
    full_long["Benchmark"] = full_label
    ext_long = ext_agg[["calc_step", "max_rss_gb"]].copy()
    ext_long["Benchmark"] = ext_label
    long_df = pd.concat([full_long, ext_long], ignore_index=True)

    fig, ax = plt.subplots(figsize=style["save"]["figsize"], dpi=style["save"]["dpi"])

    sns.barplot(
        data=long_df,
        x="Benchmark",
        y="max_rss_gb",
        hue="calc_step",
        hue_order=all_steps,
        palette=color_map,
        ax=ax,
    )

    ax.set_xlabel(style["x_label"])
    ax.set_ylabel(style["y_label"])

    fig.legend(
        title=None,
        fontsize=style["font"]["legend"],
        loc=legend["loc"],
        bbox_to_anchor=legend["bbox_to_anchor"],
        ncols=math.ceil(len(all_steps) / legend["max_rows"]),
        frameon=legend["frameon"],
    )
    ax.legend().remove()

    fig.tight_layout(rect=(0, legend["bottom_margin"], 1, 1))
    save_figure(fig, output_path, style, style["save"]["figsize"][0])
    plt.close(fig)


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments for the benchmark comparison script."""
    parser = argparse.ArgumentParser(
        description="Compare calculate_chembl and extend_chembl benchmark overview tables.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--full-overview-table", type=pathlib.Path, required=True,
                         help="overview_table.csv from the calculate_chembl workflow")
    parser.add_argument("--extend-overview-table", type=pathlib.Path, required=True,
                         help="overview_table.csv from the extend_chembl workflow")
    parser.add_argument("--plot-config", type=pathlib.Path, required=True,
                         help="YAML with per-benchmark step_groups/excluded_steps/label and figure settings")
    parser.add_argument("--wallclock-plot", type=pathlib.Path, required=True,
                         help="Output path for the stacked wallclock comparison figure")
    parser.add_argument("--memory-plot", type=pathlib.Path, required=True,
                         help="Output path for the grouped peak-RSS comparison figure")
    parser.add_argument("--full-step-summary", type=pathlib.Path, required=True,
                         help="Output path for the annotated full_calculation row-level overview table")
    parser.add_argument("--extend-step-summary", type=pathlib.Path, required=True,
                         help="Output path for the annotated extension row-level overview table")
    parser.add_argument("--calc-step-aggregates", type=pathlib.Path, required=True,
                         help="Output path for the per-benchmark, per-calc_step aggregated table")
    parser.add_argument("--comparison-summary", type=pathlib.Path, required=True,
                         help="Output path for the headline wallclock/peak-RSS comparison table")
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    for path in (args.full_overview_table, args.extend_overview_table, args.plot_config):
        if not path.exists():
            print(f"Error: {path} does not exist", file=sys.stderr)
            sys.exit(1)

    with open(args.plot_config) as fh:
        plot_config = yaml.safe_load(fh)

    full_cfg = plot_config["full_calculation"]
    ext_cfg = plot_config["extension"]
    colouring_cfg = plot_config["colouring"]

    wallclock_style = load_plot_style(args.plot_config, "chembl_runtime_compare_wallclock")
    memory_style = load_plot_style(args.plot_config, "chembl_runtime_compare_max_rss")

    print(f"Loading full-calculation overview table from {args.full_overview_table}")
    full_df = pd.read_csv(args.full_overview_table)
    _validate_overview_table(full_df, args.full_overview_table)
    full_df["mapped_step"] = _prune_split_suffix(full_df["workflow_step"])

    print(f"Loading extension overview table from {args.extend_overview_table}")
    ext_df = pd.read_csv(args.extend_overview_table)
    _validate_overview_table(ext_df, args.extend_overview_table)
    ext_df["mapped_step"] = ext_df["workflow_step"]

    print("Mapping full-calculation workflow steps to calc_step groups")
    full_mapped = _map_calc_steps(
        full_df, "mapped_step", full_cfg["step_groups"], full_cfg.get("excluded_steps", [])
    )
    print("Mapping extension workflow steps to calc_step groups")
    ext_mapped = _map_calc_steps(
        ext_df, "mapped_step", ext_cfg["step_groups"], ext_cfg.get("excluded_steps", [])
    )

    full_agg = _aggregate_by_calc_step(full_mapped)
    ext_agg = _aggregate_by_calc_step(ext_mapped)

    _check_runtime_invariant(full_mapped, full_agg, "full_calculation")
    _check_runtime_invariant(ext_mapped, ext_agg, "extension")

    observed_steps = set(full_agg["calc_step"]) | set(ext_agg["calc_step"])
    _validate_colouring_config(observed_steps, colouring_cfg["calc_steps"])
    color_map = _build_step_color_map(colouring_cfg["calc_steps"], colouring_cfg["palette"])

    print(f"  [style] chembl_runtime_compare_wallclock -> {args.wallclock_plot}")
    _build_runtime_compare_plot(
        full_agg, ext_agg, full_cfg["label"], ext_cfg["label"], color_map,
        args.wallclock_plot, wallclock_style,
    )

    print(f"  [style] chembl_runtime_compare_max_rss -> {args.memory_plot}")
    _build_memory_grouped_plot(
        full_agg, ext_agg, full_cfg["label"], ext_cfg["label"], color_map,
        args.memory_plot, memory_style,
    )

    args.full_step_summary.parent.mkdir(parents=True, exist_ok=True)
    full_mapped.drop(columns=["mapped_step"]).to_csv(args.full_step_summary, index=False)
    print(f"Saved full-calculation step summary to {args.full_step_summary}")

    args.extend_step_summary.parent.mkdir(parents=True, exist_ok=True)
    ext_mapped.drop(columns=["mapped_step"]).to_csv(args.extend_step_summary, index=False)
    print(f"Saved extension step summary to {args.extend_step_summary}")

    calc_step_aggregates = pd.concat(
        [
            full_agg.assign(benchmark="full_calculation"),
            ext_agg.assign(benchmark="extension"),
        ],
        ignore_index=True,
    )[["benchmark", "calc_step", "s", "h", "max_rss_gb"]]
    args.calc_step_aggregates.parent.mkdir(parents=True, exist_ok=True)
    calc_step_aggregates.to_csv(args.calc_step_aggregates, index=False)
    print(f"Saved calc_step aggregates to {args.calc_step_aggregates}")

    comparison_summary = _build_comparison_summary(full_agg, ext_agg)
    args.comparison_summary.parent.mkdir(parents=True, exist_ok=True)
    comparison_summary.to_csv(args.comparison_summary, index=False)
    print(f"Saved comparison summary to {args.comparison_summary}")

    full_h = comparison_summary.loc[comparison_summary["metric"] == "wallclock_h", "full_calculation"].item()
    ext_h = comparison_summary.loc[comparison_summary["metric"] == "wallclock_h", "extension"].item()
    full_peak = comparison_summary.loc[comparison_summary["metric"] == "peak_rss_gb", "full_calculation"].item()
    ext_peak = comparison_summary.loc[comparison_summary["metric"] == "peak_rss_gb", "extension"].item()
    print(f"\nFull calculation:  {full_h:.2f} h wallclock, {full_peak:.2f} GB peak RSS")
    print(f"Extension:         {ext_h:.2f} h wallclock, {ext_peak:.2f} GB peak RSS")
    print(f"Speed-up (full/extension wallclock): {full_h / ext_h:.2f}x")
    print("\nAnalysis complete!")


if __name__ == "__main__":
    main()
