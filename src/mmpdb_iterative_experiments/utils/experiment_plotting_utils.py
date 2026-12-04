#!/usr/bin/env python3
"""Shared plotting utilities for runtime experiment analysis."""

import math
import pathlib
from typing import Any, Dict, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib import pyplot as plt
from matplotlib import ticker

from mmpdb_iterative_experiments.utils.plot_style import apply_style

# Figure widths are compared against the configured value at save time; a
# thousandth of an inch is far below anything that would be visible but well
# above float noise in the YAML-to-inches round trip.
WIDTH_TOLERANCE_IN = 1e-3


def plot_stacked(
    all_data: pd.DataFrame,
    dataset_name: str,
    steps_dict: Dict[str, list],
    color_map: Dict[str, str],
    time_col: str,
    dataset_col: str,
    x_col: str,
    step_col: str,
    step_names: Dict[str, str],
    output_path: pathlib.Path,
    style: Dict[str, Any],
    max_x_limit: Optional[float] = None,
    y_max: Optional[float] = None,
) -> None:
    """Create a stacked bar plot comparing full vs iterative cumulative usage.

    ``y_max`` fixes the upper y-axis limit (e.g. to share a common scale across
    datasets); when ``None`` the top is set to ``style["top_margin"]`` headroom
    above the tallest bar (mean total height, excluding error bars).
    """

    replicate_id_col = "Replicate_ID"

    apply_style(style)
    fig, ax = plt.subplots(figsize=style["save"]["figsize"], dpi=style["save"]["dpi"])

    # Filter for the relevant dataset
    df = all_data[all_data[dataset_col] == dataset_name].copy()

    # Apply x-limit filter if configured
    if max_x_limit is not None:
        df = df[df[x_col] <= max_x_limit]

    # Get unique X values
    x_vals = sorted(df[x_col].dropna().unique())

    bar_width = style["group_offset"]
    drawn_width = bar_width * style["bar_width_fraction"]
    x_indices = np.arange(len(x_vals))

    # Store data for plotting
    plot_data = {"full": {}, "iterative": {}}

    for category, steps in steps_dict.items():
        # Filter for the steps we care about
        cat_df = df[df[step_col].isin(steps)].copy()

        # Assign sequential replicate ids per step/x-value to align step totals.
        cat_df[replicate_id_col] = cat_df.groupby([x_col, step_col]).cumcount()

        # Calculate means for the stacked bars
        mean_steps = (
            cat_df.groupby([x_col, step_col])[time_col].mean().unstack(fill_value=0)
        )

        # Standard deviation of the per-replicate totals, for the error bars.
        totals = cat_df.groupby([x_col, replicate_id_col])[time_col].sum().reset_index()

        totals_grouped = totals.groupby(x_col)[time_col]
        total_std = totals_grouped.apply(lambda series: np.std(series))
        total_std = total_std.reindex(x_vals)

        plot_data[category] = {
            "means": mean_steps.reindex(x_vals, fill_value=0),
            "total_std": total_std,
        }

    errorbar_style = style["errorbar"]

    # Plot Full calculation
    bottom_full = np.zeros(len(x_vals))
    for step in steps_dict.get("full", []):
        if step in plot_data["full"]["means"].columns:
            values = plot_data["full"]["means"][step]
            color = color_map[step]
            display_label = step_names.get(step, step) if step_names else step

            ax.bar(
                x_indices - bar_width / 2,
                values,
                drawn_width,
                label=display_label,
                color=color,
                bottom=bottom_full,
                linewidth=0,
            )
            bottom_full += values

    eb = ax.errorbar(
        x_indices - bar_width / 2,
        bottom_full,
        yerr=plot_data["full"]["total_std"],
        fmt="none",
        ecolor=errorbar_style["ecolor"],
        zorder=errorbar_style["zorder"],
    )
    eb[-1][0].set_capstyle("round")

    # Plot Iterative calculation
    bottom_iter = np.zeros(len(x_vals))
    for step in steps_dict.get("iterative", []):
        if step in plot_data["iterative"]["means"].columns:
            values = plot_data["iterative"]["means"][step]
            color = color_map[step]
            display_label = step_names.get(step, step) if step_names else step

            ax.bar(
                x_indices + bar_width / 2,
                values,
                drawn_width,
                label=display_label,
                color=color,
                bottom=bottom_iter,
                linewidth=0,
            )
            bottom_iter += values

    eb = ax.errorbar(
        x_indices + bar_width / 2,
        bottom_iter,
        yerr=plot_data["iterative"]["total_std"],
        fmt="none",
        ecolor=errorbar_style["ecolor"],
        zorder=errorbar_style["zorder"],
    )
    eb[-1][0].set_capstyle("round")

    ax.set_xlabel(style["x_label"])
    ax.set_ylabel(style["y_label"])
    ax.set_xticks(x_indices)
    ax.set_xticklabels(x_vals)

    if y_max is not None:
        ax.set_ylim(top=y_max)
    else:
        # Headroom above the tallest bar (mean total height, excluding error bars).
        highest_bar = max(bottom_full.max(), bottom_iter.max())
        if highest_bar > 0:
            ax.set_ylim(top=highest_bar * (1.0 + style["top_margin"]))

    # Avoid duplicate labels in legend; respect nrows from config for grid layout.
    # ax.legend() only accepts ncol (not nrow), so derive columns from desired rows.
    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles))
    legend_nrows = style["legend"].get("nrows", 1)
    legend_ncols = math.ceil(len(by_label) / legend_nrows)
    ax.legend(
        by_label.values(),
        by_label.keys(),
        loc=style["legend"]["loc"],
        ncols=legend_ncols,
    )

    plt.tight_layout()
    save_figure(fig, output_path, style, style["save"]["figsize"][0])
    plt.close(fig)


def plot_grouped_step_bars(
    all_data: pd.DataFrame,
    dataset_name: str,
    steps: Sequence[str],
    dataset_col: str,
    metric_col: str,
    x_col: str,
    step_col: str,
    step_names: Dict[str, str],
    color_map: Dict[str, str],
    output_path: pathlib.Path,
    style: Dict[str, Any],
) -> None:
    """Plot selected calculation steps as grouped side-by-side seaborn bars."""
    df = all_data[
        (all_data[dataset_col] == dataset_name) & (all_data[step_col].isin(steps))
    ].copy()

    if df.empty:
        raise ValueError(f"No rows found for dataset '{dataset_name}' and steps {steps}.")

    df = df[[x_col, step_col, metric_col]].dropna()

    if df.empty:
        raise ValueError(f"No non-null values available in '{metric_col}' after filtering.")

    x_order = sorted(df[x_col].unique())

    display_map = {step: step_names.get(step, step) for step in steps}
    df["step_display"] = df[step_col].map(display_map)
    hue_order = [display_map[step] for step in steps]

    palette = {display_map[step]: color_map[step] for step in steps}

    apply_style(style)
    fig, ax = plt.subplots(figsize=style["save"]["figsize"], dpi=style["save"]["dpi"])

    barplot_style = style["barplot"]
    sns.barplot(
        data=df,
        x=x_col,
        y=metric_col,
        hue="step_display",
        order=x_order,
        hue_order=hue_order,
        palette=palette,
        gap=barplot_style["gap"],
        ax=ax,
        errorbar=barplot_style["errorbar"],
        err_kws={"zorder": barplot_style["err_kws"]["zorder"]},
        linewidth=barplot_style["linewidth"],
    )

    ax.set_xlabel(style["x_label"])
    ax.set_ylabel(style["y_label"])
    ax.legend(loc=style["legend"]["loc"])

    plt.tight_layout()
    save_figure(fig, output_path, style, style["save"]["figsize"][0])
    plt.close(fig)


def build_plot_path(
    template_path: pathlib.Path, dataset_name: str = "", additional_suffix: str = "", format: str = "png"
) -> pathlib.Path:
    """Build plot path with optional additional suffix and file format."""
    dataset_name_part = f"_{dataset_name}" if dataset_name else ""
    suffix = f"_{additional_suffix}" if additional_suffix else ""
    return pathlib.Path(f"{template_path}{dataset_name_part}{suffix}.{format}")


def save_figure(
    fig: plt.Figure,
    output_path: pathlib.Path,
    style: Dict[str, Any],
    configured_width_in: float,
) -> None:
    """Write ``fig`` to ``output_path``, asserting it is ``configured_width_in`` wide.

    Gates and ensures that figures are not resized silently by any effect.

    Raises:
        ValueError: if the figure canvas does not match ``configured_width_in``.
    """
    actual_width = float(fig.get_size_inches()[0])
    if abs(actual_width - configured_width_in) > WIDTH_TOLERANCE_IN:
        raise ValueError(
            f"{output_path.name}: figure canvas is {actual_width:.4f}in wide but its "
            f"style configures {configured_width_in:.4f}in. The figure was created at "
            "the wrong size; fix the figsize passed to plt.subplots()."
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=style["save"]["dpi"])


def place_bottom_legend_centered_in_reserved_band(
    fig: plt.Figure,
    handles: Sequence,
    labels: Sequence[str],
    legend_style: Dict[str, Any],
    fontsize: float,
) -> None:
    """Add a bottom-centered figure legend and reserve a fixed whitespace band.

    A vertical band of ``2 * buffer + row_height * max_rows`` (figure fraction) is
    reserved at the bottom of the figure via ``tight_layout`` so every plot in a
    series keeps identical axes dimensions regardless of how many legend entries it
    has. The legend is centered within that band, so plots with fewer rows still
    look balanced rather than pinned to one edge.

    The per-row height is measured from the actually rendered legend rather than
    taken from config, so the reserved band matches the legend's true footprint and
    the centering is exact for any row count. ``max_rows`` and ``buffer`` are read
    from ``legend_style`` (both in figure-fraction units).

    Must be called after all axes content (ticks, labels, limits) is finalized,
    since it runs ``tight_layout``. Assumes ``legend_style["loc"] == "upper
    center"`` so that the anchor point is the legend's top edge.
    """
    ncols = legend_style["ncols"]
    buffer = legend_style["buffer"]
    n_rows = max(1, math.ceil(len(labels) / ncols))
    max_rows = legend_style.get("max_rows", n_rows)

    legend = fig.legend(
        handles,
        labels,
        title=None,
        fontsize=fontsize,
        loc=legend_style["loc"],
        bbox_to_anchor=(0.5, 0.0),
        ncols=ncols,
        frameon=legend_style["frameon"],
        borderaxespad=0.0,
    )

    # Measure the legend's true rendered height as a figure fraction, then derive
    # per-row height so the reserved band matches what is actually drawn.
    fig.canvas.draw()
    legend_bbox = legend.get_window_extent().transformed(fig.transFigure.inverted())
    actual_legend_height = legend_bbox.height
    row_height = actual_legend_height / n_rows

    reserved_height = row_height * max_rows
    # loc="upper center" makes the anchor the legend's top edge. Placing the top at
    # buffer + (reserved + actual) / 2 centers the legend within the reserved band
    # [buffer, buffer + reserved_height] for any actual row count.
    anchor_y = buffer + (reserved_height + actual_legend_height) / 2
    bottom_margin = 2 * buffer + reserved_height

    legend.set_bbox_to_anchor((0.5, anchor_y), transform=fig.transFigure)
    fig.tight_layout(rect=(0, bottom_margin, 1, 1))


# ============================================================================
# Absolute runtime plotting functions
# ============================================================================


def _validate_category_order(
    values: pd.Series, column: str, order: Sequence[str], parameter_name: str
) -> None:
    """Reject a category order that does not cover the data.

    seaborn treats ``order`` and ``hue_order`` as a filter as well as a sort:
    categories present in the data but absent from the order are dropped from the
    plot without any warning. Ordering must never remove data, so make the caller
    fix the mismatch instead.
    """
    known = set(order)
    missing = [value for value in pd.unique(values.dropna()) if value not in known]

    if missing:
        raise ValueError(
            f"{parameter_name} does not cover every value of '{column}'; "
            f"{missing} would be dropped from the plot without warning. "
            f"Add them to {parameter_name} or filter them out of the data first."
        )


def _draw_strip_panel(
    ax: plt.Axes,
    df: pd.DataFrame,
    x_col: str,
    y_col: str,
    hue_col: str,
    resolved_y_order: Sequence[str],
    resolved_hue_order: Sequence[str],
    palette: Optional[Dict[str, str]],
    point_marker: str,
    jitter: float,
    point_size: float,
    point_alpha: float,
    point_edgecolor: str,
    point_edge_linewidth: float,
    x_vline: Optional[float],
    x_vline_color: str,
    vline_linestyle: str,
) -> None:
    """Draw one strip-plot panel onto an existing axis.

    Renders the jittered points, the optional feasibility ``x_vline`` marker, and
    pins the categorical y-range to ``resolved_y_order``. It deliberately does not
    touch the x-scale, x-limits, axis labels, or the legend so that the faceted
    caller can control those consistently across its axes.

    With ``point_marker="|"`` (the configured default), ``point_size``/
    ``point_edge_linewidth``/``point_edgecolor`` set line length, line thickness,
    and (via ``face``) the per-hue colour of short vertical lines; other markers
    use the usual semantics.

    ``resolved_y_order``/``resolved_hue_order`` are the already-defaulted category
    orders; the panel's ``df`` is validated against them so a mismatch fails loudly
    instead of silently dropping points.

    Raises:
        ValueError: If ``x_col`` has no non-null values, or if the resolved orders
            omit a category present in this panel's data.
    """
    x_values = df[x_col].dropna()
    if x_values.empty:
        raise ValueError(f"Column '{x_col}' contains no non-null values to plot.")

    _validate_category_order(df[y_col], y_col, resolved_y_order, "y_order")
    _validate_category_order(df[hue_col], hue_col, resolved_hue_order, "hue_order")

    sns.stripplot(
        data=df,
        x=x_col,
        y=y_col,
        hue=hue_col,
        order=resolved_y_order,
        hue_order=resolved_hue_order,
        palette=palette,
        marker=point_marker,
        jitter=jitter,
        size=point_size,
        alpha=point_alpha,
        edgecolor=point_edgecolor,
        linewidth=point_edge_linewidth,
        ax=ax,
    )

    if x_vline:
        ax.axvline(x=x_vline, linestyle=vline_linestyle, color=x_vline_color)

    # Pin the categorical y-range so every panel frames its rows identically.
    ax.set_ylim(len(resolved_y_order) - 0.5, -0.5)


def _draw_box_panel(
    ax: plt.Axes,
    df: pd.DataFrame,
    x_col: str,
    y_col: str,
    hue_col: str,
    resolved_y_order: Sequence[str],
    resolved_hue_order: Sequence[str],
    palette: Optional[Dict[str, str]],
    gap: float,
    linewidth: float,
    fliersize: float,
    x_vline: Optional[float],
    x_vline_color: str,
    vline_linestyle: str,
) -> None:
    """Draw one box-plot panel onto an existing axis.

    Renders grouped boxes (median/IQR/whiskers/outliers), the optional
    feasibility ``x_vline`` marker, and pins the categorical y-range to
    ``resolved_y_order``. It deliberately does not touch the x-scale, x-limits,
    axis labels, or the legend so that the faceted caller can control those
    consistently across its axes.

    ``resolved_y_order``/``resolved_hue_order`` are the already-defaulted category
    orders; the panel's ``df`` is validated against them so a mismatch fails loudly
    instead of silently dropping boxes.

    Raises:
        ValueError: If ``x_col`` has no non-null values, or if the resolved orders
            omit a category present in this panel's data.
    """
    x_values = df[x_col].dropna()
    if x_values.empty:
        raise ValueError(f"Column '{x_col}' contains no non-null values to plot.")

    _validate_category_order(df[y_col], y_col, resolved_y_order, "y_order")
    _validate_category_order(df[hue_col], hue_col, resolved_hue_order, "hue_order")

    sns.boxplot(
        data=df,
        x=x_col,
        y=y_col,
        hue=hue_col,
        order=resolved_y_order,
        hue_order=resolved_hue_order,
        palette=palette,
        orient="h",
        gap=gap,
        linewidth=linewidth,
        fliersize=fliersize,
        ax=ax,
    )

    if x_vline:
        ax.axvline(x=x_vline, linestyle=vline_linestyle, color=x_vline_color)

    # Pin the categorical y-range so every panel frames its rows identically.
    ax.set_ylim(len(resolved_y_order) - 0.5, -0.5)


def _resolve_order(values: pd.Series, explicit_order: Optional[Sequence[str]]) -> list:
    """Return the category order restricted to values present in the data.

    An explicit order sets the sort, but only for categories that actually occur, so
    a shared config listing datasets absent from a given run does not add empty rows.
    Without an explicit order, defaults to the sorted unique values.
    """
    present = set(values.dropna().unique())
    if explicit_order is not None:
        return [category for category in explicit_order if category in present]
    return sorted(present)


# Minor tick positions (2..9 within each decade) for a log x-axis, and the subset
# of significands that also get a text label. Ticking every 2..9 gives grid lines
# to read intermediate runtimes off, while labelling only 2/3/5 keeps the axis from
# overcrowding across several decades.
_LOG_MINOR_SUBS = (2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0)
_LOG_LABELLED_SIGNIFICANDS = {2, 3, 5}


def _style_log_x_axis(ax: plt.Axes, minor_grid_alpha: float) -> None:
    """Give a log x-axis decade major ticks plus labelled 2/3/5 minor ticks and grid.

    A default log axis only ticks at powers of ten, which is too coarse to read off
    or argue about precise runtimes. This adds minor ticks at every 2..9 within a
    decade (each with a grid line) and labels the 2/3/5 ones, so intermediate values
    stay legible without overcrowding the axis.
    """

    def label_2_3_5(value, _pos):
        significand = round(value / 10.0 ** np.floor(np.log10(value)))
        return f"{value:g}" if significand in _LOG_LABELLED_SIGNIFICANDS else ""

    ax.xaxis.set_major_locator(ticker.LogLocator(base=10.0))
    ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda v, _p: f"{v:g}"))
    ax.xaxis.set_minor_locator(ticker.LogLocator(base=10.0, subs=_LOG_MINOR_SUBS))
    ax.xaxis.set_minor_formatter(ticker.FuncFormatter(label_2_3_5))
    ax.tick_params(axis="x", which="minor", labelsize="x-small")
    ax.grid(True, which="major", axis="both")
    ax.grid(True, which="minor", axis="x", alpha=minor_grid_alpha)


def plot_plot_grid(
    panels: Sequence[Tuple[str, pd.DataFrame]],
    y_col: str,
    x_col: str,
    hue_col: str,
    output_path: pathlib.Path,
    style: Dict[str, Any],
    log_x: bool,
    x_limits: Optional[Tuple[float, float]],
    hue_order: Optional[Sequence[str]] = None,
    y_order: Optional[Sequence[str]] = None,
    palette: Optional[Dict[str, str]] = None,
) -> None:
    """Draw several plot panels (type specified by ``style["plot_type"]``) stacked in
    one figure with a shared x-axis.

    Each ``(label, df)`` pair in ``panels`` becomes one row, drawn top to bottom in
    the given order. All panels share the x-axis (only the bottom one carries the
    x tick labels and ``style["x_label"]``), a single shared y-label, and one legend
    at the bottom centre, so the figure stays compact and every panel is directly
    comparable. Figure height grows with the panel count (``save.panel_height_in``
    per panel plus a fixed ``save.legend_height_in`` band), so each panel keeps the
    same physical size regardless of how many are plotted.

    The category orders (``y_order``/``hue_order``) and ``x_limits`` are resolved
    once from all panels combined and applied to every panel, so panels stay aligned.
    Categories listed in ``y_order``/``hue_order`` but absent from the data are
    dropped rather than drawn as empty rows; when the orders are omitted they default
    to the sorted unique values present across all panels.

    Args:
        panels: Ordered ``(panel_label, panel_df)`` pairs, one per stacked panel.
            The label is drawn as a small left-aligned title above each panel.
        y_col: Column for the categorical y-axis (typically dataset names).
        x_col: Column for the numeric x-axis (e.g. runtime).
        hue_col: Column distinguishing the compared modes (e.g. "iter" vs "full").
        output_path: Path to save the figure.
        style: Visual style for the figure (geometry, fonts, panel/point/legend
            styling, and the feasibility vline position/colour).
        log_x: If True, sets the (shared) x-axis to a logarithmic scale.
        x_limits: If provided, pins the shared x-axis to these ``(left, right)``
            bounds. Must be positive when ``log_x`` is True.
        hue_order: Order of the hue categories. Must cover every value present.
        y_order: Order of the y categories. Must cover every value present; extra
            categories absent from the data are ignored rather than drawn empty.
        palette: Mapping of hue category to color. Defaults to the seaborn palette.

    Raises:
        ValueError: If ``panels`` is empty, if a resolved order omits a category
            present in a panel, or if ``x_col`` has no non-null values in a panel.
    """
    if not panels:
        raise ValueError("panels must contain at least one (label, dataframe) pair.")

    plot_type = style["plot_type"]
    if plot_type not in ["strip", "box"]:
        raise ValueError(f"Viable options for plot_type are 'strip' and 'box' only, got {plot_type}.")

    # Resolve shared orders once, from all panels combined, so no category is
    # dropped and every panel keeps identical rows/hues.
    combined = pd.concat([panel_df for _, panel_df in panels], ignore_index=True)
    resolved_y_order = _resolve_order(combined[y_col], y_order)
    resolved_hue_order = _resolve_order(combined[hue_col], hue_order)

    save = style["save"]
    feasibility_line = style["feasibility_line"]
    figure_height = save["panel_height_in"] * len(panels) + save["legend_height_in"]
    legend_bottom_margin = save["legend_height_in"] / figure_height

    apply_style(style)
    fig, axes = plt.subplots(
        nrows=len(panels),
        ncols=1,
        sharex=True,
        figsize=(save["plot_width_in"], figure_height),
        dpi=save["dpi"],
        squeeze=False,
    )
    axes = axes[:, 0]

    for ax, (panel_label, panel_df) in zip(axes, panels):
        if plot_type == "strip":
            strip = style["stripplot"]
            _draw_strip_panel(
                ax,
                panel_df,
                x_col=x_col,
                y_col=y_col,
                hue_col=hue_col,
                resolved_y_order=resolved_y_order,
                resolved_hue_order=resolved_hue_order,
                palette=palette,
                point_marker=strip["marker"],
                jitter=strip["jitter"],
                point_size=strip["size"],
                point_alpha=strip["alpha"],
                point_edgecolor=strip["edgecolor"],
                point_edge_linewidth=strip["linewidth"],
                x_vline=feasibility_line["x"],
                x_vline_color=feasibility_line["color"],
                vline_linestyle=feasibility_line["linestyle"],
            )
        elif plot_type == "box":
            box = style["boxplot"]
            _draw_box_panel(
                ax,
                panel_df,
                x_col=x_col,
                y_col=y_col,
                hue_col=hue_col,
                resolved_y_order=resolved_y_order,
                resolved_hue_order=resolved_hue_order,
                palette=palette,
                gap=box["gap"],
                linewidth=box["linewidth"],
                fliersize=box["fliersize"],
                x_vline=feasibility_line["x"],
                x_vline_color=feasibility_line["color"],
                vline_linestyle=feasibility_line["linestyle"],
            )
        ax.set_title(panel_label, loc="left", fontsize=style["panel_title_size"])
        # A single shared legend goes at the bottom; drop the per-panel one seaborn
        # adds. Grab handles/labels from the first panel before removing anything.
        panel_legend = ax.get_legend()
        if panel_legend is not None:
            panel_legend.remove()
        # Per-panel y-labels would repeat; use one shared label via supylabel.
        ax.set_ylabel("")

    # Set the scale/limits on every panel so the shared axis is fully pinned.
    for ax in axes:
        if log_x:
            ax.set_xscale("log")
            _style_log_x_axis(ax, style["minor_grid_alpha"])
        if x_limits is not None:
            ax.set_xlim(x_limits)

    # With sharex the upper panels still need their (major and minor) x tick labels
    # suppressed; only the bottom panel carries the shared numbers.
    for ax in axes[:-1]:
        ax.tick_params(axis="x", which="both", labelbottom=False)

    axes[-1].set_xlabel(style["x_label"])
    fig.supylabel(style["y_label"], fontsize=style["font"]["axes_label"])

    # One legend row: as many columns as hue categories.
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc=style["legend"]["loc"],
        ncol=len(resolved_hue_order),
        frameon=style["legend"]["frameon"],
    )

    # Reserve room at the bottom for the shared legend and tighten the gap between
    # panels; skip tight_layout so it can't fight the manual bottom margin.
    fig.subplots_adjust(bottom=legend_bottom_margin, hspace=style["panel_vspace"])

    # This grid states only its width; the height is derived from the panel count.
    save_figure(fig, output_path, style, save["plot_width_in"])
    plt.close(fig)
