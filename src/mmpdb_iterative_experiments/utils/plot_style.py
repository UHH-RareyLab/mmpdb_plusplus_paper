#!/usr/bin/env python3
"""Load per-figure plot style from YAML and apply it to matplotlib.

Each figure's style is one section under ``plots:`` in a plot-style YAML file.
It is loaded as a plain nested dict and used directly as the config object
throughout the plotting code, e.g. ``style["save"]["figsize"]`` or
``style["lineplot"]["linewidth"]``. Keys mirror the YAML, which in turn mirrors
the seaborn/matplotlib primitive each subsection configures.
"""

import pathlib
from typing import Any

import seaborn as sns
import yaml
from matplotlib import pyplot as plt


def load_plot_style(config_path: pathlib.Path, section_name: str) -> dict[str, Any]:
    """Return the ``plots.<section_name>`` block of a plot-style YAML as a nested dict.

    Raises:
        ValueError: if the file has no ``plots`` section or the named section is absent.
    """
    with open(config_path) as fh:
        cfg = yaml.safe_load(fh)

    plots = cfg.get("plots")
    if not plots:
        raise ValueError(f"{config_path} defines no 'plots' section.")
    if section_name not in plots:
        raise ValueError(
            f"{config_path}: no 'plots.{section_name}' section. Available: {sorted(plots)}"
        )
    return plots[section_name]


def apply_style(style: dict[str, Any]) -> None:
    """Set the seaborn base style and font sizes for the next figure drawn.

    Applies ``style["seaborn_style"]`` and the ``style["font"]`` point sizes to the
    global matplotlib rcParams; call it once at the top of each plotting function.
    """
    sns.set_style(style["seaborn_style"])
    font = style["font"]
    plt.rcParams.update(
        {
            "font.size": font["tick_label"],
            "axes.labelsize": font["axes_label"],
            "xtick.labelsize": font["tick_label"],
            "ytick.labelsize": font["tick_label"],
            "legend.fontsize": font["legend"],
        }
    )
