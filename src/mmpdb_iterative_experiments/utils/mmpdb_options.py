#!/usr/bin/env python3
"""Load named sets of mmpdb fragment/index options from YAML.

Each set is one entry under ``mmp_parameter_sets:`` in an mmpdb-options YAML
file, with a ``fragment`` and an ``index`` mapping. Keys are mmpdb CLI flags
without the leading ``--``; values are rendered into CLI arguments, where
``true`` becomes a bare flag and ``false`` omits the flag.
"""

import os
from typing import Any, Mapping

import yaml

MMP_PARAMETER_SETS_SECTION = "mmp_parameter_sets"
OPTION_STEPS = ("fragment", "index")

# Flags the benchmark script sets itself on its mmpdb calls. Allowing them in the
# options file would silently duplicate or contradict the script's own arguments.
FLAGS_SET_BY_BENCHMARK_SCRIPT = frozenset(
    {
        "o",
        "output",
        "j",
        "num-jobs",
        "delimiter",
        "cache",
        "memory",
        "properties",
        "extend",
        "fast-extend",
        "fragment-database",
        "mmpa-database",
    }
)


# =============================================================================
# OPERATORS
# =============================================================================


def mmpdb_options_to_cli_args(options: Mapping[str, Any], context: str) -> list[str]:
    """Render a flag->value mapping into mmpdb CLI arguments.

    Args:
        options: mmpdb flags without leading ``--`` mapped to their value.
            ``true`` renders a bare flag, ``false`` omits it, and numbers or
            strings render as ``--flag value``.
        context: Location of the mapping, used in error messages.

    Returns:
        CLI arguments in mapping order, e.g. ``["--max-heavies-transf", "8"]``.

    Raises:
        ValueError: If a flag starts with ``-``, is one the benchmark script sets
            itself, or has a value that is not a bool, number or string.
    """
    cli_args: list[str] = []
    for flag, value in options.items():
        if not isinstance(flag, str) or flag.startswith("-"):
            raise ValueError(f"{context}: option {flag!r} must be an mmpdb flag name without leading '--'.")
        if flag in FLAGS_SET_BY_BENCHMARK_SCRIPT:
            raise ValueError(
                f"{context}: option '{flag}' is set by the benchmark script itself and must not be configured. "
                f"Reserved: {sorted(FLAGS_SET_BY_BENCHMARK_SCRIPT)}"
            )
        if isinstance(value, bool):
            if value:
                cli_args.append(f"--{flag}")
        elif isinstance(value, (int, float, str)):
            cli_args.extend([f"--{flag}", str(value)])
        else:
            raise ValueError(
                f"{context}: option '{flag}' must be a bool, number or string, got {type(value).__name__} {value!r}."
            )
    return cli_args


def select_mmp_parameter_set(
    cfg: Mapping[str, Any], parameter_set: str, source: str
) -> dict[str, list[str]]:
    """Select one parameter set from a parsed mmpdb-options YAML and render its CLI arguments.

    Args:
        cfg: Parsed YAML content.
        parameter_set: Name of the entry under ``mmp_parameter_sets``.
        source: Origin of ``cfg`` (e.g. the file path), used in error messages.

    Returns:
        ``{"fragment": [...], "index": [...]}`` with the rendered CLI arguments.

    Raises:
        ValueError: If the section or set is missing, or the set has keys other
            than ``fragment``/``index``, or an option is invalid.
    """
    parameter_sets = cfg.get(MMP_PARAMETER_SETS_SECTION) if isinstance(cfg, Mapping) else None
    if not parameter_sets:
        raise ValueError(f"{source} defines no '{MMP_PARAMETER_SETS_SECTION}' section.")
    if parameter_set not in parameter_sets:
        raise ValueError(
            f"{source}: no '{MMP_PARAMETER_SETS_SECTION}.{parameter_set}' section. Available: {sorted(parameter_sets)}"
        )

    set_cfg = parameter_sets[parameter_set]
    set_context = f"{source}: {MMP_PARAMETER_SETS_SECTION}.{parameter_set}"
    if not isinstance(set_cfg, Mapping) or set(set_cfg) != set(OPTION_STEPS):
        found = sorted(set_cfg) if isinstance(set_cfg, Mapping) else repr(set_cfg)
        raise ValueError(f"{set_context} must define exactly {list(OPTION_STEPS)} (use {{}} for none), got {found}.")

    cli_args_per_step: dict[str, list[str]] = {}
    for step in OPTION_STEPS:
        step_options = set_cfg[step]
        if not isinstance(step_options, Mapping):
            raise ValueError(f"{set_context}.{step} must be a mapping, got {step_options!r}.")
        cli_args_per_step[step] = mmpdb_options_to_cli_args(step_options, f"{set_context}.{step}")
    return cli_args_per_step


# =============================================================================
# INTEGRATORS
# =============================================================================


def load_mmpdb_options(config_path: os.PathLike | str, parameter_set: str) -> dict[str, list[str]]:
    """Return the rendered mmpdb CLI arguments of ``mmp_parameter_sets.<parameter_set>``.

    Returns:
        ``{"fragment": [...], "index": [...]}``.

    Raises:
        ValueError: If the file does not define the named set correctly.
    """
    with open(config_path) as fh:
        cfg = yaml.safe_load(fh)
    return select_mmp_parameter_set(cfg, parameter_set, str(config_path))
