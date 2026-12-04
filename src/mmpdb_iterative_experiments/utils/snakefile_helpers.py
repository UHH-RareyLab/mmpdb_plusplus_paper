"""Shared helpers for Snakemake workflows.

Provides pure functions that Snakemake Snakefiles and workflow helpers can
import to derive reproducible result paths from conda-environment metadata.
"""

import os
import re
from pathlib import Path


def parse_mmpdb_commits(env_yaml_path: os.PathLike | str, expected_num_commits: int) -> list[str]:
    """Extract the mmpdb_iterative git commits pinned in a conda env file and check their count.

    A conda env may pin the mmpdb_iterative repository at more than one commit —
    e.g. an upstream `mmpdb` baseline plus a `mmpdb_plusplus` extension build.

    Parses PEP 508 VCS URLs of the form ``git+file://<path>@<commit>``, which pip
    uses to install a package from a local Git repository pinned to a commit.

    Args:
        env_yaml_path: Path to the conda environment YAML file.
        expected_num_commits: The exact number of mmpdb_iterative pins the
            workflow's env is expected to carry.

    Returns:
        The first 8 hex characters of each pinned commit, in file order.

    Raises:
        ValueError: If the env does not pin exactly ``expected_num_commits``
            mmpdb_iterative commits.
    """
    text = Path(env_yaml_path).read_text()
    commits = [commit[:8] for commit in re.findall(r'mmpdb_plusplus@([0-9a-f]{40})', text)]
    if len(commits) != expected_num_commits:
        raise ValueError(
            f"{env_yaml_path} pins {len(commits)} mmpdb_iterative commit(s) {commits}, "
            f"but this workflow expects exactly {expected_num_commits}. "
            "Update the env file's mmpdb_iterative pin(s) or the workflow's expected count."
        )
    return commits

