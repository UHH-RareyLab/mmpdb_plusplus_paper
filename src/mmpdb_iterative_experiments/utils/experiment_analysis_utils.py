#!/usr/bin/env python3
"""Utility functions for runtime experiment analysis."""

import sys
import pathlib
import re
from typing import Dict, List, Optional, Sequence, Tuple, Any
import yaml
import pandas as pd
import seaborn as sns
import numpy as np


# ============================================================================
# File Discovery Functions
# ============================================================================

def get_experiment_summary_pair(csv_file: pathlib.Path) -> Optional[Tuple[pathlib.Path, pathlib.Path]]:
    """Get experiment and summary file pair if valid.
    
    Args:
        csv_file: Path to a CSV file that might be an experiment file.
        
    Returns:
        Tuple of (experiment_file, summary_file) if valid, None otherwise.
    """
    if "_summary.csv" in csv_file.name:
        return None
    
    summary_file = csv_file.parent / csv_file.name.replace(".csv", "_summary.csv")
    
    if not summary_file.exists():
        return None
    
    return (csv_file, summary_file)


def is_summary_file(csv_file: pathlib.Path) -> bool:
    """Check if a given CSV file is a summary file based on its name."""
    return "_summary.csv" in csv_file.name


def find_experiment_files(results_folder: pathlib.Path) -> List[Tuple[pathlib.Path, pathlib.Path]]:
    """Find all experiment CSV files and their corresponding summary files.
    
    Args:
        results_folder: Path to the folder containing experiment results.
        
    Returns:
        List of tuples (experiment_file_path, summary_file_path) for valid pairs.
    """
    experiment_files = []
    
    for csv_file in results_folder.glob("*.csv"):
        if is_summary_file(csv_file):
            continue
        else:
            pair = get_experiment_summary_pair(csv_file)
            if pair is not None:
                experiment_files.append(pair)
            else:
                print(f"Warning: No summary file found for {csv_file.name}", file=sys.stderr)
    
    return experiment_files


# ============================================================================
# File Parsing Functions
# ============================================================================

def parse_summary_file(
    summary_path: pathlib.Path,
    required_columns: Optional[List[str]] = None
) -> Dict[str, Any]:
    """Parse a summary CSV file to extract dataset configuration information.
    
    Args:
        summary_path: Path to the summary CSV file
        required_columns: Optional list of column names that must be present
        
    Returns:
        Dictionary with dataset configuration information
        
    Raises:
        ValueError: If required columns are missing from the summary file
    """
    try:
        df = pd.read_csv(summary_path)
        
        if df.empty:
            print(f"Warning: Summary file {summary_path.name} is empty", file=sys.stderr)
            return {}
        
        # Validate required columns if specified
        if required_columns:
            missing_cols = [col for col in required_columns if col not in df.columns]
            if missing_cols:
                raise ValueError(
                    f"Summary file {summary_path.name} is missing required columns: {missing_cols}. "
                    f"Available columns: {df.columns.tolist()}"
                )
        
        summary_info = df.iloc[0].to_dict()
        
        return summary_info
    except ValueError:
        # Re-raise ValueError for missing columns
        raise
    except Exception as e:
        print(f"Error parsing summary file {summary_path.name}: {e}", file=sys.stderr)
        return {}


def parse_and_complement_experiment_file(experiment_path: pathlib.Path, summary_info: Dict[str, Any]) -> pd.DataFrame:
    """Parse an experiment CSV file and enrich it with summary information.
    
    Args:
        experiment_path: Path to the experiment CSV file
        summary_info: Dictionary with dataset configuration from summary file
        
    Returns:
        DataFrame with experiment data enriched with summary information
    """
    try:
        df = pd.read_csv(experiment_path)
        
        if df.empty:
            print(f"Warning: Experiment file {experiment_path.name} is empty", file=sys.stderr)
            return pd.DataFrame()
        
        for key, value in summary_info.items():
            df[key] = value
        
        df["Experiment File"] = experiment_path.name
        
        return df
    except Exception as e:
        print(f"Error parsing experiment file {experiment_path.name}: {e}", file=sys.stderr)
        return pd.DataFrame()


def process_single_experiment(
    exp_path: pathlib.Path,
    sum_path: pathlib.Path,
    required_metadata_columns: Optional[List[str]] = None
) -> Optional[pd.DataFrame]:
    """Process a single experiment and its summary file.
    
    Args:
        exp_path: Path to experiment CSV file
        sum_path: Path to summary CSV file
        required_metadata_columns: Optional list of required metadata columns
        
    Returns:
        DataFrame with enriched experiment data, or None if processing failed
    """
    summary_info = parse_summary_file(sum_path, required_metadata_columns)
    df = parse_and_complement_experiment_file(exp_path, summary_info)
    
    if not df.empty:
        print(f"Processed {exp_path.name}")
        return df
    return None


def combine_results(data_list: List[pd.DataFrame]) -> pd.DataFrame:
    """Combine multiple experiment DataFrames into one.
    
    Args:
        data_list: List of DataFrames to combine
        
    Returns:
        Combined DataFrame
    """
    if not data_list:
        return pd.DataFrame()
    return pd.concat(data_list, ignore_index=True)


def load_all_experiments(
    results_folder: pathlib.Path,
    required_metadata_columns: Optional[List[str]] = None
) -> pd.DataFrame:
    """Load all experiment files from a results folder.
    
    Args:
        results_folder: Path to folder containing experiment results
        required_metadata_columns: Optional list of required metadata columns to validate
        
    Returns:
        DataFrame containing all experiment data
    """
    experiment_files = find_experiment_files(results_folder)

    results = [
        process_single_experiment(e, s, required_metadata_columns) 
        for e, s in experiment_files
    ]

    valid_data = [df for df in results if df is not None]

    return combine_results(valid_data)


# ============================================================================
# Analysis Functions
# ============================================================================


def extract_calcstep_columns(
    df: pd.DataFrame,
    timing_column: str,
    memory_column: str,
    calc_step_index_small: str,
    calc_step_index_full: str,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extract timing and memory columns from the DataFrame.

    Args:
        df: DataFrame containing experiment data
        timing_column: Name of the column containing timing data
        memory_column: Name of the column containing memory data
    Returns:
        Tuple of (timing_series, memory_series)
    Raises:
        ValueError: If calculation steps for iterative and full indexing are not found or have mismatched counts
    """

    only_index_df = df.query(
        f"`Calculation step` == '{calc_step_index_small}' or `Calculation step` == '{calc_step_index_full}'"
    ).copy()

    iter_runtimes = only_index_df.query(
        f"`Calculation step` == '{calc_step_index_small}'"
    )[timing_column].astype(float).to_numpy()

    full_runtimes = only_index_df.query(
        f"`Calculation step` == '{calc_step_index_full}'"
    )[timing_column].astype(float).to_numpy()

    iter_memory = only_index_df.query(
        f"`Calculation step` == '{calc_step_index_small}'"
    )[memory_column].astype(float).to_numpy()

    full_memory = only_index_df.query(
        f"`Calculation step` == '{calc_step_index_full}'"
    )[memory_column].astype(float).to_numpy()

    if len(iter_runtimes) != len(full_runtimes):
        raise ValueError(
            f"Mismatch in calculation steps: {len(iter_runtimes)} iterative vs {len(full_runtimes)} full"
        )

    if len(iter_runtimes) == 0:
        raise ValueError(
            f"No indexing calculation steps found. Looking for '{calc_step_index_small}' and '{calc_step_index_full}'"
        )

    if len(iter_memory) != len(full_memory):
        raise ValueError(
            f"Mismatch in memory calculation steps: {len(iter_memory)} iterative vs {len(full_memory)} full"
        )

    if len(iter_memory) == 0:
        raise ValueError(
            f"No indexing memory calculation steps found. Looking for '{calc_step_index_small}' and '{calc_step_index_full}'"
        )

    return (iter_runtimes, full_runtimes, iter_memory, full_memory)


def extract_combined_fragmenttation_columns(
    df: pd.DataFrame,
    timing_column: str,
    memory_column: str,
    calc_step_fragment_small: str,
    calc_step_merge_fragments: str
) -> Tuple[np.ndarray, np.ndarray]:

    small_frag_df = df.query(
            f"`Calculation step` == '{calc_step_fragment_small}'"
        ).reset_index(drop=True)

    merge_frag_df = df.query(
            f"`Calculation step` == '{calc_step_merge_fragments}'"
        ).reset_index(drop=True)

    if len(small_frag_df) != len(merge_frag_df):
        raise ValueError(
            f"Mismatch in fragmentation steps: {len(small_frag_df)} fragment small vs {len(merge_frag_df)} merge"
        )

    small_merge_runtimes = (
        small_frag_df[timing_column].astype(float) + 
        merge_frag_df[timing_column].astype(float)
    ).to_numpy()

    small_merge_memory = np.maximum(
        small_frag_df[memory_column].astype(float).to_numpy(),
        merge_frag_df[memory_column].astype(float).to_numpy()
    )

    return small_merge_runtimes, small_merge_memory


def calculate_runtime_ratios(
    df_to_extend: pd.DataFrame,
    iter_runtimes: np.ndarray,
    full_runtimes: np.ndarray,
    iter_memory: np.ndarray,
    full_memory: np.ndarray,
    include_fragmentation: bool,
    small_merge_runtimes: Optional[np.ndarray] = None,
    small_merge_memory: Optional[np.ndarray] = None,
) -> pd.DataFrame:
    """Calculate runtime and memory ratios between full and iterative indexing methods.

    Uses the sum of runtime measurements for each method, but the max peak RSS
    across all steps for the memory ratio.

    Args:
        df_to_extend: DataFrame containing the rows corresponding to the full 
        indexing method, to which the ratio columns will be added
        iter_runtimes: Numpy array of runtimes for the iterative indexing method
        full_runtimes: Numpy array of runtimes for the full indexing method
        iter_memory: Numpy array of memory usage for the iterative indexing method
        full_memory: Numpy array of memory usage for the full indexing method
        include_fragmentation: If True, adds fragmentation time to both methods 
        before calculating the runtime ratio, and uses the max peak RSS across
        all iterative steps (fragment small, merge fragments, index small) for
        the memory ratio
        small_merge_runtimes: Optional numpy array of runtimes for the 
        fragmentation steps (fragment small + merge fragments) to add to 
        the iterative method if include_fragmentation is True
        small_merge_memory: Optional numpy array of peak RSS for the 
        fragmentation steps (max of fragment small and merge fragments) 
        to compare against the iterative indexing peak RSS if 
        include_fragmentation is True

    Returns:
        DataFrame with columns from the 'index full' rows plus:
            - 'iterative_ratio': Runtime ratio
            - 'memory_ratio': Memory ratio
    Raises:
        ValueError: If required calculation steps are missing or have mismatched 
        counts, or if fragmentation runtimes/memory are not provided when 
        include_fragmentation is True
    """

    if include_fragmentation and (
        small_merge_runtimes is None or small_merge_memory is None
    ):
        raise ValueError(
            "Fragmentation runtimes and memory must be provided if include_fragmentation is True"
        )

    ratio_df = df_to_extend.copy()
    if include_fragmentation:
        ratio_df["memory_ratio"] = full_memory / np.maximum(
            small_merge_memory, iter_memory
        )
        ratio_df["iterative_ratio"] = (small_merge_runtimes + full_runtimes) / (
            small_merge_runtimes + iter_runtimes
        )
    else:
        ratio_df["memory_ratio"] = full_memory / iter_memory
        ratio_df["iterative_ratio"] = full_runtimes / iter_runtimes

    return ratio_df


def calculate_runtime_and_memory_ratios(
    df: pd.DataFrame, 
    include_fragmentation: bool,
    calc_step_index_full: str,
    calc_step_index_small: str,
    calc_step_fragment_small: str,
    calc_step_merge_fragments: str,
    timing_column: str,
    memory_column: str
) -> pd.DataFrame:
    """Calculate runtime and memory ratios between full and iterative indexing methods.
    
    This function compares the runtime and memory of:
    - Full indexing method vs iterative indexing method
    - Optionally includes the fragmentation step (fragment small + merge fragments)
    
    Args:
        df: DataFrame containing experiment results with columns:
            - 'Calculation step': The calculation step name
            - timing_column: Runtime in seconds
            - memory_column: Peak RSS in GB
            - 'Dataset': Dataset name
            - Additional metadata columns
        include_fragmentation: If True, adds fragmentation time to both methods
            before calculating the ratio
        calc_step_index_full: Name of full indexing step
        calc_step_index_small: Name of iterative indexing step
        calc_step_fragment_small: Name of fragment small step
        calc_step_merge_fragments: Name of merge fragments step
        timing_column: Name of column containing timing data
        memory_column: Name of column containing memory data
    
    Returns:
        DataFrame with columns from the 'index full' rows plus:
            - 'iterative_ratio': Runtime ratio
            - 'memory_ratio': Memory ratio  
    Raises:
        ValueError: If required calculation steps are missing or have mismatched counts
    """

    iter_runtimes, full_runtimes, iter_memory, full_memory = extract_calcstep_columns(
        df,
        timing_column,
        memory_column,
        calc_step_index_small,
        calc_step_index_full
    )

    ratio_df = df.query(
        f"`Calculation step` == '{calc_step_index_full}'"
    ).copy()

    if include_fragmentation:
        small_merge_runtimes, small_merge_memory = extract_combined_fragmenttation_columns(
            df,
            timing_column,
            memory_column,
            calc_step_fragment_small,
            calc_step_merge_fragments
        )
        memory_and_runtime_df = calculate_runtime_ratios(
            ratio_df,
            iter_runtimes,
            full_runtimes,
            iter_memory,
            full_memory,
            include_fragmentation,
            small_merge_runtimes,
            small_merge_memory
        )
    else:
        memory_and_runtime_df = calculate_runtime_ratios(
            ratio_df,
            iter_runtimes,
            full_runtimes,
            iter_memory,
            full_memory,
            include_fragmentation
        )

    return memory_and_runtime_df


def _verify_calculation_steps_aligned(
    df: pd.DataFrame,
    calculation_steps: Sequence[str],
    key_columns: Sequence[str],
) -> None:
    """Verify that the per-step row subsets describe the same runs in the same order.

    The runtime extractors return plain numpy arrays, one per calculation step, which
    callers then combine element-wise. That is only correct if selecting a different
    calculation step yields the same experiments in the same order. Nothing enforces
    that; a single missing measurement would silently pair one dataset's runtime with
    another's. Compare the metadata of the subsets up front so a misalignment fails
    loudly instead of producing a plausible-looking wrong figure.

    Args:
        df: DataFrame containing all calculation steps of an experiment.
        calculation_steps: Names of the steps whose rows are combined element-wise.
        key_columns: Metadata columns that identify one run, e.g. dataset and
            molecules integrated.

    Raises:
        ValueError: If two steps differ in row count or in their key sequence.
    """
    key_columns = list(key_columns)
    reference_step = calculation_steps[0]
    reference_keys = df.query(f"`Calculation step` == '{reference_step}'")[
        key_columns
    ].reset_index(drop=True)

    for step in calculation_steps[1:]:
        step_keys = df.query(f"`Calculation step` == '{step}'")[
            key_columns
        ].reset_index(drop=True)

        if len(step_keys) != len(reference_keys):
            raise ValueError(
                f"Calculation steps are not aligned: '{reference_step}' has "
                f"{len(reference_keys)} rows but '{step}' has {len(step_keys)}. "
                f"Combining them element-wise would compare unrelated runs."
            )

        mismatches = reference_keys.ne(step_keys).any(axis=1)
        if mismatches.any():
            position = int(mismatches.idxmax())
            raise ValueError(
                f"Calculation steps are not aligned at row {position}: "
                f"'{reference_step}' has {reference_keys.iloc[position].to_dict()} "
                f"but '{step}' has {step_keys.iloc[position].to_dict()}. "
                f"Combining them element-wise would compare unrelated runs."
            )

    print(
        f"Row alignment verified: {len(reference_keys)} runs identical across "
        f"{len(calculation_steps)} calculation steps on {key_columns}"
    )


def build_absolute_runtime_long_df(
    df: pd.DataFrame,
    include_fragmentation: bool,
    calc_step_index_full: str,
    calc_step_index_small: str,
    calc_step_fragment_small: str,
    calc_step_merge_fragments: str,
    timing_column: str,
    dataset_column: str,
    mols_integrated_column: str,
    mode_column: str,
    runtime_column: str,
    full_mode_label: str,
    extension_mode_label: str,
) -> pd.DataFrame:
    """Reshape per-step runtimes into one row per run and calculation mode.

    Where the ratio functions divide the two modes into a single number, this keeps
    both absolute runtimes and stacks them, which is the long form that seaborn's
    categorical plots consume.

    Args:
        df: DataFrame containing experiment results with a 'Calculation step' column.
        include_fragmentation: If True, adds the fragmentation runtime (fragment
            small + merge fragments) to both modes, matching how the ratios treat it.
        calc_step_index_full: Name of the full indexing step.
        calc_step_index_small: Name of the extension mode indexing step.
        calc_step_fragment_small: Name of the fragment small step.
        calc_step_merge_fragments: Name of the merge fragments step.
        timing_column: Name of the column containing timing data.
        dataset_column: Name of the column containing the dataset name.
        mols_integrated_column: Name of the column containing molecules integrated.
        mode_column: Name of the mode column to create in the result.
        runtime_column: Name of the runtime column to create in the result.
        full_mode_label: Value written to mode_column for full calculation rows.
        extension_mode_label: Value written to mode_column for extension mode rows.

    Returns:
        DataFrame with columns [dataset_column, mols_integrated_column, mode_column,
        runtime_column], holding two rows per run.

    Raises:
        ValueError: If the required calculation steps are missing, have mismatched
            counts, or do not describe the same runs in the same order.
    """
    combined_steps = [calc_step_index_full, calc_step_index_small]
    if include_fragmentation:
        combined_steps += [calc_step_fragment_small, calc_step_merge_fragments]

    _verify_calculation_steps_aligned(
        df, combined_steps, [dataset_column, mols_integrated_column]
    )

    # The memory columns are irrelevant here; only wallclock runtimes are compared.
    iter_runtimes, full_runtimes, _, _ = extract_calcstep_columns(
        df,
        timing_column,
        timing_column,
        calc_step_index_small,
        calc_step_index_full,
    )

    if include_fragmentation:
        fragmentation_runtimes, _ = extract_combined_fragmenttation_columns(
            df,
            timing_column,
            timing_column,
            calc_step_fragment_small,
            calc_step_merge_fragments,
        )
    else:
        fragmentation_runtimes = np.zeros(len(full_runtimes))

    # The 'index full' rows carry the metadata of every run exactly once, and the
    # alignment check above guarantees they are ordered like the extracted arrays.
    absolute_df = df.query(f"`Calculation step` == '{calc_step_index_full}'")[
        [dataset_column, mols_integrated_column]
    ].copy()
    absolute_df[full_mode_label] = full_runtimes + fragmentation_runtimes
    absolute_df[extension_mode_label] = iter_runtimes + fragmentation_runtimes

    return absolute_df.melt(
        id_vars=[dataset_column, mols_integrated_column],
        value_vars=[full_mode_label, extension_mode_label],
        var_name=mode_column,
        value_name=runtime_column,
    )


def apply_experiment_filters(
    df: pd.DataFrame,
    true_filter_columns: List[str],
    false_filter_columns: List[str]
) -> pd.DataFrame:
    """Apply boolean column filters to an experiment DataFrame.

    This function always operates on a copy of the input DataFrame.

    Filtering behavior:
    - Columns in true_filter_columns keep rows where the value is truthy.
    - Columns in false_filter_columns keep rows where the value is falsy.
    - Filters are applied sequentially, true filters first, then false filters.
    - All referenced columns are validated to exist before any filtering is applied.

    Args:
        df: DataFrame to filter
        true_filter_columns: Column names for which truthy rows are kept.
        false_filter_columns: Column names for which falsy rows are kept.

    Returns:
        Filtered DataFrame (copy)
    """
    filtered_df = df.copy()

    # Validate all referenced columns exist before applying any filter.
    all_referenced = list(true_filter_columns) + list(false_filter_columns)
    missing_cols = [col for col in all_referenced if col not in filtered_df.columns]
    if missing_cols:
        raise ValueError(
            "Experiment data is missing required filter columns: "
            f"{missing_cols}. Available columns: {filtered_df.columns.tolist()}"
        )

    for column in true_filter_columns:
        # Be defensive: treat NaN as False and cast to bool.
        mask = filtered_df[column].fillna(False).astype(bool)
        filtered_df = filtered_df[mask]

    for column in false_filter_columns:
        # Be defensive: treat NaN as False and cast to bool.
        mask = filtered_df[column].fillna(False).astype(bool)
        filtered_df = filtered_df[~mask]

    return filtered_df


# ============================================================================
# Output Functions
# ============================================================================

def save_ratio_results(
    df: pd.DataFrame, 
    output_path: pathlib.Path,
    metadata_columns: List[str],
    ratio_columns: List[str]
) -> None:
    """Save ratio results to a CSV file with only metadata and ratio columns.
    
    Note: Metadata columns should be validated earlier in parse_summary_file.
    
    Args:
        df: DataFrame containing ratio results to save
        output_path: Path where the CSV file should be saved
        metadata_columns: List of metadata column names to include
        ratio_columns: List of ratio column names to include
    """
    # Select only metadata columns and ratio columns
    output_columns = metadata_columns + ratio_columns
    output_df = df[output_columns].copy()
    
    # Drop duplicates (should already be one row per experiment from calculate_runtime_ratios)
    output_df = output_df.drop_duplicates()
    
    # Save to CSV
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_df.to_csv(output_path, index=False)


def create_summary_statistics(
    df: pd.DataFrame,
    groupby_col_list: List[List[str]],
    output_path_template: pathlib.Path,
    col_to_analyze: str,
):
    """Create grouped summary statistics for a numeric column and write them to CSV.

    For each grouping in ``groupby_col_list``, this writes a CSV containing
    ``describe()`` statistics of ``col_to_analyze``, which is Min, Max, Percentiles, Mean and std dev.

    Args:
        df: Input DataFrame containing metadata columns and the column to analyze
        groupby_col_list: List of columns to groupby, e.g. [["Dataset"],
            ["Dataset", "Large Set Size"]].
        output_path_template: Output path prefix used to build per-group files
        col_to_analyze: Numeric column to summarize

    Raises:
        ValueError: If the column or group-by columns are missing or no grouping is given
    """
    if not groupby_col_list:
        raise ValueError("groupby_col_list must contain at least one grouping.")

    if col_to_analyze not in df.columns:
        raise ValueError(
            f"Missing required column '{col_to_analyze}'. "
            f"Available columns: {df.columns.tolist()}"
        )

    for groupby_cols in groupby_col_list:
        if not groupby_cols:
            raise ValueError("Each grouping in groupby_col_list must contain at least one column.")

        missing_group_cols = [col for col in groupby_cols if col not in df.columns]
        if missing_group_cols:
            raise ValueError(
                "Experiment data is missing required grouping columns: "
                f"{missing_group_cols}. Available columns: {df.columns.tolist()}"
            )

        groupby_stats = df.groupby(groupby_cols)[col_to_analyze].describe()

        grouping_label = "_".join(groupby_cols)
        grouping_label = re.sub(r"\s+", "_", grouping_label)
        grouping_label = re.sub(r"[^A-Za-z0-9_]+", "", grouping_label)

        column_label = re.sub(r"\s+", "_", col_to_analyze)
        column_label = re.sub(r"[^A-Za-z0-9_]+", "", column_label)

        output_path = pathlib.Path(f"{output_path_template}_{column_label}_{grouping_label}.csv")
        output_path.parent.mkdir(parents=True, exist_ok=True)
        groupby_stats.to_csv(output_path)


def save_concatenated_experiments(
    df: pd.DataFrame,
    output_path: pathlib.Path
) -> None:
    """Save concatenated raw experiment data to a CSV file.
    
    This saves all rows from the concatenated experiments dataframe,
    including all calculation steps and timing measurements.
    
    Args:
        df: DataFrame containing concatenated experiment data
        output_path: Path where the CSV file should be saved
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, index=False)


def build_output_suffix(
    include_fragmentation: bool = False,
    withprop: bool = False,
    fastextend: bool = False
) -> str:
    """Build a suffix for output filenames based on analysis parameters.
    
    Args:
        include_fragmentation: Whether fragmentation time is included
        withprop: Whether filtering for has_properties=True
        fastextend: Whether filtering for has_fastextend=True
        
    Returns:
        String suffix to append to output filenames
    """
    frag_suffix = "_with_frag" if include_fragmentation else "_no_frag"
    filter_suffix = ""
    if withprop:
        filter_suffix += "_withprop"
    if fastextend:
        filter_suffix += "_fastextend"
    
    return frag_suffix + filter_suffix


def extract_dataset_name_from_complexity_file(filepath: pathlib.Path) -> str:
    """Extract dataset name from complexity summary filename.
    
    Args:
        filepath: Path to complexity summary CSV file
                  (e.g., asap_complexity_summary.csv)
    
    Returns:
        Dataset name extracted from filename (e.g., 'asap')
    """
    return filepath.stem.replace("_complexity_summary", "")


def extract_complexity_metrics_from_dataframe(
    df: pd.DataFrame, 
    metric_names: List[str],
    filename: str = ""
) -> Dict[str, float]:
    """Extract specific complexity metrics from a DataFrame.
    
    Args:
        df: DataFrame with 'Metric' and 'Value' columns
        metric_names: List of metric names to extract
        filename: Optional filename for error messages
    
    Returns:
        Dictionary mapping metric names to their values
        
    Raises:
        ValueError: If any required metric is not found in the DataFrame
    """
    metrics = {}
    for metric_name in metric_names:
        metric_row = df[df["Metric"] == metric_name]
        if not metric_row.empty:
            metrics[metric_name] = float(metric_row["Value"].iloc[0])
        else:
            file_info = f" in {filename}" if filename else ""
            raise ValueError(f"Required metric '{metric_name}' not found{file_info}")
    return metrics


def load_colour_config(path: pathlib.Path) -> Dict[str, Any]:
    """Load dataset colour mapping from a YAML config file.

    Datasets listed in the YAML are sorted alphabetically and assigned colours
    sequentially from the specified palette, guaranteeing consistent colouring
    across all plots regardless of which datasets appear in a given run.

    Args:
        path: Path to a dataset presentation YAML file (for example,
              dataset_renaming_and_colouring.yaml).

    Returns:
        A dict mapping dataset name -> colour (as returned by seaborn's color_palette).
    """
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    colouring_cfg = cfg.get("colouring", {})
    palette_name = colouring_cfg.get("palette", "tab10")
    datasets = sorted(colouring_cfg.get("datasets", []))
    colours = sns.color_palette(palette_name, n_colors=len(datasets))
    return {name: colour for name, colour in zip(datasets, colours)}


def load_absolute_runtime_plot_config(
    path: pathlib.Path,
) -> Tuple[List[int], Dict[str, Tuple[float, float]], bool]:
    """Load the molecules-added levels, per-combination x-axis limits, and x scale.

    The YAML must define:
      - ``mols_added_values``: molecules-added levels, one stacked panel each.
      - ``x_limits``: mapping of "<fastextend>_<properties>" combination key to a
        ``[left, right]`` pair of x-axis bounds (runtime seconds). Keys mirror the
        analysis output filenames so each figure can be scaled independently.
    It may optionally define:
      - ``log_x``: whether to log-scale the shared x-axis (defaults to True).

    Args:
        path: Path to the absolute runtime plot config YAML.

    Returns:
        Tuple of (mols_added_values, x_limits_by_combination, log_x).

    Raises:
        ValueError: If a required section is missing, or an ``x_limits`` entry is
            not a ``[left, right]`` pair.
    """

    with open(path) as fh:
        cfg = yaml.safe_load(fh)

    mols_added_values = cfg.get("mols_added_values")
    if not mols_added_values:
        raise ValueError(f"{path} defines no 'mols_added_values' section.")

    x_limits_cfg = cfg.get("x_limits")
    if not x_limits_cfg:
        raise ValueError(f"{path} defines no 'x_limits' section.")

    x_limits_by_combination: Dict[str, Tuple[float, float]] = {}
    for combination, bounds in x_limits_cfg.items():
        if not isinstance(bounds, (list, tuple)) or len(bounds) != 2:
            raise ValueError(
                f"{path}: x_limits['{combination}'] must be a [left, right] pair, "
                f"got {bounds!r}."
            )

        x_limits_by_combination[combination] = (float(bounds[0]), float(bounds[1]))

    return (
        [int(value) for value in mols_added_values],
        x_limits_by_combination,
        bool(cfg.get("log_x", True)),
    )


def load_dataset_label_mapping(path: pathlib.Path) -> Dict[str, str]:
    """Load dataset label mapping from a YAML config file.

    The YAML should define `renaming.dataset_label_mapping` mapping internal
    dataset keys to display labels.
    """
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    renaming_cfg = cfg.get("renaming", {})
    return renaming_cfg.get("dataset_label_mapping", {})


def map_dataset_name(dataset_name: str, label_mapping: Dict[str, str]) -> str:
    """Map a dataset name to its configured label with fallback to original."""
    return label_mapping.get(dataset_name, dataset_name)


def load_calculation_step_presentation(path: pathlib.Path) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Load calculation-step display names and colours from a plot style YAML.

    The YAML must define a top-level ``calculation_steps`` section with
    ``display_names`` (raw step key -> display label) and ``colors`` (raw step
    key -> hex colour), covering the same set of raw step keys so every step
    that gets a label also gets a colour.

    Returns:
        Tuple of (display_names, color_map), both keyed by raw calc step.

    Raises:
        ValueError: If the section or either sub-mapping is missing, or the
            two mappings do not cover the same set of steps.
    """
    with open(path) as fh:
        cfg = yaml.safe_load(fh)

    steps_cfg = cfg.get("calculation_steps")
    if not steps_cfg:
        raise ValueError(f"{path} defines no 'calculation_steps' section.")

    display_names = steps_cfg.get("display_names")
    if not display_names:
        raise ValueError(f"{path}: 'calculation_steps' defines no 'display_names'.")

    colors = steps_cfg.get("colors")
    if not colors:
        raise ValueError(f"{path}: 'calculation_steps' defines no 'colors'.")

    mismatched = set(display_names) ^ set(colors)
    if mismatched:
        raise ValueError(
            f"{path}: 'calculation_steps.display_names' and 'calculation_steps.colors' "
            f"must cover the same steps; mismatched key(s): {sorted(mismatched)}"
        )

    return dict(display_names), dict(colors)


def load_dataset_complexity_mapping(complexity_results_folder: pathlib.Path) -> Dict[str, Dict[str, float]]:
    """Load dataset complexity metrics from complexity summary CSV files.
    
    This function reads complexity summary files from the specified folder and extracts
    three key metrics for each dataset:
    - Fragdb_Complexity_Ratio
    - Index_Complexity_Ratio
    - Fragdb_Pairs_Per_Molecule
    - Index_Pairs_Per_Molecule
    
    Args:
        complexity_results_folder: Path to folder containing complexity summary CSV files
                                   (e.g., experiments/dataset_complexity_analysis/results)
    
    Returns:
        Dictionary mapping dataset names to their complexity metrics.
        Example: {
            'asap': {
                'Fragdb_Complexity_Ratio': 0.024,
                'Index_Complexity_Ratio': 0.034,
                'Fragdb_Pairs_Per_Molecule': 14.2,
                'Index_Pairs_Per_Molecule': 16.5
            },
            ...
        }
    """
    complexity_mapping = {}
    
    # Define the metrics to extract
    required_metrics = [
        "Fragdb_Complexity_Ratio",
        "Index_Complexity_Ratio",
        "Fragdb_Pairs_Per_Molecule",
        "Index_Pairs_Per_Molecule"
    ]
    
    # Find all complexity summary files
    complexity_files = list(complexity_results_folder.glob("*_complexity_summary.csv"))
    
    for filepath in complexity_files:
        dataset_name = extract_dataset_name_from_complexity_file(filepath)
        
        try:
            # Read the CSV file
            df = pd.read_csv(filepath)
            
            # Extract the required metrics
            metrics = extract_complexity_metrics_from_dataframe(
                df, 
                required_metrics,
                filename=filepath.name
            )
            
            complexity_mapping[dataset_name] = metrics
            
        except Exception as e:
            print(f"Error reading complexity file {filepath.name}: {e}", sys.stderr)
            continue
    
    return complexity_mapping
