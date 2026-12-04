"""
Shared utility functions for benchmark analysis scripts.

This module provides common functionality for parsing and aggregating
benchmark files across different workflow analyses.
"""

import pandas as pd
import pathlib


def _validate_benchmark_files(benchmark_files: list[pathlib.Path]) -> None:
    """
    Validate that all benchmark files exist.
    
    Args:
        benchmark_files: List of paths to benchmark files
        
    Raises:
        ValueError: If any file does not exist
    """
    for path in benchmark_files:
        if not path.is_file():
            raise ValueError(f"{path} is not a valid file")


def parse_benchmark_from_path(benchmark_path: pathlib.Path) -> pd.DataFrame:
    """
    Parse a single benchmark file and extract resource metrics.
    
    Args:
        benchmark_path: Path to the benchmark file
        
    Returns:
        DataFrame with columns: s, max_rss, cpu_time, workflow_step
    """
    workflow_step = benchmark_path.stem.replace("benchmark_", "")
    
    reduced_resource_df = pd.read_csv(benchmark_path, sep="\t")[["s", "max_rss", "cpu_time"]]
    reduced_resource_df["workflow_step"] = workflow_step

    return reduced_resource_df


def aggregate_benchmarks(benchmark_files: list[pathlib.Path]) -> pd.DataFrame:
    """
    Aggregate all benchmark files.
    
    Args:
        benchmark_files: List of paths to benchmark files
        
    Returns:
        DataFrame with aggregated resources by workflow step
    """
    _validate_benchmark_files(benchmark_files)
    
    workflow_resource_dfs = [parse_benchmark_from_path(path) for path in benchmark_files]

    if not workflow_resource_dfs:
        raise ValueError("No valid benchmark files could be parsed")

    all_workflow_resource_df = pd.concat(workflow_resource_dfs)

    sums_grpby = all_workflow_resource_df.groupby("workflow_step").agg({
        "s": "sum", 
        "max_rss": "sum", 
        "cpu_time": "sum"
    })
    counts_grpby = all_workflow_resource_df.groupby("workflow_step")["s"].count()
    counts_grpby.name = "count"

    final_resource_df = sums_grpby.merge(counts_grpby, left_index=True, right_index=True).reset_index()
    
    return final_resource_df


def calculate_workflow_resources(
    final_resource_df: pd.DataFrame, 
    workflow_steps: list[str]
) -> pd.Series:
    """
    Calculate total resources for a specific workflow.
    
    Args:
        final_resource_df: Aggregated resource DataFrame
        workflow_steps: List of workflow step names to include in the sum
        
    Returns:
        Series with total resources for the workflow
    """
    total_resources = final_resource_df[
        final_resource_df["workflow_step"].isin(workflow_steps)
    ].drop(columns=["workflow_step", "count"]).sum()
    
    total_resources.rename(index={
        "s": "Wallclock time (s)", 
        "max_rss": "Max RSS", 
        "cpu_time": "CPU time (s)"
    }, inplace=True)
    
    return total_resources


def concatenate_raw_benchmarks(benchmark_files: list[pathlib.Path]) -> pd.DataFrame:
    """
    Concatenate all benchmark files into a single raw DataFrame.
    
    Args:
        benchmark_files: List of paths to benchmark files
        
    Returns:
        DataFrame with all raw benchmark data, including a workflow_step column
    """
    _validate_benchmark_files(benchmark_files)
    
    raw_dfs = []
    for path in benchmark_files:
        # Read the full benchmark file
        df = pd.read_csv(path, sep="\t")
        
        # Add workflow step identifier
        workflow_step = path.stem.replace("benchmark_", "")
        df["workflow_step"] = workflow_step
        df["benchmark_file"] = path.name
        
        raw_dfs.append(df)
    
    if not raw_dfs:
        raise ValueError("No valid benchmark files could be parsed")
    
    # Concatenate all dataframes
    all_raw_df = pd.concat(raw_dfs, ignore_index=True)
    
    return all_raw_df
