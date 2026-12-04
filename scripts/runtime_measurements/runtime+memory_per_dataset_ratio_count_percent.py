import csv
import subprocess
import sys
import pandas as pd
from pathlib import Path
import random
import math
import os
import glob
import argparse
import tempfile
import re
from typing import List, Dict, Any, Tuple

from mmpdb_iterative_experiments.utils.mmpdb_options import load_mmpdb_options
from mmpdb_iterative_experiments.utils.gnu_time_utils import (
    REGEX_FOR_TIMING,
    REGEX_FOR_MEMORY,
    parse_elapsed_time,
    extract_timing_info,
)

# === Constants ===
HEADER_LINE = "ID\tProp\n"
RANDOM_SEED = 42
SMILES_FILE_EXTENSION = ".smi"

def benchmark_subprocess(command: List[str]) -> Dict[str, float]:
    """
    Executes a command with /usr/bin/time and returns timing and memory metrics.
    
    Args:
        command: List of command arguments to execute
    
    Returns:
        Dictionary with keys: user_time, system_time, elapsed_time (all in seconds), max_rss_gb (in GB)
    """
    # Wrap command with /usr/bin/time to get detailed metrics
    timed_command = ["/usr/bin/time", "-v"] + command
    
    try:
        completed_process = subprocess.run(
            timed_command, 
            shell=False, 
            check=True, 
            stderr=subprocess.PIPE,
            stdout=subprocess.PIPE
        )
    except subprocess.CalledProcessError as e:
        print(f"Error executing command: {e}", file=sys.stderr)
        print("Stdout:", e.stdout.decode('utf-8'),"\n", file=sys.stderr)
        print("Stderr:", e.stderr.decode('utf-8'),"\n", file=sys.stderr)
        raise e
    
    timing_info = extract_timing_info(completed_process.stderr.decode('utf-8'))
    return timing_info


def parse_args() -> argparse.Namespace:
    """Parses command-line arguments for the benchmark script."""
    parser = argparse.ArgumentParser(
        description="Input SMILES file to carry out the benchmark for."
    )
    parser.add_argument("input_file", type=str, help="Path to the input SMILES file.")
    parser.add_argument(
        "results_folder",
        type=str,
        help="Path to folder specifying where to save the results.",
    )
    parser.add_argument(
        "--tmp_folder",
        type=str,
        default=None, # Default to None to let TemporaryDirectory handle system default
        help="Where to save temporary files during execution. Defaults to system's temp location.",
    )
    # Group for defining the size of the set to be integrated (required)
    integrate_group = parser.add_mutually_exclusive_group(required=True)
    integrate_group.add_argument(
        "--mols_to_integrate_percentage",
        type=float,
        help="Percentage of total molecules that should be integrated in existing indexing results.",
    )
    integrate_group.add_argument(
        "--mols_to_integrate_count",
        type=int,
        help="Absolute number of molecules that should be integrated in existing indexing results.",
    )
    integrate_group.add_argument(
        "--ratio_of_mols_to_integrate",
        type=float,
        help="Ratio of molecules to integrate compared to the base dataset size (requires base dataset size to be specified).",
    )
    # Group for defining the size of the base dataset (now optional)
    dataset_group = parser.add_mutually_exclusive_group(required=False)
    dataset_group.description = (
        "Defines the size of the base dataset for integration. If not specified, "
        "it defaults to the full dataset size minus the number of molecules being integrated."
    )
    dataset_group.add_argument(
        "--dataset_size_percent",
        type=float,
        help="Percentage of the total dataset to be used as the base for integration.",
    )
    dataset_group.add_argument(
        "--dataset_size_count",
        type=int,
        help="Absolute number of molecules to be used as the base for integration.",
    )
    parser.add_argument(
        "--repeats",
        type=int,
        default=3,
        help="How often a measurement with random mols should be carried out.",
    )
    parser.add_argument(
        "--output_format",
        type=str,
        choices=["csv", "mmpdb"],
        default="csv",
        help="Output format option (csv or mmpdb). Default is csv.",
    )
    parser.add_argument(
        "--with_properties",
        action="store_true",
        help="Whether to include properties in the indexing step.",
    )
    parser.add_argument(
        "--fast_extend",
        action="store_true",
        help="Whether to use the fast extend option in mmpdb indexing.",
    )
    parser.add_argument(
        "--mmpdb_options_config",
        type=str,
        required=True,
        help="Path to mmpdb_options.yaml; contains the mmpdb fragment/index options per named MMP parameter set.",
    )
    parser.add_argument(
        "--mmp_parameters",
        type=str,
        required=True,
        help="Name of the MMP parameter set in --mmpdb_options_config to apply (e.g. mmpdb-default).",
    )
    parser.add_argument(
        "--mmpdb",
        type=str,
        default="mmpdb",
        help="Name of the binary used for the non-extend steps (fragment, index full, index large).",
    )
    parser.add_argument(
        "--mmpdb-extend",
        dest="mmpdb_extend",
        type=str,
        default="mmpdb_plusplus",
        help="Name of the binary used for the extension step (index small --extend).",
    )
    parser.add_argument(
        "--results_file",
        type=str,
        default=None,
        help="Custom path for the results CSV file. If not provided, will be auto-generated based on parameters.",
    )
    parser.add_argument(
        "--summary_file",
        type=str,
        default=None,
        help="Custom path for the summary CSV file. If not provided, will be auto-generated based on parameters.",
    )
    return parser.parse_args()

def read_smiles_and_properties(input_path: Path, with_properties: bool = False) -> Tuple[List[str], List[str]]:
    """Reads SMILES and properties from an input file.
    assumes the input file is tab-delimited with a header, where the first column
    is SMILES, the second column is ID, and (when with_properties is True) the
    third column contains properties.

    Args:
        input_path (Path): Path to the tabular input file containing SMILES and
        properties.
        with_properties (bool): If True, a third column is required and
        property lines are populated. If False, only 2 columns are required.

    Returns:
        Tuple[List[str], List[str]]: A tuple containing two lists: the first
        list contains SMILES + ID column, tab separated, and the second list
        contains corresponding ID + Property column tab separated (empty when
        with_properties is False).
    """
    min_cols = 3 if with_properties else 2
    smi_file_lines = []
    property_file_lines = []

    with open(input_path, "r", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        if header is None or len(header) < min_cols:
            raise ValueError(
                f"Input file '{input_path}' must have at least {min_cols} tab-delimited columns "
                f"in the header line, but got {len(header) if header is not None else 0}."
            )
        for row_num, row in enumerate(reader, start=2):
            if not any(field.strip() for field in row):  # skip blank lines
                continue
            if len(row) < min_cols:
                raise ValueError(
                    f"Input file '{input_path}' must have at least {min_cols} tab-delimited columns "
                    f"on every data row, but row {row_num} has {len(row)}: {row}"
                )
            smi_file_lines.append("\t".join(row[:2]))
            if with_properties:
                property_file_lines.append("\t".join(row[-2:]))

    return smi_file_lines, property_file_lines

def calculate_dataset_splits(args, dataset_size):
    """
    Calculates dataset split sizes and related specifiers based on arguments and dataset size.
    Returns a dictionary with all relevant split values and specifiers.
    """
    # --- Initialize variables for dataset sizes and types ---
    large_set_size = 0
    small_set_size = 0
    base_dataset_type = ""
    base_dataset_value = 0
    mols_to_integrate_type = ""
    mols_to_integrate_value = 0

    # --- Calculate split sizes based on user input ---
    # Case 1: Integration size is a ratio of the base dataset.
    if args.ratio_of_mols_to_integrate is not None:
        if args.dataset_size_percent is None and args.dataset_size_count is None:
            raise ValueError(
                "--ratio_of_mols_to_integrate requires an explicit base dataset size "
                "(--dataset_size_percent or --dataset_size_count) to be specified."
            )
        if args.dataset_size_percent is not None:
            large_set_size = dataset_size * args.dataset_size_percent / 100
            base_dataset_type = "percent"
            base_dataset_value = args.dataset_size_percent
        else:
            large_set_size = args.dataset_size_count
            base_dataset_type = "count"
            base_dataset_value = args.dataset_size_count
        small_set_size = large_set_size * args.ratio_of_mols_to_integrate / 100
        if small_set_size < 1:
            small_set_size = 1
        mols_to_integrate_type = "ratio"
        mols_to_integrate_value = args.ratio_of_mols_to_integrate
    else:
        # Case 2: Integration size is absolute or a percentage of the total dataset.
        if args.mols_to_integrate_percentage is not None:
            small_set_size = dataset_size * args.mols_to_integrate_percentage / 100
            mols_to_integrate_type = "percent"
            mols_to_integrate_value = args.mols_to_integrate_percentage
        elif args.mols_to_integrate_count is not None:
            small_set_size = args.mols_to_integrate_count
            mols_to_integrate_type = "count"
            mols_to_integrate_value = args.mols_to_integrate_count
        if args.dataset_size_percent is not None:
            large_set_size = dataset_size * args.dataset_size_percent / 100
            base_dataset_type = "percent"
            base_dataset_value = args.dataset_size_percent
        elif args.dataset_size_count is not None:
            large_set_size = args.dataset_size_count
            base_dataset_type = "count"
            base_dataset_value = args.dataset_size_count
        else:
            large_set_size = dataset_size - small_set_size
            base_dataset_type = "inferred_full"
            base_dataset_value = large_set_size

    # Round small_set_size and large_set_size to integers and ensure they are within valid bounds
    large_set_size = int(math.ceil(large_set_size))
    small_set_size = int(math.floor(small_set_size))
    
    # --- Validation check for total dataset size ---
    if (small_set_size + large_set_size) > dataset_size:
        raise ValueError(
            f"Error: The sum of molecules to integrate ({small_set_size}) and the base dataset "
            f"({large_set_size}) is {small_set_size + large_set_size}, which exceeds the total "
            f"dataset size of {dataset_size}. Please adjust the counts or percentages."
        )
    return {
        "small_set_size": small_set_size,
        "large_set_size": large_set_size,
        "base_dataset_type": base_dataset_type,
        "base_dataset_value": base_dataset_value,
        "mols_to_integrate_type": mols_to_integrate_type,
        "mols_to_integrate_value": mols_to_integrate_value,
    }

def build_config(args, tmp_dir_path, dataset_name, splits, mmpdb_options):
    """
    Builds the experiment configuration dictionary, including paths and mmpdb version.
    """
    fast_extend_specifier = "_fast_extend" if args.fast_extend else ""
    with_properties_specifier = "_with_properties" if args.with_properties else ""
    
    # Add dataset size and integration size/type to filenames for uniqueness (preferred naming scheme)
    base_dataset_part = f"_data-{splits['base_dataset_type']}{splits['base_dataset_value']}" if splits['base_dataset_type'] else ""
    mols_to_integrate_part = f"_mols-{splits['mols_to_integrate_type']}{splits['mols_to_integrate_value']}" if splits['mols_to_integrate_type'] else ""
    
    # Use custom file paths if provided, otherwise generate default filenames
    if args.results_file:
        results_file_path = Path(args.results_file)
    else:
        results_filename = (
            f"{dataset_name}{base_dataset_part}{mols_to_integrate_part}_{args.output_format}{fast_extend_specifier}{with_properties_specifier}.csv"
        )
        results_file_path = Path(args.results_folder) / results_filename
    
    if args.summary_file:
        summary_file_path = Path(args.summary_file)
    else:
        summary_filename = (
            f"{dataset_name}{base_dataset_part}{mols_to_integrate_part}_{args.output_format}{fast_extend_specifier}{with_properties_specifier}_summary.csv"
        )
        summary_file_path = Path(args.results_folder) / summary_filename

    # Find both mmpdb versions: the non-extend baseline binary and the extension binary.
    # Recording both is the reproducibility guarantee: the summary states which binary
    # produced which numbers.
    version_run_result = subprocess.run([args.mmpdb, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    mmpdb_version = version_run_result.stdout.split(",")[-1].strip()
    extend_version_run_result = subprocess.run([args.mmpdb_extend, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    mmpdb_extend_version = extend_version_run_result.stdout.split(",")[-1].strip()

    config = {
        "dataset_name": dataset_name,
        "output_format": args.output_format,
        "results_file_path": results_file_path,
        "summary_file_path": summary_file_path,
        "small_set_size": splits["small_set_size"],
        "large_set_size": splits["large_set_size"],
        "mols_to_integrate_type": splits["mols_to_integrate_type"],
        "mols_to_integrate_value": splits["mols_to_integrate_value"],
        "base_dataset_type": splits["base_dataset_type"],
        "base_dataset_value": splits["base_dataset_value"],
        "with_properties": args.with_properties,
        "fast_extend": args.fast_extend,
        "mmp_parameters": args.mmp_parameters,
        "fragment_options": mmpdb_options["fragment"],
        "index_options": mmpdb_options["index"],
        "mmpdb": args.mmpdb,
        "mmpdb_extend": args.mmpdb_extend,
        "mmpdb_version": mmpdb_version,
        "mmpdb_extend_version": mmpdb_extend_version,
        "paths": {
            "full": tmp_dir_path / (dataset_name + "_full"),
            "full_cached": tmp_dir_path / (dataset_name + "_full_cached"),
            "small": tmp_dir_path / (dataset_name + "_small"),
            "large": tmp_dir_path / (dataset_name + "_large"),
            "merge": tmp_dir_path / (dataset_name + "_merge"),
        }
    }
    return config

def setup_experiment(args: argparse.Namespace, tmp_dir_path: Path, mmpdb_options: Dict[str, List[str]]) -> Tuple[Dict[str, Any], List[str], List[str], Dict[str, Any]]:
    """
    Sets up paths, reads input data, and calculates dataset split sizes.

    Args:
        args: Parsed command-line arguments.
        tmp_dir_path: The path to the temporary directory for this run.
        mmpdb_options: Rendered mmpdb CLI arguments per step ("fragment", "index").

    Returns:
        A tuple containing:
        - A dictionary of configuration settings and paths.
        - A list of SMILES strings from the input file.
        - A list of property strings from the input file.
        - The dataset split info dictionary.
    """
    input_path = Path(args.input_file)
    dataset_name = input_path.stem

    smi_file_lines, property_file_lines = read_smiles_and_properties(input_path, with_properties=args.with_properties)
    dataset_split_info = calculate_dataset_splits(args, len(smi_file_lines))
    config = build_config(args, tmp_dir_path, dataset_name, dataset_split_info, mmpdb_options)
    return config, smi_file_lines, property_file_lines, dataset_split_info

# --- Reporting helper ---
def print_experiment_info(dataset_name, smi_file_lines, args, dataset_split_info, mmpdb_options, mmpdb_version, mmpdb_extend_version):
    print(f"Dataset name: {dataset_name}")
    print(f"Working with {len(smi_file_lines)} total SMILES entries")
    print(f"Molecules to integrate: {dataset_split_info['mols_to_integrate_value']} ({dataset_split_info['mols_to_integrate_type']})")
    if args.dataset_size_percent is not None:
        print(f"Selected percentage for base dataset: {args.dataset_size_percent}% ({dataset_split_info['large_set_size']} mols)")
    elif args.dataset_size_count is not None:
        print(f"Selected count for base dataset: {args.dataset_size_count}")
    else:
        print(f"Base dataset size not specified, using the remainder of the dataset ({dataset_split_info['large_set_size']} mols)")
    print(f"Total molecules in benchmark: {dataset_split_info['small_set_size'] + dataset_split_info['large_set_size']}")
    print(f"Output format: {args.output_format}")
    print(f"mmpdb binary (non-extend steps): {args.mmpdb} (version {mmpdb_version})")
    print(f"mmpdb binary (extend step):      {args.mmpdb_extend} (version {mmpdb_extend_version})")
    fragment_options = mmpdb_options["fragment"]
    index_options = mmpdb_options["index"]
    print(f"MMP parameters: {args.mmp_parameters} (from {args.mmpdb_options_config})")
    print(f"  mmpdb fragment options: {' '.join(fragment_options) if fragment_options else 'none'}")
    print(f"  mmpdb index options:    {' '.join(index_options) if index_options else 'none'}")


def prepare_data(
    smi_lines: List[str],
    property_lines: List[str],
    small_set_size: int,
    large_set_size: int,
    paths: Dict[str, Path]
):
    """Shuffles data and writes SMILES splits and ID files for one iteration."""
    random.shuffle(smi_lines)

    small_set_smi = smi_lines[:small_set_size]
    large_set_smi = smi_lines[small_set_size:(small_set_size + large_set_size)]
    full_set_smi = smi_lines[:(small_set_size + large_set_size)]

    with open(paths["full"].with_suffix(SMILES_FILE_EXTENSION), "w") as f:
        f.write("\n".join(full_set_smi))
    with open(paths["small"].with_suffix(SMILES_FILE_EXTENSION), "w") as f:
        f.write("\n".join(small_set_smi))
    with open(paths["large"].with_suffix(SMILES_FILE_EXTENSION), "w") as f:
        f.write("\n".join(large_set_smi))
    with open(paths["full"].with_suffix(".prop"), "w") as f:
        f.write(HEADER_LINE)
        f.write("\n".join(property_lines))

def run_fragmentation_tests(config: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Runs all fragmentation steps and returns a list of timing results."""
    paths = config["paths"]
    dataset_name = config["dataset_name"]
    fragment_options = config["fragment_options"]
    results = []

    steps = {
        "fragment full": [config["mmpdb"], "fragment", str(paths['full'].with_suffix(SMILES_FILE_EXTENSION)), "-o", str(paths['full'].with_suffix('.fragdb')), "-j", "4", "--delimiter", "tab", *fragment_options],
        "fragment small": [config["mmpdb"], "fragment", str(paths['small'].with_suffix(SMILES_FILE_EXTENSION)), "-o", str(paths['small'].with_suffix('.fragdb')), "-j", "4", "--delimiter", "tab", *fragment_options],
        "fragment large": [config["mmpdb"], "fragment", str(paths['large'].with_suffix(SMILES_FILE_EXTENSION)), "-o", str(paths['large'].with_suffix('.fragdb')), "-j", "4", "--delimiter", "tab", *fragment_options],
        # No fragment options here: mmpdb rejects combining them with --cache, and the
        # cached run takes its fragmentation parameters from the cached fragdb anyway.
        "fragment full cached": [config["mmpdb"], "fragment", str(paths['full'].with_suffix(SMILES_FILE_EXTENSION)), "-o", str(paths['full_cached'].with_suffix('.fragdb')), "--cache", str(paths['large'].with_suffix('.fragdb')), "-j", "4", "--delimiter", "tab"],
        "merge fragments": [config["mmpdb"], "fragdb_merge", str(paths['small'].with_suffix('.fragdb')), str(paths['large'].with_suffix('.fragdb')), "-o", str(paths['merge'].with_suffix('.fragdb'))]
    }

    for name, command in steps.items():
        print(f"  Running: {name}...")
        timing_info = benchmark_subprocess(command)
        results.append({
            "Dataset": dataset_name,
            "Calculation step": name,
            "Wallclock time (s)": timing_info['elapsed_time'],
            "User time (s)": timing_info['user_time'],
            "System time (s)": timing_info['system_time'],
            "Max RSS (GB)": timing_info['max_rss_gb'],
        })
        print(f"  Wallclock: {timing_info['elapsed_time']:.2f}s, User: {timing_info['user_time']:.2f}s, "
              f"System: {timing_info['system_time']:.2f}s, Max RSS: {timing_info['max_rss_gb']:.2f} GB")
    return results

def run_indexing_tests(config: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Runs all indexing steps and returns a list of timing results."""
    paths = config["paths"]
    dataset_name = config["dataset_name"]
    output_format = config["output_format"]
    with_properties = config["with_properties"]
    index_options = config["index_options"]
    results = []

    # Build command lists for each step
    index_full_cmd = [config["mmpdb"], "index", str(paths['full'].with_suffix('.fragdb')), "-o", str(paths['full'].with_suffix(f'.{output_format}'))]
    index_full_cmd.extend(index_options)
    if with_properties:
        index_full_cmd.extend(["--properties", str(paths['full'].with_suffix('.prop'))])
    index_full_cmd.append("--memory")

    index_large_cmd = [config["mmpdb"], "index", str(paths['large'].with_suffix('.fragdb')), "-o", str(paths['large'].with_suffix(f'.{output_format}'))]
    index_large_cmd.extend(index_options)
    if with_properties:
        index_large_cmd.extend(["--properties", str(paths['full'].with_suffix('.prop'))])
    index_large_cmd.append("--memory")

    index_small_cmd = [config["mmpdb_extend"], "index", str(paths['small'].with_suffix('.fragdb')), "--fragment-database", str(paths['large'].with_suffix('.fragdb')), "--mmpa-database", str(paths['large'].with_suffix(f'.{output_format}')), "--extend"]
    index_small_cmd.extend(index_options)
    if config["fast_extend"]:
        index_small_cmd.append("--fast-extend")
    if with_properties:
        index_small_cmd.extend(["--properties", str(paths['full'].with_suffix('.prop'))])
    index_small_cmd.append("--memory")

    steps = {
        "index full": index_full_cmd,
        "index large": index_large_cmd,
        "index small (with iterative method)": index_small_cmd,
    }

    for name, command in steps.items():
        print(f"  Running: {name}...")
        timing_info = benchmark_subprocess(command)
        results.append({
            "Dataset": dataset_name,
            "Calculation step": name,
            "Wallclock time (s)": timing_info['elapsed_time'],
            "User time (s)": timing_info['user_time'],
            "System time (s)": timing_info['system_time'],
            "Max RSS (GB)": timing_info['max_rss_gb'],
        })
        print(f"  Wallclock: {timing_info['elapsed_time']:.2f}s, User: {timing_info['user_time']:.2f}s, "
              f"System: {timing_info['system_time']:.2f}s, Max RSS: {timing_info['max_rss_gb']:.2f} GB")
    return results


def cleanup_iteration_files(directory_path: Path):
    """Removes all files in the specified directory."""
    files_to_delete = glob.glob(str(directory_path / "*"))
    for file_path in files_to_delete:
        try:
            os.remove(file_path)
        except OSError as e:
            print(f"Error removing file {file_path}: {e}")
    print(f"  Cleaned up {len(files_to_delete)} temporary files for this iteration.")

def save_benchmark_results(config, all_runtime_results, args):
    print("\n--- Benchmark Complete ---")
    summary_data = {
        "Dataset": [config["dataset_name"]],
        "MMPDB Version": [config["mmpdb_version"]],
        "MMPDB Extend Version": [config["mmpdb_extend_version"]],
        "Mols Integrated Type": [config["mols_to_integrate_type"]],
        "Mols Integrated Value": [config["mols_to_integrate_value"]],
        "Base Dataset Type": [config["base_dataset_type"]],
        "Base Dataset Value": [config["base_dataset_value"]],
        "Small Set Size": [config["small_set_size"]],
        "Large Set Size": [config["large_set_size"]],
        "Repeats": [args.repeats],
        "Output Format": [config["output_format"]],
        "With Properties": [config["with_properties"]],
        "Fast extend": [config["fast_extend"]],
        "MMP Parameters": [config["mmp_parameters"]],
        "MMPDB Fragment Options": [" ".join(config["fragment_options"])],
        "MMPDB Index Options": [" ".join(config["index_options"])],
    }
    summary_df = pd.DataFrame(summary_data)
    result_df = pd.DataFrame(all_runtime_results)
    Path(args.results_folder).mkdir(parents=True, exist_ok=True)
    results_file_path = config["results_file_path"]
    result_df.to_csv(results_file_path, index=False)
    summary_file_path = config["summary_file_path"]
    summary_df.to_csv(summary_file_path, index=False)
    print(f"Results saved to: {results_file_path}")
    print(f"Summary log saved to: {summary_file_path}")

def main():
    """Main function to run the mmpdb benchmark."""
    args = parse_args()
    random.seed(RANDOM_SEED)

    print("Loading mmpdb options configuration...")
    try:
        mmpdb_options = load_mmpdb_options(args.mmpdb_options_config, args.mmp_parameters)
    except ValueError as e:
        print(f"Error loading mmpdb options config: {e}", file=sys.stderr)
        sys.exit(1)
    all_runtime_results = []
    
    # Use a context manager for the temporary directory to ensure it's always cleaned up
    with tempfile.TemporaryDirectory(dir=args.tmp_folder) as tmp_dir_name:
        tmp_dir_path = Path(tmp_dir_name)
        
        # 1. Setup paths and load data once
        config, smi_file_lines, property_file_lines, dataset_split_info = setup_experiment(args, tmp_dir_path, mmpdb_options)
        print_experiment_info(config['dataset_name'], smi_file_lines, args, dataset_split_info, mmpdb_options, config['mmpdb_version'], config['mmpdb_extend_version'])

        # 2. Run benchmark for the specified number of repeats
        for i in range(args.repeats):
            print(f"\n--- Starting Iteration {i+1}/{args.repeats} ---")

            # a. Create random data splits for this iteration
            prepare_data(smi_file_lines, property_file_lines, config["small_set_size"], config["large_set_size"], config["paths"])

            # b. Run and time fragmentation steps
            all_runtime_results.extend(run_fragmentation_tests(config))

            # c. Run and time indexing steps
            all_runtime_results.extend(run_indexing_tests(config))

            # d. Clean up files from this iteration
            cleanup_iteration_files(tmp_dir_path)

    # 3. Collect and save results
    save_benchmark_results(config, all_runtime_results, args)

if __name__ == "__main__":
    main()
