"""
Helper functions to generate output file paths
"""

def get_fixed_count_output(dataset, mol_count, fast_extend, with_properties, config):
    """Generate output path for fixed count experiments"""
    fast_extend_str = "fastextend" if fast_extend else "nofastextend"
    with_prop_str = "withprop" if with_properties else "notwithprop"
    return f"fixed_count/{dataset}_mols-count{mol_count}_{config['output_format']}_{fast_extend_str}_{with_prop_str}_summary.csv"


def get_all_varying_dataset_size_files(wildcards, config, summary=False):
    """Get all experiment files for all datasets in varying_dataset_size experiment.
    
    Args:
        wildcards: Snakemake wildcards containing fast_extend and with_properties
        config: Snakemake config dictionary
        summary: If True, returns summary files; if False, returns result files
    
    Returns:
        List of all file paths for all datasets matching the wildcards
    """
    from snakemake.io import expand
    
    exp_config = config["experiment_varying_dataset_size"]
    
    # Determine suffix based on file type
    suffix = "_summary.csv" if summary else ".csv"
    
    all_files = []
    # Iterate through all datasets and their sizes
    for dataset_info in exp_config["datasets"]:
        dataset = dataset_info["dataset"]
        dataset_sizes = dataset_info["dataset_sizes"]

        # Only include datasets that run with this fast_extend/with_properties combination
        fe_value = "withfastextend" in wildcards.fast_extend
        wp_value = "withproperties" in wildcards.with_properties
        if fe_value not in dataset_info["fast_extend"] or wp_value not in dataset_info["with_properties"]:
            continue

        files = expand(
            "varying_dataset_size/{dataset}_data-count{dataset_size}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}" + suffix,
            dataset=[dataset],
            dataset_size=dataset_sizes,
            mol_count=exp_config["mol_count_to_integrate"],
            output_format=config["output_format"],
            fast_extend=[wildcards.fast_extend],
            with_properties=[wildcards.with_properties]
        )
        all_files.extend(files)
    
    return all_files


def get_all_absolute_to_percent_files(wildcards, config, summary=False):
    """Get all experiment files for all datasets in absolute_to_percent experiment.
    
    Args:
        wildcards: Snakemake wildcards containing fast_extend and with_properties
        config: Snakemake config dictionary
        summary: If True, returns summary files; if False, returns result files
    
    Returns:
        List of all file paths for all datasets matching the wildcards
    """
    from snakemake.io import expand
    
    exp_config = config["experiment_absolute_to_percent"]
    
    # Determine suffix based on file type
    suffix = "_summary.csv" if summary else ".csv"
    
    all_files = []
    # Iterate through all datasets and their mol_counts
    for dataset_info in exp_config["datasets"]:
        dataset = dataset_info["dataset"]
        mol_counts = dataset_info["mol_counts"]

        # Only include datasets that run with this fast_extend/with_properties combination
        fe_value = "withfastextend" in wildcards.fast_extend
        wp_value = "withproperties" in wildcards.with_properties
        if fe_value not in dataset_info["fast_extend"] or wp_value not in dataset_info["with_properties"]:
            continue

        files = expand(
            "absolute_to_percent/{dataset}_data-percent{dataset_percent}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}" + suffix,
            dataset=[dataset],
            dataset_percent=exp_config["dataset_percent"],
            mol_count=mol_counts,
            output_format=config["output_format"],
            fast_extend=[wildcards.fast_extend],
            with_properties=[wildcards.with_properties]
        )
        all_files.extend(files)
    
    return all_files


def get_all_ratio_percent_to_percent_files(wildcards, config, summary=False):
    """Get all experiment files for all datasets in ratio_percent_to_percent experiment.
    
    Args:
        wildcards: Snakemake wildcards containing fast_extend and with_properties
        config: Snakemake config dictionary
        summary: If True, returns summary files; if False, returns result files
    
    Returns:
        List of all file paths for all datasets matching the wildcards
    """
    from snakemake.io import expand
    
    exp_config = config["experiment_ratio_percent_to_percent"]
    
    # Determine suffix based on file type
    suffix = "_summary.csv" if summary else ".csv"
    
    all_files = []
    mol_ratios = exp_config["mol_ratios"]
    # Format ratios to replace . with _ for filenames
    ratio_strs = [str(ratio).replace('.', '_') for ratio in mol_ratios]
    # Iterate through all datasets and their mol_ratios
    for dataset_info in exp_config["datasets"]:
        dataset = dataset_info["dataset"]

        # Only include datasets that run with this fast_extend/with_properties combination
        fe_value = "withfastextend" in wildcards.fast_extend
        wp_value = "withproperties" in wildcards.with_properties
        if fe_value not in dataset_info["fast_extend"] or wp_value not in dataset_info["with_properties"]:
            continue

        files = expand(
            "ratio_percent_to_percent/{dataset}_data-percent{dataset_percent}_mols-ratio{mol_ratio}_{output_format}_{fast_extend}_{with_properties}" + suffix,
            dataset=[dataset],
            dataset_percent=exp_config["dataset_percent"],
            mol_ratio=ratio_strs,
            output_format=config["output_format"],
            fast_extend=[wildcards.fast_extend],
            with_properties=[wildcards.with_properties]
        )
        all_files.extend(files)
    
    return all_files


def get_complexity_files_for_experiment(config, experiment_name):
    """Get complexity result files for all datasets in an experiment.
    
    Args:
        config: Snakemake config dictionary
        experiment_name: Name of the experiment config key
    
    Returns:
        List of complexity result file paths
    """
    from snakemake.io import expand
    
    exp_config = config[experiment_name]
    
    # Extract unique dataset names
    if isinstance(exp_config["datasets"], list) and all(isinstance(d, dict) for d in exp_config["datasets"]):
        datasets = [d["dataset"] for d in exp_config["datasets"]]
    elif isinstance(exp_config["datasets"], list) and all(isinstance(d, str) for d in exp_config["datasets"]):
        datasets = exp_config["datasets"]
    else:
        raise ValueError("Invalid dataset configuration format in config file.")
    
    # Build paths to complexity files
    complexity_files = expand(
        config["complexity_results_path"] + "/{dataset}_complexity_summary.csv",
        dataset=datasets
    )
    
    return complexity_files


def get_absolute_to_percent_analysis_plot_files(wildcards, config, plot_kind):
    """Get per-dataset analysis plot outputs for absolute_to_percent.

    Args:
        wildcards: Snakemake wildcards containing fast_extend and with_properties.
        config: Snakemake config dictionary.
        plot_kind: One of "runtime" or "memory".

    Returns:
        List of expected per-dataset plot paths.
    """
    if plot_kind not in {"runtime", "memory"}:
        raise ValueError(f"Invalid plot_kind '{plot_kind}'. Expected 'runtime' or 'memory'.")

    exp_config = config["experiment_absolute_to_percent"]

    fe_value = "withfastextend" in wildcards.fast_extend
    wp_value = "withproperties" in wildcards.with_properties

    output_paths = []
    for dataset_info in exp_config["datasets"]:
        if fe_value not in dataset_info["fast_extend"] or wp_value not in dataset_info["with_properties"]:
            continue

        dataset_suffix = dataset_info["dataset"]
        output_paths.append(
            f"analysis/absolute_to_percent_{wildcards.fast_extend}_{wildcards.with_properties}_{plot_kind}_plot_{dataset_suffix}.png"
        )

    return output_paths
