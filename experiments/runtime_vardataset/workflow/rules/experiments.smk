"""
Rules for runtime experiments
"""

import pathlib
import sys

# Add workflow directory to path to import helpers
sys.path.insert(0, str(pathlib.Path(workflow.basedir).parent))
import helpers

def has_sample_size(dataset_identifier, config):
    """Check if dataset has sample_size defined in config"""
    dataset_config = config.get("datasets", {}).get(dataset_identifier, {})
    return "sample_size" in dataset_config


def get_dataset_input_path(dataset_identifier, config):
    """Get the input path for a preprocessed dataset.
    
    Returns sampled dataset if sample_size is defined in config,
    otherwise returns preprocessed dataset.
    """
    if has_sample_size(dataset_identifier, config):
        return f"sampled_datasets/{dataset_identifier}.csv"
    else:
        return f"preprocessed_datasets/{dataset_identifier}.csv"

# Rule for fixed count experiments (1c_100c)
rule experiment_fixed_count:
    input:
        dataset=lambda wildcards: get_dataset_input_path(wildcards.dataset, config),
        script=workflow.source_path("../../../../scripts/runtime_measurements/runtime+memory_per_dataset_ratio_count_percent.py"),
        mmpdb_options_config=workflow.source_path("../../config/mmpdb_options.yaml")
    output:
        summary="fixed_count/{dataset}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}_summary.csv",
        results="fixed_count/{dataset}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}.csv"
    params:
        results_folder="fixed_count/",
        mmpdb_binary=config["mmpdb_binary"],
        mmpdb_extend_binary=config["mmpdb_extend_binary"],
        repeats=config["repeats"],
        tmp_folder=config["tmp_folder"],
        fast_extend_flag=lambda wildcards: "--fast_extend" if "withfastextend" in wildcards.fast_extend else "",
        with_properties_flag=lambda wildcards: "--with_properties" if "withproperties" in wildcards.with_properties else "",
        mmp_parameters=config["mmp_parameters"]
    log:
        stdout="logs/fixed_count/{dataset}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}.out",
        stderr="logs/fixed_count/{dataset}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}.err"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} {input.dataset} {params.results_folder} \
            --repeats {params.repeats} \
            --output_format {wildcards.output_format} \
            --mols_to_integrate_count {wildcards.mol_count} \
            --tmp_folder {params.tmp_folder} \
            --mmpdb {params.mmpdb_binary} \
            --mmpdb-extend {params.mmpdb_extend_binary} \
            --results_file {output.results} \
            --summary_file {output.summary} \
            --mmpdb_options_config {input.mmpdb_options_config} \
            --mmp_parameters {params.mmp_parameters} \
            {params.fast_extend_flag} \
            {params.with_properties_flag} \
            > {log.stdout} 2> {log.stderr}
        """


# Rule for adding fixed count of molecules to variable dataset sizes
rule experiment_varying_dataset_size:
    input:
        dataset=lambda wildcards: get_dataset_input_path(wildcards.dataset, config),
        script=workflow.source_path("../../../../scripts/runtime_measurements/runtime+memory_per_dataset_ratio_count_percent.py"),
        mmpdb_options_config=workflow.source_path("../../config/mmpdb_options.yaml")
    output:
        summary="varying_dataset_size/{dataset}_data-count{dataset_size}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}_summary.csv",
        results="varying_dataset_size/{dataset}_data-count{dataset_size}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}.csv"
    params:
        results_folder="varying_dataset_size/",
        mmpdb_binary=config["mmpdb_binary"],
        mmpdb_extend_binary=config["mmpdb_extend_binary"],
        repeats=config["repeats"],
        tmp_folder=config["tmp_folder"],
        fast_extend_flag=lambda wildcards: "--fast_extend" if "withfastextend" in wildcards.fast_extend else "",
        with_properties_flag=lambda wildcards: "--with_properties" if "withproperties" in wildcards.with_properties else "",
        mmp_parameters=config["mmp_parameters"]
    log:
        stdout="logs/varying_dataset_size/{dataset}_data-count{dataset_size}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}.out",
        stderr="logs/varying_dataset_size/{dataset}_data-count{dataset_size}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}.err"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} {input.dataset} {params.results_folder} \
            --repeats {params.repeats} \
            --output_format {wildcards.output_format} \
            --mols_to_integrate_count {wildcards.mol_count} \
            --dataset_size_count {wildcards.dataset_size} \
            --mmpdb {params.mmpdb_binary} \
            --mmpdb-extend {params.mmpdb_extend_binary} \
            --tmp_folder {params.tmp_folder} \
            --results_file {output.results} \
            --summary_file {output.summary} \
            --mmpdb_options_config {input.mmpdb_options_config} \
            --mmp_parameters {params.mmp_parameters} \
            {params.fast_extend_flag} \
            {params.with_properties_flag} \
            > {log.stdout} 2> {log.stderr}
        """


# Rule for adding absolute count of molecules to variable dataset percentage sizes
rule experiment_absolute_to_percent:
    input:
        dataset=lambda wildcards: get_dataset_input_path(wildcards.dataset, config),
        script=workflow.source_path("../../../../scripts/runtime_measurements/runtime+memory_per_dataset_ratio_count_percent.py"),
        mmpdb_options_config=workflow.source_path("../../config/mmpdb_options.yaml")
    output:
        summary="absolute_to_percent/{dataset}_data-percent{dataset_percent}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}_summary.csv",
        results="absolute_to_percent/{dataset}_data-percent{dataset_percent}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}.csv"
    params:
        results_folder="absolute_to_percent/",
        mmpdb_binary=config["mmpdb_binary"],
        mmpdb_extend_binary=config["mmpdb_extend_binary"],
        repeats=config["repeats"],
        tmp_folder=config["tmp_folder"],
        fast_extend_flag=lambda wildcards: "--fast_extend" if "withfastextend" in wildcards.fast_extend else "",
        with_properties_flag=lambda wildcards: "--with_properties" if "withproperties" in wildcards.with_properties else "",
        mmp_parameters=config["mmp_parameters"]
    log:
        stdout="logs/absolute_to_percent/{dataset}_data-percent{dataset_percent}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}.out",
        stderr="logs/absolute_to_percent/{dataset}_data-percent{dataset_percent}_mols-count{mol_count}_{output_format}_{fast_extend}_{with_properties}.err"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} {input.dataset} {params.results_folder} \
            --repeats {params.repeats} \
            --output_format {wildcards.output_format} \
            --mols_to_integrate_count {wildcards.mol_count} \
            --dataset_size_percent {wildcards.dataset_percent} \
            --mmpdb {params.mmpdb_binary} \
            --mmpdb-extend {params.mmpdb_extend_binary} \
            --tmp_folder {params.tmp_folder} \
            --results_file {output.results} \
            --summary_file {output.summary} \
            --mmpdb_options_config {input.mmpdb_options_config} \
            --mmp_parameters {params.mmp_parameters} \
            {params.fast_extend_flag} \
            {params.with_properties_flag} \
            > {log.stdout} 2> {log.stderr}
        """


# Rule for adding percentage of molecules to variable dataset percentage sizes
rule experiment_ratio_percent_to_percent:
    input:
        dataset=lambda wildcards: get_dataset_input_path(wildcards.dataset, config),
        script=workflow.source_path("../../../../scripts/runtime_measurements/runtime+memory_per_dataset_ratio_count_percent.py"),
        mmpdb_options_config=workflow.source_path("../../config/mmpdb_options.yaml")
    output:
        summary="ratio_percent_to_percent/{dataset}_data-percent{dataset_percent}_mols-ratio{mol_ratio}_{output_format}_{fast_extend}_{with_properties}_summary.csv",
        results="ratio_percent_to_percent/{dataset}_data-percent{dataset_percent}_mols-ratio{mol_ratio}_{output_format}_{fast_extend}_{with_properties}.csv"
    params:
        results_folder="ratio_percent_to_percent/",
        mmpdb_binary=config["mmpdb_binary"],
        mmpdb_extend_binary=config["mmpdb_extend_binary"],
        repeats=config["repeats"],
        tmp_folder=config["tmp_folder"],
        mol_ratio_value=lambda wildcards: wildcards.mol_ratio.replace('_', '.'),
        fast_extend_flag=lambda wildcards: "--fast_extend" if "withfastextend" in wildcards.fast_extend else "",
        with_properties_flag=lambda wildcards: "--with_properties" if "withproperties" in wildcards.with_properties else "",
        mmp_parameters=config["mmp_parameters"]
    log:
        stdout="logs/ratio_percent_to_percent/{dataset}_data-percent{dataset_percent}_mols-ratio{mol_ratio}_{output_format}_{fast_extend}_{with_properties}.out",
        stderr="logs/ratio_percent_to_percent/{dataset}_data-percent{dataset_percent}_mols-ratio{mol_ratio}_{output_format}_{fast_extend}_{with_properties}.err"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} {input.dataset} {params.results_folder} \
            --repeats {params.repeats} \
            --output_format {wildcards.output_format} \
            --ratio_of_mols_to_integrate {params.mol_ratio_value} \
            --dataset_size_percent {wildcards.dataset_percent} \
            --mmpdb {params.mmpdb_binary} \
            --mmpdb-extend {params.mmpdb_extend_binary} \
            --tmp_folder {params.tmp_folder} \
            --results_file {output.results} \
            --summary_file {output.summary} \
            --mmpdb_options_config {input.mmpdb_options_config} \
            --mmp_parameters {params.mmp_parameters} \
            {params.fast_extend_flag} \
            {params.with_properties_flag} \
            > {log.stdout} 2> {log.stderr}
        """
