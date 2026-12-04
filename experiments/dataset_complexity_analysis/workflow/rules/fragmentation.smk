"""
Fragmentation rule for MMPA database complexity analysis workflow
"""


def has_sample_size(wildcards):
    """Check if dataset has sample_size defined in config"""
    dataset_config = config.get("datasets", {}).get(wildcards.dataset, {})
    return "sample_size" in dataset_config


rule fragment:
    """
    Create fragment database from preprocessed SMILES file.
    
    This step fragments molecules and identifies constant/variable parts
    based on the configured parameters.
    
    Uses sampled dataset if sample_size is defined, otherwise uses preprocessed dataset.
    """
    input:
        smiles=branch(
            has_sample_size,
            then="sampled_datasets/{dataset}.csv",
            otherwise="preprocessed_datasets/{dataset}.csv"
        )
    output:
        fragdb="fragdbs/{dataset}.fragdb"
    params:
        num_jobs=config["fragmentation"].get("num_jobs", 4),
        delimiter=config.get("delimiter", "tab")
    log:
        stdout="logs/{dataset}_fragment.out.log",
        stderr="logs/{dataset}_fragment.err.log"
    benchmark:
        "benchmarks/{dataset}_fragment.txt"
    conda:
        config.get("conda_env", "../envs/environment.yaml")
    shell:
        """
        mmpdb fragment \
            {input.smiles} \
            -o {output.fragdb} \
            -j {params.num_jobs} \
            --delimiter {params.delimiter} \
            --has-header \
            > {log.stdout} 2> {log.stderr}
        """
