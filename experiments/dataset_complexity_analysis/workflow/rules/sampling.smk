"""
Sampling rule for MMPA database complexity analysis workflow
Randomly samples datasets when sample_size is specified
"""


def get_sample_size(wildcards):
    """Get sample size for a dataset, or None if not specified"""
    dataset_config = config.get("datasets", {}).get(wildcards.dataset, {})
    return dataset_config.get("sample_size", None)


rule sample_dataset:
    """
    Randomly sample a dataset to a specified size.
    Only runs if sample_size is defined for the dataset.
    Uses a fixed random seed for reproducibility.
    """
    input:
        preprocessed="preprocessed_datasets/{dataset}.csv",
        script=workflow.source_path("../../../../scripts/utils/sample_dataset.py")
    output:
        sampled="sampled_datasets/{dataset}.csv"
    params:
        sample_size=get_sample_size,
        seed=42  # Fixed seed for reproducibility
    log:
        stdout="logs/{dataset}_sampling.out.log",
        stderr="logs/{dataset}_sampling.err.log"
    conda:
        config.get("conda_env", "../envs/environment.yaml")
    shell:
        """
        python {input.script} \
            {input.preprocessed} \
            {output.sampled} \
            --sample-size {params.sample_size} \
            --seed {params.seed} \
            > {log.stdout} 2> {log.stderr}
        """
