"""
Rules for preprocessing datasets for runtime experiments
"""

import pathlib

# Helper function to get raw dataset path
def get_raw_dataset_path(wildcards):
    """Get the path to the raw dataset file"""
    filename = config["datasets"][wildcards.dataset]["filename"]
    return str(pathlib.Path(config["raw_datasets_folder"]) / filename)


# Rule to preprocess a single dataset
rule preprocess_dataset:
    input:
        raw=get_raw_dataset_path,
        script=workflow.source_path("../../../../scripts/utils/preprocess_dataset.py")
    output:
        processed="preprocessed_datasets/{dataset}.csv",
        duplicates="preprocessed_datasets/{dataset}_duplicates.csv"
    params:
        smiles_col=lambda wildcards: config["datasets"][wildcards.dataset]["smiles_col"],
        id_col=lambda wildcards: config["datasets"][wildcards.dataset]["id_col"],
        sep=lambda wildcards: config["datasets"][wildcards.dataset]["sep"],
        dataset_name=lambda wildcards: wildcards.dataset,
        properties_col=lambda wildcards: (
            f'--properties-col "{config["datasets"][wildcards.dataset]["properties_col"]}"'
            if "properties_col" in config["datasets"][wildcards.dataset]
            else ""
        ),
        drop_missing_properties=lambda wildcards: (
            "--drop-missing-properties"
            if config.get("drop_missing_properties", False)
            else ""
        )
    log:
        stdout="logs/preprocessing/{dataset}.out.log",
        stderr="logs/preprocessing/{dataset}.err.log"
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} {input.raw} {output.processed} \
            --smiles-col "{params.smiles_col}" \
            --id-col "{params.id_col}" \
            --sep "{params.sep}" \
            --dataset-name {params.dataset_name} \
            --duplicates-output {output.duplicates} \
            {params.properties_col} \
            {params.drop_missing_properties} \
            > {log.stdout} 2> {log.stderr}
        """
