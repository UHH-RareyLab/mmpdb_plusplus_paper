"""
Rules for preparing base files (copying and initial setup)
"""

import pathlib

rule benchmark_copy_base_mmpdb:
    """
    Copy an existing MMPDB radius specific file to the work directory as the base for extension.
    """
    input:
       pathlib.Path(config["chembl_base_path"]) / "radius-{radius}.mmpdb"
    output:
        "radius-{radius}_base.mmpdb"
    benchmark:
        "benchmarks/benchmark_copy_radius-{radius}_base_mmpdb.txt"
    log:
        stdout="logs/copy_radius-{radius}_base_mmpdb.out.log",
        stderr="logs/copy_radius-{radius}_base_mmpdb.err.log"
    resources:
        exclusive_access=1
    wildcard_constraints:
        radius="\d+"
    shell:
        """
        cp {input} {output} > {log.stdout} 2> {log.stderr}
        """

rule benchmark_copy_fragdb_dir:
    """
    Copy the existing fragdb directory to the work directory for merging.
    """
    input:
        pathlib.Path(config["chembl_base_path"]) / "fragdbs"
    output:
        directory("fragdb_dir")
    benchmark:
        "benchmarks/benchmark_copy_fragdb_dir.txt"
    log:
        stdout="logs/copy_fragdb_dir.out.log",
        stderr="logs/copy_fragdb_dir.err.log"
    resources:
        exclusive_access=1
    shell:
        """
        mkdir -p {output}
        cp -r {input}/*.fragdb {output}/ > {log.stdout} 2> {log.stderr}
        """

rule benchmark_merge_base_fragdbs:
    """
    Merge all existing fragdb files into a single combined fragdb.
    """
    input:
        fragdb_dir = "fragdb_dir"
    output:
        "merged.fragdb"
    benchmark:
        "benchmarks/benchmark_merge_base_fragdbs.txt"
    log:
        stdout="logs/merge_base_fragdbs.out.log",
        stderr="logs/merge_base_fragdbs.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        mmpdb_plusplus fragdb_merge -o {output} {input.fragdb_dir}/*.fragdb > {log.stdout} 2> {log.stderr}
        """

rule benchmark_filter_fragdb_by_smiles:
    """
    Filter the merged fragdb by removing entries based on SMILES from a TSV file.
    Creates a filtered copy of the merged fragdb.
    """
    input:
        merged_fragdb = "merged.fragdb",
        filter_tsv = "filter_smiles.tsv",
        script_path = workflow.source_path("../../../../scripts/utils/filter_fragdb_by_smiles.py")
    output:
        filtered_merged_fragdb = "filtered_merged.fragdb"
    benchmark:
        "benchmarks/benchmark_filter_fragdb_by_smiles.txt"
    log:
        stdout="logs/filter_fragdb_by_smiles.out.log",
        stderr="logs/filter_fragdb_by_smiles.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        echo "Filtering merged fragdb using {input.filter_tsv}" >> {log.stdout}
        python {input.script_path} \
            --input {input.merged_fragdb} \
            --output {output.filtered_merged_fragdb} \
            --tsv {input.filter_tsv} >> {log.stdout} 2>> {log.stderr}
        """

rule benchmark_filter_index_by_smiles:
    """
    Filter a radius-specific base MMPDB index file by removing entries based on
    SMILES from a TSV file. Creates a filtered copy of the base index file.
    Run once per radius.
    """
    input:
        base_mmpdb = "radius-{radius}_base.mmpdb",
        filter_tsv = "filter_smiles.tsv",
        script_path = workflow.source_path("../../../../scripts/utils/filter_index_by_smiles.py")
    output:
        filtered_mmpdb = "radius-{radius}_base_filtered.mmpdb"
    benchmark:
        "benchmarks/benchmark_filter_index_by_smiles_radius-{radius}.txt"
    log:
        stdout="logs/filter_index_by_smiles_radius-{radius}.out.log",
        stderr="logs/filter_index_by_smiles_radius-{radius}.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    wildcard_constraints:
        radius="\d+"
    shell:
        """
        echo "Filtering radius-{wildcards.radius} base MMPDB index file using {input.filter_tsv}" >> {log.stdout}
        python {input.script_path} \\
            --input {input.base_mmpdb} \\
            --output {output.filtered_mmpdb} \\
            --tsv {input.filter_tsv} >> {log.stdout} 2>> {log.stderr}
        """

rule benchmark_filter_index_by_constants:
    """
    Filter the compound-filtered base MMPDB index by removing pairs whose
    constant is not in the final combined constants list.

    The base index was built with a constant frequency cap computed on the
    smaller, pre-extension dataset. A constant at or under that cap in the
    base can grow past it once the extension's molecules are counted, in
    which case a from-scratch build on the full dataset would exclude it -
    but the base index already has its pairs baked in, and extension never
    retroactively removes them. This rule removes those leaked pairs (and
    everything that becomes orphaned as a result) before extension runs, so
    the final index matches what a from-scratch build with the same
    constant list would contain. Compounds are left untouched, including
    compounds that end up with zero pairs.
    """
    input:
        base_filtered_mmpdb = "radius-{radius}_base_filtered.mmpdb",
        combined_constants = "combined_constants.tsv.gz",
        script_path = workflow.source_path("../../../../scripts/utils/filter_index_by_constants.py")
    output:
        filtered_mmpdb = "radius-{radius}_base_constants_filtered.mmpdb"
    benchmark:
        "benchmarks/benchmark_filter_index_by_constants_radius-{radius}.txt"
    log:
        stdout="logs/filter_index_by_constants_radius-{radius}.out.log",
        stderr="logs/filter_index_by_constants_radius-{radius}.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    wildcard_constraints:
        radius="\d+"
    shell:
        """
        echo "Filtering radius-{wildcards.radius} base MMPDB index by allowed constants from {input.combined_constants}" >> {log.stdout}
        python {input.script_path} \\
            --input {input.base_filtered_mmpdb} \\
            --output {output.filtered_mmpdb} \\
            --allowed-constants {input.combined_constants} >> {log.stdout} 2>> {log.stderr}
        """

rule copy_new_smiles:
    """
    Copy the new SMILES file containing compounds to add.
    """
    input:
        config["new_smiles_path"]
    output:
        "new_smiles.smi.gz"
    benchmark:
        "benchmarks/benchmark_copy_new_smiles.txt"
    log:
        stdout="logs/copy_new_smiles.out.log",
        stderr="logs/copy_new_smiles.err.log"
    resources:
        exclusive_access=1
    shell:
        """
        cp {input} {output} > {log.stdout} 2> {log.stderr}
        """

rule benchmark_create_filter_tsv:
    """
    Create TSV file containing SMILES to filter from fragdbs.
    Finds molecules present in second_smiles_file but not in first_smiles_file.
    """
    input:
        first_smiles = config["chembl34_smiles_path"],
        second_smiles = config["chembl35_smiles_path"],
        script_path = workflow.source_path("../../../../scripts/utils/find_smiles_difference.py")
    output:
        "filter_smiles.tsv"
    benchmark:
        "benchmarks/benchmark_create_filter_tsv.txt"
    log:
        stdout="logs/create_filter_tsv.out.log",
        stderr="logs/create_filter_tsv.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script_path} \
            {input.first_smiles} \
            {input.second_smiles} \
            --output {output} > {log.stdout} 2> {log.stderr}
        """
