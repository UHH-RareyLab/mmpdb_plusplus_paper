"""
Rules for SMILES splitting, fragmentation, and partitioning
"""

rule benchmark_smi_split:
    """
    Split SMILES file into multiple chunks for parallel processing.
    Based on 01_chembl_smi_split.sh
    """
    input:
        smiles_path=config["smiles_path"] 
    output:
        expand("smis/{i:04d}.smi.gz", i=range(config["n_smi_splits"]))
    benchmark:
        "benchmarks/benchmark_smi_split.txt"
    resources:
        exclusive_access=1
    params:
        n_smi_splits = config["n_smi_splits"]
    log:
        stdout="logs/smi_split.out.log",
        stderr="logs/smi_split.err.log"
    conda:
        config["conda_env"]
    shell:
        """
        mmpdb smi_split {input.smiles_path} -n {params.n_smi_splits} --has-header -t smis/{{i:04d}}.smi.gz > {log.stdout} 2> {log.stderr}
        """

rule benchmark_frag_calc:
    """
    Calculate MMPDB fragments for each SMILES split.
    Based on 02_chembl_fragment_calculation.sh
    """
    input:
        "smis/{i}.smi.gz"
    output:
        "fragdbs/{i}.fragdb"
    benchmark:
        "benchmarks/benchmark_frag_calc_{i}.txt"
    resources:
        exclusive_access=1
    log:
        stdout="logs/frag_calc_{i}.out.log",
        stderr="logs/frag_calc_{i}.err.log"
    conda:
        config["conda_env"]
    params:
        min_heavies_per_const_frag = config["fragmentation"]["min_heavies_per_const_frag"]
    shell:
        """
        mmpdb fragment {input} -o {output} --min-heavies-per-const-frag {params.min_heavies_per_const_frag} > {log.stdout} 2> {log.stderr}
        """

rule benchmark_frag_constants:
    """
    Calculate the counts of the fragment constants across all fragdb files.
    Based on 03_chembl_frag_constants.sh
    """
    input:
        expand("fragdbs/{i:04d}.fragdb", i=range(config["n_smi_splits"]))
    output:
        "constants.tsv.gz"
    benchmark:
        "benchmarks/benchmark_frag_constants.txt"
    resources:
        exclusive_access=1
    log:
        stdout="logs/frag_constants.out.log",
        stderr="logs/frag_constants.err.log"
    conda:
        config["conda_env"]
    params:
        min_count = config["frag_constants"]["min_count"],
        max_count = config["frag_constants"]["max_count"],
        min_heavies_per_const_frag = config["frag_constants"]["min_heavies_per_const_frag"],
        min_heavies_total_const_frag = config["frag_constants"]["min_heavies_total_const_frag"]
    shell:
        """
        mmpdb fragdb_constants {input} --min-count {params.min_count} --max-count {params.max_count} --min-heavies-per-const-frag {params.min_heavies_per_const_frag} --min-heavies-total-const-frag {params.min_heavies_total_const_frag} -o {output} > {log.stdout} 2> {log.stderr}
        """

rule benchmark_frag_partition_dry_run:
    """
    Dry run of fragdb partitioning to determine partition strategy.
    Based on 03_chembl_frag_constants.sh
    """
    input:
        fragdbs = expand("fragdbs/{i:04d}.fragdb", i=range(config["n_smi_splits"])),
        constants = "constants.tsv.gz"
    output:
        "fragdb-partitions/partition_dryrun.txt"
    benchmark:
        "benchmarks/benchmark_frag_partition_dryrun.txt"
    resources:
        exclusive_access=1
    log:
        stdout="logs/frag_partition_dryrun.out.log",
        stderr="logs/frag_partition_dryrun.err.log"
    conda:
        config["conda_env"]
    params:
        max_weight = config["frag_partition"]["max_weight"],
        output_template = "fragdb-partitions/{{i:04}}.fragdb"
    shell:
        """
        mmpdb fragdb_partition {input.fragdbs} --dry-run -c {input.constants} --max-weight {params.max_weight} -t {params.output_template} 2> {log.stderr} | tee {output} > {log.stdout}
        """
    
rule benchmark_frag_partition:
    """
    Partition fragdb files across multiple tasks for parallel processing.
    Based on 04_chembl_frag_partition.sh
    """
    input:
        fragdbs = expand("fragdbs/{i:04d}.fragdb", i=range(config["n_smi_splits"])),
        constants = "constants.tsv.gz",
        dryrun_complete = "fragdb-partitions/partition_dryrun.txt"
    output:
        "fragdb-partitions/{partition_id}.fragdb"
    benchmark:
        "benchmarks/benchmark_frag_partition_{partition_id}.txt"
    resources:
        exclusive_access=1
    log:
        stdout="logs/frag_partition_{partition_id}.out.log",
        stderr="logs/frag_partition_{partition_id}.err.log"
    conda:
        config["conda_env"]
    params:
        max_weight = config["frag_partition"]["max_weight"],
        num_tasks = config["num_tasks"],
        output_template = "fragdb-partitions/{i:04d}.fragdb"
    shell:
        """
        mmpdb fragdb_partition {input.fragdbs} -c {input.constants} --max-weight {params.max_weight} -t {params.output_template} --tid {wildcards.partition_id} --num-tasks {params.num_tasks} > {log.stdout} 2> {log.stderr}
        """
