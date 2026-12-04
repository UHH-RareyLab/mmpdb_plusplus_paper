"""
Rules for indexing fragdb partitions to create MMPDB databases
"""

rule benchmark_index:
    """
    Index fragdb partitions to create MMPDB databases for each radius (0-3).
    Based on 05_chembl_index.sh
    """
    input:
        fragdb = "fragdb-partitions/{partition_id}.fragdb"
    output:
        "mmpdbs/radius-{radius}.{partition_id}.mmpdb"
    benchmark:
        "benchmarks/benchmark_index_radius_{radius}_{partition_id}.txt"
    resources:
        exclusive_access=1
    log:
        stdout="logs/index_radius_{radius}_{partition_id}.out.log",
        stderr="logs/index_radius_{radius}_{partition_id}.err.log"
    conda:
        config["conda_env"]
    params:
        max_variable_heavies = config["index"]["max_variable_heavies"],
        max_heavies_transf = config["index"]["max_heavies_transf"],
        sqlite_tmpdir = "sqlite3"
    shell:
        """
        export SQLITE_TMPDIR={params.sqlite_tmpdir}
        
        mmpdb index {input.fragdb} \
            --output {output} \
            --max-variable-heavies {params.max_variable_heavies} \
            --max-heavies-transf {params.max_heavies_transf} \
            --min-radius {wildcards.radius} --max-radius {wildcards.radius} > {log.stdout} 2> {log.stderr}
        """

rule benchmark_index_allradii:
    """
    Index fragdb partitions to create MMPDB databases with all radii (0-3 combined).
    Based on 05b_chembl_index_allradii.sh
    """
    input:
        fragdb = "fragdb-partitions/{partition_id}.fragdb"
    output:
        "mmpdbs/all_radii.{partition_id}.mmpdb"
    benchmark:
        "benchmarks/benchmark_index_allradii_{partition_id}.txt"
    resources:
        exclusive_access=1
    log:
        stdout="logs/index_allradii_{partition_id}.out.log",
        stderr="logs/index_allradii_{partition_id}.err.log"
    conda:
        config["conda_env"]
    params:
        max_variable_heavies = config["index"]["max_variable_heavies"],
        max_heavies_transf = config["index"]["max_heavies_transf"],
        sqlite_tmpdir = "sqlite3"
    shell:
        """
        export SQLITE_TMPDIR={params.sqlite_tmpdir}
        
        mmpdb index {input.fragdb} \
            --output {output} \
            --max-variable-heavies {params.max_variable_heavies} \
            --max-heavies-transf {params.max_heavies_transf} \
            --min-radius 0 --max-radius 3 > {log.stdout} 2> {log.stderr}
        """
