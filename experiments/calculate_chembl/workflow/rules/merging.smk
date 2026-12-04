"""
Rules for merging MMPDB databases
"""

rule benchmark_merge:
    """
    Merge MMPDB databases for each radius (0-3).
    Based on 06_chembl_merge.sh
    """
    input:
        expand(
            "mmpdbs/radius-{{radius}}.{partition_id}.mmpdb",
            partition_id=[f"{i:04d}" for i in range(config["num_tasks"])]
        )
    output:
        "radius-{radius}.mmpdb"
    benchmark:
        "benchmarks/benchmark_merge_radius_{radius}.txt"
    resources:
        exclusive_access=1
    log:
        stdout="logs/merge_radius_{radius}.out.log",
        stderr="logs/merge_radius_{radius}.err.log"
    conda:
        config["conda_env"]
    params:
        sqlite_tmpdir = "sqlite3"
    shell:
        """
        export SQLITE_TMPDIR={params.sqlite_tmpdir}
        mmpdb merge -o {output} {input} > {log.stdout} 2> {log.stderr}
        """

rule benchmark_merge_allradii:
    """
    Merge MMPDB databases with all radii (0-3 combined).
    Based on 06b_chembl_merge.sh
    """
    input:
        expand(
            "mmpdbs/all_radii.{partition_id}.mmpdb",
            partition_id=[f"{i:04d}" for i in range(config["num_tasks"])]
        )
    output:
        "all_radii.mmpdb"
    benchmark:
        "benchmarks/benchmark_merge_allradii.txt"
    resources:
        exclusive_access=1
    log:
        stdout="logs/merge_allradii.out.log",
        stderr="logs/merge_allradii.err.log"
    conda:
        config["conda_env"]
    params:
        sqlite_tmpdir = "sqlite3"
    shell:
        """
        export SQLITE_TMPDIR={params.sqlite_tmpdir}
        mmpdb merge -o {output} {input} > {log.stdout} 2> {log.stderr}
        """
