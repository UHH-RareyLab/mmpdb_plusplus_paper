"""
Rules for extending the MMPDB database
"""

rule benchmark_extend_mmpdb:
    """
    Extend the a radius specific, copied MMPDB with the new limited fragdb.
    Uses the combined base fragdb as fragment base.
    Extends in place. Creates a flag file to signal completion.
    """
    input:
        limited_fragdb = "mols_to_add_constants_limited.fragdb",
        combined_fragdb = "filtered_merged_constants_limited.fragdb",
        mmpdb_to_extend = "radius-{radius}_base_constants_filtered.mmpdb"
    output:
        flag = "radius-{radius}_extended.done"
    benchmark:
        "benchmarks/benchmark_extend_radius-{radius}.txt"
    log:
        stdout="logs/extend_radius-{radius}.out.log",
        stderr="logs/extend_radius-{radius}.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    wildcard_constraints:
        radius="\d+"
    params:
        max_variable_heavies = config["index"]["max_variable_heavies"],
        max_heavies_transf = config["index"]["max_heavies_transf"],
        sqlite_tmpdir = "sqlite3"
    shell:
        """
        export SQLITE_TMPDIR={params.sqlite_tmpdir}
        mkdir -p {params.sqlite_tmpdir}
        
        # Extend the copied mmpdb file in place
        mmpdb_plusplus index {input.limited_fragdb} \
            --fragment-database {input.combined_fragdb} \
            --mmpa-database {input.mmpdb_to_extend} \
            --extend \
            --fast-extend \
            --max-variable-heavies {params.max_variable_heavies} \
            --max-heavies-transf {params.max_heavies_transf} \
            --min-radius {wildcards.radius} \
            --max-radius {wildcards.radius} > {log.stdout} 2> {log.stderr}
        
        # Create flag file to signal completion
        touch {output.flag}
        """

rule move_extended_mmpdb:
    """
    Move the extended MMPDB file to its final name.
    This step is not benchmarked as it's just a file move operation.
    """
    input:
        flag = "radius-{radius}_extended.done",
        mmpdb = "radius-{radius}_base_constants_filtered.mmpdb"
    output:
        "radius-{radius}.mmpdb"
    resources:
        exclusive_access=1
    log:
        stdout="logs/move_radius-{radius}.out.log",
        stderr="logs/move_radius-{radius}.err.log"
    wildcard_constraints:
        radius="\d+"
    shell:
        """
        mv {input.mmpdb} {output} > {log.stdout} 2> {log.stderr}
        """
