"""
Rules for fragmenting new compounds and preparing constants
"""

rule benchmark_fragment_new_compounds:
    """
    Fragment the new compounds to create a small fragdb for extension.
    """
    input:
        "new_smiles.smi.gz"
    output:
        "frags_to_add.fragdb"
    benchmark:
        "benchmarks/benchmark_fragment_new_compounds.txt"
    log:
        stdout="logs/fragment_new_compounds.out.log",
        stderr="logs/fragment_new_compounds.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    params:
        min_heavies_per_const_frag = config["fragmentation"]["min_heavies_per_const_frag"]
    shell:
        """
        mmpdb_plusplus fragment {input} -o {output} --min-heavies-per-const-frag {params.min_heavies_per_const_frag} --has-header > {log.stdout} 2> {log.stderr}
        """

rule benchmark_create_combined_constants:
    """
    Create a constants file for all fragmentation results (base + new compounds).
    This limits constants to those with 2-1000 pairs.
    """
    input:
        filtered_merged_fragdb = "filtered_merged.fragdb",
        small_fragdb = "frags_to_add.fragdb"
    output:
        "combined_constants.tsv.gz"
    benchmark:
        "benchmarks/benchmark_create_combined_constants.txt"
    log:
        stdout="logs/create_combined_constants.out.log",
        stderr="logs/create_combined_constants.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    params:
        min_count = config["frag_constants"]["min_count"],
        max_count = config["frag_constants"]["max_count"],
        min_heavies_per_const_frag = config["frag_constants"]["min_heavies_per_const_frag"],
        min_heavies_total_const_frag = config["frag_constants"]["min_heavies_total_const_frag"]
    shell:
        """
        mmpdb_plusplus fragdb_constants {input.filtered_merged_fragdb} {input.small_fragdb} \
            --min-count {params.min_count} \
            --max-count {params.max_count} \
            --min-heavies-per-const-frag {params.min_heavies_per_const_frag} \
            --min-heavies-total-const-frag {params.min_heavies_total_const_frag} \
            -o {output} > {log.stdout} 2> {log.stderr}
        """

rule benchmark_limit_small_fragdb:
    """
    Limit the small fragdb to only fragments with constants that have < 1000 occurrences.
    """
    input:
        small_fragdb = "frags_to_add.fragdb",
        constants = "combined_constants.tsv.gz"
    output:
        "mols_to_add_constants_limited.fragdb"
    benchmark:
        "benchmarks/benchmark_limit_small_fragdb.txt"
    log:
        stdout="logs/limit_small_fragdb.out.log",
        stderr="logs/limit_small_fragdb.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        mmpdb_plusplus fragdb_partition {input.small_fragdb} \
            --constants {input.constants} \
            --num-files 1 \
            -t {output} > {log.stdout} 2> {log.stderr}
        """

rule benchmark_limit_filtered_merged_fragdb:
    """
    Limit the filtered merged fragdb to only fragments with constants that have < 1000 occurrences.
    This ensures the fragment base matches the filtered constants used for extension.
    """
    input:
        filtered_merged_fragdb = "filtered_merged.fragdb",
        constants = "combined_constants.tsv.gz"
    output:
        "filtered_merged_constants_limited.fragdb"
    benchmark:
        "benchmarks/benchmark_limit_filtered_merged_fragdb.txt"
    log:
        stdout="logs/limit_filtered_merged_fragdb.out.log",
        stderr="logs/limit_filtered_merged_fragdb.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        mmpdb_plusplus fragdb_partition {input.filtered_merged_fragdb} \
            --constants {input.constants} \
            --num-files 1 \
            -t {output} > {log.stdout} 2> {log.stderr}
        """
