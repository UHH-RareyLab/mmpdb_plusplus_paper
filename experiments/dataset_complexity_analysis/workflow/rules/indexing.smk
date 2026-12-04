"""
Indexing rule for MMPA database complexity analysis workflow
"""

rule index:
    """
    Create MMPA database from fragment database.
    
    This step indexes the fragments to create matched molecular pairs
    according to the configured parameters.
    """
    input:
        fragdb="fragdbs/{dataset}.fragdb"
    output:
        mmpdb="mmpdbs/{dataset}.mmpdb"
    log:
        stdout="logs/{dataset}_index.out.log",
        stderr="logs/{dataset}_index.err.log"
    benchmark:
        "benchmarks/{dataset}_index.txt"
    conda:
        config.get("conda_env", "../envs/environment.yaml")
    shell:
        """
        mmpdb index \
            {input.fragdb} \
            -o {output.mmpdb} \
            --memory \
            > {log.stdout} 2> {log.stderr}
        """
