"""
Analysis rule for MMPA database complexity analysis workflow
"""

import pathlib

rule analyze_complexity:
    """
    Analyze the complexity and connectivity of the MMPA database.
    
    This step calculates various metrics including:
    - Fragmentation-level metrics (all fragmented molecules)
    - Index-level metrics (only molecules with pairs)
    - Total molecules and pairs
    - Unique molecular pairs
    - Theoretical maximum pairs at both levels
    - Complexity ratios (actual/theoretical)
    - Per-molecule pair statistics
    - Molecules without pairs
    """
    input:
        mmpdb="mmpdbs/{dataset}.mmpdb",
        fragdb="fragdbs/{dataset}.fragdb"
    output:
        summary=pathlib.Path(config["results_folder"]) / "{dataset}_complexity_summary.csv",
        detailed=pathlib.Path(config["results_folder"]) / "{dataset}_complexity_detailed.csv" if config.get("detailed_output", False) else []
    params:
        script_path=workflow.source_path("../../../../scripts/runtime_measurements/analyze_mmpdb_complexity.py"),
        detailed_flag=lambda wildcards, output: f"--detailed-output {output.detailed}" if config.get("detailed_output", False) else ""
    log:
        stdout="logs/{dataset}_analyze.out.log",
        stderr="logs/{dataset}_analyze.err.log"
    benchmark:
        "benchmarks/{dataset}_analyze.txt"
    conda:
        config.get("conda_env", "../envs/environment.yaml")
    shell:
        """
        python {params.script_path} \
            {input.mmpdb} \
            {output.summary} \
            --fragdb {input.fragdb} \
            {params.detailed_flag} \
            > {log.stdout} 2> {log.stderr}
        """
