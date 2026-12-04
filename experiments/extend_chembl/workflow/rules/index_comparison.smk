"""
Rules for comparing extended index databases with ChEMBL35 reference
"""

import pathlib

rule compare_indexdbs_with_smiles:
    """
    Compare extended MMPDB index databases with ChEMBL35 reference and write SMILES of different molecules.
    
    This rule compares the extended index databases with ChEMBL35 to identify differences in their
    content, statistics, and datasets. If differences are found, it writes
    the SMILES of the different molecules to a .smi file.
    """
    input:
        db_extended=pathlib.Path(config["results_folder"]) / "radius-{radius}.mmpdb",
        db_chembl35=pathlib.Path(config["chembl35_results_path"]) / "radius-{radius}.mmpdb",
        script_path=workflow.source_path("../../../../scripts/correctness_tests/index_mmpdb_db_compare.py")
    output:
        comparison=pathlib.Path(config["results_folder"]) / "comparison_with_chembl35" / "radius-{radius}__indexdb_comparison_with_smiles.txt",
        smiles=pathlib.Path(config["results_folder"]) / "comparison_with_chembl35" / "radius-{radius}__different_molecules.smi"
    log:
        stdout="logs/compare_indexdbs_with_smiles_radius-{radius}.out.log",
        stderr="logs/compare_indexdbs_with_smiles_radius-{radius}.err.log"
    resources:
        exclusive_access=1
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script_path} \
            {output.comparison} \
            --db-a-filename {input.db_chembl35} \
            --db-b-filename {input.db_extended} \
            --output-smiles-file {output.smiles} > {log.stdout} 2> {log.stderr}
        """


rule classify_constant_differences:
    """
    Classify pair-count differences between extended and full index databases.

    This rule analyzes whether per-constant pair count differences are explained
    by the chembl34-vs-chembl35 constant frequency cap (--max-count) difference,
    categorizing them as:

      - forward_leak:   allowed in chembl34 but excluded in chembl35;
                         extend kept base pairs that a from-scratch build excludes.
      - reverse_missing: excluded in chembl34 but allowed in chembl35;
                          base-only (old x old) pairs were never generated and
                          extension cannot retroactively add them.
      - unexplained:    any other differing constant.

    The script also cross-checks the classification against an independently
    measured total pair-count difference (sum of per-constant deltas must equal
    it exactly).  This script does not modify any input database.
    """
    input:
        extended_db=pathlib.Path(config["results_folder"]) / "radius-{radius}.mmpdb",
        full_db=pathlib.Path(config["chembl35_results_path"]) / "radius-{radius}.mmpdb",
        chembl34_constants=config.get("chembl34_constants_path"),
        chembl35_constants=config.get("chembl35_constants_path"),
        script_path=workflow.source_path("../../../../scripts/correctness_tests/classify_constant_differences.py")
    output:
        report=pathlib.Path(config["results_folder"]) / "constant_difference_classification" / "radius-{radius}__classification.txt",
        unexplained_tsv=pathlib.Path(config["results_folder"]) / "unexplained_constants" / "radius-{radius}__unexplained.tsv"
    log:
        stdout="logs/classify_constant_differences_radius-{radius}.out.log",
        stderr="logs/classify_constant_differences_radius-{radius}.err.log"
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script_path} \
            --extended-db {input.extended_db} \
            --full-db {input.full_db} \
            --chembl34-constants {input.chembl34_constants} \
            --chembl35-constants {input.chembl35_constants} \
            --output {output.report} \
            --unexplained-tsv-path {output.unexplained_tsv} > {log.stdout} 2> {log.stderr}
        """
