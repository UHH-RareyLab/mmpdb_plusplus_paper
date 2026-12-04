import pathlib

rule analyze_benchmark_results:
    """
    Analyze benchmark results from all workflow steps and create a summary table.
    """
    input:
        # Fragmentation benchmarks
        smi_split="benchmarks/benchmark_smi_split.txt",
        frag_calc=expand("benchmarks/benchmark_frag_calc_{i:04d}.txt", i=range(config["n_smi_splits"])),
        frag_constants="benchmarks/benchmark_frag_constants.txt",
        frag_partition_dryrun="benchmarks/benchmark_frag_partition_dryrun.txt",
        frag_partition=expand("benchmarks/benchmark_frag_partition_{partition_id}.txt", 
                              partition_id=[f"{i:04d}" for i in range(config["num_tasks"])]),
        # Indexing benchmarks
        index_radius=expand("benchmarks/benchmark_index_radius_{radius}_{partition_id}.txt",
                           radius=config["radii"],
                           partition_id=[f"{i:04d}" for i in range(config["num_tasks"])]),
        index_allradii=expand("benchmarks/benchmark_index_allradii_{partition_id}.txt",
                             partition_id=[f"{i:04d}" for i in range(config["num_tasks"])]),
        # Merging benchmarks
        merge_radius=expand("benchmarks/benchmark_merge_radius_{radius}.txt", radius=config["radii"]),
        merge_allradii="benchmarks/benchmark_merge_allradii.txt",
        script_path=workflow.source_path("../../../../scripts/correctness_tests/benchmark_analysis_calc_chembl.py")
    output:
        overview_table=pathlib.Path(config["results_folder"]) / "overview_table.csv",
        raw_benchmarks=pathlib.Path(config["results_folder"]) / "raw_benchmarks.csv",
        all_radii_summary=pathlib.Path(config["results_folder"]) / "all_radii_summary.csv",
        separate_radii_summary=pathlib.Path(config["results_folder"]) / "separate_radii_summary.csv"
    log:
        stdout="logs/analyze_benchmark_results.out.log",
        stderr="logs/analyze_benchmark_results.err.log"
    conda:
        config["conda_env"]
    params:
        results_folder=config["results_folder"],
        benchmark_files=lambda wildcards, input: " ".join([
            input.smi_split,
            *input.frag_calc,
            input.frag_constants,
            input.frag_partition_dryrun,
            *input.frag_partition,
            *input.index_radius,
            *input.index_allradii,
            *input.merge_radius,
            input.merge_allradii
        ])
    shell:
        """
        python {input.script_path} {params.benchmark_files} --output-dir {params.results_folder} > {log.stdout} 2> {log.stderr}
        """


rule copy_results_to_results_dir:
    """
    Copy final MMPDB databases, constants file, fragdbs folder, and fragdb-partitions to the results directory.
    """
    input:
        radius_dbs=expand("radius-{radius}.mmpdb", radius=config["radii"]),
        all_radii_db="all_radii.mmpdb",
        constants="constants.tsv.gz",
        fragdbs=expand("fragdbs/{i:04d}.fragdb", i=range(config["n_smi_splits"])),
        fragdb_partitions=expand("fragdb-partitions/{partition_id:04d}.fragdb", 
                                 partition_id=range(config["num_tasks"]))
    output:
        radius_dbs=expand(pathlib.Path(config["results_folder"]) / "radius-{radius}.mmpdb", radius=config["radii"]),
        all_radii_db=pathlib.Path(config["results_folder"]) / "all_radii.mmpdb",
        constants=pathlib.Path(config["results_folder"]) / "constants.tsv.gz",
        fragdbs_marker=pathlib.Path(config["results_folder"]) / "fragdbs" / ".copy_complete",
        fragpartitions_marker=pathlib.Path(config["results_folder"]) / "fragdb-partitions" / ".copy_complete"
    log:
        stdout="logs/copy_results.out.log",
        stderr="logs/copy_results.err.log"
    params:
        results_folder=config["results_folder"],
        fragdbs_src="fragdbs",
        fragdbs_dest=pathlib.Path(config["results_folder"]) / "fragdbs",
        fragpartitions_src="fragdb-partitions",
        fragpartitions_dest=pathlib.Path(config["results_folder"]) / "fragdb-partitions"
    shell:
        """
        # Copy radius-specific databases
        for db in {input.radius_dbs}; do
            cp "$db" {params.results_folder}/ >> {log.stdout} 2>> {log.stderr}
        done
        
        # Copy all_radii database
        cp {input.all_radii_db} {params.results_folder}/ >> {log.stdout} 2>> {log.stderr}
        
        # Copy constants file
        cp {input.constants} {params.results_folder}/ >> {log.stdout} 2>> {log.stderr}
        
        # Copy fragdbs folder
        mkdir -p {params.fragdbs_dest}
        cp -r {params.fragdbs_src}/* {params.fragdbs_dest}/ >> {log.stdout} 2>> {log.stderr}
        
        # Create marker file to indicate copy completion for fragdbs
        touch {output.fragdbs_marker}
        
        # Copy fragdb-partitions folder
        mkdir -p {params.fragpartitions_dest}
        cp -r {params.fragpartitions_src}/* {params.fragpartitions_dest}/ >> {log.stdout} 2>> {log.stderr}
        
        # Create marker file to indicate copy completion for fragdb-partitions
        touch {output.fragpartitions_marker}
        
        echo "Successfully copied all results to {params.results_folder}" >> {log.stdout}
        """
