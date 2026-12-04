"""
Rules for utility operations (copying results, cleanup, etc.)
"""

import pathlib

rule copy_results_to_results_dir:
    """
    Copy analysis results to the final results directory.
    Copies only analysis outputs (CSV and PNG files), preprocessed/sampled datasets, and logs.
    """
    output:
        copy_complete=pathlib.Path(config["results_folder"]) / ".copy_complete"
    log:
        stdout="logs/copy_results.out.log",
        stderr="logs/copy_results.err.log"
    params:
        results_dir=config["results_folder"],
        working_dir=config["working_dir"]
    shell:
        """
        # Create results directory if it doesn't exist
        mkdir -p {params.results_dir}
        
        # Copy analysis outputs (CSV and PNG files only)
        if [ -d "{params.working_dir}/analysis" ]; then
            echo "Copying analysis outputs..." >> {log.stdout}
            mkdir -p {params.results_dir}/analysis
            cp {params.working_dir}/analysis/*.csv {params.results_dir}/analysis/ >> {log.stdout} 2>> {log.stderr} || true
            cp {params.working_dir}/analysis/*.png {params.results_dir}/analysis/ >> {log.stdout} 2>> {log.stderr} || true
        fi
        
        # Copy preprocessed datasets if they exist
        if [ -d "{params.working_dir}/preprocessed_datasets" ]; then
            echo "Copying preprocessed_datasets..." >> {log.stdout}
            mkdir -p {params.results_dir}/preprocessed_datasets
            cp -r {params.working_dir}/preprocessed_datasets/* {params.results_dir}/preprocessed_datasets/ >> {log.stdout} 2>> {log.stderr}
        fi
        
        # Copy sampled datasets if they exist
        if [ -d "{params.working_dir}/sampled_datasets" ]; then
            echo "Copying sampled_datasets..." >> {log.stdout}
            mkdir -p {params.results_dir}/sampled_datasets
            cp -r {params.working_dir}/sampled_datasets/* {params.results_dir}/sampled_datasets/ >> {log.stdout} 2>> {log.stderr}
        fi
        
        # Copy logs directory
        if [ -d "{params.working_dir}/logs" ]; then
            echo "Copying logs..." >> {log.stdout}
            mkdir -p {params.results_dir}/logs
            cp -r {params.working_dir}/logs/* {params.results_dir}/logs/ >> {log.stdout} 2>> {log.stderr}
        fi
        
        echo "Results copied to {params.results_dir}" >> {log.stdout}
        touch {output.copy_complete}
        """
