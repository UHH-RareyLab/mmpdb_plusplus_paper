"""
Rules for analyzing experiment results
"""

import pathlib
import sys

# Add workflow directory to path to import helpers
sys.path.insert(0, str(pathlib.Path(workflow.basedir).parent))
import helpers


# Rule for analyzing and plotting varying dataset experiment results
rule analyze_varying_dataset_size:
    input:
        results=lambda wildcards: helpers.get_all_varying_dataset_size_files(wildcards, config, summary=False),
        summaries=lambda wildcards: helpers.get_all_varying_dataset_size_files(wildcards, config, summary=True),
        script=workflow.source_path("../../../../scripts/experiment_evaluation/analyze_and_plot_varying_dataset_size_exp.py"),
        dataset_presentation_config=workflow.source_path("../../config/dataset_renaming_and_colouring.yaml"),
        plot_style_config=workflow.source_path("../../config/plot_style.yaml")
    output:
        ratio_csv="analysis/varying_dataset_size_{fast_extend}_{with_properties}_ratio.csv",
        raw_csv="analysis/varying_dataset_size_{fast_extend}_{with_properties}_raw.csv",
        summary_ratio_coarse="analysis/varying_dataset_size_{fast_extend}_{with_properties}_summary_stats_iterative_ratio_Dataset.csv",
        summary_ratio_detail="analysis/varying_dataset_size_{fast_extend}_{with_properties}_summary_stats_iterative_ratio_Dataset_Large_Set_Size_Mols_Integrated_Value.csv",
        summary_memory_coarse="analysis/varying_dataset_size_{fast_extend}_{with_properties}_summary_stats_memory_ratio_Dataset.csv",
        summary_memory_detail="analysis/varying_dataset_size_{fast_extend}_{with_properties}_summary_stats_memory_ratio_Dataset_Large_Set_Size_Mols_Integrated_Value.csv",
    params:
        results_folder="varying_dataset_size/",
        withprop=lambda wildcards: "--withprop" if "withproperties" in wildcards.with_properties else "",
        fastextend=lambda wildcards: "--fastextend" if "withfastextend" in wildcards.fast_extend else "",
        include_frag="--include-fragmentation" if config.get("include_fragmentation", False) else "",
        runtime_plot=lambda wildcards: f"analysis/varying_dataset_size_{wildcards.fast_extend}_{wildcards.with_properties}_runtime_plot",
        memory_plot=lambda wildcards: f"analysis/varying_dataset_size_{wildcards.fast_extend}_{wildcards.with_properties}_memory_plot",
        summary_stats_output_template=lambda wildcards: f"analysis/varying_dataset_size_{wildcards.fast_extend}_{wildcards.with_properties}_summary_stats",
        runtime_dataset_plot_template=lambda wildcards: f"analysis/varying_dataset_size_{wildcards.fast_extend}_{wildcards.with_properties}_runtime_plot",
        memory_dataset_plot_template=lambda wildcards: f"analysis/varying_dataset_size_{wildcards.fast_extend}_{wildcards.with_properties}_memory_plot"
    log:
        stdout="logs/analysis/varying_dataset_size_{fast_extend}_{with_properties}_analysis.out",
        stderr="logs/analysis/varying_dataset_size_{fast_extend}_{with_properties}_analysis.err"
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} {params.results_folder} {output.ratio_csv} {output.raw_csv} {params.runtime_plot} {params.memory_plot} \
            {params.withprop} \
            {params.fastextend} \
            {params.include_frag} \
            --runtime-dataset-plot-template {params.runtime_dataset_plot_template} \
            --memory-dataset-plot-template {params.memory_dataset_plot_template} \
            --summary-stats-output-template {params.summary_stats_output_template} \
            --colour-config {input.dataset_presentation_config} \
            --plot-style-config {input.plot_style_config} \
            > {log.stdout} 2> {log.stderr}
        """

# Rule for analyzing and plotting absolute_to_percent experiment results
rule analyze_absolute_to_percent:
    input:
        results=lambda wildcards: helpers.get_all_absolute_to_percent_files(wildcards, config, summary=False),
        summaries=lambda wildcards: helpers.get_all_absolute_to_percent_files(wildcards, config, summary=True),
        script=workflow.source_path("../../../../scripts/experiment_evaluation/analyze_and_plot_absolute_to_percent_exp.py"),
        dataset_presentation_config=workflow.source_path("../../config/dataset_renaming_and_colouring.yaml"),
        molecules_added_single_abs_plots_config=workflow.source_path("../../config/absolute_runtime_plot.yaml"),
        plot_style_config=workflow.source_path("../../config/plot_style.yaml")
    output:
        ratio_csv="analysis/absolute_to_percent_{fast_extend}_{with_properties}_ratio.csv",
        raw_csv="analysis/absolute_to_percent_{fast_extend}_{with_properties}_raw.csv",
        summary_ratio_coarse="analysis/absolute_to_percent_{fast_extend}_{with_properties}_summary_stats_iterative_ratio_Dataset.csv",
        summary_ratio_detail="analysis/absolute_to_percent_{fast_extend}_{with_properties}_summary_stats_iterative_ratio_Dataset_Mols_Integrated_Value.csv",
        summary_memory_coarse="analysis/absolute_to_percent_{fast_extend}_{with_properties}_summary_stats_memory_ratio_Dataset.csv",
        summary_memory_detail="analysis/absolute_to_percent_{fast_extend}_{with_properties}_summary_stats_memory_ratio_Dataset_Mols_Integrated_Value.csv",
        summary_abs_runtime_coarse="analysis/absolute_to_percent_{fast_extend}_{with_properties}_summary_stats_Runtime_s_Dataset_Calculation_mode.csv",
        summary_abs_runtime_detail="analysis/absolute_to_percent_{fast_extend}_{with_properties}_summary_stats_Runtime_s_Dataset_Calculation_mode_Mols_Integrated_Value.csv",
        runtime_plot="analysis/absolute_to_percent_{fast_extend}_{with_properties}_runtime_plot.png",
        memory_plot="analysis/absolute_to_percent_{fast_extend}_{with_properties}_memory_plot.png",
    params:
        results_folder="absolute_to_percent/",
        withprop=lambda wildcards: "--withprop" if "withproperties" in wildcards.with_properties else "",
        fastextend=lambda wildcards: "--fastextend" if "withfastextend" in wildcards.fast_extend else "",
        include_frag="--include-fragmentation" if config.get("include_fragmentation", False) else "",
        summary_stats_output_template=lambda wildcards: f"analysis/absolute_to_percent_{wildcards.fast_extend}_{wildcards.with_properties}_summary_stats",
        runtime_dataset_plot_template=lambda wildcards: f"analysis/absolute_to_percent_{wildcards.fast_extend}_{wildcards.with_properties}_runtime_plot",
        memory_dataset_plot_template=lambda wildcards: f"analysis/absolute_to_percent_{wildcards.fast_extend}_{wildcards.with_properties}_memory_plot",
        # One plot per molecules-added level is emitted from this template as a side output.
        absolute_runtime_plot_template=lambda wildcards: f"analysis/absolute_to_percent_{wildcards.fast_extend}_{wildcards.with_properties}_abs_runtime_plot"
    log:
        stdout="logs/analysis/absolute_to_percent_{fast_extend}_{with_properties}_analysis.out",
        stderr="logs/analysis/absolute_to_percent_{fast_extend}_{with_properties}_analysis.err"
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} {params.results_folder} {output.ratio_csv} {output.raw_csv} {output.runtime_plot} {output.memory_plot} \
            {params.withprop} \
            {params.fastextend} \
            {params.include_frag} \
            --runtime-dataset-plot-template {params.runtime_dataset_plot_template} \
            --memory-dataset-plot-template {params.memory_dataset_plot_template} \
            --absolute-runtime-plot-template {params.absolute_runtime_plot_template} \
            --summary-stats-output-template {params.summary_stats_output_template} \
            --colour-config {input.dataset_presentation_config} \
            --absolute-runtime-plot-config {input.molecules_added_single_abs_plots_config} \
            --plot-style-config {input.plot_style_config} \
            > {log.stdout} 2> {log.stderr}
        """

# Rule for the cross-fast-extend comparison figures (main.tex SI:
# "Influence of the fast-extend option"). Consumes the raw CSVs already emitted by
# analyze_ratio_percent_to_percent and analyze_varying_dataset_size for the matching
# with-/without-fast-extend settings, so Snakemake builds those upstream.
rule analyze_fastextend_comparison:
    input:
        ratio_noprop_nofe="analysis/ratio_percent_to_percent_nofastextend_noproperties_raw.csv",
        ratio_noprop_fe="analysis/ratio_percent_to_percent_withfastextend_noproperties_raw.csv",
        ratio_wprop_nofe="analysis/ratio_percent_to_percent_nofastextend_withproperties_raw.csv",
        ratio_wprop_fe="analysis/ratio_percent_to_percent_withfastextend_withproperties_raw.csv",
        varying_nofe="analysis/varying_dataset_size_nofastextend_noproperties_raw.csv",
        varying_fe="analysis/varying_dataset_size_withfastextend_noproperties_raw.csv",
        script=workflow.source_path("../../../../scripts/experiment_evaluation/analyze_and_plot_fastextend_comparison.py"),
        dataset_presentation_config=workflow.source_path("../../config/dataset_renaming_and_colouring.yaml"),
        plot_style_config=workflow.source_path("../../config/plot_style.yaml")
    output:
        ratio_noprop_plot="analysis/ratio_percent_to_percent_noproperties_fastextendcompare.png",
        ratio_wprop_plot="analysis/ratio_percent_to_percent_withproperties_fastextendcompare.png",
        varying_plot="analysis/varying_dataset_size_fastextendcompare.png",
        ratio_noprop_summary_per_dataset="analysis/fastextend_comparison_ratio_noproperties_summary_per_dataset.csv",
        ratio_noprop_summary_per_dataset_mols="analysis/fastextend_comparison_ratio_noproperties_summary_per_dataset_mols.csv",
        ratio_wprop_summary_per_dataset="analysis/fastextend_comparison_ratio_withproperties_summary_per_dataset.csv",
        ratio_wprop_summary_per_dataset_mols="analysis/fastextend_comparison_ratio_withproperties_summary_per_dataset_mols.csv",
        varying_summary_per_dataset_mols="analysis/fastextend_comparison_varying_dataset_summary_per_dataset_mols.csv",
        varying_summary_per_dataset_size_mols="analysis/fastextend_comparison_varying_dataset_summary_per_dataset_size_mols.csv",
    params:
        include_frag="--include-fragmentation" if config.get("include_fragmentation", False) else ""
    log:
        stdout="logs/analysis/fastextend_comparison_analysis.out",
        stderr="logs/analysis/fastextend_comparison_analysis.err"
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} \
            --ratio-noprop-nofe {input.ratio_noprop_nofe} \
            --ratio-noprop-fe {input.ratio_noprop_fe} \
            --ratio-wprop-nofe {input.ratio_wprop_nofe} \
            --ratio-wprop-fe {input.ratio_wprop_fe} \
            --varying-nofe {input.varying_nofe} \
            --varying-fe {input.varying_fe} \
            --ratio-noprop-plot {output.ratio_noprop_plot} \
            --ratio-wprop-plot {output.ratio_wprop_plot} \
            --varying-plot {output.varying_plot} \
            --ratio-noprop-summary-per-dataset {output.ratio_noprop_summary_per_dataset} \
            --ratio-noprop-summary-per-dataset-mols {output.ratio_noprop_summary_per_dataset_mols} \
            --ratio-wprop-summary-per-dataset {output.ratio_wprop_summary_per_dataset} \
            --ratio-wprop-summary-per-dataset-mols {output.ratio_wprop_summary_per_dataset_mols} \
            --varying-summary-per-dataset-mols {output.varying_summary_per_dataset_mols} \
            --varying-summary-per-dataset-size-mols {output.varying_summary_per_dataset_size_mols} \
            --colour-config {input.dataset_presentation_config} \
            --plot-style-config {input.plot_style_config} \
            {params.include_frag} \
            > {log.stdout} 2> {log.stderr}
        """


# Rule for analyzing and plotting ratio_percent_to_percent experiment results
rule analyze_ratio_percent_to_percent:
    input:
        results=lambda wildcards: helpers.get_all_ratio_percent_to_percent_files(wildcards, config, summary=False),
        summaries=lambda wildcards: helpers.get_all_ratio_percent_to_percent_files(wildcards, config, summary=True),
        script=workflow.source_path("../../../../scripts/experiment_evaluation/analyze_and_plot_ratio_percent_to_percent_exp.py"),
        dataset_presentation_config=workflow.source_path("../../config/dataset_renaming_and_colouring.yaml"),
        plot_style_config=workflow.source_path("../../config/plot_style.yaml")
    output:
        ratio_csv="analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_ratio.csv",
        raw_csv="analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_raw.csv",
        summary_ratio_coarse="analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_summary_stats_iterative_ratio_Dataset.csv",
        summary_ratio_detail="analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_summary_stats_iterative_ratio_Dataset_Mols_Integrated_Value.csv",
        summary_memory_coarse="analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_summary_stats_memory_ratio_Dataset.csv",
        summary_memory_detail="analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_summary_stats_memory_ratio_Dataset_Mols_Integrated_Value.csv",
        runtime_plot="analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_runtime_plot.png",
        memory_plot="analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_memory_plot.png"
    params:
        results_folder="ratio_percent_to_percent/",
        withprop=lambda wildcards: "--withprop" if "withproperties" in wildcards.with_properties else "",
        fastextend=lambda wildcards: "--fastextend" if "withfastextend" in wildcards.fast_extend else "",
        include_frag="--include-fragmentation" if config.get("include_fragmentation", False) else "",
        summary_stats_output_template=lambda wildcards: f"analysis/ratio_percent_to_percent_{wildcards.fast_extend}_{wildcards.with_properties}_summary_stats",
        # Dataset-specific plots are emitted as side outputs using these templates.
        runtime_dataset_plot_template=lambda wildcards: f"analysis/ratio_percent_to_percent_{wildcards.fast_extend}_{wildcards.with_properties}_runtime_plot",
        memory_dataset_plot_template=lambda wildcards: f"analysis/ratio_percent_to_percent_{wildcards.fast_extend}_{wildcards.with_properties}_memory_plot"
    log:
        stdout="logs/analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_analysis.out",
        stderr="logs/analysis/ratio_percent_to_percent_{fast_extend}_{with_properties}_analysis.err"
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} {params.results_folder} {output.ratio_csv} {output.raw_csv} {output.runtime_plot} {output.memory_plot} \
            {params.withprop} \
            {params.fastextend} \
            {params.include_frag} \
            --runtime-dataset-plot-template {params.runtime_dataset_plot_template} \
            --memory-dataset-plot-template {params.memory_dataset_plot_template} \
            --summary-stats-output-template {params.summary_stats_output_template} \
            --colour-config {input.dataset_presentation_config} \
            --plot-style-config {input.plot_style_config} \
            > {log.stdout} 2> {log.stderr}
        """