"""
Rule for comparing calculate_chembl and extend_chembl benchmark results
"""

rule compare_benchmark_resources:
    """
    Group the calculate_chembl and extend_chembl overview tables into
    comparable calculation-stage categories and plot wallclock runtime and
    peak memory usage side by side.
    """
    input:
        full_overview_table=config["full_overview_table"],
        extend_overview_table=config["extend_overview_table"],
        plot_config=workflow.source_path("../../config/benchmark_comparison_plots.yaml"),
        script=workflow.source_path("../../../../scripts/experiment_evaluation/analyze_and_plot_benchmark_comparison.py")
    output:
        wallclock_plot="chembl_runtime_compare_wallclock.png",
        memory_plot="chembl_runtime_compare_max_rss.png",
        full_step_summary="chembl_fullcalc_step_counts_summary.csv",
        extend_step_summary="chembl_extcalc_step_counts_summary.csv",
        calc_step_aggregates="chembl_calc_step_aggregates.csv",
        comparison_summary="chembl_benchmark_comparison_summary.csv"
    log:
        stdout="logs/compare_benchmark_resources.out.log",
        stderr="logs/compare_benchmark_resources.err.log"
    conda:
        config["conda_env"]
    shell:
        """
        python {input.script} \
            --full-overview-table {input.full_overview_table} \
            --extend-overview-table {input.extend_overview_table} \
            --plot-config {input.plot_config} \
            --wallclock-plot {output.wallclock_plot} \
            --memory-plot {output.memory_plot} \
            --full-step-summary {output.full_step_summary} \
            --extend-step-summary {output.extend_step_summary} \
            --calc-step-aggregates {output.calc_step_aggregates} \
            --comparison-summary {output.comparison_summary} \
            > {log.stdout} 2> {log.stderr}
        """
