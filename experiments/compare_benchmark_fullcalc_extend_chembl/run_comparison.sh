#!/bin/bash
# Script to run the benchmark comparison workflow
# Compares calculate_chembl and extend_chembl resource usage
#
# Usage: ./run_comparison.sh [config_file [snakemake_options]]
#
# Arguments:
#   config_file: Path of the config file, relative to this folder
#                Default: config/chembl35_vs_chembl34ext.yaml
#                Snakemake options require it, as the first argument is always the config file
#
# Examples:
#   ./run_comparison.sh config/chembl35_vs_chembl34ext.yaml -n              # Dry run
#   ./run_comparison.sh config/chembl35_vs_chembl34ext.yaml --forceall      # Force rerun all rules

# Change to the directory where this script is located
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"
cd "$SCRIPT_DIR"

# Get config name from first argument, default to config/chembl35_vs_chembl34ext.yaml
CONFIG=${1:-config/chembl35_vs_chembl34ext.yaml}
shift || true  # Remove first argument, continue if no args provided

echo "Activating virtual environment..."
source <REPO_ROOT>/.venv/bin/activate

echo "Running Snakemake workflow for benchmark comparison..."
echo "Using config: ${CONFIG}"
snakemake --snakefile workflow/Snakefile --use-conda --rerun-incomplete --configfile ${CONFIG} --cores 1 "$@"

echo "Deactivating virtual environment..."
deactivate
