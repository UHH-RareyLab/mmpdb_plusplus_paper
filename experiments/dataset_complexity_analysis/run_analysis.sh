#!/bin/bash
# Script to run the MMPA Database Complexity Analysis Snakemake workflow
#
# Usage: ./run_analysis.sh [snakemake_options]
#
# Examples:
#   ./run_analysis.sh -n              # Dry run
#   ./run_analysis.sh --forceall      # Force rerun all rules
#   ./run_analysis.sh -j 4            # Run with 4 cores

# Change to the directory where this script is located
# This allows the script to be run from anywhere
# dirname gets the script's directory, cd changes to it, pwd returns the absolute path
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"
cd "$SCRIPT_DIR"

echo "Activating virtual environment..."
source <REPO_ROOT>/.venv/bin/activate

echo "Running Snakemake workflow..."
snakemake --snakefile workflow/Snakefile --use-conda --rerun-incomplete --configfile config/config.yaml --cores 1 --resources mem_mb=120000 --local-cores 1 "$@"

echo "Deactivating virtual environment..."
deactivate