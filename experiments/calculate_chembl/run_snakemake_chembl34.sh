#!/bin/bash
# Script to run the ChEMBL MMPDB calculation Snakemake workflow
#
# Usage: ./run_snakemake_chembl34.sh [snakemake_options]
#
# Examples:
#   ./run_snakemake_chembl34.sh -n              # Dry run
#   ./run_snakemake_chembl34.sh --forceall      # Force rerun all rules
#   ./run_snakemake_chembl34.sh -j 4            # Run with 4 cores

# Change to the directory where this script is located
# This allows the script to be run from anywhere
# dirname gets the script's directory, cd changes to it, pwd returns the absolute path
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"
cd "$SCRIPT_DIR"

echo "Activating virtual environment..."
source <REPO_ROOT>/.venv/bin/activate

echo "Running Snakemake workflow..."
snakemake --snakefile workflow/Snakefile --use-conda --rerun-incomplete --configfile config/chembl34_config.yaml --cores 1 --resources mem_mb=120000 exclusive_access=1 --local-cores 1 --max-jobs-per-timespan "1/1s" "$@"
status=$?

# Email notification (set SNAKEMAKE_NOTIFY_EMAIL to your address to enable)
if [ -z "$SNAKEMAKE_NOTIFY_EMAIL" ]; then
    echo "Note: set SNAKEMAKE_NOTIFY_EMAIL to your address to receive success/failure emails."
elif [ $status -eq 0 ]; then
    mail -s "[SUCCESS] snakemake chembl34" "$SNAKEMAKE_NOTIFY_EMAIL" <<< "chembl34 workflow finished successfully."
else
    mail -s "[FAILURE] snakemake chembl34 (exit $status)" "$SNAKEMAKE_NOTIFY_EMAIL" <<< "chembl34 workflow failed with exit code $status."
fi

echo "Deactivating virtual environment..."
deactivate
