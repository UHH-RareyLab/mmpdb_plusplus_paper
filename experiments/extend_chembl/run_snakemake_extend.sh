#!/bin/bash
# Script to run the ChEMBL MMPDB extension Snakemake workflow
#
# Usage: ./run_snakemake_extend.sh [snakemake_options]
#
# Examples:
#   ./run_snakemake_extend.sh -n              # Dry run
#   ./run_snakemake_extend.sh --forceall      # Force rerun all rules
#   ./run_snakemake_extend.sh -j 4            # Run with 4 cores

# Change to the directory where this script is located
# This allows the script to be run from anywhere
# dirname gets the script's directory, cd changes to it, pwd returns the absolute path
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"
cd "$SCRIPT_DIR"

echo "Activating virtual environment..."
source <REPO_ROOT>/.venv/bin/activate

echo "Running Snakemake workflow..."
snakemake --snakefile workflow/Snakefile --use-conda --rerun-incomplete --cores 1 --configfile config/extend_config.yaml --resources exclusive_access=1 --max-jobs-per-timespan "1/60s" "$@"
status=$?

# Email notification (set SNAKEMAKE_NOTIFY_EMAIL to your address to enable)
if [ -z "$SNAKEMAKE_NOTIFY_EMAIL" ]; then
    echo "Note: set SNAKEMAKE_NOTIFY_EMAIL to your address to receive success/failure emails."
elif [ $status -eq 0 ]; then
    mail -s "[SUCCESS] snakemake extend_chembl" "$SNAKEMAKE_NOTIFY_EMAIL" <<< "extend_chembl workflow finished successfully."
else
    mail -s "[FAILURE] snakemake extend_chembl (exit $status)" "$SNAKEMAKE_NOTIFY_EMAIL" <<< "extend_chembl workflow failed with exit code $status."
fi

echo "Deactivating virtual environment..."
deactivate
