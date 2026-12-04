#!/bin/bash
# Script to run the runtime experiments Snakemake workflow
#
# Usage: ./run_snakemake.sh [snakemake_options]
#
# Examples:
#   ./run_snakemake.sh -n                    # Dry run
#   ./run_snakemake.sh -j 4                  # Run with 4 cores
#   ./run_snakemake.sh --forceall            # Force rerun all rules

# Change to the directory where this script is located
# This allows the script to be run from anywhere
# dirname gets the script's directory, cd changes to it, pwd returns the absolute path
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"
cd "$SCRIPT_DIR"

echo "Activating virtual environment..."
source <REPO_ROOT>/.venv/bin/activate

echo "Running Snakemake workflow..."
snakemake --snakefile workflow/Snakefile --use-conda --rerun-incomplete --configfile config/config.yaml --cores 1 --resources mem_mb=120000 exclusive_access=1 "$@"
status=$?

# Email notification (set SNAKEMAKE_NOTIFY_EMAIL to your address to enable)
if [ -z "$SNAKEMAKE_NOTIFY_EMAIL" ]; then
    echo "Note: set SNAKEMAKE_NOTIFY_EMAIL to your address to receive success/failure emails."
elif [ $status -eq 0 ]; then
    mail -s "[SUCCESS] snakemake runtime_vardataset" "$SNAKEMAKE_NOTIFY_EMAIL" <<< "runtime_vardataset workflow finished successfully."
else
    mail -s "[FAILURE] snakemake runtime_vardataset (exit $status)" "$SNAKEMAKE_NOTIFY_EMAIL" <<< "runtime_vardataset workflow failed with exit code $status."
fi

echo "Deactivating virtual environment..."
deactivate
