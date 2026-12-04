#!/bin/bash
# Script to visualize the Snakemake DAG

# Change to the directory where this script is located
# This allows the script to be run from anywhere
# dirname gets the script's directory, cd changes to it, pwd returns the absolute path
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"
cd "$SCRIPT_DIR"

# Activate virtual environment (located at project root)
source <REPO_ROOT>/.venv/bin/activate

# Generate rule graph visualization
# This will create a rule_graph.svg file showing the workflow structure
snakemake --snakefile workflow/Snakefile --rulegraph --configfile config/chembl34_config.yaml | dot -Tsvg > results/rule_graph.svg

echo "Rule graph visualization saved to results/rule_graph.svg"

# Deactivate virtual environment
deactivate
