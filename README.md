# MMPDB Iterative Experiments

Research project investigating the iterative MMPDB (Matched Molecular Pair Database) implementation. 

## Reproducing the paper results

1. Build the [ChEMBL files](#chembl) and fill `data/raw/` with the
   [benchmark datasets](#benchmark-datasets).
2. Replace the path placeholders once, from the repository root:

   ```bash
   grep -rl --exclude=README.md -e '<REPO_ROOT>' -e '<WORK_ROOT>' . | xargs -r sed -i -e "s|<REPO_ROOT>|$PWD|g" -e "s|<WORK_ROOT>|/path/to/node-local/scratch|g"
   ```

   `<WORK_ROOT>` holds the Snakemake working directories and temporary files. For the
   benchmarks it should be a node-local disk; the paper timings were measured on one.
3. Create the environment with `uv sync`. Every `run_*.sh` activates its `.venv`.
4. Run the experiments with their `run_*.sh` scripts. The databases are not shipped, so the
   ChEMBL experiments must run in this order:
   1. `calculate_chembl`: `run_snakemake_chembl34.sh` and `run_snakemake_chembl35.sh`
   2. `extend_chembl`: `run_snakemake_extend.sh` (reads the databases of both step-1 runs)
   3. `compare_benchmark_fullcalc_extend_chembl`: `run_comparison.sh` (reads the results of
      steps 1 and 2)

   `runtime_vardataset` (`run_snakemake.sh`) and `dataset_complexity_analysis`
   (`run_analysis.sh`) are independent of these.

### ChEMBL

The ChEMBL34 and ChEMBL35 molecule sets were selected with a filtering pipeline that cannot
be published. Instead, the repository ships the ChEMBL IDs of the selected molecules in
`data/chembl_ids/`, and `scripts/utils/build_chembl_smiles_from_ids.py` recreates the input
files from the public ChEMBL SDFs:

1. Download `chembl_34.sdf.gz` and `chembl_35.sdf.gz` from the ChEMBL FTP server
   (`https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_34/` and
   `.../chembl_35/`) into `data/raw/awale_playbook_chembl/chembldbs/`.
2. From the repository root:

   ```bash
   d=data/raw/awale_playbook_chembl/chembldbs
   uv run python scripts/utils/build_chembl_smiles_from_ids.py $d/chembl_34.sdf.gz data/chembl_ids/chembl34_ids.txt.gz -o $d/chembl34-sanitized-20251022.smi.gz
   uv run python scripts/utils/build_chembl_smiles_from_ids.py $d/chembl_35.sdf.gz data/chembl_ids/chembl35_ids.txt.gz -o $d/chembl-sanitized-20250916.smi.gz
   uv run python scripts/utils/build_chembl_smiles_from_ids.py $d/chembl_35.sdf.gz data/chembl_ids/chembl35_not_in_34_ids.txt.gz -o $d/chembl35_not_in_34_smiles.smi.gz
   ```

The script keeps the largest fragment of each molecule and outputs RDKit canonical SMILES.
One custom rule writes sulfoxides as `S=O` instead of ChEMBL's charge-separated `[S+][O-]`;
this was the largest source of difference to the input SMILES of the paper runs. After the input normalization of `mmpdb fragment`, more than
99.9 % of the recreated structures are identical to the input SMILES of the paper runs, so we expect no
relevant differences in the runtime measurements or the correctness results.

### Benchmark datasets

The benchmark workflows (`runtime_vardataset`, `dataset_complexity_analysis`) read the
public datasets below from `data/raw/datasets_for_paper_runtime_evals/`. Save each dataset
there unchanged under the filename in the table; the workflows do all preprocessing (column
selection, deduplication, HERG-C sampling).

Download the TDC and Polaris datasets with their Python packages (latest versions as of
December 2026: `PyTDC` 1.1.15, `polaris-lib` 0.13.0) and save the returned table as CSV.
`PyTDC` conflicts with the project environment, so install it in a separate one. The paper
runs used ASAP without its last row (`ASAP-0032605`, 1,327 of 1,328 rows).

| Short form | Source | Filename |
|---|---|---|
| TOST | Tosstorff et al. 2022, doi:10.1007/s10822-022-00478-x | `Tosstorff_Roche_pIC50_PDE10A.csv` |
| ASAP | Polaris `asap-discovery/antiviral-potency-2025-unblinded` | `ASAP_AntiviralPotency_pIC50.csv` |
| LIPO | MoleculeNet Lipophilicity (`Lipophilicity.csv`) | `Wenlock_AstraZeneca_logD.csv` |
| LD50 | TDC `Tox(name="LD50_Zhu")` | `Zhu_Tox21_LD50.csv` |
| HLM | Fang et al. 2023, doi:10.1021/acs.jcim.3c00160 | `Fang_Biogen_HLM_MDR1MDCK_Solu_RLM_hPPB_rPPB.csv` |
| HERG-K | TDC `Tox(name="hERG_Karim")` | `Karim_hERG_binInhib.csv` |
| HERG-C | TDC `Tox(name="herg_central", label_name="hERG_inhib")` | `Du_hERGCentral_binInhib.csv` |

## Project Organization

```
├── data/chembl_ids/        # ChEMBL IDs of the Playbook molecule sets (see above)
├── data/raw/               # Input data (see above)
├── experiments/            # One Snakemake workflow per experiment
│   └── <experiment>/
│       ├── config/         # Run configurations
│       ├── workflow/       # Snakefile, rules, conda environments
│       ├── results/        # Results of the paper runs (without databases)
│       └── run_*.sh        # Entry points
├── notebooks/              # Original creation of chembl35_not_in_34_smiles.smi.gz (source of its ID list)
├── scripts/                # Scripts called by the workflow rules
│   ├── correctness_tests/
│   ├── experiment_evaluation/
│   ├── runtime_measurements/
│   └── utils/
├── src/mmpdb_iterative_experiments/  # Python package shared by the scripts
└── pyproject.toml, uv.lock           # Environment of the run scripts (uv)
```

## Experiments

- `calculate_chembl`: full MMPA calculation of ChEMBL34 and ChEMBL35
- `extend_chembl`: extension of the ChEMBL34 results to ChEMBL35, compared with the full ChEMBL35 calculation
- `compare_benchmark_fullcalc_extend_chembl`: runtime and memory of full calculation vs. extension for ChEMBL
- `runtime_vardataset`: runtime and memory benchmarks of the extension mode on the benchmark datasets
- `dataset_complexity_analysis`: MMPA database complexity analysis of the benchmark datasets
