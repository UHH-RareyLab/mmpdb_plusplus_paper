#!/usr/bin/env python3
"""
Rebuild a Playbook ChEMBL input SMILES file from the public ChEMBL SDF and a list of
ChEMBL IDs.

The molecules of the paper runs were selected by a filtering pipeline that cannot be
published; the selected IDs are shipped in data/chembl_ids/. For each of them this script
writes the RDKit canonical SMILES of the largest fragment of the SDF structure. ChEMBL draws
sulfoxides and sulfoximines charge-separated ([S+]-[O-]); they are written as S=O, as in the
SMILES of the paper runs.

Listed molecules RDKit cannot read are dropped and logged (one in 2 million for ChEMBL34/35).
The output is written in SDF order, which is the order of the shipped ID lists, and only
renamed to its final path once every listed ID was found in that order.

The main process splits the SDF text into records and sends the listed ones in batches to
joblib workers, which parse them; parsing is the expensive part (~20 min single-core per
release).
"""

import argparse
import gzip
from collections.abc import Iterable, Iterator, Sequence
from itertools import batched
from pathlib import Path

import rdkit
from joblib import Parallel, delayed
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

CHEMBL_ID_TAG = "> <chembl_id>\n"
BATCH_SIZE = 10_000


# ============================================================================
# OPERATORS: Pure functions with no I/O or side effects
# ============================================================================


def _chembl_id(record: str) -> str:
    return record.split(CHEMBL_ID_TAG, 1)[1].split("\n", 1)[0].strip()


def _uncharge_sulfur_oxides(mol: Chem.Mol) -> tuple[Chem.Mol, int]:
    """
    Turn every [S+]-[O-] (terminal O) into S=O. Returns the molecule and the number of bonds changed.
    Molecules without such a bond are returned as they are: copying and re-sanitizing every
    molecule took a third of the total runtime, for the ~0.3 % that change.
    """
    matches = []
    for bond in mol.GetBonds():
        sulfur, oxygen = bond.GetBeginAtom(), bond.GetEndAtom()
        if sulfur.GetSymbol() == "O":
            sulfur, oxygen = oxygen, sulfur
        if (
            bond.GetBondType() == Chem.BondType.SINGLE
            and sulfur.GetSymbol() == "S" and sulfur.GetFormalCharge() == 1
            and oxygen.GetSymbol() == "O" and oxygen.GetFormalCharge() == -1 and oxygen.GetDegree() == 1
        ):
            matches.append((bond.GetIdx(), sulfur.GetIdx(), oxygen.GetIdx()))
    if not matches:
        return mol, 0
    mol = Chem.RWMol(mol)
    for bond_idx, sulfur_idx, oxygen_idx in matches:
        mol.GetBondWithIdx(bond_idx).SetBondType(Chem.BondType.DOUBLE)
        mol.GetAtomWithIdx(sulfur_idx).SetFormalCharge(0)
        mol.GetAtomWithIdx(oxygen_idx).SetFormalCharge(0)
    Chem.SanitizeMol(mol)
    return mol.GetMol(), len(matches)


def _smiles_batch(records: Sequence[str]) -> list[tuple[str, str | None, int]]:
    """
    Worker function. Returns (chembl_id, SMILES or None if RDKit cannot read the record, number
    of sulfur oxides uncharged) per record. Silences RDKit and creates the fragment chooser
    itself: joblib workers are fresh processes, and RDKit objects cannot be sent to them.
    """
    RDLogger.DisableLog("rdApp.*")
    chooser = rdMolStandardize.LargestFragmentChooser()
    results = []
    for record in records:
        mol = Chem.MolFromMolBlock(record)
        if mol is None:
            results.append((_chembl_id(record), None, 0))
            continue
        fragment, changed = _uncharge_sulfur_oxides(chooser.choose(mol))
        results.append((_chembl_id(record), Chem.MolToSmiles(fragment), changed))
    return results


# ============================================================================
# INTEGRATORS: Functions that handle I/O and orchestrate operators
# ============================================================================


def _read_ids(ids_path: Path) -> list[str]:
    with gzip.open(ids_path, "rt") as handle:
        return [line.strip() for line in handle]


def _sdf_records(sdf_path: Path) -> Iterator[str]:
    with gzip.open(sdf_path, "rt") as handle:
        lines = []
        for line in handle:
            lines.append(line)
            if line.startswith("$$$$"):
                yield "".join(lines)
                lines = []


def _listed_batches(records: Iterable[str], wanted: set[str]) -> Iterator[tuple[str, ...]]:
    return batched((record for record in records if _chembl_id(record) in wanted), BATCH_SIZE)


def _write_smiles(sdf_path: Path, ids: Sequence[str], output_path: Path, jobs: int) -> None:
    partial_path = output_path.with_name(output_path.name + ".partial")
    batches = _listed_batches(_sdf_records(sdf_path), wanted=set(ids))
    results = Parallel(n_jobs=jobs, return_as="generator")(delayed(_smiles_batch)(batch) for batch in batches)
    found, dropped, num_written, num_uncharged = [], [], 0, 0
    with gzip.open(partial_path, "wt") as out:
        out.write("smiles\tchembl_id\n")
        for batch in results:
            for chembl_id, smiles, changed in batch:
                found.append(chembl_id)
                if smiles is None:
                    dropped.append(chembl_id)
                    continue
                out.write(f"{smiles}\t{chembl_id}\n")
                num_written += 1
                num_uncharged += changed > 0
            if len(found) % 250_000 < BATCH_SIZE:
                print(f"  {len(found)} / {len(ids)} listed molecules processed", flush=True)

    print(f"Molecules written: {num_written} (sulfur oxides uncharged in {num_uncharged})")
    print(f"Listed molecules dropped (not readable by RDKit): {len(dropped)} {dropped}")
    if found != list(ids):
        missing = set(ids) - set(found)
        partial_path.unlink()
        raise RuntimeError(
            f"Invariant violated: listed IDs found in the SDF != ID list ({len(missing)} missing, "
            f"e.g. {sorted(missing)[:3]} - wrong SDF?), or the order differs"
        )
    print(f"Invariant: every listed ID found in the SDF, in list order ({len(ids)} IDs): OK")
    partial_path.rename(output_path)


def _validate_inputs(sdf_path: Path, ids_path: Path, output_path: Path) -> None:
    for path in (sdf_path, ids_path):
        if not path.is_file():
            raise FileNotFoundError(f"Input file not found: {path}")
    if not output_path.parent.is_dir():
        raise FileNotFoundError(f"Output directory not found: {output_path.parent}")


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Rebuild a ChEMBL input SMILES file (smiles<TAB>chembl_id, gzipped) from a ChEMBL SDF and an ID list."
    )
    parser.add_argument("sdf", type=Path, help="ChEMBL SDF from the ChEMBL FTP server (e.g. chembl_35.sdf.gz)")
    parser.add_argument("ids", type=Path, help="Gzipped list of ChEMBL IDs, one per line (data/chembl_ids/)")
    parser.add_argument("-o", "--output", type=Path, required=True, help="Output .smi.gz")
    parser.add_argument("-j", "--jobs", type=int, default=8, help="Number of worker processes (default: 8)")
    return parser.parse_args()


def main() -> None:
    args = parse_arguments()
    print(f"RDKit {rdkit.__version__}")
    _validate_inputs(args.sdf, args.ids, args.output)
    ids = _read_ids(args.ids)
    print(f"Read {len(ids)} ChEMBL IDs from {args.ids}")
    print(f"Writing SMILES of the listed molecules in {args.sdf} to {args.output} ({args.jobs} jobs)")
    _write_smiles(args.sdf, ids, args.output, jobs=args.jobs)


if __name__ == "__main__":
    main()
