#!/usr/bin/env python3
"""
Diff all *_summary.csv files between two folders (only same-name pairs).
The full report is written to the output file given with -o.

Exit codes: 0 = all identical, 1 = differences found, 2 = usage error.
"""

import argparse
import difflib
import sys
from contextlib import redirect_stdout
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Diff all *_summary.csv files between two folders (only same-name pairs)."
    )
    parser.add_argument("folder_a", type=Path)
    parser.add_argument("folder_b", type=Path)
    parser.add_argument("-o", "--output", type=Path, required=True,
                        help="File to write the diff report to")
    args = parser.parse_args()

    with args.output.open("w") as out, redirect_stdout(out):
        files_a = sorted(args.folder_a.glob("*_summary.csv"))
        names_a = {p.name for p in files_a}
        names_b = {p.name for p in args.folder_b.glob("*_summary.csv")}

        n_identical = 0
        n_different = 0
        n_only_a = 0

        print(f"Diffing *_summary.csv files: {args.folder_a} vs {args.folder_b}")
        print()

        for file_a in files_a:
            if file_a.name not in names_b:
                print(f"Only in A: {file_a.name}")
                n_only_a += 1
                continue

            file_b = args.folder_b / file_a.name
            diff = list(
                difflib.unified_diff(
                    file_a.read_text().splitlines(),
                    file_b.read_text().splitlines(),
                    fromfile=str(file_a),
                    tofile=str(file_b),
                    lineterm="",
                )
            )

            print("=" * 44)
            print(f"Diff: {file_a.name}")
            print("=" * 44)
            if diff:
                n_different += 1
                print("\n".join(diff))
            else:
                n_identical += 1
                print("identical")
            print()

        n_only_b = len(names_b - names_a)
        for name in sorted(names_b - names_a):
            print(f"Only in B: {name}")

        n_common = n_identical + n_different
        print("-" * 44)
        print(f"Summary: {n_common} common files diffed ({n_identical} identical, {n_different} different)")
        print(f"         {n_only_a} only in A, {n_only_b} only in B")

    return 1 if n_different > 0 else 0


if __name__ == "__main__":
    sys.exit(main())

