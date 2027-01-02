"""
Compare BEAST result CSVs against the committed reference output.

Usage:
    python .github/scripts/compare_reference.py RESULTS_DIR [REFERENCE_DIR]

REFERENCE_DIR defaults to tests/reference/example_data. Every *_results.csv in
the reference must exist in RESULTS_DIR with the same rows and columns.
Numeric columns are compared with a tight relative tolerance (small
floating-point differences between numpy/scipy versions are allowed); text
columns must match exactly. Exits 1 on any difference.

The reference is generated with the default seed (0) on example_data/. If a
change is meant to alter results, regenerate it (see CONTRIBUTING.md) and
explain the change in the pull request.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

RTOL = 1e-6
ATOL = 1e-9
# String repr of a dict whose values are also stored in their own columns;
# its formatting depends on the numpy version.
SKIP_COLUMNS = {"composite_stats"}


def compare_file(ref_path: Path, res_path: Path) -> list:
    problems = []
    ref = pd.read_csv(ref_path)
    res = pd.read_csv(res_path)
    if list(ref.columns) != list(res.columns):
        return [f"columns differ: {list(ref.columns)} vs {list(res.columns)}"]
    if len(ref) != len(res):
        return [f"row count differs: {len(ref)} vs {len(res)}"]
    for col in ref.columns:
        if col in SKIP_COLUMNS:
            continue
        a, b = ref[col], res[col]
        if pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
            a_val = a.to_numpy(dtype=float)
            b_val = b.to_numpy(dtype=float)
            close = np.isclose(a_val, b_val, rtol=RTOL, atol=ATOL, equal_nan=True)
            if not close.all():
                idx = np.flatnonzero(~close)
                with np.errstate(divide="ignore", invalid="ignore"):
                    rel = np.abs(a_val[idx] - b_val[idx]) / np.abs(a_val[idx])
                problems.append(
                    f"{col}: {idx.size} value(s) differ, first at row {idx[0]} "
                    f"({a_val[idx[0]]:.10g} vs {b_val[idx[0]]:.10g}), "
                    f"max relative difference {np.nanmax(rel):.3g}"
                )
        elif not a.fillna("").astype(str).equals(b.fillna("").astype(str)):
            row = int(np.flatnonzero(a.fillna("").astype(str) != b.fillna("").astype(str))[0])
            problems.append(f"{col}: text differs, first at row {row} ({a[row]!r} vs {b[row]!r})")
    return problems


def main() -> int:
    if len(sys.argv) not in (2, 3):
        print(__doc__)
        return 2
    results_dir = Path(sys.argv[1])
    reference_dir = Path(sys.argv[2]) if len(sys.argv) == 3 else Path("tests/reference/example_data")

    references = sorted(reference_dir.glob("*_results.csv"))
    if not references:
        print(f"::error::No reference files in {reference_dir}")
        return 1

    failed = False
    for ref_path in references:
        res_path = results_dir / ref_path.name
        if not res_path.exists():
            print(f"::error::{ref_path.name}: missing from {results_dir}")
            failed = True
            continue
        problems = compare_file(ref_path, res_path)
        if problems:
            failed = True
            for p in problems:
                print(f"::error::{ref_path.name}: {p}")
        else:
            print(f"ok  {ref_path.name}")

    if failed:
        print(
            "Results differ from the reference output. If this change is meant "
            "to alter results, regenerate the reference (see CONTRIBUTING.md) "
            "and explain the change in the pull request."
        )
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
