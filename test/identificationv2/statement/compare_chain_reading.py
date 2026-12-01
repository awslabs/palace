# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2 (S3; design note 10.2 G13, 11.1 S3): compare a C++ reading of a set (the bridge's
columns: a directory of .npy files, or an .npz) with the pinned file's asset (dump_chain_reading.py /
dump_stage_a.py), column by column (asset_layout.py's names): every column of the asset must be present with its
dtype; DISCRETE fields (integers, flags, codes, every '.off') EXACT; F fields (a first-order factor: the last name part
starts with 'F') within 1e-9 relative; every other float (a key, a position) within tau absolute (default 1e-7, the
page's compare); NaN where NaN. Columns of the C++ side the asset does not hold are listed, not compared.
  python compare_chain_reading.py <asset .npz> <C++ columns> [--tau=1e-7] [--json=<out.json>]
Exit 0 when every column passes, 1 otherwise. Not run by CTest; numpy only."""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import asset_layout as AL  # noqa: E402

REL_F = 1e-9


def kind(name):
    last = name.split(".")[-2] if name.endswith(".none") else name.split(".")[-1]
    return "F" if last.startswith("F") and not name.endswith((".off", ".none")) else "key"


def compare(name, a, b, tau):
    """one column: (ok, the number of elements that differ, the largest difference)."""
    if a.dtype != b.dtype or a.shape != b.shape:
        return False, -1, float("inf")
    if a.dtype.kind != "f":
        bad = a != b
        return not bad.any(), int(bad.sum()), float(bad.any())
    eq = (a == b) | (np.isnan(a) & np.isnan(b))
    with np.errstate(invalid="ignore", over="ignore"):
        d = np.where(eq, 0.0, np.abs(a - b))
        lim = REL_F * np.maximum(np.abs(a), np.abs(b)) if kind(name) == "F" else np.full(a.shape, tau)
        bad = ~eq & ~(d <= lim)
    return not bad.any(), int(bad.sum()), float(np.nanmax(d, initial=0.0))


def main():
    ref, test = AL.load(sys.argv[1]), AL.load(sys.argv[2])
    tau = next((float(a[6:]) for a in sys.argv[3:] if a.startswith("--tau=")), 1e-7)
    out = next((a[7:] for a in sys.argv[3:] if a.startswith("--json=")), None)
    rows, fails = [], 0
    for name in sorted(ref):
        if name not in test:
            rows.append(dict(column=name, ok=False, why="absent from the C++ columns"))
            fails += 1
            continue
        ok, n, dmax = compare(name, ref[name], test[name], tau)
        rows.append(dict(column=name, ok=ok, kind=kind(name), n=int(ref[name].size), differ=n, max_diff=dmax))
        fails += not ok
    extra = sorted(set(test) - set(ref))
    summary = dict(columns=len(ref), failed=fails, extra_cpp_columns=extra, tau=tau, rel_F=REL_F)
    for r in rows:
        if not r["ok"]:
            print("FAIL", json.dumps(r))
    print(json.dumps(summary))
    if out:
        with open(out, "w") as f:
            json.dump(dict(summary=summary, rows=rows), f, indent=1)
    return 0 if fails == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
