# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2 (S3; design note 10.2 G13, 11.1 S3): compare a C++ reading of a set (the bridge's
columns: a directory of .npy files, or an .npz) with the pinned file's asset (dump_chain_reading.py /
dump_stage_a.py), column by column (asset_layout.py's names): every column of the asset must be present with its
dtype; DISCRETE fields (integers, flags, codes, every '.off') EXACT; F fields (a first-order factor: the last name part
starts with 'F') within 1e-9 relative; every other float (a key, a position) within tau absolute (default 1e-7, the
page's compare); NaN where NaN; a factor formed at a maximum of keys (F_Cmax, chain_g.F_pk, runs.F_cores, runs.F_gaps)
also passes as the pinned F of any station whose key is within tau of the maximum (RULING P2-R12: each such tie is
printed and counted). Columns of the C++ side the asset does not hold are listed, not compared.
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
    """one column: (ok, the number of elements that differ, the largest difference, the elements that differ)."""
    if a.dtype != b.dtype or a.shape != b.shape:
        return False, -1, float("inf"), None
    if a.dtype.kind != "f":
        bad = a != b
        return not bad.any(), int(bad.sum()), float(bad.any()), bad
    eq = (a == b) | (np.isnan(a) & np.isnan(b))
    with np.errstate(invalid="ignore", over="ignore"):
        d = np.where(eq, 0.0, np.abs(a - b))
        lim = REL_F * np.maximum(np.abs(a), np.abs(b)) if kind(name) == "F" else np.full(a.shape, tau)
        bad = ~eq & ~(d <= lim)
    return not bad.any(), int(bad.sum()), float(np.nanmax(d, initial=0.0)), bad


# RULING P2-R12 (the one rule, as test-identificationv2reading.cpp's AtomsCompare::AtMax): a factor the pinned file forms
# as the F at the maximum of computed keys (_f_at_max [10ah:181-184]: F_Cmax at C's minimum, a node group's peak
# chain_g.F_pk, a run's cores runs.F_cores and gaps runs.F_gaps) is equal when it is, within 1e-9 relative, the pinned F
# of ANY candidate whose key (the pinned file's) is within tau of their maximum; every such tie is counted and listed.
AT_MAX = ("F_Cmax", "chain_g.F_pk", "runs.F_cores", "runs.F_gaps")


def _row(ref, name, c):
    """row c of a ragged column (its '.off')"""
    o = ref[name + ".off"]
    return ref[name][o[c]:o[c + 1]]


def _owner(off, j):
    """the row of a ragged column that holds element j"""
    return int(np.searchsorted(off, j, side="right")) - 1


def _candidates(ref, name, j):
    """(keys, F) of the stations the pinned file took element j of an AT_MAX column at the maximum of (None: no form)"""
    if name == "F_Cmax":
        return -_row(ref, "C", j), _row(ref, "F_C", j)
    if name == "chain_g.F_pk":
        c, idx = _owner(ref["chain_g.off"], j), _row(ref, "chain_g.idx", j)
        phi, F = _row(ref, "PhiV", c), _row(ref, "FPhiV", c)
        idx = idx[(idx < len(phi)) & (idx < len(F))]
        return ref["chain_g.sign"][j] * phi[idx], F[idx]
    col = "runs.F_cores" if name == "runs.F_cores" else "runs.F_gaps"
    r = _owner(ref[col + ".off"], j)
    q, c = j - ref[col + ".off"][r], _owner(ref["runs.off"], r)
    C, FC, hi, ns = _row(ref, "C", c), _row(ref, "F_C", c), _row(ref, "hi", c), len(_row(ref, "st", c))
    i0, i1 = int(ref["runs.i0"][r]), int(ref["runs.i1"][r])
    idx = [i0] if i0 < ns and i1 < ns else []
    while idx and idx[-1] != i1:
        idx.append((idx[-1] + 1) % ns)
    cores = []   # positions in idx of each run of hi
    for p in range(len(idx)):
        if hi[idx[p]] and (p == 0 or not hi[idx[p - 1]]):
            cores.append([p, p])
        if hi[idx[p]]:
            cores[-1][1] = p
    n_cores, n_gaps = (np.diff(ref[k + ".off"][r:r + 2])[0] for k in ("runs.F_cores", "runs.F_gaps"))
    if len(cores) != n_cores or n_gaps + 1 != max(len(cores), 1):
        return None
    idx = np.asarray(idx, np.int64)
    if name == "runs.F_cores":
        p = idx[cores[q][0]:cores[q][1] + 1]
        return C[p], FC[p]
    p = idx[cores[q][1] + 1:cores[q + 1][0]]
    return -C[p], FC[p]


def at_max_ties(ref, name, got, bad, tau):
    """P2-R12 on the elements bad of an AT_MAX column: (the ties accepted, each listed; the elements still failing)"""
    def near(x, y):
        return x == y or abs(x - y) <= REL_F * max(abs(x), abs(y))
    ties, left = [], 0
    for j in np.flatnonzero(bad).tolist():
        cand = _candidates(ref, name, j)
        keys, F = cand if cand is not None else (np.zeros(0), np.zeros(0))
        kmax = float(np.max(keys)) if len(keys) else 0.0
        hit = [i for i in range(len(keys)) if abs(keys[i] - kmax) <= tau and near(float(got[j]), float(F[i]))]
        if not hit:
            left += 1
            continue
        i, want = hit[0], float(ref[name][j])
        ties.append(dict(column=name, element=j, station=i, keys=[kmax, float(keys[i])], F=[want, float(F[i])],
                         F_ratio=max(want, float(got[j])) / min(want, float(got[j]))))
    return ties, left


def main():
    ref, test = AL.load(sys.argv[1]), AL.load(sys.argv[2])
    tau = next((float(a[6:]) for a in sys.argv[3:] if a.startswith("--tau=")), 1e-7)
    out = next((a[7:] for a in sys.argv[3:] if a.startswith("--json=")), None)
    rows, fails, ties = [], 0, []
    for name in sorted(ref):
        if name not in test:
            rows.append(dict(column=name, ok=False, why="absent from the C++ columns"))
            fails += 1
            continue
        ok, n, dmax, bad = compare(name, ref[name], test[name], tau)
        found = []
        if not ok and name in AT_MAX and bad is not None:
            found, left = at_max_ties(ref, name, test[name], bad, tau)
            ok, ties = left == 0, ties + found
        rows.append(dict(column=name, ok=ok, kind=kind(name), n=int(ref[name].size), differ=n, max_diff=dmax,
                         ties=len(found)))
        fails += not ok
    extra = sorted(set(test) - set(ref))
    summary = dict(columns=len(ref), failed=fails, extra_cpp_columns=extra, tau=tau, rel_F=REL_F,
                   ties_at_a_maximum=len(ties))
    for t in ties:
        print("TIE (P2-R12)", json.dumps(t))
    for r in rows:
        if not r["ok"]:
            print("FAIL", json.dumps(r))
    print(json.dumps(summary))
    if out:
        with open(out, "w") as f:
            json.dump(dict(summary=summary, rows=rows, ties=ties), f, indent=1)
    return 0 if fails == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
