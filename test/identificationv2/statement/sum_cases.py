# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, shared commit S4 (rulings P2-R10, P2-R11): NUMPY'S OWN SUMS AND EXTREMA over sizes,
for the shared kernels' unit cases (Sum in its orders, NumpyMaximum / NumpyMinimum, FRun). Seven data sets drawn by
splitmix64 (the unit case draws the same values bit for bit: draws() below), sizes n = 0..400: numpy's np.sum of each
(a contiguous float64 line), np.max and np.min of the mixed, mixed-zero and NaN sets (n >= 1), and the pinned file's own
_f_run [10ah:187-198] over m = 2..400 nodes with one gap (its np.sum(Fi[k] + Fo[k]) branch). Floats as float.hex.
  python sum_cases.py <proofs dir> <out.json>
Not run by CTest; the rule lane's Python and numpy, single-threaded (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1)."""
import hashlib
import json
import math
import os
import sys

MASK = (1 << 64) - 1
SETS = ("positive", "mixed", "cancel", "tinyhuge", "negzero", "mixzero", "nan")
EXTREMA_SETS = ("mixed", "mixzero", "nan")
SIZES = 401


def splitmix64(state):
    state = (state + 0x9E3779B97F4A7C15) & MASK
    z = ((state ^ (state >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return state, z ^ (z >> 31)


def draws(name, n):
    """n values of a set: the stream starts at state (set index << 32) + n; a value takes two draws z, y; u = the top 53
    bits of z / 2^53, m = (u + u) - 1 (exact)."""
    state, out = (SETS.index(name) << 32) + n, []
    for i in range(n):
        state, z = splitmix64(state)
        state, y = splitmix64(state)
        u = float(z >> 11) * 2.0 ** -53
        m = (u + u) - 1.0
        v = {"positive": u, "mixed": m, "cancel": math.ldexp(m, y % 86 - 30), "negzero": -0.0,
             "mixzero": -0.0 if z & 1 else 0.0}.get(name)
        if name == "tinyhuge":
            v = math.ldexp(float(1 + y % 8), -1074) if i % 7 == 0 else math.ldexp(m, y % 1961 - 960)
        elif name == "nan":
            v = float("nan") if i % 19 == 7 else m
        out.append(v)
    return out


def hx(v):
    return "nan" if math.isnan(v) else float(v).hex()


def main(proofs, out):
    os.environ.pop("GUARD19H_RECORD", None)
    sys.path.insert(0, proofs)
    import numpy as np
    import classify_r10a_h as S
    files = ("classify_r10a_h.py", "classify_r6_h.py", "guard_r19h.py")
    doc = dict(numpy=np.__version__, python=sys.version.split()[0], sizes=SIZES, sets=list(SETS),
               sha256={f: hashlib.sha256(open(os.path.join(proofs, f), "rb").read()).hexdigest() for f in files})
    line = {s: [np.array(draws(s, n), dtype=np.float64) for n in range(SIZES)] for s in SETS}
    doc["sum"] = {s: [hx(np.sum(a)) for a in line[s]] for s in SETS}
    doc["max"] = {s: [hx(np.max(a)) for a in line[s][1:]] for s in EXTREMA_SETS}
    doc["min"] = {s: [hx(np.min(a)) for a in line[s][1:]] for s in EXTREMA_SETS}
    Fi = np.array(draws("positive", SIZES))
    Fo = np.abs(np.array(draws("cancel", SIZES)))
    sel = [list(range(m // 2)) + list(range(m // 2 + 1, m + 1)) for m in range(2, SIZES)]
    doc["f_run"] = [hx(S._f_run(np.array(k), Fi, Fo, False)) for k in sel]
    with open(out + ".tmp", "w") as f:
        json.dump(doc, f, indent=0, sort_keys=True)
        f.write("\n")
    os.replace(out + ".tmp", out)
    print("%s: numpy %s, %d sets x %d sizes, %d _f_run cases" % (out, np.__version__, len(SETS), SIZES, len(sel)))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
