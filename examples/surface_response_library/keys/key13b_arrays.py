# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE REFERENCE'S PROBLEMS AS THE PAIR SET'S ARRAYS (design note 4b, 5.4; ruling
P6-R41).

Base 13's records (identv2-ref/base13/runs/key13b, key13: pickles of its
identv2.problem.Problem; base 12's class is the same file) read into pairs.py's problem
dicts, bit for bit (no value is recomputed but one: a non-zero reading coordinate below
the input domain, |x| < 2^-100 R, is +0.0 as the product writes it, ruling P6-R89 (b)),
and the reference's own decision of a pair (problem.within: numpy, the reference's
GROUND) for the comparison with the exact one.
The reference is imported from the path given (read only) and runs under its own Python
(identv2-ref/.venv); nothing here is product code.
"""

import math
import pickle
import sys

from . import pairs as PR

# The reference's kind names -> the kind's code of a 3D problem (pairs.KINDS: the schema's
# seven model kinds in the library builder's order).
KIND_OF_REFERENCE = {"single vertex": 0, "compound": 1, "fillet": 2, "window": 3}


def reference(root):
    """The reference's problem module (base 12 / 13's identv2.problem) from its
    directory.
    """
    if root not in sys.path:
        sys.path.insert(0, root)
    from identv2 import problem  # noqa: E402 (the reference's own package)

    return problem


def load(path):
    """One record of the reference (a dict with its 'problems' list)."""
    with open(path, "rb") as f:
        return pickle.load(f)


def _pts(X):
    """a reading's points as floats; a non-zero coordinate below pairs.DOMAIN's lower bound
    in magnitude is +0.0 (P6-R89 (b); identificationv2keys.cpp ProblemOf's transform)."""
    lo = PR.DOMAIN[0]
    flush = lambda v: 0.0 if v != 0.0 and abs(v) < lo else v  # noqa: E731
    return [(flush(float(x)), flush(float(y))) for x, y in X]


def reading_arrays(r):
    """One reading of the reference as it stored it: frame, pieces and stretch in the
    frame, the probes' occupancy, edge distance and conductor per (probe, sheet) (index 2
    k + j).
    """
    flat = lambda X: [v for row in X for v in row]  # noqa: E731
    return dict(
        O=[float(x) for x in r["O"]],
        M=[float(x) for x in flat(r["M"])],
        a=_pts(r["a"]),
        b=_pts(r["b"]),
        s=[_pts(x) for x in r["s"]],
        occ=[int(x) for x in flat(r["occ"])],
        dn=[float(x) for x in flat(r["dn"])],
        oc=[int(x) for x in flat(r["oc"])],
    )


def problem_arrays(p, cut_R):
    """One reference Problem as pairs.py's dict: n_own 1 (the reference has one own
    conductor), its GROUND set for the test-only setting, dz NaN where it has no facing
    sheet, cut_R its MODEL_CUT_R (identv2.params).
    """
    return dict(
        kind=KIND_OF_REFERENCE[p.kind],
        profile=[float(x) for x in p.profile],
        dz=math.nan if p.dz is None else float(p.dz),
        cut=float(cut_R),
        lab=[int(x) for x in p.lab],
        cond=[int(x) for x in p.cond],
        maxdepth=[float(x) for x in p.maxdepth],
        own=[int(p.own)],
        ground=sorted(int(x) for x in p.ground),
        readings=[reading_arrays(r) for r in p.reads],
    )


def reference_within_any(PB, pa, pb, t):
    """The reference's decision of a pair at t (cover13.within_any: some reading pair)."""
    return any(
        PB.within(pa, a, pb, b, t)
        for a in range(len(pa.reads))
        for b in range(len(pb.reads))
    )
