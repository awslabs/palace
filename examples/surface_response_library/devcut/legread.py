# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE READ OF A SOLVED LEG (design note P10b+c 7.4; the schema page F3, F4, P2): one thick leg's fetched tables read into
the entry's response. Its configuration is the one that ran (postpro/palace_config_resolved.json): the PrescribedPotential
sources must be CHECK, CHECK2 and the model's basis rows in that order (the drive set's), every Dielectric entry one
(Type, slot) with EdgeDistances = [R]. Q of (Type, slot) = the column 'Q_ij (J)' of surface-response-matrix.csv on the rows
whose 'R (m)' is R x 1e-6 (relative 1e-9) and whose interface is that entry's Index, ONE edge an interface, the upper
triangle copied to both halves from one value; the basis block is Palace indices 3.. (the rows), QC = the entries (1, 1) and
(2, 2), QX the entries (1, 3..) and (2, 3..) (CHECK, CHECK2 and their cross terms: never rows of Q). Every (Type, slot) of the
page must be there. A leg that cannot be read so is refused by name (LegRefused: the entry writer's REFUSED-INPUT)."""
import csv
import json
import os

import numpy as np

TYPES = ("SA", "MS", "MA")
R_REL_TOL = 1e-9
RESOLVED = os.path.join("postpro", "palace_config_resolved.json")
SURFACE = os.path.join("postpro", "surface-response-matrix.csv")


class LegRefused(Exception):
    """a leg's tables that the entry cannot be made from."""


def surface_q(path, R_um):
    """{interface: the full symmetric matrix of 'Q_ij (J)' over Palace's source indices 1..n} at 'R (m)' = R x 1e-6."""
    rows, edges = {}, {}
    with open(path) as f:
        rd = csv.reader(f)
        ci = {h.strip(): k for k, h in enumerate(next(rd))}
        for r in rd:
            if not r or abs(float(r[ci["R (m)"]]) / (R_um * 1e-6) - 1.0) > R_REL_TOL:
                continue
            itf = int(r[ci["interface"]])
            edges.setdefault(itf, set()).add(int(r[ci["edge"]]))
            rows.setdefault(itf, []).append((int(r[ci["basis_i"]]), int(r[ci["basis_j"]]), float(r[ci["Q_ij (J)"]])))
    out = {}
    for itf, rr in rows.items():
        if len(edges[itf]) != 1:
            raise LegRefused("interface %d has edges %s" % (itf, sorted(edges[itf])))
        n = max(max(i, j) for i, j, _ in rr)
        Q = np.zeros((n, n))
        for i, j, q in rr:
            Q[i - 1, j - 1] = Q[j - 1, i - 1] = q
        out[itf] = Q
    return out


def read_leg(leg_dir, rows, R_um, slots):
    """{"Q": {(Type, slot): (n, n)}, "QC": {(Type, slot): (2,)}, "QX": {(Type, slot): (2, n)}} of the leg fetched into
    LEG_DIR (QX: the cross terms Q(CHECK, row j), Q(CHECK2, row j) = Palace's (k + 1, j + 3), F4; P10BC-R62); ROWS the basis
    rows' names (the drive set's, page order), SLOTS the ownership file's slot count."""
    for p in (RESOLVED, SURFACE):
        if not os.path.isfile(os.path.join(leg_dir, p)):
            raise LegRefused("%s: %s missing" % (leg_dir, p))
    with open(os.path.join(leg_dir, RESOLVED)) as f:
        b = json.load(f)["Boundaries"]
    pp = sorted(b.get("PrescribedPotential", []), key=lambda s: s["Index"])
    src = [os.path.splitext(os.path.basename(s.get("DataFile", "")))[0] for s in pp]
    if [s["Index"] for s in pp] != list(range(1, len(pp) + 1)) or src != ["check", "check2"] + list(rows):
        raise LegRefused("%s: the sources are not CHECK, CHECK2 and the %d rows" % (leg_dir, len(rows)))
    diel = b.get("Postprocessing", {}).get("Dielectric", [])
    want = {(t, s) for t in TYPES for s in range(slots)}
    got = {(d["Type"], int(d["OwnershipSlot"])): int(d["Index"]) for d in diel}
    if set(got) != want or len(got) != len(diel) or any(d.get("EdgeDistances") != [R_um] for d in diel):
        raise LegRefused("%s: the Dielectric entries %s are not one a (Type, slot) of %s at [R]" % (leg_dir, sorted(got), slots))
    Qf = surface_q(os.path.join(leg_dir, SURFACE), R_um)
    n = len(rows) + 2
    out = {"Q": {}, "QC": {}, "QX": {}}
    for key, itf in sorted(got.items()):
        Q = Qf.get(itf)
        if Q is None or Q.shape != (n, n):
            raise LegRefused("%s: interface %d holds %s, want (%d, %d)" % (leg_dir, itf, None if Q is None else Q.shape, n, n))
        out["Q"][key], out["QC"][key] = Q[2:, 2:].copy(), np.array([Q[0, 0], Q[1, 1]])
        out["QX"][key] = Q[:2, 2:].copy()
    return out


PALACE_JSON = os.path.join("postpro", "palace.json")


def solver_counts(leg_dir):
    """THE FGMRES CHECK'S MINOR-3 (P10BC-R183 (3)): {total_its, total_solves, its_above_solves} of a solved leg from its own
    output (postpro/palace.json LinearSolver: TotalIts, TotalSolves). The flag is set where the linear solver took more
    iterations than solves (the exact factorisation converges in one a source; a leg iterating more holds more Krylov
    memory): information, no refusal. A leg whose output holds no such numbers: both null, the flag null."""
    p = os.path.join(leg_dir, PALACE_JSON)
    ls = {}
    if os.path.isfile(p):
        with open(p) as f:
            ls = json.load(f).get("LinearSolver") or {}
    its, solves = ls.get("TotalIts"), ls.get("TotalSolves")
    if not (type(its) is int and type(solves) is int):
        return {"total_its": None, "total_solves": None, "its_above_solves": None}
    return {"total_its": its, "total_solves": solves, "its_above_solves": its > solves}
