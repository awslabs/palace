# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE CELL ARRAYS OF ONE LEG (the page of record draft 7e, F8; ERRATA-v2 E9, E11; the cut-cell routine's CONTRACT s5): the
reader of the two files the leg's Solver.Electrostatic.CellMatrix key writes into postpro/ (cell-response-matrix.csv: Slot,
Level, basis_i, basis_j, D_ij (J), the upper triangle over EVERY source of the leg at the rule's levels 2 and 3;
cell-volume.csv: Slot, Level, V (m^3) or A (m^2), x (m), y (m)[, z (m)]) and of its domain-response-matrix.csv, and the
assembly of one owned slot's D, DC, DX, DB, VC, VM and of the leg's EC. Index 1 = CHECK, 2 = CHECK2, 3 .. 2 + n = the basis
rows in the page's order (a section's device drives after them: never rows of D). UNITS: D, DC, DX, DB, EC in J as Palace
writes them (a 2D leg: J of its Lc slice, 1 um in the section legs); V m^3 x 1e18 = um^3; A m^2 x 1e12 = um^2, the area of a
1-um slice's cross-section (um^3 of the slice); x, y, z m x 1e6 = um. FRAMES: the leg's mesh frame, no change (a 3D model's
build frame: its ownership rows are written in it; a straight section's section frame). One leg: nothing here combines legs."""
import csv
import math
import os

import numpy as np

MATRIX, VOLUME, DOMAIN = "cell-response-matrix.csv", "cell-volume.csv", "domain-response-matrix.csv"
LEVELS = (2, 3)            # the rule's two levels (E1): the value is level 3's, the bar their difference
CHECKS = 2                 # Index 1, 2: CHECK and CHECK2 (F4's drives)
UM3_PER_M3, UM2_PER_M2, UM_PER_M = 1e18, 1e12, 1e6


class CellLegRefused(Exception):
    """A keyed leg whose cell files are missing or not complete: a broken leg, refused by name (CELL-LEG), never a state
    of D (CONTRACT-B2 3)."""

    def __init__(self, why):
        super().__init__("CELL-LEG: " + why)


def _table(path):
    """the rows of one of Palace's CSV tables as {header: column} (the padding stripped), every value a float."""
    if not os.path.isfile(path):
        raise CellLegRefused("%s missing" % path)
    with open(path, newline="") as f:
        rd = csv.reader(f)
        head = [h.strip() for h in next(rd, [])]
        rows = [[float(v) for v in r] for r in rd if r]
    if any(len(r) != len(head) for r in rows) or not all(math.isfinite(v) for r in rows for v in r):
        raise CellLegRefused("%s: a row of another width or a value not finite" % path)
    return {h: np.array([r[k] for r in rows]) for k, h in enumerate(head)}


def _key(t, k, names, where):
    """row K's integer columns NAMES of table T (an integral value, else refused)."""
    v = [t[h][k] for h in names]
    if any(x != int(x) for x in v):
        raise CellLegRefused("%s: row %d's %s are not integers" % (where, k, names))
    return tuple(int(x) for x in v)


def cell_matrices(post, n_src, slots):
    """{(slot, level): the full symmetric (N_SRC, N_SRC) matrix of D_ij (J)} of POST/cell-response-matrix.csv: every slot of
    SLOTS at both LEVELS, every pair 1 <= i <= j <= N_SRC exactly once (else CELL-LEG)."""
    path = os.path.join(post, MATRIX)
    t = _table(path)
    if any(h not in t for h in ("Slot", "Level", "basis_i", "basis_j", "D_ij (J)")):
        raise CellLegRefused("%s: the columns %s" % (path, sorted(t)))
    want, out, seen = {(s, L) for s in slots for L in LEVELS}, {}, set()
    for k in range(len(t["Slot"])):
        s, L, i, j = _key(t, k, ("Slot", "Level", "basis_i", "basis_j"), path)
        if (s, L) not in want or not 1 <= i <= j <= n_src or (s, L, i, j) in seen:
            raise CellLegRefused("%s: row %d (slot %d, level %d, %d, %d) off the leg's %d sources or twice" % (
                path, k, s, L, i, j, n_src))
        seen.add((s, L, i, j))
        M = out.setdefault((s, L), np.zeros((n_src, n_src)))
        M[i - 1, j - 1] = M[j - 1, i - 1] = t["D_ij (J)"][k]
    if len(seen) != len(want) * n_src * (n_src + 1) // 2:
        raise CellLegRefused("%s: %d of %d rows (slots %s, levels %s)" % (path, len(seen), len(want) * n_src * (n_src + 1) // 2,
                                                                         sorted(slots), LEVELS))
    return out


def cell_volumes(post, slots, dim, axisymmetric=False):
    """{(slot, level): (the meshed cell's volume in um^3 (a 2D leg: its area in um^2, = um^3 of the 1-um slice; an
    AXISYMMETRIC 2D leg (P10BC-R104, the ecell lane's A2): the volume of the revolved cell in um^3, header V (m^3)), its
    centroid in um (DIM,) (axisymmetric: the revolved cell's mean (r, z))} of POST/cell-volume.csv: every slot of SLOTS at
    both LEVELS once, the volume > 0 (else CELL-LEG)."""
    path = os.path.join(post, VOLUME)
    t = _table(path)
    vol, scale = ("V (m^3)", UM3_PER_M3) if dim == 3 or axisymmetric else ("A (m^2)", UM2_PER_M2)
    axes = ["%s (m)" % a for a in "xyz"[:dim]]
    if any(h not in t for h in ["Slot", "Level", vol] + axes) or len(t) != 3 + dim:
        raise CellLegRefused("%s: the columns %s for a %dD leg" % (path, sorted(t), dim))
    want, out = {(s, L) for s in slots for L in LEVELS}, {}
    for k in range(len(t["Slot"])):
        key = _key(t, k, ("Slot", "Level"), path)
        if key not in want or key in out or not t[vol][k] > 0.0:
            raise CellLegRefused("%s: row %d (slot %d, level %d) off the slots, twice or of no volume" % ((path, k) + key))
        out[key] = (float(t[vol][k]) * scale, np.array([t[a][k] for a in axes]) * UM_PER_M)
    if set(out) != want:
        raise CellLegRefused("%s: holds %s, want %s" % (path, sorted(out), sorted(want)))
    return out


def check_energies(post):
    """EC (2,) J: the whole-domain energies of CHECK and CHECK2, Q(1, 1) and Q(2, 2) of the SAME leg's
    POST/domain-response-matrix.csv (E11, SCH-R52: one an entry, every sub-slot's denominator)."""
    path = os.path.join(post, DOMAIN)
    t = _table(path)
    if any(h not in t for h in ("basis_i", "basis_j", "Q_ij (J)")):
        raise CellLegRefused("%s: the columns %s" % (path, sorted(t)))
    ec = {}
    for k in range(len(t["basis_i"])):
        i, j = _key(t, k, ("basis_i", "basis_j"), path)
        if i == j and i <= CHECKS:
            if i in ec:
                raise CellLegRefused("%s: Q(%d, %d) twice" % (path, i, i))
            ec[i] = float(t["Q_ij (J)"][k])
    if sorted(ec) != [1, 2]:
        raise CellLegRefused("%s: no Q(1, 1) and Q(2, 2)" % path)
    return np.array([ec[1], ec[2]])


def slot_arrays(M, V, slot, n_rows):
    """F8's arrays of owned slot SLOT from its level matrices M and volumes V (cell_matrices, cell_volumes) over the N_ROWS
    basis rows (Index 3 .. 2 + N_ROWS): D (n, n), DC (2,), DX (2, n), DB (2,) = |DC at level 3 - DC at level 2| (E1), VC (1,)
    and VM at level 3 (the stored level)."""
    M2, M3 = M[(slot, 2)], M[(slot, 3)]
    if M3.shape[0] < CHECKS + n_rows:
        raise CellLegRefused("slot %d: %d sources for the 2 checks and %d rows" % (slot, M3.shape[0], n_rows))
    b = slice(CHECKS, CHECKS + n_rows)
    dc3, dc2 = np.diag(M3)[:CHECKS], np.diag(M2)[:CHECKS]
    return {"D": M3[b, b].copy(), "DC": dc3.copy(), "DX": M3[:CHECKS, b].copy(), "DB": np.abs(dc3 - dc2),
            "VC": np.array([V[(slot, 3)][0]]), "VM": V[(slot, 3)][1].copy()}


def read_leg_cells(post, n_rows, n_src, slots, dim, axisymmetric=False):
    """THE CELL ARRAYS OF ONE LEG: {"EC": (2,), "slots": {slot: slot_arrays}, "levels": {slot: {level: {VC, VM, DC}}}} from
    the leg's POST directory; N_SRC its sources (2 + N_ROWS, + a section's device drives), SLOTS the owned slots, DIM 3 or 2;
    AXISYMMETRIC: a curved section's leg (cell_volumes; its energies those of the whole revolution, as Palace writes them)."""
    M, V, EC = cell_matrices(post, n_src, slots), cell_volumes(post, slots, dim, axisymmetric), check_energies(post)
    levels = {s: {L: {"VC": V[(s, L)][0], "VM": V[(s, L)][1].tolist(), "DC": [M[(s, L)][0, 0], M[(s, L)][1, 1]]}
                  for L in LEVELS} for s in slots}
    return {"EC": EC, "slots": {s: slot_arrays(M, V, s, n_rows) for s in slots}, "levels": levels}


# R12's bars (the page's F8 (5)): symmetric 1e-12 of the largest |entry| and the identities 1e-9 (R9's, F4's); PSD -1e-12 of
# the largest eigenvalue (basis NONE); the level bar 1e-3 of EC (basis NONE beyond a tenth of the 1 % bound, E1); the cell
# check b_V 0.17 % and b_M 0.235 um (PROVISIONAL, basis one model: re-set from the corpus pass before the rebuild).
SYM_BAR, F4_BAR, PSD_BAR, LEVEL_BAR, B_V, B_M_UM = 1e-12, 1e-9, 1e-12, 1e-3, 0.0017, 0.235
CAUSES = ("G-CELL", "IDENTITY", "PSD", "SHARE", "LEVEL", "CELL")   # F8 (5): the fixed order; the first failing names it
STAMP_WORDS = {"rule": "I7-O1", "levels": [2, 3], "subdivision": "red, shortest-diagonal, ties lexicographic"}
SUB_SLOT_ARRAYS = ("D", "DC", "DX", "DB", "VC", "VM", "VR", "MR")   # F8's arrays of an owned sub-slot (P10BC-R109: finite)


def cell_state(stamp, S, EC, C, R_um):
    """THE STATE OF D THE READER WILL GIVE (R12, F8 (5)), evaluated by the writer on what it writes (CONTRACT-B2 5): STAMP the
    entry's cell (None: D-ABSENT), S [{D, DC, DX, DB, VC, VM, VR, MR}] per owned sub-slot, EC (2,), C (2, n) the entry's check
    weights, R_um the stamps' R. Returns (state, detail); a state, never a refusal (the surface responses are kept)."""
    if stamp is None:
        return "D-ABSENT", "cell null"
    if stamp["gate"] == "G-CELL":
        return "D-REFUSED G-CELL", "the builders' gate"
    sym = lambda M: np.abs(M - M.T).max() <= SYM_BAR * np.abs(M).max()   # noqa: E731
    cross = lambda s: not (np.abs(s["DX"] - C @ s["D"]) > F4_BAR * np.sqrt(   # noqa: E731
        np.abs(s["DC"])[:, None] * np.abs(np.diag(s["D"]))[None, :])).any()
    eig = lambda D: np.linalg.eigvalsh(D)[[0, -1]]   # noqa: E731
    finite = lambda s: all(np.isfinite(np.asarray(s[k], dtype=float)).all() for k in SUB_SLOT_ARRAYS)   # noqa: E731 R109
    once = {"IDENTITY": True, "PSD": True, "SHARE": all(sum(s["DC"][k] for s in S) <= EC[k] for k in (0, 1)),
            "LEVEL": stamp["levels"] == STAMP_WORDS["levels"],
            "CELL": all(stamp[k] == STAMP_WORDS[k] for k in ("rule", "subdivision")) and stamp["R_um"] == R_um}
    each = {"IDENTITY": lambda s: finite(s) and sym(s["D"]) and cross(s) and all(
                abs(C[k] @ s["D"] @ C[k] - s["DC"][k]) <= F4_BAR * abs(s["DC"][k]) for k in (0, 1)),
            "PSD": lambda s: eig(s["D"])[0] >= -PSD_BAR * max(eig(s["D"])[1], 0.0),
            "SHARE": lambda s: all(0.0 <= s["DC"][k] <= EC[k] for k in (0, 1)),
            "LEVEL": lambda s: all(0.0 <= s["DB"][k] <= LEVEL_BAR * EC[k] for k in (0, 1)),
            "CELL": lambda s: s["VR"][0] > 0.0 and abs(s["VC"][0] / s["VR"][0] - 1.0) <= B_V and
            float(np.linalg.norm(s["VM"] - s["MR"])) <= B_M_UM}
    for cause in CAUSES[1:]:
        bad = [i for i, s in enumerate(S) if not each[cause](s)]
        if bad or not once[cause]:
            return "D-REFUSED " + cause, "owned sub-slot %d" % bad[0] if bad else "the entry"
    return "D-READ", ""
