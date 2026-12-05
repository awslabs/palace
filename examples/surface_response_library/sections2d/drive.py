# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The wall of a 2D section and its trace mesh (spec S1.59-S1.62 read for sections).

The wall is the square |x|, |y| <= a, walked counter-clockwise from (-a, -a) by its
perimeter coordinate s in [0, 8a). Its P1 trace mesh (the knots) has spacing a / 40, a
quarter of it within four spacings of each contact end, and a knot at every corner and
contact end. A contact is where a metal film meets the wall (y in [0, t] on the own sheet,
[g - t, g] on the facing one; one trace space for the thin and thick legs). The mesher
splits the wall at the knots so that a drive's trace is carried exactly. THE DRIVE SET: per
group but the reference a LIFT (1 on its contacts, 0 on the others, linear in s on the free
wall between contacts: the 1D discrete harmonic extension; its metal held at 1 V) and K WALL
MODES (the smoothest P1 modes, zero on every contact, M-orthonormal).
"""

import hashlib
import os

import numpy as np
import scipy.linalg as sla

SPACING_PER_A = 40.0
GRADE_FACTOR, GRADE_SPANS = 4.0, 4.0
# THE TWO CHECK DRIVES (the page's F4 as ruling SCH-R49 rules it, provisional until a real
# solve passes its bar): Palace holds a source's terminals at exactly 1 V, so a lift row
# weighs 0 or 1, (CHECK, CHECK2) by its index j mod 3; a mode row keeps F4's two formulas
CHECK_ROWS_MAX = 256  # F4's precondition (SCH-R47): the mode sequences have period 256
LIFT_CHECK_PAIRS = ((1.0, 1.0), (1.0, 0.0), (0.0, 1.0))


def check_weights(n_lift, K):
    """C (2, n_lift + K): the weights of CHECK (row 0) and CHECK2 (row 1) over the stored
    basis rows (V's order: the lifts in group order, then the modes). A MODE row j keeps
    F4's formulas at its index j: (-1)^j (256 + 3 ((77 j + 3) mod 256)) / 1024 and
    (-1)^floor(j / 2) (256 + 3 ((141 j + 101) mod 256)) / 1024 (integers over 1024: exact);
    a LIFT row j weighs LIFT_CHECK_PAIRS[j mod 3] (SCH-R49 (ii))."""
    j = np.arange(n_lift + K, dtype=np.int64)
    c0 = (1 - 2 * (j % 2)) * (256 + 3 * ((77 * j + 3) % 256))
    c1 = (1 - 2 * ((j // 2) % 2)) * (256 + 3 * ((141 * j + 101) % 256))
    C = np.vstack([c0, c1]).astype(np.float64) / 1024.0
    for i in range(n_lift):
        C[:, i] = LIFT_CHECK_PAIRS[i % 3]
    return C


def check_trace(c, rows):
    """The P1 trace of one check drive: its weights c over the stored rows (the knot values
    of each row), summed row by row in their order (no BLAS: the build and the trace tool
    make the same bytes)."""
    v = np.zeros(np.shape(rows)[1])
    for cj, row in zip(c, rows):
        v = v + cj * np.asarray(row, float)
    return v


def group_order(smp):
    """G2: the SMP's group ids in the page's canonical order: the reference first (the
    ground if any metal is ground, else the own conductor: smp.py's rule), then the others
    by their smallest metal vertex (x, then y; an own film's lowest vertex at y = 0, a
    facing film's at g - t)."""
    first = {}
    sheets = [(smp["own"], 0.0)]
    if smp["facing"]:
        sheets.append(
            (smp["facing"]["intervals"], smp["facing"]["g"] - smp["profile"]["t"])
        )
    for ivs, y in sheets:
        for x0, x1, _, g in ivs:
            if g != smp["reference"]:
                first[g] = min(first.get(g, (np.inf, np.inf)), (min(x0, x1), y))
    return [smp["reference"]] + sorted(first, key=lambda g: (first[g], g))


def stored_rows(smp, lift, K):
    """The build's drive index of each stored basis row (V's order, the page's G2: the
    lifts in group_order 1..G-1, then the K modes); the build drives the lifts in sorted
    group id, then the modes."""
    ids = sorted(lift)
    return [ids.index(g) for g in group_order(smp)[1:]] + [len(ids) + m for m in range(K)]


def perimeter_xy(a, s):
    """The wall point of perimeter coordinate s (counter-clockwise from (-a, -a))."""
    s = np.mod(np.asarray(s, float), 8 * a)
    x = np.where(
        s < 2 * a, -a + s, np.where(s < 4 * a, a, np.where(s < 6 * a, a - (s - 4 * a), -a))
    )
    y = np.where(
        s < 2 * a,
        -a,
        np.where(s < 4 * a, -a + (s - 2 * a), np.where(s < 6 * a, a, a - (s - 6 * a))),
    )
    return np.stack([x, y], axis=-1)


def contacts(smp):
    """The wall's contacts [(s0, s1, group)], sorted: films meeting the walls x = +-a."""
    a, t = smp["a"], smp["profile"]["t"]
    films = [(iv, 0.0, t) for iv in smp["own"]]
    if smp["facing"]:
        g = smp["facing"]["g"]
        films += [(iv, g - t, g) for iv in smp["facing"]["intervals"]]
    out = []
    for (x0, x1, _, grp), y0, y1 in films:
        if x1 >= a:
            out.append((3 * a + y0, 3 * a + y1, grp))  # right side: s = 3a + y
        if x0 <= -a:
            out.append((7 * a - y1, 7 * a - y0, grp))  # left side: s = 7a - y
    return sorted(out)


def knots(smp):
    """The trace mesh: knot perimeter coordinates s (sorted; the loop closes from the last
    to the first), their points and the contact group of each knot (-1: the free wall)."""
    a = smp["a"]
    hw = a / SPACING_PER_A
    C = contacts(smp)
    ends = sorted({e for c in C for e in c[:2]})
    spans = [
        np.clip(e + d, 0, 8 * a)
        for e in ends
        for d in (-GRADE_SPANS * hw, GRADE_SPANS * hw)
    ]
    brk = sorted({0.0, 2 * a, 4 * a, 6 * a} | set(ends) | set(spans))
    brk = sorted(set(round(b, 9) for b in brk) | {8 * a})
    s = []
    for b0, b1 in zip(brk[:-1], brk[1:]):
        m = 0.5 * (b0 + b1)
        near = any(abs(m - e) < GRADE_SPANS * hw for e in ends)
        near = near or any(c0 <= m <= c1 for c0, c1, _ in C)
        h = hw / GRADE_FACTOR if near else hw
        n = max(1, int(np.ceil((b1 - b0) / h - 1e-9)))
        s += list(b0 + (b1 - b0) * np.arange(n) / n)
    s = np.array(sorted(set(round(x, 9) for x in s)))
    grp = np.full(len(s), -1, np.int64)
    for c0, c1, gr in C:
        grp[(s >= c0 - 1e-9) & (s <= c1 + 1e-9)] = gr
    return {
        "s": s,
        "xy": perimeter_xy(a, s),
        "group": grp,
        "perimeter": 8 * a,
        "contacts": C,
    }


def trace_fem(kn):
    """P1 mass and stiffness of the closed trace (element i: knot i -> i + 1, the last to
    the first)."""
    s, P = kn["s"], kn["perimeter"]
    n = len(s)
    L = np.diff(np.r_[s, s[0] + P])
    M, K = np.zeros((n, n)), np.zeros((n, n))
    for i in range(n):
        j = (i + 1) % n
        M[np.ix_([i, j], [i, j])] += L[i] * np.array([[1 / 3, 1 / 6], [1 / 6, 1 / 3]])
        K[np.ix_([i, j], [i, j])] += np.array([[1, -1], [-1, 1]]) / L[i]
    return M, K


def lifts(kn, smp):
    """{group: trace values at the knots} for every group but the reference (the 1D harmonic
    extension: linear in s between contacts)."""
    s, gk, P = kn["s"], kn["group"], kn["perimeter"]
    ci = np.flatnonzero(gk >= 0)
    out = {}
    for gr in [g_["id"] for g_ in smp["groups"] if g_["id"] != smp["reference"]]:
        v = np.zeros(len(s))
        if len(ci):
            cv = (gk[ci] == gr).astype(float)
            sc = np.r_[s[ci] - P, s[ci], s[ci] + P]  # cyclic: the contacts once each way
            v = np.interp(s, sc, np.r_[cv, cv, cv])
        out[gr] = v
    return out


def modes(kn, K):
    """The K smoothest wall modes (columns): zero on every contact knot, M-orthonormal; the
    sign makes the largest entry positive."""
    M, Kst = trace_fem(kn)
    free = np.flatnonzero(kn["group"] < 0)
    K = min(K, len(free))
    w, V = sla.eigh(
        Kst[np.ix_(free, free)], M[np.ix_(free, free)], subset_by_index=[0, K - 1]
    )
    Z = np.zeros((len(kn["s"]), K))
    Z[free] = V
    for j in range(K):
        k = int(np.argmax(np.abs(Z[:, j]) - 1e-12 * np.arange(len(Z))))
        Z[:, j] *= np.sign(Z[k, j])
    return Z, w


def l2_project(kn, g_fun, nq=6):
    """The P1 coefficients of the M-projection (S1.61) of the wall function g_fun(xy (m, 2))
    -> (m,) onto the trace."""
    s, P = kn["s"], kn["perimeter"]
    n = len(s)
    M, _ = trace_fem(kn)
    xg, wg = np.polynomial.legendre.leggauss(nq)
    s1 = np.r_[s[1:], s[0] + P]
    L = s1 - s
    sq = s[:, None] + 0.5 * (xg[None, :] + 1) * L[:, None]  # (n, nq)
    gq = np.asarray(g_fun(perimeter_xy(kn["perimeter"] / 8, sq.ravel())), float).reshape(
        n, nq
    )
    wq = 0.5 * L[:, None] * wg[None, :]
    lam = 0.5 * (xg[None, :] + 1)  # the hat of knot i + 1 on element i
    b = np.zeros(n)
    np.add.at(b, np.arange(n), (gq * wq * (1 - lam)).sum(axis=1))
    np.add.at(b, (np.arange(n) + 1) % n, (gq * wq * lam).sum(axis=1))
    return np.linalg.solve(M, b)


def drive_vector(kn, lift, Z, V, v_ref, c):
    """The drive coefficients in the reference gauge (S1.62): lift amplitudes V_k - V_ref
    (group order), then the modes' M-projection of the rest of (c - V_ref); c the P1 trace
    of the device potential, V = {group: its potential}."""
    M, _ = trace_fem(kn)
    al = [V[gr] - v_ref for gr in sorted(lift)]
    rest = c - v_ref - sum(a_ * lift[gr] for a_, gr in zip(al, sorted(lift)))
    return np.r_[al, Z.T @ (M @ rest)]


def write_trace(path, kn, values, place=None):
    """A Palace PrescribedPotential DataFile: the closed curve 'x,y,z,V' through the knots
    (Palace interpolates linearly on the closest segment), so a P1 trace is carried exactly.
    place maps the knots to the mesh's frame (a curved section's (r, z): axisym.py).
    """
    xy = kn["xy"] if place is None else place(kn["xy"])
    with open(path, "w") as f:
        f.write("x,y,z,V\n")
        for (x, y), v in zip(xy, values):
            f.write("%.16e,%.16e,0.0,%.16e\n" % (x, y, v))


TRACE_MANIFEST = "trace-manifest.tsv"  # B4: the proof's manifest of a section's traces


def write_trace_manifest(tdir, names):
    """B4: {file: sha256} of the named traces of tdir, written as tdir/TRACE_MANIFEST (the
    line 'file<TAB>sha256', then one line a file in name order): the build's own (the model's
    traces, no device drive) and the trace tool's re-made ones, byte for byte alike."""
    man = {}
    for name in sorted(names):
        with open(os.path.join(tdir, name), "rb") as f:
            man[name] = hashlib.sha256(f.read()).hexdigest()
    with open(os.path.join(tdir, TRACE_MANIFEST), "w") as f:
        f.write("file\tsha256\n" + "".join("%s\t%s\n" % kv for kv in man.items()))
    return man


def read_trace_manifest(tdir):
    """{file: sha256} of tdir/TRACE_MANIFEST; a file of another form is a ValueError."""
    with open(os.path.join(tdir, TRACE_MANIFEST)) as f:
        lines = f.read().split("\n")
    rows = [line.split("\t") for line in lines[1:-1]]
    if lines[0] != "file\tsha256" or lines[-1] != "" or any(len(r) != 2 for r in rows):
        raise ValueError("TRACE-MANIFEST: %s is not of the manifest's form" % TRACE_MANIFEST)
    return dict(rows)


def trace_of(kn, lift, Z, a):
    """The P1 wall trace (knot values) of the drive coefficients a (lifts, then modes)."""
    nl = len(lift)
    v = Z @ a[nl:]
    for a_, gr in zip(a[:nl], sorted(lift)):
        v = v + a_ * lift[gr]
    return v
