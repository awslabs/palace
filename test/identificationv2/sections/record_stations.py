# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""[identification v2, package P3b, commit 0 part 4; rulings P3B-R5, R11, R13, R20-R22, R27, R29; note 11.1-11.9, 12.9 with
errata E1, E2, E5, E6] THE RECORDER'S STATION FILES IN THE PRODUCT'S FORM (11.8): OUTDIR/header.json (schema
'p3b-stations-1') and one .npy per field of LIST StationList and LIST SubStretches, from base 13's chip records (the tile
records written by record_sections.py's 'tiles' mode) and the device's dielectric interface faces (one face = a mesh
triangle between two volumes of different relative permittivity). Stretches: claim_kind 0 = a maximal run of section
claims on a chain (the stand-in of a SectionHomes id), 1 = each non-section claim's part (its ClaimSet id). The content is
read ONCE per sub-stretch at its midpoint and every interval end moved by its exact signed rate.
usage: record_stations.py B13 PLAN CHIP DIEL TILEDIR FACES OUTDIR NPROC"""
import hashlib
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import record_sections as RS  # noqa: E402

SCHEMA = "p3b-stations-1"
GUARD = 1e-9                    # tau_id: one guard for 'equal', 'collinear' and 'linear' (mesh units, times max(1, |x|))
KIND_END, KIND_NODE, KIND_MNODE, KIND_MBOX, KIND_DEND, KIND_DBOX = 0, 1, 2, 3, 4, 5        # ev_kind (LIST SubStretches)
F_WALL_IN, F_WALL_OUT, F_STAPER, F_TAPERNB, F_TRUNC, F_CURVED = 1, 2, 4, 8, 16, 32          # flags; bit 5: erratum E7
NARROW_EPS, C_GAP, C_STRIP = 0.01, 1.76, 0.53   # erratum E11 (TS-R6; CLAUSE.md b2378879eda51739 (a)): eps, c_gap, c_strip
KAP_REACH = 1e-6    # P3B-R41 (1): a station's reach to the statement's input polyline (mesh units; basis: the pinned reading's
                    # own points lie within 2.6e-9 um of it on the first chip, bin/kr_probe.py); farther: kR NaN, counted


def claim_table(r, parts):
    """the ClaimSet stand-in: every claim part (one claim's part in one tile's core: W-c0-2) sorted by (chain, t0); its id is
    its row. Returns (g, a, b, section, flags) arrays, the flags from the part's tile record row (S_TAPER, TAPER_NB, TRUNC)."""
    row = parts[:, 0].astype(np.int64)
    o = np.lexsort((parts[:, 2], parts[:, 1]))
    row, g, a, b = row[o], parts[o, 1].astype(np.int64), parts[o, 2], parts[o, 3]
    fl = (F_STAPER * (r["s_taper"][row] > 0) + F_TAPERNB * (r["taper_nb"][row] > 0)
          + F_TRUNC * (r["trunc_cond"][row] > 0)).astype(np.uint8)
    return dict(g=g, a=a, b=b, section=(r["section"][row] > 0), flags=fl, row=row, t1=(r["home"][row] >= 0))


def stretch_table(C):
    """the stretches: kind 0 = the maximal runs of section claims on a chain (record_sections._union: parts within 1e-6
    mesh units are one run), sorted by (chain, start); kind 1 = every non-section claim part (its stretch id = its claim id).
    Returns a list of (kind, stretch id, g, a, b)."""
    out, by = [], {}
    for i in np.nonzero(C["section"])[0].tolist():
        by.setdefault(int(C["g"][i]), []).append((float(C["a"][i]), float(C["b"][i])))
    runs = [(g, a, b) for g in sorted(by) for a, b in RS._union(by[g])]
    out += [(0, k, g, a, b) for k, (g, a, b) in enumerate(runs)]
    out += [(1, int(i), int(C["g"][i]), float(C["a"][i]), float(C["b"][i])) for i in np.nonzero(~C["section"])[0].tolist()]
    return out


def _metal_ev(A, u, n, L, a, lay, z):
    """sr1_13._metal_events with each event's KIND (its arithmetic unchanged): a metal node's projection within |x| <= a
    (METAL-NODE), a metal segment's crossing of x = -a or +a (METAL-BOX)."""
    X = A[None, :] + np.linspace(0.0, L, max(2, int(np.ceil(L / (0.5 * lay.R))) + 1))[:, None] * u[None, :]
    ids = lay.near(z, X, a + 0.5 * lay.R)
    if len(ids) == 0:
        return np.zeros(0), np.zeros(0, np.uint8)
    sh = lay.sheets[z]
    P, Q = sh["A"][ids] - A, sh["B"][ids] - A
    xP, xQ, eP, eQ = P @ n, Q @ n, P @ u, Q @ u
    ev, kd = [eP[np.abs(xP) <= a], eQ[np.abs(xQ) <= a]], []
    kd = [np.full(len(ev[0]), KIND_MNODE), np.full(len(ev[1]), KIND_MNODE)]
    for c in (-a, a):
        m = (xP - c) * (xQ - c) < 0
        lam = (c - xP[m]) / (xQ[m] - xP[m])
        ev.append(eP[m] + lam * (eQ[m] - eP[m]))
        kd.append(np.full(int(m.sum()), KIND_MBOX))
    ev, kd = np.concatenate(ev), np.concatenate(kd).astype(np.uint8)
    k = (ev > 0) & (ev < L)
    return ev[k], kd[k]


def _diel_ev(P, Q, a, L):
    """sr1_13._diel_events with each event's KIND (its arithmetic unchanged): a DIEL edge's end inside the box (DIEL-END),
    its crossing of one of the box's four faces (DIEL-BOX)."""
    ins = lambda V: (np.abs(V[:, 1]) <= a) & (np.abs(V[:, 2]) <= a)        # noqa: E731
    ev = [P[ins(P), 0], Q[ins(Q), 0]]
    kd = [np.full(len(ev[0]), KIND_DEND), np.full(len(ev[1]), KIND_DEND)]
    for ax, oth in ((1, 2), (2, 1)):
        for c in (-a, a):
            m = (P[:, ax] - c) * (Q[:, ax] - c) < 0
            lam = (c - P[m, ax]) / (Q[m, ax] - P[m, ax])
            Y = P[m] + lam[:, None] * (Q[m] - P[m])
            k = np.abs(Y[:, oth]) <= a
            ev.append(Y[k, 0])
            kd.append(np.full(int(k.sum()), KIND_DBOX))
    ev, kd = np.concatenate(ev), np.concatenate(kd).astype(np.uint8)
    k = (ev > 0) & (ev < L)
    return ev[k], kd[k]


def _pieces(ch, sa, sb):
    """the straight pieces of chain ch's stretch [sa, sb] (every kept node an event, 11.5): (s0, s1, kind0, kind1, node0,
    node1); a cut within EV_TOL of the one before it is dropped (the stretch's end kept), so the pieces partition [sa, sb]
    with each shared end ONE number; node = the kept node's index in ch.s (a loop's closing node = 0: erratum E5)."""
    sc = np.asarray(ch.s, float)
    j = np.nonzero((sc > sa) & (sc < sb))[0]
    cut, nd = np.r_[sa, sc[j], sb], np.r_[-1, j, -1]
    keep = np.r_[True, np.diff(cut) > RS._H["S"].EV_TOL_UM]
    keep[-1] = True
    i2 = np.nonzero(keep)[0][-2] if keep.sum() > 1 else 0
    if i2 > 0 and cut[-1] - cut[i2] <= RS._H["S"].EV_TOL_UM:
        keep[i2] = False                                 # the stretch's end wins over a kept node within EV_TOL of it
    cut, nd = cut[keep], nd[keep]
    nx = len(ch.x)
    nd = np.where(nd == nx, 0, nd) if ch.loop else nd
    kd = np.where(nd >= 0, KIND_NODE, KIND_END)
    return [(float(cut[i]), float(cut[i + 1]), int(kd[i]), int(kd[i + 1]), int(nd[i]), int(nd[i + 1]))
            for i in range(len(cut) - 1)]


def _subs(L, s0, s1, k0, k1, evs):
    """one straight piece's sub-stretches (11.1): its events (along positions in (0, L) with kinds, evs a list of (pos, kind))
    and its two ends, sorted by (position, kind); an event within EV_TOL of the one before it is one with it (sr1_13's
    rule; the first, so the lower kind at an exact tie, stays), the piece's end staying. Returns (e0, e1, s_ev0, s_ev1,
    kind0, kind1) rows; s = s0 + e (s1 - s0) / L inside, s0 and s1 exactly at the ends (one number each)."""
    tol = RS._H["S"].EV_TOL_UM
    pos = np.concatenate([[0.0]] + [p for p, _ in evs] + [[L]])
    kd = np.concatenate([[k0]] + [k for _, k in evs] + [[k1]]).astype(np.int64)
    o = np.lexsort((kd, pos))
    pos, kd = pos[o], kd[o]
    keep = np.r_[True, np.diff(pos) > tol]
    keep[-1] = True
    i2 = np.nonzero(keep)[0][-2]
    if i2 > 0 and L - pos[i2] <= tol:
        keep[i2] = False
    pos, kd = pos[keep], kd[keep]
    s = s0 + pos * (s1 - s0) / L
    s[0], s[-1] = s0, s1
    return [(pos[i], pos[i + 1], s[i], s[i + 1], int(kd[i]), int(kd[i + 1])) for i in range(len(pos) - 1)]


def _cross_rates(lay, z, p, nm, a, u):
    """reader.crossings on the line p + x nm (|x| <= a; its arithmetic and its 9-decimal rounding) with each crossing's
    EXACT signed rate dx / d(along) = (d . nm) / (d . u) of the crossed segment (direction d). Returns {x: rate}; two
    crossings at one rounded x keep the larger rate magnitude (counted by the caller as a tie)."""
    sh = lay.sheets[z]
    X = p[None, :] + np.linspace(-a, a, int(np.ceil(2 * a / (0.25 * lay.R))) + 1)[:, None] * nm[None, :]
    out = {}
    for i in lay.near(z, X, 0.25 * lay.R).tolist():
        A, B = sh["A"][i], sh["B"][i]
        d = B - A
        M = np.array([[nm[0], -d[0]], [nm[1], -d[1]]])
        if abs(np.linalg.det(M)) < 1e-14 * max(1.0, d @ d):
            continue
        x, t = np.linalg.solve(M, A - p)
        if -a <= x <= a and -1e-12 <= t <= 1 + 1e-12:
            k, r = float(np.round(x, 9)), float((d @ nm) / (d @ u))
            out[k] = r if k not in out or abs(r) > abs(out[k]) else out[k]
    return out


def _intervals(lay, z, p, nm, a, u, snap0):
    """reader.sheet_intervals along n_m (the ends along n_m from the own edge; snap0: the own sheet, |x| < 1e-6 is the own
    edge x = 0) with each end's signed rate per unit along: (x0, x1, conductor label, rate0, rate1) rows; an end at +-a
    (the box) or at the own edge has rate 0."""
    cr = _cross_rates(lay, z, p, nm, a, u)
    s = np.array(sorted(cr), float)
    if snap0:
        s = np.unique(np.where(np.abs(s) < 1e-6, 0.0, s))
    cuts = np.unique(np.concatenate([[-a], s[(s > -a) & (s < a)], [a]]))
    mid = 0.5 * (cuts[:-1] + cuts[1:])
    _, inm, cc = lay.occupancy(p[None, :] + mid[:, None] * nm[None, :], z)
    rate = lambda c: 0.0 if (abs(c) == a or (snap0 and c == 0.0)) else cr[float(c)]          # noqa: E731
    return [(float(x0), float(x1), int(c), rate(x0), rate(x1)) for x0, x1, m, c in zip(cuts[:-1], cuts[1:], inm, cc) if m]


def wall_faces(faces_npz, mesh, zs, R, a, outline_um):
    """P3B-R29's faces: the dielectric interface faces (bin/diel_faces.py: two volumes of different permittivity) that do
    NOT lie in a sheet plane (flat AND every node within 1e-3 R of a sheet's height), within a of a sheet's height (the
    boxes' reach); per face its corners, normal, the lower permittivity's side along it, its outline flag (station13's
    rule on the faces' plan extent: every node within outline_um of its lo or hi) and a tree on the centroids."""
    from scipy.spatial import cKDTree
    from identv2.mesh import read_msh2
    z = np.load(faces_npz)
    X = read_msh2(mesh).X
    V = X[np.asarray(z["nodes"])]
    zz = V[:, :, 2]
    insheet = np.asarray(z["flat"]) & np.any([np.all(np.abs(zz - h) <= 1e-3 * R, axis=1) for h in zs], axis=0)
    near = np.any([(zz.max(1) >= h - a) & (zz.min(1) <= h + a) for h in zs], axis=0)
    k = np.nonzero(~insheet & near)[0]
    V = V[k]
    e = np.unique(np.sort(np.asarray(z["nodes"])[k][:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
    EA, EB = X[e[:, 0]], X[e[:, 1]]
    lo, hi = V[:, :, :2].reshape(-1, 2).min(0), V[:, :, :2].reshape(-1, 2).max(0)
    nlo, nhi = np.abs(V[:, :, :2] - lo) <= outline_um, np.abs(V[:, :, :2] - hi) <= outline_um
    nb, one = nlo | nhi, (nlo.all(axis=1) | nhi.all(axis=1)).any(axis=1)   # one: every node near ONE line (the C++'s)
    c = V.mean(axis=1)
    return dict(V=V, n=np.asarray(z["normal"])[k], low=np.asarray(z["low_side"])[k], eps=np.asarray(z["eps_pair"])[k],
                out=nb.any(axis=2).all(axis=1), tree=cKDTree(c), r=float(np.linalg.norm(V - c[:, None], axis=2).max()),
                n_all=int(len(zz)), n_insheet=int(insheet.sum()), n_kept=int(len(k)), n_out_one=int(one.sum()), EA=EA, EB=EB,
                etree=cKDTree(0.5 * (EA + EB)), ehalf=0.5 * float(np.linalg.norm(EB - EA, axis=1).max(initial=0.0)))


def _traces(F, P0, u3, nm3, a):
    """the faces' traces in the plane through P0 normal to u3, in the station frame (x along n_m, h along n_z = u x n_m),
    clipped to the box |x|, |h| <= a (Liang-Barsky): rows (x0, h0, x1, h1, face), ends ordered h0 < h1 (x0 < x1 where h
    is equal within GUARD). A corner on the plane counts on the + side (one generic rule: a face crossed at a corner
    gives its two edge crossings)."""
    nz3 = np.cross(u3, nm3)
    ids = np.asarray(F["tree"].query_ball_point(P0, float(np.sqrt(2.0) * a + F["r"])), np.int64)
    if len(ids) == 0:
        return np.zeros((0, 5))
    V = F["V"][ids] - P0
    d = V @ u3
    pos, segs = d >= 0, []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        m = pos[:, i] != pos[:, j]
        t = np.where(m, d[:, i] / np.where(m, d[:, i] - d[:, j], 1.0), 0.0)
        segs.append((m, V[:, i] + t[:, None] * (V[:, j] - V[:, i])))
    two = (segs[0][0].astype(int) + segs[1][0] + segs[2][0]) == 2
    P = np.array([[s[1][k] for s in segs if s[0][k]] for k in np.nonzero(two)[0]]).reshape(-1, 2, 3)
    X, H = P @ nm3, P @ nz3
    return _clip(X, H, ids[two], a)


def _clip(X, H, face, a):
    """segments (X[:, 0], H[:, 0]) -> (X[:, 1], H[:, 1]) clipped to |x|, |h| <= a; empty or single-point results dropped;
    ends ordered as _traces says. Rows (x0, h0, x1, h1, face)."""
    dx, dh = X[:, 1] - X[:, 0], H[:, 1] - H[:, 0]
    t0, t1, ok = np.zeros(len(X)), np.ones(len(X)), np.ones(len(X), bool)
    for p, q in ((-dx, X[:, 0] + a), (dx, a - X[:, 0]), (-dh, H[:, 0] + a), (dh, a - H[:, 0])):
        z = p == 0
        ok &= ~(z & (q < 0))
        r = np.where(z, 0.0, q / np.where(z, 1.0, p))
        t0 = np.where(~z & (p < 0), np.maximum(t0, r), t0)
        t1 = np.where(~z & (p > 0), np.minimum(t1, r), t1)
    ok &= t1 - t0 > GUARD
    E = np.c_[X[:, 0] + t0 * dx, H[:, 0] + t0 * dh, X[:, 0] + t1 * dx, H[:, 0] + t1 * dh][ok]
    face = face[ok]
    pt = np.hypot(E[:, 2] - E[:, 0], E[:, 3] - E[:, 1]) <= GUARD * np.maximum(1.0, np.abs(E).max(axis=1, initial=0.0))
    E, face = E[~pt], face[~pt]                 # a trace of zero length (the plane through a corner) is a point: none
    flip = (E[:, 3] < E[:, 1] - GUARD) | ((np.abs(E[:, 3] - E[:, 1]) <= GUARD) & (E[:, 2] < E[:, 0]))
    E[flip] = E[flip][:, [2, 3, 0, 1]]
    return np.c_[E, face]


def _merge(T, F):
    """P3B-R29: the touching collinear traces of ONE interface (one permittivity pair) as one segment: traces grouped by
    (pair, direction, offset of their line) within GUARD, then merged where their intervals along the line touch within
    GUARD. Returns [(x0, h0, x1, h1), face ids] and the count of touching NON-collinear pairs of one pair (a bent trace)."""
    if len(T) == 0:
        return [], 0
    E, fid = T[:, :4], T[:, 4].astype(np.int64)
    D = E[:, 2:] - E[:, :2]
    D /= np.linalg.norm(D, axis=1)[:, None]
    ang, off = np.arctan2(D[:, 1], D[:, 0]), D[:, 0] * E[:, 1] - D[:, 1] * E[:, 0]
    ep = F["eps"][fid]
    o = np.lexsort((off, ang, ep[:, 1], ep[:, 0]))
    cut = np.r_[True, np.any(ep[o[1:]] != ep[o[:-1]], axis=1) | (np.abs(np.diff(ang[o])) > GUARD)
                | (np.abs(np.diff(off[o])) > GUARD * np.maximum(1.0, np.abs(off[o[1:]])))]
    segs = []
    for grp in np.split(o, np.nonzero(cut)[0][1:]):
        r = grp[0]
        t = np.sort((E[grp].reshape(-1, 2, 2) - E[r, :2]) @ D[r], axis=1)
        q = np.argsort(t[:, 0], kind="stable")
        lo, hi, fs = t[q[0], 0], t[q[0], 1], [int(fid[grp[q[0]]])]
        for k in q[1:].tolist():
            if t[k, 0] <= hi + GUARD:
                hi, fs = max(hi, t[k, 1]), fs + [int(fid[grp[k]])]
                continue
            segs.append((np.r_[E[r, :2] + lo * D[r], E[r, :2] + hi * D[r]], fs))
            lo, hi, fs = t[k, 0], t[k, 1], [int(fid[grp[k]])]
        segs.append((np.r_[E[r, :2] + lo * D[r], E[r, :2] + hi * D[r]], fs))
    return segs, _bent(segs, F)


def _bent(segs, F):
    """the pairs of merged segments of one permittivity pair that touch (an end of one within GUARD of an end of the
    other): after _merge they are not collinear, so each is a bend of one interface's trace in the box."""
    if len(segs) < 2:
        return 0
    P = np.array([s[0] for s in segs]).reshape(-1, 2, 2)
    ep = np.array([F["eps"][s[1][0]] for s in segs])
    d = np.linalg.norm(P[:, None, :, None, :] - P[None, :, None, :, :], axis=-1).min(axis=(2, 3))
    same = np.all(ep[:, None] == ep[None, :], axis=2)
    tol = GUARD * np.maximum(1.0, np.abs(P).max())
    return int(np.triu((d <= tol) & same, 1).sum())


def wall_read(F, A, u, nm, z0, e0, e1, a):
    """P3B-R29 on one sub-stretch [e0, e1] (along the piece from A): the merged traces at its midpoint (w_seg), each one's
    vacuum side along n_m (the lower permittivity's side of its faces, P3B-R22; a face whose normal has no component along
    n_m (|n . n_m| <= 1e-3) or faces that disagree: 0), its flags (bit 0 a face off the outline, bit 1 one on it) and the
    signed rates of its four ends from the traces at e0 + l/4 and e1 - l/4. WALL-CURVED (P3B-R30: (a) only): the planes'
    segment counts differ or an end does not move linearly within GUARD; a bent trace of one interface (bent) is counted
    and written as its straight pieces. Returns (segs, sides, flags, rates, curved_a, bent, floor): floor = per trace whether
    its 0 is a floor's (every face within 1e-3 of perpendicular to n_m: no side), not an undecided one (MINOR-6)."""
    u3, nm3 = np.r_[u, 0.0], np.r_[nm, 0.0]
    ell, em = e1 - e0, 0.5 * (e0 + e1)
    rd = [_merge(_traces(F, np.r_[A + e * u, z0], u3, nm3, a), F) for e in (em, em - 0.25 * ell, em + 0.25 * ell)]
    segs, bent = rd[0]
    E = [np.array([s[0] for s in r[0]]).reshape(-1, 4) for r in rd]
    sides, flags, floor = [], [], []
    for _, fs in segs:
        c = F["n"][fs] @ nm3
        v = np.where(np.abs(c) > 1e-3, np.sign(F["low"][fs] * c), 0)
        sides.append(int(v[0]) if np.all(v == v[0]) else 0)
        floor.append(bool(np.all(np.abs(c) <= 1e-3)))
        flags.append(int(np.any(~F["out"][fs])) * 1 + int(np.any(F["out"][fs])) * 2)
    curved_a = not (len(E[0]) == len(E[1]) == len(E[2]))
    rates = np.zeros((len(E[0]), 4))
    if not curved_a and len(E[0]):
        j1 = [int(np.argmin(np.abs(E[1] - e).sum(axis=1))) for e in E[0]]
        j2 = [int(np.argmin(np.abs(E[2] - e).sum(axis=1))) for e in E[0]]
        lo, hi = E[1][j1], E[2][j2]
        rates = (hi - lo) / (0.5 * ell)
        curved_a = bool(np.any(np.abs(E[0] - 0.5 * (lo + hi)) > GUARD * np.maximum(1.0, np.abs(E[0]))))
    if curved_a:
        rates = np.zeros((len(E[0]), 4))      # W-c0-6: no rate stands; the midpoint's traces, flagged WALL_CURVED
    return E[0], sides, flags, rates, curved_a, bent > 0, floor


def _frame(ch, s0, s1):
    """one straight piece's frame: A, its length L, u along the chain's direction, n its left normal, n_m THE ONE NORMAL
    into the metal (erratum E1: the chain's metal normal of the piece, base 13's nmetal = P1's metal_left flag's normal,
    as rate_rows reads it), and whether n_m is +-n within GUARD (counted, never repaired)."""
    S = RS._H["S"]
    A, B = S.sec13.at(ch, s0)[0], S.sec13.at(ch, s1)[0]
    L = float(np.linalg.norm(B - A))
    u = (B - A) / L
    n = np.array([-u[1], u[0]])
    sc = np.asarray(ch.s, float)
    nm = np.asarray(ch.nmetal, float)[min(int(np.searchsorted(sc, s0 + 0.5 * (s1 - s0)) - 1), len(ch.nmetal) - 1)][:2]
    nm = nm / np.linalg.norm(nm)
    sg = 1.0 if float(n @ nm) >= 0 else -1.0
    return A, L, u, n, sg * n, bool(abs(abs(float(n @ nm)) - 1.0) <= 1e-6)


def _content(lay, zs, p, nm, u, a):
    """the metal intervals at a sub-stretch's midpoint p (11.1-11.2; the section test's reading: own sheet first, snap0,
    then the facing one): rows (sheet, x_lo, x_hi, conductor label, relation, law, rate_lo, rate_hi) with relation 1 SAME
    / 2 OTHER against the own edge's conductor (the own interval starting at x = 0) and law 0 (PEC: the recorder's
    stand-in); the own edge's label (-1: no own interval at 0, counted)."""
    own = _intervals(lay, zs[0], p, nm, a, u, True)
    lab = next((c for x0, _, c, _, _ in own if x0 == 0.0), -1)
    far = _intervals(lay, zs[1], p, nm, a, u, False) if len(zs) > 1 else []
    rows = [(sh, x0, x1, c, 1 if c == lab else 2, 0, r0, r1) for sh, iv in ((0, own), (1, far)) for x0, x1, c, r0, r1 in iv]
    return rows, lab



def _face_edges(F, A, u, n, L, a, z0):
    """P3B-R29's DIEL events of the face reading: the kept faces' edges near the own straight piece in its frame (along,
    across, height), as sr1_13._diel_frame reads the DIEL edges: _diel_ev then gives a face corner in the box (DIEL-END: a
    face begins or ends) and a face edge crossing a box face (DIEL-BOX: a trace's end enters or leaves the box)."""
    X = A[None, :] + np.linspace(0.0, L, max(2, int(np.ceil(L / 1.0)) + 1))[:, None] * u[None, :]
    h = F["etree"].query_ball_point(np.c_[X, np.full(len(X), z0)], float(np.sqrt(2.0) * a) + 1.0 + F["ehalf"])
    ids = np.unique(np.concatenate([np.asarray(x, np.int64) for x in h])) if len(h) else np.zeros(0, np.int64)
    o = np.array([A[0], A[1], z0])
    Fr = np.array([[u[0], u[1], 0.0], [n[0], n[1], 0.0], [0.0, 0.0, 1.0]])
    return (F["EA"][ids] - o) @ Fr.T, (F["EB"][ids] - o) @ Fr.T


def _box_lines(F, A, u, n, L, a, z0):
    """the rest of P3B-R29's 'a trace's end enters or leaves the box': where a face meets one of the box's four corner lines
    (across = +-a, height = +-a, along the piece), its trace's end passes a corner of the box (DIEL-BOX)."""
    X = A[None, :] + np.linspace(0.0, L, max(2, int(np.ceil(L / 1.0)) + 1))[:, None] * u[None, :]
    h = F["tree"].query_ball_point(np.c_[X, np.full(len(X), z0)], float(np.sqrt(2.0) * a) + 1.0 + F["r"])
    ids = np.unique(np.concatenate([np.asarray(x, np.int64) for x in h])) if len(h) else np.zeros(0, np.int64)
    Fr = np.array([[u[0], u[1], 0.0], [n[0], n[1], 0.0], [0.0, 0.0, 1.0]])
    V = (F["V"][ids] - np.array([A[0], A[1], z0])) @ Fr.T
    e1, e2, ev = V[:, 1] - V[:, 0], V[:, 2] - V[:, 0], []
    det = e1[:, 1] * e2[:, 2] - e1[:, 2] * e2[:, 1]
    ok = np.abs(det) > 1e-14 * np.maximum(1.0, (e1 ** 2).sum(1) * (e2 ** 2).sum(1))
    for cx in (-a, a):
        for ch in (-a, a):
            rx, rh = cx - V[ok, 0, 1], ch - V[ok, 0, 2]
            s1 = (rx * e2[ok, 2] - rh * e2[ok, 1]) / det[ok]
            s2 = (e1[ok, 1] * rh - e1[ok, 2] * rx) / det[ok]
            m = (s1 >= 0) & (s2 >= 0) & (s1 + s2 <= 1)
            ev.append((V[ok, 0, 0] + s1 * e1[ok, 0] + s2 * e2[ok, 0])[m])
    ev = np.concatenate(ev)
    ev = ev[(ev > 0) & (ev < L)]
    return ev, np.full(len(ev), KIND_DBOX, np.uint8)

def narrow_widths(met, a):
    """erratum E11 (CLAUSE.md (b)): the narrow widths at the owned edge from a station's metal rows (sheet, x_lo, x_hi, ...,
    rate_lo, rate_hi): g = -(the largest own-sheet x_hi in (-a, 0)), either relation, its rate -rate_hi; w = x_hi of the
    own-sheet row from x_lo = 0 when x_hi < a, its rate +rate_hi. Returns ((g, r_g) or None, (w, r_w) or None)."""
    own = [m for m in met if m[0] == 0]
    gs = [m for m in own if -a < m[2] < 0.0]
    ws = [m for m in own if m[1] == 0.0 and m[2] < a]
    g = max(gs, key=lambda m: m[2]) if gs else None
    return ((-g[2], -g[7]) if g else None), ((ws[0][2], ws[0][7]) if ws else None)


def narrow_cells(d, r, l, t, c):
    """erratum E11 (CLAUSE.md (e)): the cells one narrow width (d at the sub-stretch's midpoint, rate r) asks on length l:
    ceil(4 |r| l / min(t, eps d_min / c)), d_min = d - |r| l / 2 its smallest on the sub-stretch; 1 at the least; None when
    d_min <= 0 (the width closes on the sub-stretch: no tolerance; counted by the caller, the term absent: wording W-c6-13)."""
    dmin = d - abs(r) * l / 2
    if dmin <= 0.0:
        return None
    return max(1, int(np.ceil(4.0 * abs(r) * l / min(t, NARROW_EPS * dmin / c) - 1e-12)))


def stretch_subs(kind, sid, g, sa, sb):
    """one stretch's sub-stretches (11.1) with their content read once at the midpoint, the signed rates (per unit of
    kept arclength), v, n = max(1, ceil(4 v l / t), on a section stretch each narrow width's cells: E11, E11b) and, beside them, sr1_13's
    DIEL-edge wall bits and rate_rows' v."""
    S, F = RS._H["S"], RS._H["F"]
    lay, ch = S._G["lay"], S._G["chains"][g]
    R = lay.R
    a, z0, t = S.A_R * R, float(ch.x[0, 2]), RS.T_R * R
    zf = lay.facing(z0)
    zs = [z0] if zf is None else [z0, zf]
    out = []
    for s0, s1, k0, k1, n0, n1 in _pieces(ch, sa, sb):
        A, L, u, n, nm, nm_ok = _frame(ch, s0, s1)
        P, Q, po = S._diel_frame(A, u, n, L, a, z0)
        evs = [_metal_ev(A, u, n, L, a, lay, z) for z in zs] + [_diel_ev(P, Q, a, L), _diel_ev(*_face_edges(F, A, u, n, L, a, z0), a, L),
                                                                _box_lines(F, A, u, n, L, a, z0)]
        MP, MQ = RS._metal_frame(lay, zs, A, u, n, L, a, R)
        sc = (s1 - s0) / L
        for e0, e1, se0, se1, q0, q1 in _subs(L, s0, s1, k0, k1, evs):
            em = 0.5 * (e0 + e1)
            met, lab = _content(lay, zs, A + em * u, nm, u, a)
            W = wall_read(F, A, u, nm, z0, e0, e1, a)
            v = max([abs(r) for m in met for r in m[6:8]] + np.abs(W[3]).ravel().tolist() + [0.0]) / sc
            nt, nn = max(1, int(np.ceil(4.0 * v * (se1 - se0) / t - 1e-12))), []      # erratum E11: the narrow widths' terms
            for wd, c in zip(narrow_widths(met, a) if kind == 0 else (None, None), (C_GAP, C_STRIP)):    # E11b: sections only
                if wd is not None:
                    nn.append(narrow_cells(wd[0], wd[1] / sc, se1 - se0, t, c))
            out.append(dict(g=g, kind=kind, sid=sid, se=(se0, se1), ek=(q0, q1), en=(n0 if e0 == 0.0 and q0 == KIND_NODE else -1,
                            n1 if e1 == L and q1 == KIND_NODE else -1), u=u, nm=nm, nm_ok=nm_ok, z0=z0, zf=zf,
                            smid=s0 + em * sc, sc=sc, met=met, lab=lab, W=W, v=v, nt=nt, nz=nn.count(None),
                            n=max([nt] + [k for k in nn if k is not None]),
                            dl=S._wall_at(P, Q, po, em, a), v_rule=max(RS._rate(MP, MQ, em, a), RS._rate(P, Q, em, a))))
    return out


def _sub_arrays(subs):
    """LIST SubStretches' fields of a chunk's sub-stretches (12.9 + erratum E5); station0 relative to the chunk. The rates
    in the station content's order (m_x_lo, m_x_hi of each metal interval, then x0, h0, x1, h1 of each wall segment), per
    unit of kept arclength."""
    rate = [np.r_[np.array([m[6:8] for m in d["met"]]).ravel(), np.asarray(d["W"][3]).ravel()] / d["sc"] for d in subs]
    nc = np.array([d["n"] for d in subs], np.int32)
    wall = np.array([(1 if any(f & 1 for f in d["W"][2]) else 0) | (2 if any(f & 2 for f in d["W"][2]) else 0)
                     for d in subs], np.uint8)
    return dict(chain=np.array([d["g"] for d in subs], np.int32), claim_kind=np.array([d["kind"] for d in subs], np.uint8),
                stretch=np.array([d["sid"] for d in subs], np.int32), s_ev0=np.array([d["se"][0] for d in subs]),
                s_ev1=np.array([d["se"][1] for d in subs]), ev_kind0=np.array([d["ek"][0] for d in subs], np.uint8),
                ev_kind1=np.array([d["ek"][1] for d in subs], np.uint8), ev_node0=np.array([d["en"][0] for d in subs], np.int32),
                ev_node1=np.array([d["en"][1] for d in subs], np.int32),
                n_m=np.array([np.r_[d["nm"], 0.0] for d in subs]).reshape(-1, 3),
                r_off=np.r_[0, np.cumsum([len(r) for r in rate])].astype(np.int64),
                rate=np.concatenate(rate + [np.zeros(0)]), v=np.array([d["v"] for d in subs]), n_cells=nc, wall=wall,
                station0=np.r_[0, np.cumsum(nc)[:-1]].astype(np.int64))


def _claim_at(d, s):
    """the ClaimSet id of the claim whose part holds each station's point s (W-c0-4: a run's cell may straddle two claims of
    one run, which touch with equal content; the station's own point decides); -1 where none holds it (counted)."""
    if d["kind"] == 1:
        return np.full(len(s), d["sid"], np.int32)
    idx, a, b = RS._H["secparts"].get(d["g"], (np.zeros(0, np.int64), np.zeros(0), np.zeros(0)))
    j = np.searchsorted(a, s, side="right") - 1
    ok = (j >= 0) & (s <= b[np.maximum(j, 0)] + 1e-6)
    return np.where(ok, idx[np.maximum(j, 0)], -1).astype(np.int32)


def _expand_one(d, k):
    """the stations of one sub-stretch (chunk row k): n equal cells sharing their ends as ONE number each, a station at
    each cell's midpoint, its content = the midpoint's moved by rate x (s - s_mid)."""
    S = RS._H["S"]
    ch, n, (se0, se1) = S._G["chains"][d["g"]], d["n"], d["se"]
    b = se0 + (se1 - se0) * np.arange(n + 1) / n
    b[0], b[-1] = se0, se1
    s, ds = 0.5 * (b[:-1] + b[1:]), 0.5 * (b[:-1] + b[1:]) - d["smid"]
    xy, z = S.sec13.at(ch, s)
    u3, nm3 = np.r_[d["u"], 0.0], np.r_[d["nm"], 0.0]
    nz3 = np.cross(u3, nm3)
    M = np.array(d["met"], float).reshape(-1, 8)
    W, Wr = np.asarray(d["W"][0]).reshape(-1, 4), np.asarray(d["W"][3]).reshape(-1, 4) / d["sc"]
    fl = int(any(f & 1 for f in d["W"][2])) * F_WALL_IN | int(any(f & 2 for f in d["W"][2])) * F_WALL_OUT \
        | (F_CURVED if d["W"][4] else 0)                         # P3B-R30: (a) only; a bent trace is its pieces
    cl = _claim_at(d, s)
    cf = np.where(cl >= 0, RS._H["C"]["flags"][np.maximum(cl, 0)], 0).astype(np.uint8)
    one = lambda v, t: np.full(n, v, t)                                    # noqa: E731
    return dict(claim_kind=one(d["kind"], np.uint8), stretch=one(d["sid"], np.int32), claim=cl, chain=one(d["g"], np.int32),
                s=s, s_lo=b[:-1], s_hi=b[1:], sub_stretch=one(k, np.int32), x=np.c_[xy[0], xy[1], np.full(n, z)],
                u=np.tile(u3, (n, 1)), n_m=np.tile(nm3, (n, 1)), n_z=np.tile(nz3, (n, 1)), kap=np.full(n, np.nan), kR=np.full(n, np.nan),
                m_n=one(len(M), np.int64), m_sheet=np.tile(M[:, 0], n).astype(np.uint8),
                m_x_lo=(M[:, 1][None] + M[:, 6][None] / d["sc"] * ds[:, None]).ravel(),
                m_x_hi=(M[:, 2][None] + M[:, 7][None] / d["sc"] * ds[:, None]).ravel(),
                m_conductor=np.tile(M[:, 3], n).astype(np.int32), m_relation=np.tile(M[:, 4], n).astype(np.uint8),
                m_law=np.tile(M[:, 5], n).astype(np.uint8), h_facing=one(np.nan if d["zf"] is None else (d["zf"] - d["z0"]) * nz3[2], float),
                w_n=one(len(W), np.int64), w_seg=(W[None] + Wr[None] * ds[:, None, None]).reshape(-1, 4),
                w_flags=np.tile(np.asarray(d["W"][2], np.uint8), n), w_side=np.tile(np.asarray(d["W"][1], np.int8), n),
                i_n=one(0, np.int64), flags=(cf | fl).astype(np.uint8))


def _chunk(items):
    """a chunk of stretches -> (LIST SubStretches' arrays, LIST StationList's arrays with per-station counts m_n / w_n /
    i_n, per sub-stretch diagnostics); ids are chunk-relative (the parent offsets them)."""
    subs = [d for it in items for d in stretch_subs(*it)]
    if not subs:
        return None
    st = [_expand_one(d, k) for k, d in enumerate(subs)]
    t = RS.T_R * RS._H["S"]._G["lay"].R
    diag = np.array([(d["nm_ok"], d["lab"] < 0, d["W"][4], d["W"][5], d["dl"][0], d["dl"][1], len(d["W"][0]) > 0,
                      max(1, int(np.ceil(4.0 * d["v_rule"] * (d["se"][1] - d["se"][0]) / t - 1e-12))), d["n"],
                      d["se"][1] - d["se"][0], sum(1 for x in d["W"][1] if x == 0), d["nt"], d["nz"],
                      sum(1 for x, f in zip(d["W"][1], d["W"][6]) if x == 0 and f)) for d in subs], float)
    return _sub_arrays(subs), {k: np.concatenate([s[k] for s in st]) for k in st[0]}, diag


def setup(b13, plan, chip, dielp, tiledir, faces, mesh):
    """base 13's chip set-up (sr1_13.setup, as record_sections' chip mode), the claim table, the section parts per chain,
    the dielectric interface faces; returns the stretch list and a record of the inputs."""
    RS.reference(b13)
    import sr1_13 as S
    import station13 as ST
    pres, chains, info = S.setup(plan, chip, dielp)
    RS._H["S"] = S
    r, parts, metas = RS.load_tiles(tiledir)
    C = RS._H["C"] = claim_table(r, parts)
    sp = {}
    for i in np.nonzero(C["section"])[0].tolist():
        sp.setdefault(int(C["g"][i]), []).append(i)
    RS._H["secparts"] = {g: (np.array(v, np.int64), C["a"][v], C["b"][v]) for g, v in sp.items()}
    lay = S._G["lay"]
    RS._H["F"] = F = wall_faces(faces, mesh, sorted(lay.sheets), lay.R, S.A_R * lay.R, ST.OUTLINE_UM)
    rec = dict(chip=chip, plan=plan, tiles=len(metas), claims=int(len(C["g"])), section_claims=int(C["section"].sum()),
               faces=dict(all=F["n_all"], in_sheet_plane=F["n_insheet"], kept=F["n_kept"], outline=int(F["out"].sum()),
                          outline_one_line=F["n_out_one"]),
               sheets=sorted(float(z) for z in lay.sheets), R=float(lay.R), a=float(S.A_R * lay.R), info=info,
               mesh=mesh, mesh_sha256=_sha256_file(mesh),
               tiles_digest=hashlib.sha256("".join(sorted(_sha256_file(os.path.join(tiledir, f)) for f in os.listdir(tiledir)
                                                          if f.endswith(".npz"))).encode()).hexdigest())
    return stretch_table(C), rec


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def run_stations(b13, plan, chip, dielp, tiledir, faces, mesh, outdir, nproc):
    """the chip's station files (11.8) and one summary line (the counts of the contact)."""
    from multiprocessing import Pool
    t0, nproc = time.time(), int(nproc)
    st, rec = setup(b13, plan, chip, dielp, tiledir, faces, mesh)
    print(json.dumps(dict(setup_s=round(time.time() - t0, 1), stretches=len(st), faces=rec["faces"])), flush=True)
    parts = [st[q[0]:q[-1] + 1] for q in np.array_split(np.arange(len(st)), max(1, nproc * 64)) if len(q)]
    SUB, STA, DG, ns, nb = [], [], [], 0, 0
    with Pool(nproc) as pool:
        for i, res in enumerate(pool.imap(_chunk, parts, chunksize=1)):
            if res is not None:
                sub, sta, dg = res
                sub["station0"] += ns
                sta["sub_stretch"] += nb
                ns, nb = ns + len(sta["s"]), nb + len(sub["s_ev0"])
                SUB.append(sub), STA.append(sta), DG.append(dg)
            if i % max(1, len(parts) // 10) == 0:
                print(json.dumps(dict(chunk=i, of=len(parts), stations=ns, subs=nb, t_s=round(time.time() - t0, 1))), flush=True)
    sub = {k: np.concatenate([x[k] for x in SUB]) for k in SUB[0] if k != "r_off"}
    sub["r_off"] = np.r_[0, np.cumsum(np.concatenate([np.diff(x["r_off"]) for x in SUB]))].astype(np.int64)
    sta = {k: np.concatenate([x[k] for x in STA]) for k in STA[0]}
    for c in "mwi":
        sta[c + "_off"] = np.r_[0, np.cumsum(sta.pop(c + "_n"))].astype(np.int64)
    A, BR = os.environ.get("IDV2_STATEMENT_ASSET", ""), os.environ.get("PALACE_IDV2_BRIDGE", "")
    if A:
        sta["kR"], rec["kap_read"] = statement_kR(sta["x"], sta["chain"], sta["s"], A, BR, outdir.rstrip("/") + ".kr")
        rec["kap_source"] = dict(asset=A, asset_sha256=_sha256_file(A), bridge=BR, bridge_sha256=_sha256_file(BR))
    else:
        rec["kap_read"], rec["kap_source"] = None, "not read (IDV2_STATEMENT_ASSET unset): kap = kR = NaN everywhere"
    sta["kap"] = sta["kR"] / rec["R"]
    rec["seconds"] = round(time.time() - t0, 1)
    return write(outdir, sub, sta, np.concatenate(DG), rec)


def _statement_chains(asset):
    """the statement's input chains of the reference's stage-A asset: per chain (its order) the polyline P (closed: its
    closing node appended), the node arclengths (closed: T appended), T, its metal side (+1 metal_left, -1 not) and its
    plan box (lo, hi)."""
    z = np.load(asset)
    P, Po, s, so, T, ml, cl = z["P"], z["P.off"], z["s"], z["s.off"], z["T"], z["metal_left"], z["closed"]
    out = []
    for k in range(len(T)):
        Q, sk = P[Po[k]:Po[k + 1]].reshape(-1, 2), s[so[k]:so[k + 1]]
        if cl[k]:
            Q, sk = np.r_[Q, Q[:1]], np.r_[sk, T[k]]
        out.append((Q, sk, float(T[k]), 1.0 if ml[k] else -1.0, Q.min(axis=0), Q.max(axis=0)))
    return out


def _project_on(Q, sq, xy, js):
    """each point's nearest foot on the candidate segments js (one row of segment ids a point): (distance, q)."""
    A, d = Q[js], Q[js + 1] - Q[js]
    ll = np.maximum((d * d).sum(-1), 1e-300)
    t = np.clip(((xy[:, None] - A) * d).sum(-1) / ll, 0.0, 1.0)
    dd = np.linalg.norm(A + t[..., None] * d - xy[:, None], axis=-1)
    a = np.argmin(dd, axis=1)
    r = np.arange(len(xy))
    return dd[r, a], (sq[js] + t * np.sqrt(ll))[r, a]


def _chain_q(ref, xy, s, tol):
    """the statement chain under one base-13 chain's stations (xy in its plane, s its arclength) and each station's q on it:
    the one chain whose polyline lies within tol of 16 spread stations (none or several: (-1 or -2, None), counted); then
    every station on the 7 segments about q0 + d (s - s0) (d = +-1 the two directions), the rest on every segment; q NaN
    beyond tol (counted)."""
    pick = np.unique(np.linspace(0, len(s) - 1, min(16, len(s))).astype(np.int64))
    every = lambda Q, i: np.broadcast_to(np.arange(len(Q) - 1), (len(i), len(Q) - 1))   # noqa: E731
    ks = [k for k, (Q, sq, T, _, lo, hi) in enumerate(ref) if np.all(xy[pick] >= lo - tol) and np.all(xy[pick] <= hi + tol)
          and _project_on(Q, sq, xy[pick], every(Q, pick))[0].max() <= tol]
    if len(ks) != 1:
        return (-1 if not ks else -2), None
    Q, sq, T, n = ref[ks[0]][0], ref[ks[0]][1], ref[ks[0]][2], len(ref[ks[0]][0]) - 1
    closed = bool(np.array_equal(Q[0], Q[-1]))
    wrap = (lambda v: np.mod(v, T)) if closed else (lambda v: np.clip(v, 0.0, T))          # noqa: E731
    qa, qb, ds = _project_on(Q, sq, xy[pick[:1]], every(Q, pick[:1]))[1][0], \
        _project_on(Q, sq, xy[pick[-1:]], every(Q, pick[-1:]))[1][0], s[pick[-1]] - s[pick[0]]
    d = 1.0 if abs(wrap(qa + ds - qb + T / 2) - T / 2) <= abs(wrap(qa - ds - qb + T / 2) - T / 2) else -1.0
    j0 = np.clip(np.searchsorted(sq, wrap(qa + d * (s - s[pick[0]])), side="right") - 1, 0, n - 1)
    dist, q = _project_on(Q, sq, xy, np.mod(j0[:, None] + np.arange(-3, 4)[None], n))
    far, step = np.nonzero(dist > tol)[0], max(1, 4000000 // n)
    for c in range(0, len(far), step):
        i = far[c:c + step]
        dist[i], q[i] = _project_on(Q, sq, xy[i], every(Q, i))
    return ks[0], np.where(dist <= tol, wrap(q), np.nan)


def _bridge_read(bridge, asset, q, k, n_chains, scratch):
    """P2's Read at the points q of the statement chains k (palace-idv2-bridge read on the stage-A asset; scratch removed
    after): (code, kR) per point, in the order given."""
    import shutil
    import subprocess
    j = np.argsort(k, kind="stable")
    os.makedirs(scratch, exist_ok=True)
    off = np.r_[0, np.cumsum(np.bincount(k[j], minlength=n_chains))].astype("<i8")
    np.savez(os.path.join(scratch, "points.npz"), **{"q": q[j].astype("<f8"), "q.off": off})
    subprocess.run([bridge, "read", asset, os.path.join(scratch, "points.npz"), os.path.join(scratch, "read")], check=True)
    code, kr = np.empty(len(q), np.int64), np.empty(len(q))
    code[j], kr[j] = (np.load(os.path.join(scratch, "read", f + ".npy")) for f in ("code", "kR"))
    shutil.rmtree(scratch)
    return code, kr


def statement_kR(x, chain, s, asset, bridge, scratch):
    """erratum E12, P3B-R41 (1): kR at each station = the reference's round-19h statement reading at the station's
    coordinate (P2's Read on the reference's stage-A asset: W-fix-1) where it reads SECTION (code 0), times the chain's
    metal side (+1 on a metal_left chain: kap > 0 where the metal is convex); NaN elsewhere, never 0 by default.
    Returns (kR, counts)."""
    ref = _statement_chains(asset)
    k_of, q = np.full(len(s), -1, np.int64), np.full(len(s), np.nan)
    cnt = dict(no_chain=0, several_chains=0)
    o = np.lexsort((s, chain))
    cut = np.r_[0, np.flatnonzero(np.diff(chain[o])) + 1, len(o)]
    for a, b in zip(cut[:-1], cut[1:]):
        i = o[a:b]
        k, qi = _chain_q(ref, x[i, :2], s[i], KAP_REACH)
        if k < 0:
            cnt["no_chain" if k == -1 else "several_chains"] += int(len(i))
        else:
            k_of[i], q[i] = k, qi
    j = np.nonzero(np.isfinite(q))[0]
    code, kr = _bridge_read(bridge, asset, q[j], k_of[j], len(ref), scratch)
    kR, sg = np.full(len(s), np.nan), np.array([r[3] for r in ref])
    kR[j] = np.where(code == 0, kr * sg[k_of[j]], np.nan)
    cnt.update(off_input=int(((k_of >= 0) & ~np.isfinite(q)).sum()), read=int(len(j)), section=int((code == 0).sum()),
               turn=int((code == 1).sum()), window=int((code == 2).sum()), section_kR_nan=int(((code == 0) & ~np.isfinite(kr)).sum()))
    return kR, cnt

STATION_FIELDS = ("claim_kind", "stretch", "claim", "chain", "s", "s_lo", "s_hi", "sub_stretch", "x", "u", "n_m", "n_z", "kap",
                  "kR", "m_off", "m_sheet", "m_x_lo", "m_x_hi", "m_conductor", "m_relation", "m_law", "h_facing", "w_off",
                  "w_seg", "w_flags", "w_side", "i_off", "i_x", "i_h", "i_parity", "flags")
SUB_FIELDS = ("chain", "claim_kind", "stretch", "s_ev0", "s_ev1", "ev_kind0", "ev_kind1", "ev_node0", "ev_node1", "n_m",
              "r_off", "rate", "v", "n_cells", "wall", "station0")


def _save(outdir, lst, name, arr):
    """one field as OUTDIR/<list>.<field>.npy (W-c0-5: the two lists share four names), little-endian, C order; its
    header entry with the sha256 of the array's bytes."""
    arr = np.ascontiguousarray(arr, dtype=np.asarray(arr).dtype.newbyteorder("<"))
    np.save(os.path.join(outdir, "%s.%s.npy" % (lst, name)), arr, allow_pickle=False)
    return dict(list=lst, name=name, file="%s.%s.npy" % (lst, name), dtype=arr.dtype.str, shape=list(arr.shape),
                sha256=hashlib.sha256(arr.tobytes()).hexdigest())


def write(outdir, sub, sta, dg, rec):
    """the station files (11.8) + summary.json (the counts); prints the summary."""
    os.makedirs(outdir, exist_ok=True)
    sta.update(i_x=np.zeros(0), i_h=np.zeros(0), i_parity=np.zeros(0, np.int8))
    arrays = [_save(outdir, "StationList", k, sta[k]) for k in STATION_FIELDS] + \
             [_save(outdir, "SubStretches", k, sub[k]) for k in SUB_FIELDS]
    R, mesh = rec["R"], rec["mesh"]
    hdr = dict(schema=SCHEMA, R=R, t_R=RS.T_R, a_R=rec["a"] / R, delta=RS.T_R * R / 8.0, delta_R=RS.T_R / 8.0,
               units="mesh units (um); kap 1 / mesh unit", mesh=mesh, mesh_sha256=rec["mesh_sha256"],
               identification_digest=rec["tiles_digest"], n_stations=int(len(sta["s"])), n_sub=int(len(sub["s_ev0"])),
               n_conductors=int(sta["m_conductor"].max(initial=-1) + 1), arrays=arrays, recorder=STAND_INS,
               kap_source=rec["kap_source"], sha256_of="the array's C-order little-endian bytes (numpy tobytes)")
    json.dump(hdr, open(os.path.join(outdir, "header.json"), "w"), indent=1)
    sm = summary(sub, sta, dg, rec)
    json.dump(sm, open(os.path.join(outdir, "summary.json"), "w"), indent=1, default=float)
    print(json.dumps(sm, default=float))
    return sm


STAND_INS = dict(
    claim="ClaimSet id = the claim part's row in all parts of the tile records sorted by (chain, t0) (W-c0-2: a claim cut by a "
          "core boundary is two parts); a station's claim = the part holding its point s (W-c0-4)",
    stretch="claim_kind 0: the row of the maximal run of section claims on a chain (sorted by chain, start), the SectionHomes "
            "stand-in (runs are not split where touching homes differ in content); claim_kind 1: the claim id",
    frame="u along base 13's chain direction; n_m = +-(the piece's left normal) by the sign of base 13's nmetal (erratum E1)",
    m_conductor="the layout's conductor label (base 13's metal13 naming), not 12.4's ids; m_law 0 (PEC) everywhere",
    kap="kR = the reference's round-19h statement reading at the station's coordinate (its projection, within KAP_REACH, on "
        "the statement's input chain: P2's Read on the reference's stage-A asset, kap_source; W-fix-1) where it reads "
        "SECTION (code 0), signed by the chain's metal side (kap > 0 where the metal is convex); kap = kR / R; NaN where it "
        "reads TURN or WINDOW or no chain is found (erratum E12, P3B-R41 (1)); never 0 by default (0 = a straight section)",
    walls="w_seg = the merged traces of the dielectric interface faces not in a sheet plane (P3B-R29), from the mesh's "
          "tetrahedra (bin/diel_faces.py); w_side the lower permittivity's side along n_m; w_flags bit 1 = a face on the "
          "faces' plan outline (station13's rule)",
    flags="bit 5 (32) WALL_CURVED (erratum E7; P3B-R30: a trace end not linear between two events only); bits 2-4 from "
          "the claim's tile record row",
    images="i_off all 0: no truncation item lies within the halo of metal on the chips (RULINGS v2)",
    files="<list>.<field>.npy (W-c0-5: StationList and SubStretches share the names chain, claim_kind, stretch, n_m)")


def kap_counts(sta, t1):
    """P3B-R37's gate on the files (P3B-R41 (1)): per claim kind the stations with kap NaN and their length (s_hi - s_lo),
    among all stations and among the T1 OWNERS' (a claim under base 13's final T1 owner: its tile record's home >= 0), with
    the share of the T1 owners' length; on the section stations |kR| above 0.01 / 0.05 / 0.1 and exactly 0; kR's sign
    against the kept polyline's turn toward the metal (successive stations of a chain whose u differs, both |kR| > 0.05)."""
    k, kR, w = sta["claim_kind"], sta["kR"], sta["s_hi"] - sta["s_lo"]
    nan, own = ~np.isfinite(kR), np.where(sta["claim"] >= 0, t1[np.maximum(sta["claim"], 0)], False)
    L1 = float(w[own].sum())
    by = {str(q): dict(stations=int((k == q).sum()), nan=int((nan & (k == q)).sum()), nan_um=float(w[nan & (k == q)].sum()),
                       t1_stations=int((own & (k == q)).sum()), t1_nan=int((own & nan & (k == q)).sum()),
                       t1_nan_um=float(w[own & nan & (k == q)].sum()),
                       t1_nan_share=float(w[own & nan & (k == q)].sum()) / L1 if L1 > 0 else 0.0) for q in (0, 1)}
    sec = (k == 0) & ~nan
    a = np.where(sec, np.abs(np.nan_to_num(kR)), 0.0)
    dist = dict(read=int(sec.sum()), zero=int((sec & (kR == 0)).sum()), max=float(a.max(initial=0.0)),
                **{"over_%g" % t: int((a > t).sum()) for t in (0.01, 0.05, 0.1)})
    o = np.lexsort((sta["s"], sta["chain"]))
    u, nm, c, kk = sta["u"][o], sta["n_m"][o], sta["chain"][o], np.nan_to_num(kR[o])
    turn = ((u[1:] - u[:-1]) * nm[:-1]).sum(1)
    m = (c[1:] == c[:-1]) & (np.abs(turn) > 1e-9) & (np.abs(kk[1:]) > 0.05) & (np.abs(kk[:-1]) > 0.05)
    return dict(by_kind=by, t1_owners_um=L1, all_zero=bool(np.all(np.nan_to_num(kR, nan=1.0) == 0.0)), section_abs_kR=dist,
                sign_vs_turn=dict(pairs=int(m.sum()), agree=int((m & (np.sign(turn) == np.sign(kk[:-1]))).sum())))


def summary(sub, sta, dg, rec):
    """the counts the contact gives (per chip): stations by kind; the rule with P3B-R29's wall rates against rate_rows'
    v (commit 0's count); WALL-CURVED (P3B-R30) and the bent traces; R29 (4): the DIEL-edge wall reading against the faces'; the sides."""
    n, k = dg[:, 8], sub["claim_kind"]
    st = lambda m: int(n[m].sum())                                         # noqa: E731
    dl, fw, ca, cb = (dg[:, 4] > 0) | (dg[:, 5] > 0), dg[:, 6] > 0, dg[:, 2] > 0, dg[:, 3] > 0
    ws = sta["w_side"]
    return dict(rec, stations=int(len(sta["s"])), substretches=int(len(n)),
                by_kind={str(q): dict(stations=st(k == q), subs=int((k == q).sum()), length_um=float(dg[k == q, 9].sum()),
                                      stations_rule_v=int(dg[k == q, 7].sum()), stations_t_only=int(dg[k == q, 11].sum()),
                                      narrowed_subs=int(((dg[:, 11] != n) & (k == q)).sum())) for q in (0, 1)},
                narrow_closing_widths=int(dg[:, 12].sum()),
                subs_n_differs=int((dg[:, 7] != n).sum()), wall_subs_faces=int(fw.sum()), wall_stations_faces=st(fw),
                wall_curved=dict(subs=int(ca.sum()), stations=st(ca), um=float(dg[ca, 9].sum())),
                bent_trace=dict(subs=int(cb.sum()), stations=st(cb), um=float(dg[cb, 9].sum())),
                r29_4=dict(diel_not_faces_subs=int((dl & ~fw).sum()), diel_not_faces_stations=st(dl & ~fw),
                           faces_not_diel_subs=int((fw & ~dl).sum()), faces_not_diel_stations=st(fw & ~dl)),
                w_side=dict(plus=int((ws > 0).sum()), minus=int((ws < 0).sum()), zero=int((ws == 0).sum()),
                            zero_floor=int((n * dg[:, 13]).sum()), zero_undecided=int((n * (dg[:, 10] - dg[:, 13])).sum()),
                            undecided_subs=int((dg[:, 10] > dg[:, 13]).sum()), floor_subs=int((dg[:, 13] > 0).sum())),
                kap=kap_counts(sta, RS._H["C"]["t1"]),
                nm_not_pm_n_subs=int((dg[:, 0] == 0).sum()), no_own_interval_subs=int((dg[:, 1] > 0).sum()),
                claim_missing_stations=int((sta["claim"] < 0).sum()),
                flags={b: int(((sta["flags"] & v) > 0).sum()) for b, v in (("S_TAPER", F_STAPER), ("TAPER_NB", F_TAPERNB),
                                                                          ("TRUNC_COND", F_TRUNC), ("WALL_CURVED", F_CURVED))},
                bytes=int(sum(v.nbytes for v in sta.values()) + sum(v.nbytes for v in sub.values())))


def main(argv):
    """record_stations.py B13 PLAN CHIP DIEL TILEDIR FACES MESH OUTDIR NPROC; IDV2_STATIONS_SAMPLE=N (a trial) keeps every
    k-th stretch, N in all (the files then hold a sample, named in the summary)."""
    if len(argv) != 9:
        raise SystemExit(__doc__)
    n = int(os.environ.get("IDV2_STATIONS_SAMPLE", "0"))
    if n > 0:
        f = stretch_table
        globals()["stretch_table"] = lambda C: (lambda s: s[::max(1, len(s) // n)][:n])(f(C))
    return run_stations(*argv)


if __name__ == "__main__":
    main(sys.argv[1:])
