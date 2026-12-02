# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The mesh gates G1-G8 of a 2D section leg (thresholds of identv2-expmesh gates.py).

G1 no inverted or degenerate triangle, min SICN >= 1e-4; G2 (thick) >= 2 elements through t
on every metal sidewall; G3 (thick) >= 2 elements through oe on every pedestal wall; G4 >=
2.5 elements across the narrowest gap's floor; G5 the connected metal pieces = the SMP's
intervals; G6 material probes (21 x 21, plus rows at each sheet's depths and at +-t/8 and
+-oe/8 about each of its planes) = the SMP's geometry; G7 the longest edge of the triangles
met by the circle of radius R about the edge point <= R (a guard: in 2D the size rule keeps
it below 0.1 R; ruling P10AE-R11 (b)); G8 triangles <= 5.2 M. Also the mesh class: the
longest edge at the edge point (0, 0) over R. A failing gate is a NOT BUILT cause GATE-Gn.
"""

import numpy as np
from scipy.spatial import cKDTree

SICN_FLOOR, N_FILM, N_OE, N_GAP, H_R, N_EL_MAX = 1e-4, 2.0, 2.0, 2.5, 1.0, 5.2e6
GATES = ("G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8")


def _lines(data, types):
    """{geometric line: (class, (k, 2) element nodes)} of the given class types."""
    return {lt: (c, data["seg"][lt]) for lt, c in data["lcls"].items() if c[0] in types}


def _walls(data, types, X):
    """Per vertical wall of the given types ((facing, x) of its lines): its elements."""
    out = {}
    for lt, (c, e) in _lines(data, types).items():
        P = X[e]
        if np.all(np.abs(P[:, :, 0] - P[0, 0, 0]) < 1e-9):
            key = (c[0].startswith("F"), round(float(P[0, 0, 0]), 6))
            out[key] = out.get(key, 0) + len(e)
    return out


def _sheets(smp):
    """[(prefix, intervals, plane y0, the sign from the plane into its substrate)]."""
    out = [("", smp["own"], 0.0, -1.0)]
    if smp["facing"]:
        out.append(("F", smp["facing"]["intervals"], smp["facing"]["g"], 1.0))
    return out


def _narrowest_gap(smp, data, kind, X):
    """The narrowest gap between two metal intervals of one sheet (both ends inside the
    domain): the elements across its floor."""
    worst = None
    for P, ivs, y0, sgn in _sheets(smp):
        yfl = y0 if kind == "thin" else y0 + sgn * smp["profile"]["oe"]
        for (_, r, _, _), (l, _, _, _) in zip(ivs[:-1], ivs[1:]):
            hmax = 0.0
            for lt, (c, e) in _lines(data, (P + "SA",)).items():
                Q = X[e]
                on = np.all(np.abs(Q[:, :, 1] - yfl) < 1e-9, axis=1)
                on = on & (Q[:, :, 0].min(1) >= r - 1e-9) & (Q[:, :, 0].max(1) <= l + 1e-9)
                if on.any():
                    hmax = max(
                        hmax, float(np.linalg.norm(Q[on, 1] - Q[on, 0], axis=1).max())
                    )
            n = (l - r) / hmax if hmax > 0 else 0.0
            worst = n if worst is None else min(worst, n)
    return worst


def _metal_pieces(data, kind, smp):
    """Connected components of the metal boundary elements by shared nodes, joined through
    the wall where one film meets it (the wall carries no metal line, so a film it cuts
    joins).
    """
    types = ("METAL", "FMETAL") if kind == "thin" else ("MS", "MA", "FMS", "FMA")
    E = [e for _, (c, e) in _lines(data, types).items()]
    if not E:
        return 0
    E = np.vstack(E)
    parent = {int(v): int(v) for v in np.unique(E)}

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    X, a, t = data["X"], smp["a"], smp["profile"]["t"]
    films = [(0.0, t)] + (
        [(smp["facing"]["g"] - t, smp["facing"]["g"])] if smp["facing"] else []
    )
    first = {}
    for v in np.unique(E).tolist():
        x, y = X[v]
        for j, (y0, y1) in enumerate(films):
            if abs(abs(x) - a) < 1e-9 and y0 - 1e-9 <= y <= y1 + 1e-9:
                E = np.vstack([E, [[first.setdefault((j, x > 0), v), v]]])
    for a_, b_ in E.tolist():
        ra, rb = find(a_), find(b_)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    return len({find(v) for v in parent})


def expected_region(smp, kind, x, y):
    """The SMP's material at (x, y): 1 own substrate, 2 air, 3 facing substrate, 0 metal."""
    t, oe = smp["profile"]["t"], smp["profile"]["oe"]
    inm = lambda ivs: any(l < x < r for l, r, _, _ in ivs)
    own = inm(smp["own"])
    if kind == "thick" and own and 0 < y < t:
        return 0
    if y < (0.0 if (own or kind == "thin") else -oe):
        return 1
    if smp["facing"]:
        g, far = smp["facing"]["g"], inm(smp["facing"]["intervals"])
        if kind == "thick" and far and g - t < y < g:
            return 0
        if y > (g if (far or kind == "thin") else g + oe):
            return 3
    return 2


def locate(data, P, k=24):
    """The region of the triangle holding each point of P (0: none: metal or outside)."""
    X, T = data["X"], data["tri"]
    tree = cKDTree(X[T].mean(axis=1))
    out = np.zeros(len(P), np.int64)
    for i, p in enumerate(P):
        for j in tree.query(p, k=min(k, len(T)))[1]:
            a, b, c = X[T[j]]
            M = np.array([b - a, c - a]).T
            lam = np.linalg.solve(M, p - a)
            if lam.min() >= -1e-12 and lam.sum() <= 1 + 1e-12:
                out[i] = data["reg"][j]
                break
    return out


NUDGE_UM = (
    1.234567e-4  # probes are moved off every interface line (a line has no one material)
)


def depth_probes(smp, cols):
    """Rows at each sheet's own depths z from its metal plane into its film (own y = z,
    facing y = g - z): -5oe/4, -3oe/4, -oe/2, -t/4, t/4, t/2, 3t/4, 5t/4, and rows at +-t/8
    and +-oe/8 about each plane of a sheet (the metal plane, the film face, the etched
    floor): a plane displaced by more than oe/8 crosses a row. At the grid's columns and at
    +-t/2 of every metal end of either sheet inside the box; nudged as the grid."""
    a, t, oe = smp["a"], smp["profile"]["t"], smp["profile"]["oe"]
    planes = [
        p + s * d for p in (-oe, 0.0, t) for d in (t / 8, oe / 8) for s in (-1.0, 1.0)
    ]
    base = [-1.25 * oe, -0.75 * oe, -oe / 2, -t / 4, t / 4, t / 2, 0.75 * t, 1.25 * t]
    zs = sorted({round(z, 12) for z in base + planes})
    sheets = [(smp["own"], 0.0, 1.0)]
    if smp["facing"]:
        sheets.append((smp["facing"]["intervals"], smp["facing"]["g"], -1.0))
    ends = [e for ivs, _, _ in sheets for l, r, _, _ in ivs for e in (l, r) if -a < e < a]
    xs = sorted(
        set(cols.tolist()) | {e + s * t / 2 + NUDGE_UM for e in ends for s in (-1.0, 1.0)}
    )
    return [
        (x, y0 + sgn * z + NUDGE_UM)
        for _, y0, sgn in sheets
        for z in zs
        for x in xs
        if -a < x < a
    ]


def probes(smp, n=21, depths=True):
    """The probe grid (+ the depth rows), nudged off every interface line."""
    a = smp["a"]
    v = np.linspace(-a, a, n + 2)[1:-1] + NUDGE_UM
    return np.array(
        [(x, y) for x in v for y in v] + (depth_probes(smp, v) if depths else [])
    )


def gates(smp, data, kind):
    """({G1..G8: {value, pass}}, the mesh class, all passed); never relaxed."""
    X, T, R, t, oe = (
        data["X"],
        data["tri"],
        smp["R"],
        smp["profile"]["t"],
        smp["profile"]["oe"],
    )
    g = {"G1": {"min_sicn": float(data["sicn"].min())}}
    g["G1"]["pass"] = bool(g["G1"]["min_sicn"] >= SICN_FLOOR)
    if kind == "thick":
        for G, types, n in (("G2", ("MA", "FMA"), N_FILM), ("G3", ("SA", "FSA"), N_OE)):
            w = _walls(data, types, X)
            g[G] = {"min_elements": min(w.values()) if w else None}
            g[G]["pass"] = (min(w.values()) >= n) if w else True
    gap = _narrowest_gap(smp, data, kind, X)
    g["G4"] = {"across_narrowest": gap, "pass": True if gap is None else bool(gap >= N_GAP)}
    n_iv = len(smp["own"]) + (len(smp["facing"]["intervals"]) if smp["facing"] else 0)
    g["G5"] = {"pieces": _metal_pieces(data, kind, smp), "intervals": n_iv}
    g["G5"]["pass"] = g["G5"]["pieces"] == n_iv
    g["G6"] = probe_gate(smp, data, kind)
    r = np.hypot(X[T][:, :, 0], X[T][:, :, 1])
    cut = (r.min(axis=1) < R) & (r.max(axis=1) > R)
    L = np.linalg.norm(X[T] - X[T][:, [1, 2, 0]], axis=2).max(axis=1)
    g["G7"] = {"longest_at_R": float(L[cut].max()) if cut.any() else None}
    g["G7"]["pass"] = bool((L[cut] <= H_R * R).all())
    g["G8"] = {"triangles": int(len(T)), "pass": bool(len(T) <= N_EL_MAX)}
    at0 = np.any(r < 1e-9, axis=1)
    cls = {"h_edge_over_R": float(L[at0].max() / R) if at0.any() else None}
    return g, cls, all(v["pass"] for v in g.values())


def probe_gate(smp, data, kind):
    """G6: the material at every probe is the SMP's."""
    P = probes(smp)
    got = locate(data, P)
    want = np.array([expected_region(smp, kind, x, y) for x, y in P])
    bad = np.flatnonzero(got != want)
    first = [[float(P[i, 0]), float(P[i, 1]), int(want[i]), int(got[i])] for i in bad[:5]]
    return {
        "probes": len(P),
        "depth_probes": len(P) - 21 * 21,
        "mismatch": int(len(bad)),
        "pass": bool(len(bad) == 0),
        "first_mismatches": first,
    }


def causes(g):
    """The NOT BUILT causes of a gate record: GATE-Gn for each failed gate, in order."""
    return ["GATE-" + k for k in GATES if k in g and not g[k]["pass"]]
