# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The mesh gates G1-G8 of a 2D section leg (thresholds of identv2-expmesh gates.py).

G1 no inverted or degenerate triangle, min SICN >= 1e-4; G2 (thick) >= 2 elements through t
on every metal sidewall (vertical or sloped, with its fillet); G3 (thick) >= 2 elements
through oe on every pedestal wall (alike); G4 >= 2.5 elements across the narrowest gap's
floor; G5 the connected metal pieces = the SMP's intervals; G6 material probes (21 x 21,
plus rows at each sheet's depths and at +-t/8 and +-oe/8 about each of its planes, plus the
profile's probes beside its sloped faces and fillets) = the SMP's drawn geometry; G7 the
longest edge of the triangles met by the circle of radius R about the edge point <= R (a
guard: in 2D the size rule keeps it below 0.1 R; ruling P10AE-R11 (b)); G8 triangles <=
5.2 M. Also the mesh class: the longest edge at the edge point (0, 0) over R. A failing
gate is a NOT BUILT cause GATE-Gn.
"""

import math

import numpy as np
from scipy.spatial import cKDTree

from . import smp as S

SICN_FLOOR, N_FILM, N_OE, N_GAP, H_R, N_EL_MAX = 1e-4, 2.0, 2.0, 2.5, 1.0, 5.2e6
GATES = ("G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8")


def _lines(data, types):
    """{geometric line: (class, (k, 2) element nodes)} of the given class types."""
    return {lt: (c, data["seg"][lt]) for lt, c in data["lcls"].items() if c[0] in types}


def _walls(data, types, X, smp):
    """Per wall of the given types ((facing, the x of its end) of its vertical, sloped or
    arc lines): its elements."""
    a = smp["a"]
    ends = {
        P: np.array([x for l, r, _, _ in ivs for x in (l, r) if -a < x < a])
        for P, ivs, _, _ in _sheets(smp)
    }
    out = {}
    steps = {(w[0] == "facing", w[1]) for w in smp.get("walls", [])}
    for lt, (c, e) in _lines(data, types).items():
        P = X[e]
        f = c[0].startswith("F")
        if any(f == s and np.all(np.abs(P[:, :, 0] - x) < 1e-9) for s, x in steps):
            continue  # a dielectric step, not a pedestal wall
        if np.ptp(P[:, :, 1]) > 1e-9:
            E = ends["F" if f else ""]
            x = float(E[np.argmin(np.abs(E - P[0, 0, 0]))])
            key = (c[0].startswith("F"), round(x, 6))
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
    lo, hi = S.box_x(smp)
    for P, ivs, y0, sgn in _sheets(smp):
        yfl = y0 if kind == "thin" else y0 + sgn * smp["profile"]["oe"]
        for (_, r, _, _), (l, _, _, _) in zip(ivs[:-1], ivs[1:]):
            if not lo < r < l < hi:  # a gap beyond the axis of a clipped box
                continue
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
    joins; a film the axis of a clipped box cuts keeps its drawn end or a wall: no join).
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


def _drawn(smp, ivs, y0, sgn, x, y):
    """(in a film, in the substrate) of one sheet at (x, y) of the thick leg: the drawn
    profile (W-P10a-14), written apart from the mesher's: v from the plane into the film, u
    from an end into its gap, w from a fillet's centre."""
    p, a = smp["profile"], smp["a"]
    t, oe, rt, rb, th = (
        p["t"],
        p["oe"],
        p["r_top"],
        p["r_bot"],
        math.radians(p["angle_deg"]),
    )
    c, sn, cs = (0.0, 1.0, 0.0)
    if p["angle_deg"] != 90.0:
        c, sn, cs = 1 / math.tan(th), math.sin(th), math.cos(th)
    v, d = sgn * (y - y0), max(-sgn * (y - y0), 0.0)
    film = 0 < v < t and any(
        l + v * c * (l > -a) < x < r - v * c * (r < a) for l, r, *_ in ivs
    )
    sub = v < -oe or (
        v < 0 and any(l - d * c * (l > -a) < x < r + d * c * (r < a) for l, r, *_ in ivs)
    )
    for e, s in [
        (e, s) for l, r, *_ in ivs for e, s in ((l, -1.0), (r, 1.0)) if -a < e < a
    ]:
        u = s * (x - e)
        if film and rt > 0.0 and u < -v * c:  # the top corner's fillet removes metal
            wu, wv = u + t * c + rt * math.tan(th / 2), v - t + rt
            film = not (wu > 0 and sn * wv - cs * wu > 0 and math.hypot(wu, wv) > rt)
        if not sub and rb > 0.0 and -oe < v < 0 and u > -v * c:  # the trench's fillet fills
            wu, wv = u - oe * c - rb * math.tan(th / 2), v + oe - rb
            sub = wu < 0 and sn * wv - cs * wu < 0 and math.hypot(wu, wv) > rb
    return film, sub


def expected_region(smp, kind, x, y):
    """The SMP's material at (x, y): 1 own substrate, 2 air, 3 facing substrate, 0 metal."""
    if in_pocket(smp, x, y):
        return 2
    if kind == "thick":
        film, sub = _drawn(smp, smp["own"], 0.0, 1.0, x, y)
        if film or sub:
            return 0 if film else 1
        if smp["facing"]:
            fac = smp["facing"]
            film, sub = _drawn(smp, fac["intervals"], fac["g"], -1.0, x, y)
            if film or sub:
                return 0 if film else 3
        return 2
    if y < 0.0:  # the thin leg: the planes alone
        return 1
    return 3 if smp["facing"] and y > smp["facing"]["g"] else 2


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


def profile_probes(smp):
    """For a sloped or rounded profile, at every end inside the box: a probe each side of
    the film's face and of the etched wall at their mid-heights (a quarter of the face's run
    off it), and one between each fillet and the sharp corner it replaces (half-way from the
    arc's midpoint to the corner): a vertical or sharp drawing crosses them."""
    p, a = smp["profile"], smp["a"]
    t, oe, rt, rb, th = (
        p["t"],
        p["oe"],
        p["r_top"],
        p["r_bot"],
        math.radians(p["angle_deg"]),
    )
    c = 0.0 if p["angle_deg"] == 90.0 else 1 / math.tan(th)
    local = [(-f * t * c, t / 2) for f in (0.25, 0.75)] + [
        (f * oe * c, -oe / 2) for f in (0.25, 0.75)
    ]
    local = local if c else []
    for r, corner, ctr in (
        (rt, (-t * c, t), (-t * c - rt * math.tan(th / 2), t - rt)),
        (rb, (oe * c, -oe), (oe * c + rb * math.tan(th / 2), -oe + rb)),
    ):
        if r > 0.0:
            f = 0.5 + 0.5 * r / math.dist(corner, ctr)  # the arc's midpoint at f = r / |.|
            local.append(tuple(ctr[i] + f * (corner[i] - ctr[i]) for i in (0, 1)))
    out = []
    for _, ivs, y0, sgn in _sheets(smp):
        ends = [(e, s) for l, r, *_ in ivs for e, s in ((l, -1.0), (r, 1.0)) if -a < e < a]
        out += [(e + s * u, y0 - sgn * v) for e, s in ends for u, v in local]
    return out


def _plane(smp, sheet):
    """(the sheet's plane y0, the sign from it into its substrate)."""
    return (0.0, -1.0) if sheet == "own" else (smp["facing"]["g"], 1.0)


def in_pocket(smp, x, y):
    """(x, y) lies in a pocket's vacuum: on a step's pocket side, between its sheet's plane
    and the pocket's floor (written apart from the mesher's: W-P10a-27)."""
    for sheet, xw, side, depth in smp.get("walls", []):
        y0, sgn = _plane(smp, sheet)
        if side * (x - xw) > 0 and 0 < sgn * (y - y0) < depth:
            return True
    return False


def wall_probes(smp):
    """For every step: probes t/8 either side of it below the etched floor, at half its
    depth and t/8 above its floor, and t/8 either side of a floor inside the box half-way
    along it: a step or a floor displaced by t/4 crosses one."""
    a, t, oe = smp["a"], smp["profile"]["t"], smp["profile"]["oe"]
    out = []
    for sheet, xw, side, depth in smp.get("walls", []):
        y0, sgn = _plane(smp, sheet)
        at = lambda x, z: (x + NUDGE_UM, y0 + sgn * z + NUDGE_UM)  # noqa: E731
        zs = sorted({oe + t / 8, depth / 2, depth - t / 8})
        out += [at(xw + d, z) for z in zs for d in (-t / 8, t / 8)]
        if abs(y0 + sgn * depth) < a:  # a floor inside the box
            out += [at((xw + side * a) / 2, depth + d) for d in (-t / 8, t / 8)]
    return out


def probes(smp, n=21, depths=True):
    """The probe grid (+ the depth rows, the profile's probes and the steps' probes), nudged
    off every interface line."""
    a = smp["a"]
    v = np.linspace(-a, a, n + 2)[1:-1] + NUDGE_UM
    rows = depth_probes(smp, v) + profile_probes(smp) + wall_probes(smp) if depths else []
    return np.array([(x, y) for x in v for y in v] + rows)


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
            w = _walls(data, types, X, smp)
            g[G] = {"min_elements": min(w.values()) if w else None}
            g[G]["pass"] = (min(w.values()) >= n) if w else True
    gap = _narrowest_gap(smp, data, kind, X)
    lo, hi = S.box_x(smp)
    g["G4"] = {"across_narrowest": gap, "pass": True if gap is None else bool(gap >= N_GAP)}
    n_iv = sum(1 for _, ivs, _, _ in _sheets(smp) for l, r, *_ in ivs if r > lo and l < hi)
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
    """G6: the material at every probe is the SMP's (a clipped box: the probes on its side
    of the axis)."""
    P = probes(smp)
    n_all, (lo, hi) = len(P), S.box_x(smp)
    if (lo, hi) != (-smp["a"], smp["a"]):
        P = P[(P[:, 0] > lo) & (P[:, 0] < hi)]
    got = locate(data, P)
    want = np.array([expected_region(smp, kind, x, y) for x, y in P])
    bad = np.flatnonzero(got != want)
    first = [[float(P[i, 0]), float(P[i, 1]), int(want[i]), int(got[i])] for i in bad[:5]]
    n_prof, n_wall = len(profile_probes(smp)), len(wall_probes(smp))
    rec = {
        "probes": len(P),
        "depth_probes": n_all - 21 * 21 - n_prof - n_wall,
        "mismatch": int(len(bad)),
        "pass": bool(len(bad) == 0),
        "first_mismatches": first,
    }
    if n_prof:  # a sloped or rounded profile only: a vertical sharp one keeps A2's record
        rec["profile_probes"] = n_prof
    if n_wall:  # a section holding a dielectric step only
        rec["wall_probes"] = n_wall
    if len(P) < n_all:  # a clipped box only
        rec["beyond_axis"] = n_all - len(P)
    return rec


def causes(g):
    """The NOT BUILT causes of a gate record: GATE-Gn for each failed gate, in order."""
    return ["GATE-" + k for k in GATES if k in g and not g[k]["pass"]]
