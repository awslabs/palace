# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The 2D section meshes of an SMP: thick (the fabricated profile) and thin.

Gmsh's built-in kernel meshes an explicit planar straight-line graph, so every line is known
by construction and one SMP gives one mesh, byte for byte. Regions: 1 own substrate, 2 air,
3 facing substrate (metal is a hole of the thick leg, an internal line of the thin one).
Every boundary line has a CLASS and one Palace attribute: WALL (1); the own sheet's SA / MS
/ MA (thick) or SA / METAL (thin), split OWNED (within R of the edge point (0, 0) and inside
the cell) or REST; the facing sheet's FSA / FMS / FMA / FMETAL. Metal lines carry their
group. The wall is split at the trace knots. Size: fe2d's rule min(max(h, 0.1 d), max(0.1,
0.3 (d - 8)), 10) um, d the distance to the nearest singular point; h is the corner level.
"""

import math

import numpy as np

from . import smp as S

GROWTH, H_NEAR, H_FAR, D_FAR = 0.1, 0.1, 10.0, 8.0
REGION_NAMES = {1: "substrate", 2: "air", 3: "facing_substrate"}


def size_rule(sp, h, growth=GROWTH):
    """The element size at (x, y): h at the singular points sp, growing by growth with d."""
    sp = np.asarray(sp, float)

    def size(dim, tag, x, y, z, lc):
        d = float(np.min(np.hypot(sp[:, 0] - x, sp[:, 1] - y)))
        return min(max(h, growth * d), max(H_NEAR, 0.3 * (d - D_FAR)), H_FAR)

    return size


class Path:
    """Vertices v[0..n] and the class of each edge v[i] -> v[i + 1]."""

    def __init__(self, p):
        self.v, self.c = [p], []

    def to(self, p, cls):
        if p != self.v[-1]:
            self.v.append(p)
            self.c.append(cls)

    def reversed(self):
        q = Path(self.v[-1])
        q.v, q.c = self.v[::-1], self.c[::-1]
        return q


def _follow(loop, path):
    for p, c in zip(path.v[1:], path.c):
        loop.to(p, c)


def sheet_paths(ivs, a, y0, t, oe, sheet, kind):
    """(substrate side, air side) paths left -> right of one sheet at the plane y0: the own
    sheet's films grow up, the facing sheet's hang down from y0 = g. Thick: films of t, the
    substrate etched by oe off metal; thin: lines."""
    sgn = 1.0 if sheet == "own" else -1.0
    P = "" if sheet == "own" else "F"
    yf, yo = y0 + sgn * t, y0 - sgn * oe  # film face, etched floor
    if kind == "thin":
        yf = yo = y0
    at_left = bool(ivs) and ivs[0][0] <= -a
    sub, air = Path((-a, y0 if at_left else yo)), Path((-a, yf if at_left else yo))
    for l, r, _, grp in ivs:
        if kind == "thin":
            sub.to((l, y0), (P + "SA", -1))
            sub.to((r, y0), (P + "METAL", grp))
            continue
        if l > -a:
            sub.to((l, yo), (P + "SA", -1))
            sub.to((l, y0), (P + "SA", -1))
            air.to((l, yo), (P + "SA", -1))
            air.to((l, y0), (P + "SA", -1))
            air.to((l, yf), (P + "MA", grp))
        sub.to((r, y0), (P + "MS", grp))
        air.to((r, yf), (P + "MA", grp))
        if r < a:
            sub.to((r, yo), (P + "SA", -1))
            air.to((r, y0), (P + "MA", grp))
            air.to((r, yo), (P + "SA", -1))
    if sub.v[-1][0] < a:
        sub.to((a, yo), (P + "SA", -1))
    if air.v[-1][0] < a:
        air.to((a, yo), (P + "SA", -1))
    return (sub, sub) if kind == "thin" else (sub, air)


def singular_points(smp, kind):
    """The metal edge points inside the domain: the film's corners and the pedestal foot
    (thick), the line end (thin)."""
    a, t, oe = smp["a"], smp["profile"]["t"], smp["profile"]["oe"]
    sheets = [(smp["own"], 0.0, 1.0)]
    if smp["facing"]:
        sheets.append((smp["facing"]["intervals"], smp["facing"]["g"], -1.0))
    pts = []
    for ivs, y0, sgn in sheets:
        for x in sorted({x for l, r, _, _ in ivs for x in (l, r) if -a < x < a}):
            pts += (
                [(x, y0)]
                if kind == "thin"
                else [(x, y0), (x, y0 + sgn * t), (x, y0 - sgn * oe)]
            )
    return pts


def region_loops(smp, kind):
    """[(region, closed Path)] counter-clockwise: 1 own substrate, 2 air, 3 facing
    substrate."""
    a, t, oe = smp["a"], smp["profile"]["t"], smp["profile"]["oe"]
    W = ("WALL", -1)
    o_sub, o_air = sheet_paths(smp["own"], a, 0.0, t, oe, "own", kind)
    fac = smp["facing"]
    L1 = Path((-a, -a))
    L1.to((a, -a), W), L1.to((a, o_sub.v[-1][1]), W)
    _follow(L1, o_sub.reversed())
    L1.to((-a, -a), W)
    L2 = Path(o_air.v[0])
    _follow(L2, o_air)
    out = [(1, L1), (2, L2)]
    if fac:
        f_sub, f_air = sheet_paths(fac["intervals"], a, fac["g"], t, oe, "facing", kind)
        L2.to((a, f_air.v[-1][1]), W)
        _follow(L2, f_air.reversed())
        L3 = Path(f_sub.v[0])
        _follow(L3, f_sub)
        L3.to((a, a), W), L3.to((-a, a), W), L3.to(f_sub.v[0], W)
        out.append((3, L3))
    else:
        L2.to((a, a), W), L2.to((-a, a), W)
    L2.to(o_air.v[0], W)
    return out


def _cuts(p0, p1, cls, smp, kxy):
    """The interior points at which an edge is split: the wall at the trace knots; an own-
    sheet interface line at the owned cell's circle (radius R about (0, 0)) and its lateral
    bounds.
    """
    (x0, y0), (x1, y1) = p0, p1
    R, (xlo, xhi) = smp["R"], smp["cell"]
    if cls[0] == "WALL":
        if x0 == x1:
            q = kxy[np.abs(kxy[:, 0] - x0) < 1e-9]
            q = q[(q[:, 1] - min(y0, y1) > 1e-9) & (max(y0, y1) - q[:, 1] > 1e-9)]
        else:
            q = kxy[np.abs(kxy[:, 1] - y0) < 1e-9]
            q = q[(q[:, 0] - min(x0, x1) > 1e-9) & (max(x0, x1) - q[:, 0] > 1e-9)]
        return [tuple(map(S.qz, p)) for p in q]
    if cls[0] not in ("SA", "MS", "MA", "METAL"):
        return []
    out = []
    if y0 == y1 and abs(y0) < R:
        c = math.sqrt(R * R - y0 * y0)
        bounds = (-c, c) + tuple(b for b in (xlo, xhi) if b is not None)
        out += [(x, y0) for x in bounds if min(x0, x1) < x < max(x0, x1)]
    if x0 == x1 and abs(x0) < R:
        c = math.sqrt(R * R - x0 * x0)
        out += [(x0, y) for y in (-c, c) if min(y0, y1) < y < max(y0, y1)]
    return [tuple(map(S.qz, p)) for p in out]


def final_edges(smp, kind, kn):
    """[(region, [vertices], [class])] with every cut applied and the own-sheet interface
    classes marked owned / rest: a class is (type, group, owned)."""
    kxy = np.round(kn["xy"], 6)
    R, (xlo, xhi) = smp["R"], smp["cell"]
    out = []
    for reg, L in region_loops(smp, kind):
        V, C = [L.v[0]], []
        for p0, p1, c in zip(L.v[:-1], L.v[1:], L.c):
            d = np.subtract(p1, p0)
            along = lambda q: float(np.dot(np.subtract(q, p0), d))
            for q in sorted(set(_cuts(p0, p1, c, smp, kxy)), key=along) + [p1]:
                m = (0.5 * (V[-1][0] + q[0]), 0.5 * (V[-1][1] + q[1]))
                own_if = c[0] in ("SA", "MS", "MA", "METAL")
                ins = own_if and math.hypot(*m) <= R
                ins = ins and (xlo is None or m[0] >= xlo) and (xhi is None or m[0] <= xhi)
                C.append((c[0], c[1], int(ins)))
                V.append(q)
        out.append((reg, V, C))
    return out


def attributes(edges):
    """Class -> Palace boundary attribute: WALL 1, the others from 2 in sorted order."""
    cls = sorted({c for _, _, C in edges for c in C} - {("WALL", -1, 0)})
    return dict([(("WALL", -1, 0), 1)] + [(c, i + 2) for i, c in enumerate(cls)])


def build_geometry(gm, edges):
    """Points, lines (shared between regions, one class each), loops, surfaces."""
    pts, lines, lcls = {}, {}, {}
    for reg, V, C in edges:
        tags = []
        for p in V[:-1]:
            if p not in pts:
                pts[p] = gm.model.geo.addPoint(p[0], p[1], 0.0, tag=len(pts) + 1)
            tags.append(pts[p])
        loop = []
        for i, c in enumerate(C):
            a_, b_ = tags[i], tags[(i + 1) % len(tags)]
            key = (min(a_, b_), max(a_, b_))
            if key not in lines:
                lines[key] = (gm.model.geo.addLine(a_, b_, tag=len(lines) + 1), a_)
                lcls[lines[key][0]] = c
            elif lcls[lines[key][0]] != c:
                raise S.SMPError(
                    "a shared line with two classes %s / %s" % (lcls[lines[key][0]], c)
                )
            loop.append(lines[key][0] if lines[key][1] == a_ else -lines[key][0])
        cl = gm.model.geo.addCurveLoop(loop, tag=reg)
        gm.model.geo.addPlaneSurface([cl], tag=reg)
    return pts, lines, lcls


GMSH_OPTIONS = (
    ("Mesh.MeshSizeExtendFromBoundary", 0),
    ("Mesh.MeshSizeFromPoints", 0),
    ("Mesh.MeshSizeFromCurvature", 0),
    ("Mesh.Algorithm", 6),
    ("Mesh.MshFileVersion", 2.2),
    ("Mesh.Binary", 0),
    ("Mesh.SaveAll", 0),
)


def attribute_name(c):
    return "%s:%d:%d" % c


def make_mesh(smp, kind, h, kn, out_msh, growth=GROWTH):
    """Mesh one leg at corner level h (um) and write it as Gmsh 2.2 ASCII; return its record
    and the arrays the gates read. One thread, so the bytes are the SMP's alone."""
    import gmsh as gm

    edges = final_edges(smp, kind, kn)
    attr = attributes(edges)
    gm.initialize(readConfigFiles=False)
    try:
        gm.option.setNumber("General.Terminal", 0)
        gm.option.setNumber("General.NumThreads", 1)
        gm.model.add("section")
        pts, lines, lcls = build_geometry(gm, edges)
        gm.model.geo.synchronize()
        for reg, _, _ in edges:
            gm.model.addPhysicalGroup(2, [reg], tag=reg, name=REGION_NAMES[reg])
        for c, i in sorted(attr.items(), key=lambda kv: kv[1]):
            tags = sorted(t for t, cc in lcls.items() if cc == c)
            gm.model.addPhysicalGroup(1, tags, tag=i, name=attribute_name(c))
        gm.model.mesh.setSizeCallback(size_rule(singular_points(smp, kind), h, growth))
        for k, v in GMSH_OPTIONS:
            gm.option.setNumber(k, v)
        gm.model.mesh.generate(2)
        gm.write(out_msh)
        data = mesh_arrays(gm, edges, lcls)
    finally:
        gm.finalize()
    names = {attribute_name(c): i for c, i in attr.items()}
    return {"kind": kind, "h_um": h, "growth": growth, "attributes": names}, data


def mesh_arrays(gm, edges, lcls):
    """Nodes (n, 2), triangles (m, 3) with their region, the triangles' minimum SICN, the
    line elements of every geometric line {line tag: (k, 2) node indices} and the line
    classes.
    """
    tags, xyz, _ = gm.model.mesh.getNodes()
    tags = np.asarray(tags, np.int64)
    idx = np.full(tags.max() + 1, -1, np.int64)
    idx[tags] = np.arange(len(tags))
    X = np.asarray(xyz).reshape(-1, 3)[:, :2].copy()
    tri, reg, etags = [], [], []
    for r, _, _ in edges:
        ty, et, en = gm.model.mesh.getElements(2, r)
        for t_, e_, n_ in zip(ty, et, en):
            if t_ != 2:
                raise S.SMPError(
                    "element type %d in region %d (triangles expected)" % (t_, r)
                )
            tri.append(idx[np.asarray(n_, np.int64)].reshape(-1, 3))
            reg.append(np.full(len(e_), r, np.int8))
            etags.append(np.asarray(e_, np.int64))
    q = gm.model.mesh.getElementQualities(np.concatenate(etags).tolist(), "minSICN")
    seg = {}
    for lt in lcls:
        ty, et, en = gm.model.mesh.getElements(1, lt)
        seg[lt] = idx[np.asarray(en[0], np.int64)].reshape(-1, 2)
    T, Rg = np.vstack(tri), np.concatenate(reg)
    return {
        "X": X,
        "tri": T,
        "reg": Rg,
        "sicn": np.asarray(q, float),
        "seg": seg,
        "lcls": lcls,
    }
