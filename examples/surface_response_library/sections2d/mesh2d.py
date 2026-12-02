# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The 2D section meshes of an SMP: thick (the fabricated profile) and thin.

Gmsh's built-in kernel meshes an explicit planar graph of straight lines and the fillets'
circle arcs, so every line is known by construction and one SMP gives one mesh, byte for
byte. The profile is drawn at every end inside the box (sloped faces, rounded top and trench
corners; profile_shape) or refused PROFILE where it does not fit (profile_misfit). Regions:
1 own substrate, 2 air, 3 facing substrate (metal is a hole of the thick leg, an internal
line of the thin one). Every boundary line has a CLASS and one Palace attribute: WALL (1);
the own sheet's SA / MS / MA (thick) or SA / METAL (thin), split OWNED (within R of the edge
point (0, 0) and inside the cell) or REST; the facing sheet's FSA / FMS / FMA / FMETAL.
Metal lines carry their group. The wall is split at the trace knots. Size: fe2d's rule
min(max(h, 0.1 d), max(0.1, 0.3 (d - 8)), 10) um, d the distance to the nearest singular
point; h is the corner level; a fillet's arc is sized min(h, radius / 8) alike.
"""

import math

import numpy as np
from limit.profile import ProfileRefused

from . import smp as S
from . import wall as WL

GROWTH, H_NEAR, H_FAR, D_FAR = 0.1, 0.1, 10.0, 8.0
REGION_NAMES = {1: "substrate", 2: "air", 3: "facing_substrate"}


def size_rule(sp, h, growth=GROWTH, arcs=()):
    """The element size at (x, y): h at the singular points sp, growing by growth with d;
    each fillet's arc (centre, radius, start, end) at min(h, radius / 8) (W5), growing alike
    with the distance to the arc."""
    sp = np.asarray(sp, float)
    rule = lambda d, h0: min(max(h0, growth * d), max(H_NEAR, 0.3 * (d - D_FAR)), H_FAR)
    cr = lambda u, v: u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]
    if arcs:
        Cc, rad = np.array([q[0] for q in arcs]), np.array([q[1] for q in arcs])
        A0, A1 = (np.array([q[i] for q in arcs]) - Cc for i in (2, 3))
        ha, turn = np.minimum(h, rad / 8), cr(A0, A1)

    def size(dim, tag, x, y, z, lc):
        d = float(np.min(np.hypot(sp[:, 0] - x, sp[:, 1] - y)))
        if not arcs:
            return rule(d, h)
        w = np.array([x, y]) - Cc
        on = (cr(A0, w) * turn >= 0) & (cr(w, A1) * turn >= 0)
        ends = np.minimum(np.linalg.norm(w - A0, axis=1), np.linalg.norm(w - A1, axis=1))
        da = np.where(on, np.abs(np.linalg.norm(w, axis=1) - rad), ends)
        return min([rule(d, h)] + [rule(float(q), float(p)) for q, p in zip(da, ha)])

    return size


class Path:
    """Vertices v[0..n], the class of each edge v[i] -> v[i + 1] and its arc centre k[i]
    (None: a straight line)."""

    def __init__(self, p):
        self.v, self.c, self.k = [p], [], []

    def to(self, p, cls, centre=None):
        if p != self.v[-1]:
            self.v.append(p)
            self.c.append(cls)
            self.k.append(centre)

    def reversed(self):
        q = Path(self.v[-1])
        q.v, q.c, q.k = self.v[::-1], self.c[::-1], self.k[::-1]
        return q


def _follow(loop, path):
    for p, c, k in zip(path.v[1:], path.c, path.k):
        loop.to(p, c, k)


def profile_shape(prof):
    """One end of a film in its own frame (u from the metal into the gap, v from the plane
    into the film): (the etched wall from the floor to the foot, the film's face from the
    foot to the top face), each ([(u, v)], [the arc centre of each step or None]). The foot
    (0, 0) is never rounded; a vertical unrounded end gives A2's points exactly (cot 90 deg
    taken as 0).
    """
    t, oe, ang, rt, rb = (prof[k] for k in ("t", "oe", "angle_deg", "r_top", "r_bot"))
    th = math.radians(ang)
    c, sn, cs = (
        (0.0, 1.0, 0.0) if ang == 90.0 else (1 / math.tan(th), math.sin(th), math.cos(th))
    )
    ped, film = ([(oe * c, -oe), (0.0, 0.0)], [None]), ([(0.0, 0.0), (-t * c, t)], [None])
    if rb > 0.0:
        L = rb * math.tan(th / 2)
        wall = (oe * c - L * cs, -oe + L * sn)
        ctr = (oe * c + L, -oe + rb)
        # the wall's straight piece; none where rb = oe at 90 deg (the arc ends at the foot)
        keep = math.hypot(*wall) >= S.QUANTUM_UM
        ped = ([(oe * c + L, -oe)] + [wall] * keep + [(0.0, 0.0)], [ctr] + [None] * keep)
    if rt > 0.0:
        L = rt * math.tan(th / 2)
        wall, top = (-t * c + L * cs, t - L * sn), (-t * c - L, t)
        film = ([(0.0, 0.0), wall, top], [None, (-t * c - L, t - rt)])
    return ped, film


def sheet_paths(ivs, a, y0, prof, sheet, kind):
    """(substrate side, air side) paths left -> right of one sheet at the plane y0: the own
    sheet's films grow up, the facing sheet's hang down from y0 = g. Thick: films of t, the
    substrate etched by oe off metal, every end inside the box drawn by profile_shape; thin:
    lines."""
    sgn = 1.0 if sheet == "own" else -1.0
    P = "" if sheet == "own" else "F"
    SA, MA = (P + "SA", -1), P + "MA"
    yf, yo = y0 + sgn * prof["t"], y0 - sgn * prof["oe"]  # film face, etched floor
    if kind == "thin":
        yf = yo = y0
    at_left = bool(ivs) and ivs[0][0] <= -a
    sub, air = Path((-a, y0 if at_left else yo)), Path((-a, yf if at_left else yo))
    for l, r, _, grp in ivs:
        if kind == "thin":
            sub.to((l, y0), (P + "SA", -1))
            sub.to((r, y0), (P + "METAL", grp))
            continue
        if l > -a:  # the gap at x < l: floor -> foot -> top face
            (Q, K), (Qf, Kf) = _placed(prof, l, -1.0, y0, sgn)
            for p in (sub, air):
                p.to(Q[0], SA)
                for q, k in zip(Q[1:], K):
                    p.to(q, SA, k)
            for q, k in zip(Qf[1:], Kf):
                air.to(q, (MA, grp), k)
        sub.to((r, y0), (P + "MS", grp))
        if r < a:  # the gap at x > r: top face -> foot -> floor
            (Q, K), (Qf, Kf) = _placed(prof, r, 1.0, y0, sgn)
            air.to(Qf[-1], (MA, grp))
            for q, k in zip(Qf[-2::-1], Kf[::-1]):
                air.to(q, (MA, grp), k)
            for q, k in zip(Q[-2::-1], K[::-1]):
                sub.to(q, SA, k)
                air.to(q, SA, k)
        else:
            air.to((r, yf), (MA, grp))
    if sub.v[-1][0] < a:
        sub.to((a, yo), (P + "SA", -1))
    if air.v[-1][0] < a:
        air.to((a, yo), (P + "SA", -1))
    return (sub, sub) if kind == "thin" else (sub, air)


def wall_misfit(smp):
    """None if both legs draw every step of the SMP, else the reason (refused WALL)."""
    for kind in ("thick", "thin") if smp.get("walls") else ():
        try:
            region_loops(smp, kind)
        except WL.WallMisfit as e:
            return str(e)
    return None


MIN_RADIUS_UM = 1e-4  # 0.1 nm = 100 quanta of the SMP (W-P10a-15)


def profile_misfit(smp):
    """None if the SMP's sloped or rounded profile fits its films and gaps, else why
    (refused PROFILE before any leg, W-P10a-15): a radius below 0.1 nm; a film narrower than
    its faces and arcs; a gap's floor shorter than its two trench corners and arcs; a floor
    between an end and the box wall shorter than one."""
    p, a = smp["profile"], smp["a"]
    if p["angle_deg"] == 90.0 and p["r_top"] == 0.0 and p["r_bot"] == 0.0:
        return None  # A2's vertical films: nothing to fit
    for k in ("r_top", "r_bot"):
        if 0.0 < p[k] < MIN_RADIUS_UM:
            return "%s %r um is below %r um" % (k, p[k], MIN_RADIUS_UM)
    (ped, _), (film, _) = profile_shape(p)
    wt, wb = -min(u for u, _ in film), max(u for u, _ in ped)
    for ivs in [smp["own"]] + ([smp["facing"]["intervals"]] if smp["facing"] else []):
        for i, (l, r, _, _) in enumerate(ivs):
            need = [(r - l, wt * ((l > -a) + (r < a)), "the film [%g, %g]" % (l, r))]
            if i + 1 < len(ivs):
                need.append(
                    (ivs[i + 1][0] - r, 2 * wb, "the gap [%g, %g]" % (r, ivs[i + 1][0]))
                )
            if i == 0 and l > -a:
                need.append((l + a, wb, "the floor from the box wall to %g" % l))
            if i + 1 == len(ivs) and r < a:
                need.append((a - r, wb, "the floor from %g to the box wall" % r))
            for have, want, what in need:
                if want > 0.0 and have - want < S.QUANTUM_UM:
                    return "%s (%g um) does not hold the profile's %g um" % (
                        what,
                        have,
                        want,
                    )
    return None


def _ends(smp):
    """[(x, s, y0, sgn)]: every metal end inside the box, sheet by sheet in x order; s = -1
    where the gap is at x < the end, +1 where it is at x > it; sgn = +1 own, -1 facing."""
    a = smp["a"]
    sheets = [(smp["own"], 0.0, 1.0)]
    if smp["facing"]:
        sheets.append((smp["facing"]["intervals"], smp["facing"]["g"], -1.0))
    out = []
    for ivs, y0, sgn in sheets:
        ends = {x: s for l, r, _, _ in ivs for x, s in ((l, -1.0), (r, 1.0)) if -a < x < a}
        out += [(x, ends[x], y0, sgn) for x in sorted(ends)]
    return out


def _placed(prof, x, s, y0, sgn):
    """profile_shape's (points, centres) of the wall and of the face, at one end."""
    at = lambda pts: [None if p is None else (x + s * p[0], y0 + sgn * p[1]) for p in pts]
    return [(at(P), at(K)) for P, K in profile_shape(prof)]


def singular_points(smp, kind):
    """The metal edge points inside the domain: the foot and every unrounded corner of the
    film and the trench (thick), the line end (thin)."""
    pts = []
    for x, s, y0, sgn in _ends(smp):
        (ped, kp), (film, kf) = _placed(smp["profile"], x, s, y0, sgn)
        corners = [film[-1]] * (kf[-1] is None) + [ped[0]] * (kp[0] is None)
        pts += [(x, y0)] + ([] if kind == "thin" else corners)
    return pts


def arcs(smp, kind):
    """[(centre, radius, start, end)] of every fillet of the thick leg."""
    if kind == "thin":
        return []
    rb, rt, out = smp["profile"]["r_bot"], smp["profile"]["r_top"], []
    for end in _ends(smp):
        for (P, K), r in zip(_placed(smp["profile"], *end), (rb, rt)):
            out += [(k, r, P[i], P[i + 1]) for i, k in enumerate(K) if k is not None]
    return out


def region_loops(smp, kind):
    """[(region, closed Path)] counter-clockwise: 1 own substrate, 2 air (with the pockets'
    vacuum), 3 facing substrate."""
    a = smp["a"]
    W = ("WALL", -1)
    o_sub, o_air = WL.walled(
        smp, "own", kind, *sheet_paths(smp["own"], a, 0.0, smp["profile"], "own", kind)
    )
    fac = smp["facing"]
    L1 = Path((-a, -a) if o_sub.v[0][0] == -a else o_sub.v[0])
    if o_sub.v[-1][0] == a:  # else the pocket's floor is the box's: the step's foot
        L1.to((a, -a), W)
    L1.to(o_sub.v[-1], W)
    _follow(L1, o_sub.reversed())
    L1.to(L1.v[0], W)
    L2 = Path(o_air.v[0])
    _follow(L2, o_air)
    out = [(1, L1), (2, L2)]
    if fac:
        f_sub, f_air = WL.walled(
            smp,
            "facing",
            kind,
            *sheet_paths(fac["intervals"], a, fac["g"], smp["profile"], "facing", kind)
        )
        L2.to((a, f_air.v[-1][1]), W)
        _follow(L2, f_air.reversed())
        L3 = Path(f_sub.v[0])
        _follow(L3, f_sub)
        if L3.v[-1][0] == a:
            L3.to((a, a), W)
        if f_sub.v[0][0] == -a:
            L3.to((-a, a), W)
        L3.to(f_sub.v[0], W)
        out.append((3, L3))
    else:
        L2.to((a, a), W), L2.to((-a, a), W)
    L2.to(o_air.v[0], W)
    return out


def _arc_cuts(p0, p1, ctr, smp):
    """The points at which a fillet's arc p0 -> p1 (< 180 deg about ctr) meets the owned
    cell's circle and, inside it, the cell's bounds (on the arc: never rounded)."""
    R, (xlo, xhi), (cx, cy) = smp["R"], smp["cell"], ctr
    r, d = math.hypot(p0[0] - cx, p0[1] - cy), math.hypot(cx, cy)
    q = []
    if abs(R - r) < d < R + r:
        m, ux, uy = (d * d + r * r - R * R) / (2 * d), -cx / d, -cy / d
        w = math.sqrt(max(r * r - m * m, 0.0))
        q += [(cx + m * ux - k * w * uy, cy + m * uy + k * w * ux) for k in (-1, 1)]
    for b in (xlo, xhi):
        if b is not None and abs(b - cx) < r:
            w = math.sqrt(r * r - (b - cx) ** 2)
            q += [(b, cy + k * w) for k in (-1, 1) if math.hypot(b, cy + k * w) < R]
    cr = lambda u, v: (u[0] - cx) * (v[1] - cy) - (u[1] - cy) * (v[0] - cx)
    turn = cr(p0, p1)
    return [p for p in q if cr(p0, p) * turn > 0 and cr(p, p1) * turn > 0]


def _cuts(p0, p1, cls, smp, kxy, centre=None):
    """The interior points at which an edge is split: the wall at the trace knots; an own-
    sheet interface line or arc at the owned cell's circle (radius R about (0, 0)) and its
    lateral bounds; the same points whichever way the edge is walked.
    """
    p0, p1 = sorted((p0, p1))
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
    if centre is not None:
        return _arc_cuts(p0, p1, centre, smp)
    out = []
    if y0 == y1 and abs(y0) < R:
        c = math.sqrt(R * R - y0 * y0)
        bounds = (-c, c) + tuple(b for b in (xlo, xhi) if b is not None)
        out += [(x, y0) for x in bounds if min(x0, x1) < x < max(x0, x1)]
    if x0 == x1 and abs(x0) < R:
        c = math.sqrt(R * R - x0 * x0)
        out += [(x0, y) for y in (-c, c) if min(y0, y1) < y < max(y0, y1)]
    if x0 != x1 and y0 != y1:  # a sloped face: the circle, and the bounds inside it
        dx, dy = x1 - x0, y1 - y0
        A, B = dx * dx + dy * dy, 2 * (x0 * dx + y0 * dy)
        disc = B * B - 4 * A * (x0 * x0 + y0 * y0 - R * R)
        s = [(-B + k * math.sqrt(disc)) / (2 * A) for k in (-1, 1)] if disc > 0 else []
        s += [
            v
            for v in ((b - x0) / dx for b in (xlo, xhi) if b is not None)
            if math.hypot(x0 + v * dx, y0 + v * dy) < R
        ]
        out += [(x0 + v * dx, y0 + v * dy) for v in s if 0 < v < 1]
    return [tuple(map(S.qz, p)) for p in out]


def final_edges(smp, kind, kn):
    """[(region, [vertices], [class], [arc centre or None])] with every cut applied and the
    own-sheet interface classes marked owned / rest: a class is (type, group, owned)."""
    kxy = np.round(kn["xy"], 6)
    R, (xlo, xhi) = smp["R"], smp["cell"]
    out = []
    for reg, L in region_loops(smp, kind):
        V, C, K = [L.v[0]], [], []
        for p0, p1, c, k in zip(L.v[:-1], L.v[1:], L.c, L.k):
            d = np.subtract(p1, p0)
            along = lambda q: float(np.dot(np.subtract(q, p0), d))
            for q in sorted(set(_cuts(p0, p1, c, smp, kxy, k)), key=along) + [p1]:
                m = (0.5 * (V[-1][0] + q[0]), 0.5 * (V[-1][1] + q[1]))
                if k is not None:  # the arc's own midpoint
                    f = math.dist(p0, k) / math.dist(m, k)
                    m = (k[0] + f * (m[0] - k[0]), k[1] + f * (m[1] - k[1]))
                own_if = c[0] in ("SA", "MS", "MA", "METAL")
                ins = own_if and math.hypot(*m) <= R
                ins = ins and (xlo is None or m[0] >= xlo) and (xhi is None or m[0] <= xhi)
                C.append((c[0], c[1], int(ins)))
                K.append(k)
                V.append(q)
        out.append((reg, V, C, K))
    return out


def attributes(edges):
    """Class -> Palace boundary attribute: WALL 1, the others from 2 in sorted order."""
    cls = sorted({c for _, _, C, _ in edges for c in C} - {("WALL", -1, 0)})
    return dict([(("WALL", -1, 0), 1)] + [(c, i + 2) for i, c in enumerate(cls)])


def build_geometry(gm, edges):
    """Points, lines and arcs (shared between regions, one class each), loops, surfaces."""
    pts, lines, lcls = {}, {}, {}
    for reg, V, C, K in edges:
        tags = []
        for p in V[:-1]:
            if p not in pts:
                pts[p] = gm.model.geo.addPoint(p[0], p[1], 0.0, tag=len(pts) + 1)
            tags.append(pts[p])
        loop = []
        for i, (c, k) in enumerate(zip(C, K)):
            a_, b_ = tags[i], tags[(i + 1) % len(tags)]
            if k is not None and k not in pts:  # an arc's centre: a point of no mesh line
                pts[k] = gm.model.geo.addPoint(k[0], k[1], 0.0, tag=len(pts) + 1)
            key = (min(a_, b_), max(a_, b_), 0 if k is None else pts[k])
            if key not in lines:
                n = len(lines) + 1
                lt = (
                    gm.model.geo.addLine(a_, b_, tag=n)
                    if k is None
                    else gm.model.geo.addCircleArc(a_, pts[k], b_, tag=n)
                )
                lines[key] = (lt, a_)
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


def make_mesh(smp, kind, h, kn, out_msh, growth=GROWTH, clip=None, place=None):
    """Mesh one leg at corner level h (um) and write it as Gmsh 2.2 ASCII; return its record
    and the arrays the gates read. One thread, so the bytes are the SMP's alone. A curved
    section (axisym.py) hands clip (the region loops cut at the axis) and place (the mesh
    moved to the (r, z) half-plane before it is written; the gates read the SMP's frame)."""
    why = profile_misfit(smp) if kind == "thick" else None
    if why:
        raise ProfileRefused(why)
    import gmsh as gm

    edges = final_edges(smp, kind, kn)
    if clip is not None:
        edges = clip(edges)
    attr = attributes(edges)
    gm.initialize(readConfigFiles=False)
    try:
        gm.option.setNumber("General.Terminal", 0)
        gm.option.setNumber("General.NumThreads", 1)
        gm.model.add("section")
        pts, lines, lcls = build_geometry(gm, edges)
        gm.model.geo.synchronize()
        for reg, _, _, _ in edges:
            gm.model.addPhysicalGroup(2, [reg], tag=reg, name=REGION_NAMES[reg])
        for c, i in sorted(attr.items(), key=lambda kv: kv[1]):
            tags = sorted(t for t, cc in lcls.items() if cc == c)
            gm.model.addPhysicalGroup(1, tags, tag=i, name=attribute_name(c))
        sizes = size_rule(singular_points(smp, kind), h, growth, arcs(smp, kind))
        gm.model.mesh.setSizeCallback(sizes)
        for k, v in GMSH_OPTIONS:
            gm.option.setNumber(k, v)
        gm.model.mesh.generate(2)
        data = mesh_arrays(gm, edges, lcls)
        if place is not None:
            place(gm)
        gm.write(out_msh)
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
    for r, _, _, _ in edges:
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
