# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The curved 2D section (design note P10a+P10e 5.3; ruling P10AE-R6): the section of an own
edge of signed curvature kappa (1/um, + convex: S1.20's, handed in the SMP, never the
builder's), solved as the (r, z) half-plane of a body of revolution (Palace
Model.Axisymmetric, electrostatic).

The SMP's frame is kept for the geometry, the size rule and the gates (the own edge at
x = 0, own metal on x > 0). The axis r = 0 is the line x = 1 / kappa: a convex edge has its
own metal inside (r = r_e - x), a concave one outside (r = r_e + x), r_e = 1 / |kappa|; both
sheets are the planes z = 0 and z = g (a facing interval is an annulus). Where the axis lies
inside the box (CLIPPED-BOX: smp.states, smp.box_x) the region loops are cut at it and its
lines carry no condition (natural). The drive set is the SMP's (the knots, lifts and modes
of the whole wall; Palace takes a wall point's value from the closest segment of the closed
DataFile curve, so the walls that remain carry each trace exactly: W-P10a-21). Palace's
energies are those of the whole revolution: every response is divided by 2 pi r_e, so that
it is, as a straight section's, per unit length of the own edge.
"""

import math

import numpy as np

from . import mesh2d as MH
from . import smp as S

AXIS = ("AXIS", -1, 0)  # the class of the box's lines on the axis: no condition (natural)


def curved(smp):
    return smp.get("kappa", 0.0) != 0.0


def edge_radius(smp):
    """r_e = 1 / |kappa| (um): the radius of revolution of the own edge."""
    if not curved(smp):
        raise S.SMPError("a straight section has no axis")
    return 1.0 / abs(smp["kappa"])


def place_xy(smp, xy):
    """Points (..., 2) of the SMP's frame in the (r, z) half-plane: the knots' DataFiles."""
    xy = np.array(xy, float)
    r_e = edge_radius(smp)
    xy[..., 0] = r_e - xy[..., 0] if smp["kappa"] > 0.0 else r_e + xy[..., 0]
    return xy


def _crossing(p, q, x_ax):
    """The point of the segment pq on the line x = x_ax: an end that lies on it, else one
    formula of the ordered ends, so that two regions sharing the segment share the point."""
    for e in (p, q):
        if e[0] == x_ax:
            return e
    (x0, y0), (x1, y1) = sorted((p, q))
    return (x_ax, y0 + (y1 - y0) * (x_ax - x0) / (x1 - x0))


def clip_loop(V, C, K, x_ax, side):
    """One closed region loop of mesh2d.final_edges (V[0] == V[-1]; C, K the class and arc
    centre of each segment) cut to the half-plane side (x - x_ax) <= 0: the part beyond is
    dropped and the cut closed along the axis (class AXIS). A region the axis cuts more than
    once, or an arc the axis meets, is not built here (SMPError: the mesher's cause)."""
    d = [side * (p[0] - x_ax) for p in V]
    i0 = next((i for i in range(len(C)) if d[i] < 0.0), None)
    if i0 is None:
        raise S.SMPError("a region lies beyond the axis x = %r" % x_ax)
    W, D, E, entries = [V[i0]], [], [], 0

    def to(p, c, k=None):
        if p != W[-1]:
            W.append(p), D.append(c), E.append(k)

    for i in list(range(i0, len(C))) + list(range(i0)):
        p0, p1, c, k = V[i], V[i + 1], C[i], K[i]
        if k is not None:
            if abs(k[0] - x_ax) <= math.dist(p0, k):
                raise S.SMPError("an arc of the profile meets the axis x = %r" % x_ax)
            if d[i] <= 0.0:
                to(p1, c, k)
        elif d[i] <= 0.0 and d[i + 1] <= 0.0:
            to(p1, c)
        elif d[i] <= 0.0:  # leaving the half-plane
            to(_crossing(p0, p1, x_ax), c)
        elif d[i + 1] <= 0.0:  # entering it: the axis from the exit point
            entries += 1
            to(_crossing(p0, p1, x_ax), AXIS)
            to(p1, c)
    if entries > 1:
        raise S.SMPError("the axis x = %r cuts a region more than once" % x_ax)
    return W, D, E


def clip(smp):
    """mesh2d.make_mesh's clip hook: None where the axis lies beyond the box."""
    (lo, hi), a = S.box_x(smp), smp["a"]
    if (lo, hi) == (-a, a):
        return None
    x_ax, side = (hi, 1.0) if smp["kappa"] > 0.0 else (lo, -1.0)
    return lambda edges: [(reg,) + clip_loop(V, C, K, x_ax, side) for reg, V, C, K in edges]


def place(smp):
    """mesh2d.make_mesh's place hook: the mesh moved to the (r, z) half-plane, its triangles
    turned back counter-clockwise where the map mirrors (convex); no node at r < 0."""
    r_e, s = edge_radius(smp), (-1.0 if smp["kappa"] > 0.0 else 1.0)

    def move(gm):
        gm.model.mesh.affineTransform([s, 0.0, 0.0, r_e, 0.0, 1.0, 0, 0, 0, 0, 1.0, 0])
        if s < 0.0:
            gm.model.mesh.reverse()
        least = float(np.min(np.asarray(gm.model.mesh.getNodes()[1])[0::3]))
        if least < 0.0:
            raise S.SMPError("a node at r = %r < 0" % least)

    return move


def make_mesh(smp, kind, h, kn, out_msh, growth=MH.GROWTH):
    """mesh2d.make_mesh of a curved section (the same record and gate arrays)."""
    return MH.make_mesh(smp, kind, h, kn, out_msh, growth, clip=clip(smp), place=place(smp))


def configure(cfg):
    """A leg's Palace configuration (config2d.config) solved axisymmetric."""
    cfg["Model"]["Axisymmetric"] = True
    return cfg


def per_length(smp, mats):
    """A solve's matrices (build.read_leg) of the whole revolution, per unit length of the
    own edge: / (2 pi r_e)."""
    f = 1.0 / (2.0 * math.pi * edge_radius(smp))
    return {k: v * f for k, v in mats.items()}


def section_xy(smp, rz):
    """Points (..., 2) of the (r, z) half-plane in the SMP's frame: place_xy's inverse
    (x = r_e - r convex, r - r_e concave)."""
    xy = np.array(rz, float)
    r_e = edge_radius(smp)
    xy[..., 0] = r_e - xy[..., 0] if smp["kappa"] > 0.0 else xy[..., 0] - r_e
    return xy


def per_length_cells(smp, cells):
    """A curved leg's cell arrays (devcut.cellread.read_leg_cells, axisymmetric: Palace's
    whole revolution) in a straight section's form (the ecell lane's A2 for the builders,
    MINORS-OWED 57, P10BC-R104): D, DC, DX, DB and EC / (2 pi r_e) as per_length (J per um
    of the own edge); VC the equivalent area A_eq = V / (2 pi r_e) (um^2); VM, a ratio, NOT
    divided: the revolved cell's mean (r, z) moved to the SMP's frame (section_xy)."""
    f = per_length(smp, {"f": 1.0})["f"]

    def slot(s):
        out = {k: s[k] * f for k in ("D", "DC", "DX", "DB", "VC")}
        return dict(s, VM=section_xy(smp, s["VM"]), **out)

    levels = {
        k: {L: {"VC": v["VC"] * f, "VM": section_xy(smp, v["VM"]).tolist(), "DC": [x * f for x in v["DC"]]}
            for L, v in lv.items()}
        for k, lv in cells["levels"].items()
    }
    return {"EC": cells["EC"] * f, "slots": {k: slot(s) for k, s in cells["slots"].items()}, "levels": levels}
