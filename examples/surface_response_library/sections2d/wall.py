# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The dielectric wall of a 2D section (design note 6.3; rulings P10AE-R4, R30; A10).

A step is [sheet, x_w, side, depth]: a vertical step of the sheet's substrate at x_w in the
ring beyond D (S1.49), the pocket's vacuum on x < x_w (side -1) or x > x_w (side +1) down to
the depth (a depth beyond the box is its floor: smp.canonical). The mesher draws it on the
sheet's surface path (walled): down the step at x_w to the pocket's floor and along it to
the box wall on the pocket side, the pocket's vacuum joined to the air region (eps 1, no
fictitious line); a floor at the box edge is the box wall. A step stands on its gap's flat
floor, one a sheet and side, no metal of its sheet on its pocket side (else WallMisfit:
refused WALL by name). Read apart from the drawing: the gates (gates2d.in_pocket,
wall_probes), the plan's key (plan.wall_key), the station list's steps (stations.walls_of,
the side its own field: P3B-R20).

THE SERVED STATE is smp.walls_served: the switch WALL_SECTIONS_SERVED is on since N1' passed
(P10AE-R34) and serves the near ring |x_w| < smp.NEAR_RING_R R; a far step is held WALL;
a station's step is served only where every end's |dx_w / ds| <= smp.GAMMA_MAX (P10AE-R36).
"""

from . import smp as S


class WallMisfit(S.SMPError):
    """A dielectric step this mesher cannot draw (W-P10a-27): refused WALL by name."""


def fit(p, w, a, yo, sa, y0, sgn):
    """None if the step w stands on its gap's flat floor (the surface path p at yo, class
    sa) with no metal or drawn profile of its sheet on its pocket side, else the reason."""
    _, xw, side, depth = w
    i, j = (-1, -2) if side > 0 else (0, 1)
    ok = p.v[i] == (side * a, yo) and side * (xw - p.v[j][0]) > 0 and p.v[j][1] == yo
    if not (ok and p.c[min(i, 0)] == sa and p.k[min(i, 0)] is None):
        return "metal or a drawn end of its sheet lies on the pocket side of x = %g" % xw
    if not sgn * (yo - (y0 - sgn * depth)) > 0:
        return "a pocket of depth %g is not below the etched floor" % depth
    return None


def splice(p, w, a, y0, sgn, yo, sa, air):
    """The surface path p (a mesh2d.Path) with the step w: down it at x_w to the pocket's
    floor and along the floor to the box wall on the pocket side; a floor at the box edge is
    the box wall (the air's path walks it, the substrate's does not)."""
    _, xw, side, depth = w
    yf, W, P = y0 - sgn * depth, ("WALL", -1), type(p)
    through = abs(yf) >= a
    if side > 0:
        q = P(p.v[0])
        for v, c, k in zip(p.v[1:-1], p.c[:-1], p.k[:-1]):
            q.to(v, c, k)
        q.to((xw, yo), sa), q.to((xw, yf), sa)
        if air or not through:
            q.to((a, yf), W if through else sa)
        return q
    q = P((-a, yf) if (air or not through) else (xw, yf))
    q.to((xw, yf), W if through else sa), q.to((xw, yo), sa)
    for v, c, k in zip(p.v[1:], p.c, p.k):
        q.to(v, c, k)
    return q


def walled(smp, sheet, kind, sub, air):
    """A sheet's (substrate, air) surface paths with its steps, one a side (W-P10a-27)."""
    ws = sorted(w for w in smp.get("walls", []) if w[0] == sheet)
    if not ws:
        return sub, air
    a, (y0, sgn) = smp["a"], (0.0, 1.0) if sheet == "own" else (smp["facing"]["g"], -1.0)
    yo = y0 if kind == "thin" else y0 - sgn * smp["profile"]["oe"]
    sa = ("SA" if sheet == "own" else "FSA", -1)
    if len({w[2] for w in ws}) < len(ws):
        raise WallMisfit("two steps of the %s sheet on one side" % sheet)
    for w in ws:
        why = fit(sub, w, a, yo, sa, y0, sgn) or fit(air, w, a, yo, sa, y0, sgn)
        if why:
            raise WallMisfit(why)
        sub, air = (splice(p, w, a, y0, sgn, yo, sa, f) for p, f in ((sub, 0), (air, 1)))
    return sub, air
