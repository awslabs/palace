# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The singular exponents from the profile and the per-type rule (spec S2.6, S2.8).

Near a singular point of the cross-section the potential is phi = r^lambda f(theta); the
energy of a surface layer that ends at the point converges with the corner level h at the
rate a = 2 lambda - 1. lambda is the first root of the wedge determinant (continuity of phi
and of eps dphi/dtheta on every dielectric ray; phi = 0 on a conductor face), the solver of
libcorner's exponents.py, with the sectors computed from the sidewall angle W and the
stamped permittivities. The etched wall continues the metal's slope, as the product's 2D
coupon draws it. The three points and their sectors:
  foot    the etch's foot, the pedestal wall meeting the etched floor (no conductor; a full
          turn): substrate pi + W, ambient pi - W. Absent when OveretchDepth is 0.
  triple  the metal's foot, metal, substrate and ambient meeting (a conductor fan): over a
          pedestal substrate pi - W and ambient pi; on a flat substrate (no overetch)
          ambient pi - W and substrate pi.
  top     the metal's top corner (a conductor fan): ambient pi + W.
THE PER-TYPE RULE (MODEL-PROBLEM-RULE R2; P10AE-R9 (a)): each type takes the slowest rate
among the points it touches (SA: foot, triple; MS: triple; MA: top, triple); a rounded point
leaves the list (TopRoundingRadius rounds the top corner, BottomRoundingRadius the foot; no
radius rounds the triple line); a type with no point left is converged (rate None: served at
the finest level, no extrapolation). The ambient is vacuum: Palace refuses at load a
configuration whose air is not exactly 1. The interface layers are surface integrals of the
solve, not meshed media, and do not enter the wedge. Rates are stored at full precision.
"""

import math

import numpy as np
from scipy.optimize import brentq

VACUUM_PERMITTIVITY = 1.0
POINTS = ("foot", "triple", "top")
TYPE_POINTS = {"SA": ("foot", "triple"), "MS": ("triple",), "MA": ("top", "triple")}


def det_wedges(lam, sectors, pec):
    """The wedge determinant at lambda; sectors [(angle, eps), ...] going round; pec: the
    first and the last ray are conductor faces (a fan), else a full turn (periodic)."""
    n = len(sectors)
    rows = []
    if pec:
        r = np.zeros(2 * n)
        r[0] = 1.0
        rows.append(r)
    for k in range(n - 1 if pec else n):
        th, ek = sectors[k]
        j = (k + 1) % n
        ej = sectors[j][1]
        c, s = math.cos(lam * th), math.sin(lam * th)
        r = np.zeros(2 * n)
        r[2 * k], r[2 * k + 1], r[2 * j] = c, s, -1.0
        rows.append(r)
        r = np.zeros(2 * n)
        r[2 * k], r[2 * k + 1], r[2 * j + 1] = -ek * s, ek * c, -ej
        rows.append(r)
    if pec:
        th = sectors[-1][0]
        r = np.zeros(2 * n)
        r[2 * n - 2], r[2 * n - 1] = math.cos(lam * th), math.sin(lam * th)
        rows.append(r)
    return np.linalg.det(np.array(rows))


def first_root(sectors, pec, lo, hi=1.6, step=1e-3):
    """The first sign change of the determinant above lo, refined to full precision."""
    x = lo
    f0 = det_wedges(x, sectors, pec)
    while x < hi:
        f1 = det_wedges(x + step, sectors, pec)
        if f0 * f1 < 0:
            return brentq(
                det_wedges,
                x,
                x + step,
                args=(sectors, pec),
                xtol=1e-15,
                rtol=4 * np.finfo(float).eps,
            )
        x, f0 = x + step, f1
    raise ValueError("no wedge root in [%g, %g] for sectors %r" % (lo, hi, sectors))


def point_sectors(process):
    """{point: (sectors, pec)} of the sharp drawing of the process (no rounding applied)."""
    p = process.profile
    w = math.radians(p.sidewall_angle_deg)
    sub, vac = process.substrate_permittivity, VACUUM_PERMITTIVITY
    points = {"top": ([(math.pi + w, vac)], True)}
    if p.overetch_depth_um > 0.0:
        points["foot"] = ([(math.pi + w, sub), (math.pi - w, vac)], False)
        points["triple"] = ([(math.pi - w, sub), (math.pi, vac)], True)
    else:
        points["triple"] = ([(math.pi - w, vac), (math.pi, sub)], True)
    return points


def singular_points(process):
    """The points that stay singular: the drawn ones less those a radius rounds."""
    p = process.profile
    rounded = set()
    if p.top_rounding_radius_um > 0.0:
        rounded.add("top")
    if p.bottom_rounding_radius_um > 0.0:
        rounded.add("foot")
    return [x for x in POINTS if x in point_sectors(process) and x not in rounded]


def point_lambda(process, point):
    sectors, pec = point_sectors(process)[point]
    return first_root(sectors, pec, lo=0.05 if pec else 0.3)


def point_rates(process):
    """{point: a = 2 lambda - 1} of every point that stays singular."""
    return {x: 2.0 * point_lambda(process, x) - 1.0 for x in singular_points(process)}


def type_rates(process):
    """{type: (rate, point)}: the slowest rate among the singular points the type touches;
    (None, None) when none is left (the type is converged: no extrapolation)."""
    rates = point_rates(process)
    out = {}
    for t, touched in TYPE_POINTS.items():
        left = [(rates[x], x) for x in touched if x in rates]
        out[t] = min(left) if left else (None, None)
    return out


TWO_TERM_TYPES = (
    "MA",
)  # NL-R8: MA's two singular lines (the top corner in air, the triple line) at their own rates


def two_term_rates(process):
    """{type: (a1, a2)} of the third-level check's two-term form (NL-R8 (b)): for each of TWO_TERM_TYPES whose two touched
    points both stay singular, their rates, the slower first (a1 = the type's rate of record); a type with one point left
    is absent (its check keeps the one-term form)."""
    rates = point_rates(process)
    out = {}
    for t in TWO_TERM_TYPES:
        left = sorted(rates[x] for x in TYPE_POINTS[t] if x in rates)
        if len(left) == 2:
            out[t] = (left[0], left[1])
    return out


def exponents(process):
    """{type: rate or None}: the exponents the extrapolation of the process uses."""
    return {t: rate for t, (rate, _) in type_rates(process).items()}
