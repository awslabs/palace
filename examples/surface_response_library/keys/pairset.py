# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE SHARED PAIR SET (design note 4b, 5.4; test L1): its planted pairs, its decisions
and its two files.

pairs3d.npz and pairs2d.npz (test/data/identificationv2/keys/) hold a table of problems,
the pairs (i, j) with their source, and per pair pairs.py's EXACT decision and first
failing clause at the five t of 5.4 for both GROUND roles (the product's merge; the
reference's, test only) and, for a pair taken from the reference, the reference's own
decision. The C++ unit case re-makes every decision from the same arrays and must give
the same bytes. The selection of the pairs is the lane's declared rule (rulings P6-R41
(Q1), P6-R43, P6-R44): the files in the tree hold no problem drawn from a chip; a
chip-drawn set is written by the same write() outside the tree (its sources marked
below) and is re-made by the cases gated on PALACE_IDV2_KEYS_CHIP_PAIRS. The planted
pairs are made here, from nothing but this file.
"""

import copy
import math

from . import pairs as PR

CUT_R = 3.0 + 2.68 / 1.9  # MODEL_CUT_R (constants row 4a) as the reference's binary64
PROFILE = (0.1, 0.05, 90.0, 0.0, 0.0)
# The pairs' sources; the chip-drawn ones (battery12, chip-*) are never in the tree.
SOURCES3D = ("planted", "battery12", "tests12", "rows13", "chip-corner", "chip-window")
SOURCES3D += ("synthetic", "symmetry")
SOURCES2D = ("planted", "clause-vector", "chip-section", "symmetry")
CHIP_SOURCES = ("battery12", "chip-corner", "chip-window", "chip-section")
# A probe's (occupancy, edge distance, conductor) with no sheet there.
NO_SHEET = (PR.UNREAD, math.inf, -1)
# PYTHAGOREAN END-CASE TIES: offsets (dx, dy) off the axes with dx^2 + dy^2 = t^2 exactly in
# binary64 inputs (from a prime factor 1 mod 4 of t's mantissa; t = 0.0175 R has none). A
# binary64 evaluation of |p - q|^2 - t^2 is not zero on them or on their next float.
PYTHAGOREAN = {
    0.001: (2.5058721565573462e-05, 0.0009996859809327623),
    0.005: (0.003, 0.004),
    0.02: (0.012, 0.016),
    0.05: (0.019230769230769232, 0.046153846153846156),
}


def plain3d(dz=math.nan):
    """The planted pairs' base problem: one reading in its own frame, the served stretch
    S on y = -1 (|x| <= 1) with its SERVED piece, an OWN piece on y = 0 (|x| <= 2); every
    probe on the own sheet SUBSTRATE 10 R from its edges, and so the facing sheet where
    there is one (dz given).
    """
    own_sheet, facing = (PR.SUBSTRATE, 10.0, -1), (
        NO_SHEET if math.isnan(dz) else (PR.SUBSTRATE, 10.0, -1)
    )
    probes = [own_sheet, facing] * len(PR.PROBES)
    r = dict(
        O=[0.0, 0.0],
        M=[1.0, 0.0, 0.0, 1.0],
        a=[],
        b=[],
        s=[[(-1.0, -1.0), (1.0, -1.0)]],
        occ=[p[0] for p in probes],
        dn=[p[1] for p in probes],
        oc=[p[2] for p in probes],
    )
    P = dict(
        kind=0,
        profile=list(PROFILE),
        dz=dz,
        cut=CUT_R,
        lab=[],
        cond=[],
        maxdepth=[],
        own=[1],
        ground=[5],
        readings=[r],
    )
    add_piece(P, (-1.0, -1.0), (1.0, -1.0), PR.SERVED, 1, CUT_R)
    add_piece(P, (-2.0, 0.0), (2.0, 0.0), PR.OWN, 1, CUT_R - 1.0)
    return P


def add_piece(P, a, b, lab, cond, maxdepth):
    """One piece more (label, conductor, largest depth) in every reading (planted
    problems have one).
    """
    P["lab"].append(lab), P["cond"].append(cond), P["maxdepth"].append(maxdepth)
    for r in P["readings"]:
        r["a"].append(tuple(a)), r["b"].append(tuple(b))
    return P


def _moved_own(P, y):
    P["readings"][0]["a"][1], P["readings"][0]["b"][1] = (-2.0, y), (2.0, y)
    return P


def _probe(
    P, occ, oc, dn, k=18
):  # entry 18: probe 9 = (-1.5, -1) R on the own sheet, 0.5 R from S
    r = P["readings"][0]
    r["occ"][k], r["oc"][k], r["dn"][k] = occ, oc, dn
    return P


def planted3d_at(t):
    """The planted pairs of one t (5.4): distances exactly t and just beyond, t +- t /
    256, exactly 90 deg and just under, a probe undecided (its edge exactly t away) and
    decided, |d dz| exactly t and beyond, a piece at largest depth exactly t and just
    under, a sub-piece at K5's prune tie.
    """
    up, down, P0 = math.nextafter(t, math.inf), math.nextafter(t, 0.0), plain3d()
    out = [
        ("exactly t", P0, _moved_own(plain3d(), t)),
        ("just beyond t", P0, _moved_own(plain3d(), up)),
        ("t + t/256", P0, _moved_own(plain3d(), t + t / 256)),
        ("t - t/256", P0, _moved_own(plain3d(), t - t / 256)),
    ]
    A = add_piece(plain3d(), (0.0, 0.5), (t / 2, 0.5), PR.OWN, 1, CUT_R - 1.5)
    out.append(
        (
            "exactly 90 deg",
            A,
            add_piece(plain3d(), (0.0, 0.5), (0.0, 0.5 + t / 2), PR.OWN, 1, CUT_R - 1.5),
        )
    )
    out.append(
        (
            "just under 90 deg",
            A,
            add_piece(
                plain3d(), (0.0, 0.5), (2.0**-30, 0.5 + t / 2), PR.OWN, 1, CUT_R - 1.5
            ),
        )
    )
    for name, dn in (("probe undecided at t", t), ("probe decided just beyond t", up)):
        out.append(
            (
                name,
                _probe(plain3d(), PR.OWN, 1, dn),
                _probe(plain3d(), PR.SUBSTRATE, -1, dn),
            )
        )
    out += [
        ("dz exactly t apart", plain3d(t), plain3d(2.0 * t)),
        ("dz just beyond t", plain3d(t), plain3d(math.nextafter(2.0 * t, math.inf))),
    ]
    for name, md in (("largest depth exactly t", t), ("largest depth just under t", down)):
        out.append(
            (name, add_piece(plain3d(), (-3.0, 4.0), (-2.0, 4.0), PR.OTHER, 7, md), P0)
        )
    # S's distance is CUT_R: both ends at depth 0, so 0.5 (d0 + d1 + L) = t for L = 2 t.
    y = CUT_R - 1.0
    out.append(
        (
            "K5's prune tie",
            add_piece(plain3d(), (0.0, y), (2.0 * t, y), PR.OTHER, 7, 2.0 * t),
            add_piece(plain3d(), (4.0 * t, y), (6.0 * t, y), PR.OTHER, 7, 2.0 * t),
        )
    )
    if t in PYTHAGOREAN:  # A's end (0, 0) exactly t from B's end (dx, dy); the rest within
        dx, dy = PYTHAGOREAN[t]
        assert PR.F(dx) ** 2 + PR.F(dy) ** 2 == PR.F(t) ** 2
        A = add_piece(plain3d(), (0.0, 0.0), (2.0 * dx, 0.0), PR.OTHER, 7, CUT_R - 1.0)
        # its OTHER piece 1 R from S against 1 + dy: read by the clause's closest approach
        # (CLAUSE-3D v3 6) where 176 t > 1 and refused there where 176 dy > 1
        read = ", its approach read" if 176 * t > 1.0 and 176 * dy > 1.0 else ""
        for name, x in (
            ("Pythagorean tie" + read, dx),
            ("just beyond the Pythagorean tie", math.nextafter(dx, 1.0)),
        ):
            B = add_piece(plain3d(), (x, dy), (2.0 * x, dy), PR.OTHER, 7, CUT_R - 1.0)
            out.append((name, A, B))
    out += near_ties3d(t) + narrow3d_at(t) + approach3d_at(t)
    return [("%s (t = %r R)" % (name, t), A, B) for name, A, B in out]


def floats_around(q):
    """The binary64 values at or next below the rational q and next above it."""
    lo = float(q)  # correctly rounded
    if PR.F(lo) > q:
        lo = math.nextafter(lo, -math.inf)
    return lo, math.nextafter(lo, math.inf)


# FULL-MANTISSA NEAR-TIES (the review's MAJOR-1; ruling P6-R45 (1)): 53-bit coordinates on
# which the binary64 value of a clause's polynomial is a rounding error, inside the filter's
# bound, at the tie and one float either side: the filter alone, or a product that is not
# error-free, decides some of them wrongly. x0, x1, da, db of the interior case; the ends of
# the probe case's stretch.
X53 = (-math.pi / 5.0, math.e / 4.0, 1.0 / 7.0, 1.0 / 9.0)
S53 = (-15.0 * math.sqrt(2.0), 12.0 * math.sqrt(3.0))


def _other(P, p, q):  # an OTHER piece over S (|x| <= 1): its largest depth read on S
    return add_piece(P, p, q, PR.OTHER, 7, CUT_R - (min(p[1], q[1]) + 1.0))


def near_ties3d(t):
    """At t: A's piece (x0 + da, -t/2)-(x1 - db, -t/2) against B's (x0, y)-(x1, y): y =
    t/2 (A's ends exactly t from B's interior) and one float either side; the same turned
    to the vertical; probe 9 at a distance d from a stretch with 53-bit ends, d the floats
    around MODEL_CUT_R - t (exactly) and one more each way.
    """
    (x0, x1, da, db), h, out = X53, t / 2.0, []
    for axis, turn in (("interior", lambda p: p), ("vertical", lambda p: (p[1], p[0]))):
        A = _other(plain3d(), turn((x0 + da, -h)), turn((x1 - db, -h)))
        for name, y in (
            ("exactly t", h),
            ("one float beyond", math.nextafter(h, 1.0)),
            ("one float inside", math.nextafter(h, 0.0)),
        ):
            B = _other(plain3d(), turn((x0, y)), turn((x1, y)))
            out.append(("%s tie %s (53-bit)" % (axis, name), A, B))
    lo, hi = floats_around(PR.F(CUT_R) - PR.F(t))
    for name, d in (
        ("one float below", math.nextafter(lo, 0.0)),
        ("the float below", lo),
        ("the float above", hi),
        ("one float above", math.nextafter(hi, math.inf)),
    ):
        y = -1.0 - d
        assert PR.F(y) == -1 - PR.F(d)
        pair = []
        for occ, oc in ((PR.OWN, 1), (PR.SUBSTRATE, -1)):
            P = plain3d()
            r = P["readings"][0]
            r["s"] = [[(S53[0], y), (S53[1], y)]]
            r["a"][0], r["b"][0] = (S53[0], y), (S53[1], y)
            r["a"][1], r["b"][1] = (S53[0] - 1.0, y + 1.0), (S53[1] + 1.0, y + 1.0)
            pair.append(_probe(P, occ, oc, 10.0))
        out.append(("probe depth at %s MODEL_CUT_R - t (53-bit)" % name, *pair))
    return out


def planted3d_fixed():
    """The planted pairs of every t: GROUND merged against the reference's (a piece's
    label and conductor; a probe's kind), n_own 1 against 2 and its control, metal beyond
    the key's reach (L3), the input domain's ends (P6-R42), the halving at the rounding's
    end (P6-R45).
    """
    P0, two = plain3d(), plain3d()
    two["own"] = [1, 2]
    g = lambda lab, c: add_piece(
        plain3d(), (-1.0, 1.0), (1.0, 1.0), lab, c, CUT_R - 2.0
    )  # noqa: E731
    out = [
        (
            "GROUND piece against OTHER of another conductor",
            g(PR.GROUND, 5),
            g(PR.OTHER, 6),
        ),
        (
            "GROUND piece against OTHER of the same conductor",
            g(PR.GROUND, 5),
            g(PR.OTHER, 5),
        ),
        (
            "GROUND probe against OTHER",
            _probe(plain3d(), PR.GROUND, 5, 10.0),
            _probe(plain3d(), PR.OTHER, 5, 10.0),
        ),
        ("n_own 1 against 2", P0, two),
        ("n_own 2 against 2", two, two),
        (
            "metal beyond the reach",
            add_piece(plain3d(), (-3.0, 6.0), (3.0, 6.0), PR.OTHER, 8, -1.0),
            P0,
        ),
    ]
    for name, x in (
        ("domain's small end inside", 2.0**-100),
        ("domain's small end outside", 2.0**-101),
    ):
        A = add_piece(plain3d(), (x, 3.0), (1.0, 3.0), PR.OTHER, 7, CUT_R - 4.0)
        out.append((name, A, A))
    for name, x in (
        ("S0's domain end, beyond the 3D clause's", 2.0**100),
        ("domain's large end outside", 2.0**101),
        ("the 3D clause's domain end inside", 2.0**90),
        ("the 3D clause's domain end outside", math.nextafter(2.0**90, math.inf)),
    ):
        A = add_piece(plain3d(), (3.0, 6.0), (x, 6.0), PR.OTHER, 7, CUT_R)
        out.append((name, A, A))
    out.append(("halving at the rounding's end", *halving_at_rounding()))
    out += narrow3d_fixed()
    out += [
        ("%s [g%d]" % (n, g), turned3d(A, g), turned3d(B, g))
        for n, A, B in narrow3d_fixed()
        for g in range(1, 8)
    ]
    return out


def halving_at_rounding(X=2.0**48):
    """THE HALVING THAT CANNOT GO ON (the review's MINOR-1; ruling P6-R45 (2)): the planted
    problem moved to x = X, A's piece (X, 0.5)-(X + 2^-4, 0.5) one float of X long, B's two
    partners each within t of one of its ends only: the rounded midpoint is an end at every
    t, so the pair is refused by name as input (once it never ended).
    """
    pair, u = [], math.ulp(X)
    for pieces in (
        [((X, 0.5), (X + u, 0.5))],
        [((X - 1.0, 0.5), (X, 0.5)), ((X + u, 0.5), (X + 1.0, 0.5))],
    ):
        P = plain3d()
        r = P["readings"][0]
        r["s"] = [[(X - 1.0, -1.0), (X + 1.0, -1.0)]]
        r["a"][0], r["b"][0] = (X - 1.0, -1.0), (X + 1.0, -1.0)
        r["a"][1], r["b"][1] = (X - 2.0, 0.0), (X + 2.0, 0.0)
        for p, q in pieces:
            add_piece(P, p, q, PR.OTHER, 7, CUT_R - 1.5)
        pair.append(P)
    assert u > max(PR.TOLERANCES_R) and 0.5 * (X + (X + u)) == X
    return pair


def narrow_base(y=0.0, dz=math.nan):
    """THE CLAUSE'S PLANTED BASE (CLAUSE-3D version 3): plain3d's problem with S and its
    SERVED piece on y (|x| <= 1, the metal above) and no OWN piece.
    """
    P = plain3d(dz)
    r = P["readings"][0]
    r["s"], r["a"], r["b"] = [[(-1.0, y), (1.0, y)]], [(-1.0, y)], [(1.0, y)]
    P["lab"], P["cond"], P["maxdepth"] = [PR.SERVED], [1], [CUT_R]
    return P


def far_edge(P, p, q, lab=PR.OTHER, cond=7):
    """A far edge from p to q (the metal on its left); its largest depth read on S."""
    return add_piece(P, p, q, lab, cond, CUT_R - min(abs(p[1]), abs(q[1])))


# THE EIGHT PLANE SYMMETRIES (m00, m01, m10, m11): turns by 0, 90, 180, 270 deg, mirrors.
SYMMETRIES = ((1, 0, 0, 1), (0, -1, 1, 0), (-1, 0, 0, -1), (0, 1, -1, 0))
SYMMETRIES += ((1, 0, 0, -1), (-1, 0, 0, 1), (0, 1, 1, 0), (0, -1, -1, 0))


def turned3d(P, g):
    """P's image under the plane symmetry g, exactly; a mirror reverses every piece and
    polyline so that the metal stays on the left.
    """
    m00, m01, m10, m11 = SYMMETRIES[g]
    Q, mirror = copy.deepcopy(P), m00 * m11 - m01 * m10 < 0
    f = lambda p: (m00 * p[0] + m01 * p[1], m10 * p[0] + m11 * p[1])  # noqa: E731
    for r in Q["readings"]:
        a, b = [f(p) for p in r["a"]], [f(p) for p in r["b"]]
        r["a"], r["b"] = (b, a) if mirror else (a, b)
        r["s"] = [[f(p) for p in (poly[::-1] if mirror else poly)] for poly in r["s"]]
    return Q


def _gap(d, lab=PR.OTHER, cond=7, P=None):  # a gap of d under S (its far edge entered)
    return far_edge(narrow_base() if P is None else P, (2.0, -d), (-2.0, -d), lab, cond)


def _strip(w, P=None):  # a strip of w over S (its far edge left)
    return far_edge(narrow_base() if P is None else P, (2.0, w), (-2.0, w), PR.OWN, 1)


def _shifted(P, dy):  # every piece of P but the served one moved by dy
    r = P["readings"][0]
    for k in range(1, len(P["lab"])):
        r["a"][k], r["b"][k] = [(x, y + dy) for x, y in (r["a"][k], r["b"][k])]
    return P


def _finger(sx, w=2.0**-5):
    """A strip of w over S whose rounded end (six chords through Pythagorean points, its
    x-extent scaled by sx) lies beyond the served piece's end.
    """
    P, r = _strip(w), w / 2
    P["readings"][0]["a"][-1] = (1.0, w)  # the strip's far edge starts where the end does
    sc = [(0, 5), (3, 4), (4, 3), (5, 0), (4, -3), (3, -4), (0, -5)]  # (sin, cos) x 5
    pts = [(1.0 + sx * r * s / 5, r - r * c / 5) for s, c in sc]
    for p, q in zip(pts, pts[1:]):
        far_edge(P, p, q, PR.OWN, 1)
    return P


def narrow3d_fixed():
    """THE CLAUSE'S HAND CASES (CLAUSE-3D version 3), one answer at every t: widths in the
    ratio's bound and one float beyond, a taper opened at its narrow end, a taper beyond the
    gap's angle, a slot behind a strip, a facing sheet, a gap against an overlap, a gap
    against none, a corner's other arm (convex, concave) tilted either way, a rounded end.
    """
    j, k, up = 2.0**-11, 2.0**-10, lambda x: math.nextafter(x, math.inf)
    taper = lambda: far_edge(narrow_base(), (2.0, -0.21484375), (-2.0, -0.04296875))  # noqa
    wide = lambda: far_edge(narrow_base(), (2.0, -0.625), (-1.25, -0.015625))  # noqa: E731
    own = lambda: far_edge(
        narrow_base(), (2.0, -0.625), (-1.25, -0.015625), PR.OWN, 1
    )  # noqa
    out = [
        ("gap 176:177", _gap(176 * j), _gap(177 * j)),
        ("gap just beyond 176:177", _gap(176 * j), _gap(up(177 * j))),
        ("taper moved within the bound", taper(), _shifted(taper(), -(2.0**-12))),
        ("taper opened at its narrow end", taper(), _shifted(taper(), -(j + 2.0**-20))),
        ("taper beyond the gap's angle", wide(), _shifted(wide(), -k)),
        ("taper beyond the gap's angle, own metal", own(), _shifted(own(), -k)),
        ("strip 53:54", _strip(53 * k), _strip(54 * k)),
        ("strip just beyond 53:54", _strip(53 * k), _strip(up(54 * k))),
    ]
    w, s = 2.0**-5, 2.0**-5 + 2.0**-4  # a slot behind a strip: its far edge entered
    slot = lambda y: far_edge(_strip(w), (-2.0, y), (2.0, y), PR.OWN, 1)  # noqa: E731
    out.append(("slot behind a strip", slot(s), slot(s + j)))
    face = lambda d: _gap(d, 7, 8, narrow_base(dz=0.5))  # noqa: E731  (facing OTHER)
    out.append(("a facing sheet is not read", face(176 * j), face(up(177 * j + j))))
    out.append(("gap against an overlap", _gap(2.0**-12), _gap(-(2.0**-12))))
    out.append(("gap against none", _gap(176 * j, PR.OWN, 1), narrow_base()))
    e = 2.0**-16
    for name, y in (("convex", 1.0), ("concave", -1.0)):  # the arm leaves the corner b
        arm = lambda x: far_edge(narrow_base(), (1.0, 0.0), (x, y), PR.OWN, 1)  # noqa
        out.append(
            ("a %s corner's other arm, tilted either way" % name, arm(1 - e), arm(1 + e))
        )
        out.append(
            (
                "a %s corner's other arm, tilted by one and two units" % name,
                arm(1 - e),
                arm(1 - 2 * e),
            )
        )
    out.append(
        ("a rounded end beyond the served piece", _finger(1.0), _finger(1 + 2.0**-6))
    )
    for how, digits in (("binary64", None), ("10 digits", 10)):  # ruling P6-R56 (4)
        A, B, faces = _edge_at_angle(digits)
        tag = "faces" if faces else "does not face"
        out.append(("edge at the gap's angle (%s, %s)" % (how, tag), A, B))
        if digits is None:
            out.append(
                ("edge at the gap's angle (%s, the pair reversed, %s)" % (how, tag), B, A)
            )
    return out + approach3d_fixed()


def _edge_at_angle(digits=None):
    """A's gap of 0.0625 R at x = -1 opening at THE GAP'S ANGLE acos(176 / 177) (tan =
    sqrt(353) / 176: no rational edge lies on it), its ends in binary64 or to 10 digits; B's
    served piece 2^-11 + 2^-20 higher (read, the narrow end fails). (A, B, faces?).
    """
    T = math.sqrt(353.0) / 176.0
    p, q = (2.0, -(0.0625 + 3.0 * T)), (-1.5, -(0.0625 - 0.5 * T))
    if digits:
        p, q = [tuple(float("%.*g" % (digits, x)) for x in e) for e in (p, q)]
    A = far_edge(narrow_base(), p, q)
    B = far_edge(narrow_base(2.0**-11 + 2.0**-20), p, q)
    vx, vy = PR.F(q[0]) - PR.F(p[0]), PR.F(q[1]) - PR.F(p[1])
    return A, B, 177**2 * vx * vx >= 176**2 * (vx * vx + vy * vy)


def _float_above(q):  # the least float > q (a Fraction), 0 when q < 0
    if q < 0:
        return 0.0
    x = float(q)
    return x if PR.F(x) > q else math.nextafter(x, math.inf)


def narrow3d_at(t):
    """The clause's near-ties at t (53-bit): A's width the floats just under and at or over
    D = c t, B's wider by just under t (its foot moved by a residue: the test fails where
    read); widths at the bound c + 1 : c exactly and one float either side.
    """
    F, out = PR.F, []
    for w, c, cause in (("gap", 176, 9), ("strip", 53, 10)):
        D, x = F(c) * F(t), float(F(c) * F(t))
        for name, d in (
            ("just under", x if F(x) < D else math.nextafter(x, 0.0)),
            ("at or just over", x if F(x) >= D else math.nextafter(x, math.inf)),
        ):
            m = float(F(d) + F(t))
            m = m if F(m) - F(d) <= F(t) else math.nextafter(m, 0.0)
            r = _float_above(F(c + 1) / F(c) * F(d) - F(m))
            A = _gap(d) if w == "gap" else _strip(d)
            B = _gap(m, P=narrow_base(r)) if w == "gap" else _strip(m, narrow_base(-r))
            out.append(("%s %s D (53-bit)" % (w, name), A, B))
            out.append(("%s %s D, the pair reversed (53-bit)" % (w, name), B, A))
    e = 44 - math.floor(math.log2(0.5 * t))  # j: a 45-bit odd mantissa near t / 2
    j = math.ldexp(int(0.5 * t * 2.0**e) | 1, -e)
    for w, (c0, c1), make in (("gap", PR.GAP_C, _gap), ("strip", PR.STRIP_C, _strip)):
        b = c1 * j  # exact: c0 j and c1 j have at most 53 bits
        for name, x in (
            ("at", b),
            ("one float inside", math.nextafter(b, 0.0)),
            ("one float beyond", math.nextafter(b, math.inf)),
        ):
            out.append(
                ("%s at %d:%d, %s (53-bit)" % (w, c0, c1, name), make(c0 * j), make(x))
            )
    read = 176 * t > 5.04 and t >= 0.04  # its partner within t, its width below D
    name = "far point beyond the reach, " + ("read" if read else "D below it")
    out.append((name, _gap(5.0), _gap(5.04)))
    return out


def _end_on(d, P=None, x=0.0, cond=7):  # an OTHER piece pointing at S, its end d under x
    return far_edge(narrow_base() if P is None else P, (x, -d), (x, -16.0), PR.OTHER, cond)


def approach3d_fixed():
    """THE CLOSEST APPROACH'S HAND CASES (CLAUSE-3D v3 6), one answer at every t: another
    conductor end-on to S and to the served piece's end, at 176 : 177 and one float beyond;
    touching in both keys, and against a gap; a second approach and an unserved own piece's
    gap (not read); a piece in one key only, at its cut (none: no test); a tie at 177 : 176
    not exact in binary64, drawn three ways (binary64, the pair reversed, 10 digits).
    """
    j, up = 2.0**-11, lambda x: math.nextafter(x, math.inf)
    side = lambda x: far_edge(narrow_base(), (x, -1.0), (x, 1.0))  # noqa: E731  (x = 1 + d)
    touch = lambda x, y: far_edge(narrow_base(), (x, y), (x, -0.5))  # noqa: E731
    other = lambda: far_edge(
        narrow_base(), (3.0, 2.0 + 64 * j), (2.0, 2.0 + 64 * j)
    )  # noqa
    gap = lambda y: far_edge(other(), (2.0, y), (3.0, y), PR.OWN, 1)  # noqa: E731
    second = lambda d: _end_on(d, _end_on(64 * j), 0.5, 8)  # noqa: E731
    n, e = "an approach to the served piece's end, ", 2.0**-12  # e: a depth below every t
    out = [
        ("an approach end-on, 176:177", _end_on(176 * j), _end_on(177 * j)),
        ("an approach end-on, just beyond 176:177", _end_on(176 * j), _end_on(up(177 * j))),
        (n + "176:177", side(1.0 + 176 * j), side(1.0 + 177 * j)),
        (n + "just beyond 176:177", side(1.0 + 176 * j), side(up(1.0 + 177 * j))),
        ("an approach that touches, in both keys", touch(0.0, 0.5), touch(j, 0.5)),
        ("an approach that touches, against a gap", touch(0.0, 0.0), touch(0.0, -j)),
        ("a second approach is not read", second(128 * j), second(129 * j)),
        ("an unserved own piece's gap is not read", gap(2.0), gap(2.0 - j)),
        (
            "an approach in one key only, at its cut (none)",
            _end_on(CUT_R - e),
            narrow_base(),
        ),
    ]
    for how, digits in (("binary64", 17), ("10 digits", 10)):  # ruling P6-R59: three ways
        dA, dB = (float("%.*g" % (digits, x)) for x in (0.1, float(PR.F(177, 1760))))
        A, B = _end_on(dA), _end_on(dB)
        tag = "holds" if 177 * PR.F(dA) >= 176 * PR.F(dB) else "beyond"
        out.append(("an approach at 177:176, not exact (%s, %s)" % (how, tag), A, B))
        if digits == 17:
            name = "an approach at 177:176, not exact (%s, the pair reversed, %s)"
            out.append((name % (how, tag), B, A))
    return out


def approach3d_at(t):
    """The closest approach's near-ties at t (53-bit; CLAUSE-3D v3 6), each pair also
    reversed: A's approach the floats just under and at or over D = 176 t, B's farther by
    just under t and a residue (its served piece moved: the test fails where read); at the
    bound 176 : 177 exactly and one float either side; a piece at the cut (depth below t)
    against one 0.05 R farther (the depth is not read).
    """
    F, out, rev = PR.F, [], lambda s: s.replace(" (53-bit)", ", the pair reversed (53-bit)")
    D, x = F(176) * F(t), float(F(176) * F(t))
    for name, d in (
        ("just under", x if F(x) < D else math.nextafter(x, 0.0)),
        ("at or just over", x if F(x) >= D else math.nextafter(x, math.inf)),
    ):
        m = float(F(d) + F(t))
        m = m if F(m) - F(d) <= F(t) else math.nextafter(m, 0.0)
        r = _float_above(F(177) / F(176) * F(d) - F(m))
        A, B, s = _end_on(d), _end_on(m, narrow_base(r)), "approach %s D (53-bit)" % name
        out += [(s, A, B), (rev(s), B, A)]
    e = 44 - math.floor(math.log2(0.5 * t))  # j: a 45-bit odd mantissa near t / 2
    j = math.ldexp(int(0.5 * t * 2.0**e) | 1, -e)
    b = 177 * j  # exact
    for name, y in (
        ("at", b),
        ("one float inside", math.nextafter(b, 0.0)),
        ("one float beyond", math.nextafter(b, math.inf)),
    ):
        A, B, s = _end_on(176 * j), _end_on(y), "approach at 176:177, %s (53-bit)" % name
        out += [(s, A, B), (rev(s), B, A)]
    c = CUT_R - 2.0**-12
    s = "an approach at the cut against one beyond it, "
    out.append((s + ("read" if 176 * t > c else "beyond D"), _end_on(c), _end_on(c + 0.05)))
    return out


def plain2d(R=2.0, a=4.0, facing=None, own=((0.0, None),)):
    """The planted 2D base: R = 2 so that t = t_R R is a binary64 exactly; the own
    sheet's intervals (x0, x1 or the box: OWN, group 0) and, with facing = (g, [(x0,
    x1)]), a facing sheet of OTHER metal (group 1).
    """
    iv = [(x0, a if x1 is None else x1) for x0, x1 in own]
    fc = [] if facing is None else [(x0, a if x1 is None else x1) for x0, x1 in facing[1]]
    return dict(
        disc='["planted 2D"]',
        R=R,
        a=a,
        facing=facing is not None,
        g=math.nan if facing is None else facing[0],
        x0=[[x[0] for x in iv], [x[0] for x in fc]],
        x1=[[x[1] for x in iv], [x[1] for x in fc]],
        kind=[[PR.OWN] * len(iv), [PR.OTHER] * len(fc)],
        group=[[0] * len(iv), [1] * len(fc)],
        own_group=0,
        kappa=0.0,
        walls=[],
        images=[],
    )


def _with(S, **kw):
    S = dict(S)
    S.update(kw)
    return S


def planted2d_at(tR):
    """The planted 2D pairs of one t (t = t_R R exactly at R = 2): a facing end, the
    facing gap, a wall offset and an image exactly t apart and just beyond; the curvature
    clause at its tie |d kappa| a^2 / 2 = t (a = 2) and beyond; facing ends fl(t_R R)
    apart at R = 1.9, where the binary64 product exceeds the exact one (not within).
    """
    t = 2.0 * tR
    up = math.nextafter(2.0 * t, math.inf)
    F = lambda x0, g=1.0: plain2d(facing=(g, [(x0, None)]))  # noqa: E731
    out = [
        ("facing end exactly t", F(t), F(2.0 * t)),
        ("facing end just beyond t", F(t), F(up)),
        ("gap exactly t", F(-4.0, t), F(-4.0, 2.0 * t)),
        ("gap just beyond t", F(-4.0, t), F(-4.0, up)),
    ]
    for name, x in (("wall offset exactly t", 2.0 * t), ("wall offset just beyond t", up)):
        out.append(
            (
                name,
                _with(plain2d(), walls=[(0, t, 1, 0.5)]),
                _with(plain2d(), walls=[(0, x, 1, 0.5)]),
            )
        )
    for name, x in (("image exactly t", 2.0 * t), ("image just beyond t", up)):
        out.append(
            (
                name,
                _with(plain2d(), images=[(t, 0.5, 1)]),
                _with(plain2d(), images=[(x, 0.5, 1)]),
            )
        )
    p = tR * 1.9  # 5.3: t_R R rounded UP at the reference's R: facing ends p and 2p apart
    assert PR.F(p) > PR.F(tR) * PR.F(1.9)
    ends = lambda x: plain2d(R=1.9, a=5.7, facing=(1.0, [(x, None)]))  # noqa: E731
    out.append(("facing ends fl(t_R R) apart", ends(p), ends(2.0 * p)))
    C = plain2d(a=2.0)
    for name, k in (
        ("curvature at its tie", t / 2.0),
        ("curvature just beyond", math.nextafter(t / 2.0, 1.0)),
    ):
        out.append((name, C, _with(C, kappa=k)))
    out += near_ties2d(tR)
    return [("%s (t_R = %r)" % (name, tR), A, B) for name, A, B in out]


def near_ties2d(tR):
    """FULL-MANTISSA NEAR-TIES at R = 1.9, a = 3 R (MAJOR-1): curvatures k0 = -0.9 x 2 t /
    a^2 (rounded) against the floats around k0 + 2 t / a^2 (exactly) and one more each way;
    facing ends x0 = -0.9 t (rounded) against the floats around x0 + t (exactly), t = t_R R.
    In u - v - fl(t) a nonzero binary64 value has the exact sign (rounding is monotone):
    the facing ends guard the exact value of t_R R (rounded, it decides one of them
    wrongly), the curvature also the filter and the error-free product.
    """
    R, a, out = 1.9, 5.7, []
    t, F = PR.F(tR) * PR.F(R), PR.F
    k0, x0 = -0.9 * float(2 * t / F(a) ** 2), -0.9 * float(t)
    C = plain2d(R=R, a=a)
    ends = lambda x: plain2d(R=R, a=a, facing=(1.0, [(x, None)]))  # noqa: E731
    for what, A, B, q in (
        (
            "curvature",
            _with(C, kappa=k0),
            lambda k: _with(C, kappa=k),
            F(k0) + 2 * t / F(a) ** 2,
        ),
        ("facing ends", ends(x0), ends, F(x0) + t),
    ):
        lo, hi = floats_around(q)
        for name, x in (
            ("one float inside", math.nextafter(lo, -math.inf)),
            ("the float inside", lo),
            ("the float beyond", hi),
            ("one float beyond", math.nextafter(hi, math.inf)),
        ):
            out.append(("%s at %s the tie (53-bit)" % (what, name), A, B(x)))
    return out


def planted2d_fixed():
    """The planted 2D pairs of every t: equal but for an image's parity, and an image
    against none (m38; decision 2494); THE ONE-QUANTUM CASE both ways (E2 (d): an end 1
    pm inside the box wall is an end, read exactly; CLAUSE.md's tool with its quantum
    would read the box); GROUND against OTHER metal; the input domain's ends (P6-R42).
    """
    P0, img = plain2d(), lambda q: _with(plain2d(), images=[(1.0, 0.5, q)])  # noqa: E731
    gnd = plain2d(facing=(1.0, [(1.0, None)]))
    gnd["kind"] = [gnd["kind"][0], [PR.GROUND]]
    out = [
        ("image odd against even", img(-1), img(1)),
        ("image against none", img(1), P0),
        ("strip end 1 pm inside the box wall", plain2d(own=((0.0, 4.0 - 1e-6),)), P0),
        (
            "gap end 1 pm inside the box wall",
            plain2d(own=((-4.0, -4.0 + 1e-6), (0.0, None))),
            P0,
        ),
        ("GROUND facing metal against OTHER", gnd, plain2d(facing=(1.0, [(1.0, None)]))),
    ]
    for name, x in (
        ("domain's small end inside", 2.0**-100),
        ("domain's small end outside", 2.0**-101),
    ):
        A = _with(plain2d(), kappa=x)
        out.append((name, A, A))
    for name, x in (
        ("domain's large end inside", 2.0**100),
        ("domain's large end outside", 2.0**101),
    ):
        A = plain2d(a=x)
        out.append((name, A, A))
    return out


def clause_vectors(path):
    """CLAUSE.md (f)'s fifteen pairs (tests/clause_vectors.json of lane tol-sensitivity)
    as the clause's known answers (widths in um, NaN = no such end; t = 0.02 x 1.9 um)
    and as section pairs (R 1.9, a 5.7 um: the gap g as an own-sheet interval ending at
    -g, the strip w as the own interval [0, w], the box where absent; others_within_t
    false = one more own-sheet element 0.1 um apart).
    """
    import json

    with open(path) as f:
        V = json.load(f)
    nan = lambda x: math.nan if x is None else float(x)  # noqa: E731
    rows, out = [], []
    for p in V["pairs"]:
        cause = 0 if p["within"] else PR.NARROW.index(p["decided_by"])
        rows.append(
            (
                nan(p["g_um"]),
                nan(p["w_um"]),
                nan(p["g2_um"]),
                nan(p["w2_um"]),
                p["others_within_t"],
                cause,
            )
        )
        extra = [] if p["others_within_t"] else [(3.0, 3.5)]
        A = plain2d(R=1.9, a=5.7, own=_widths(p["g_um"], p["w_um"], 5.7) + extra)
        B = plain2d(
            R=1.9,
            a=5.7,
            own=_widths(p["g2_um"], p["w2_um"], 5.7)
            + [(x + 0.1, y + 0.1) for x, y in extra],
        )
        out.append(("clause vector %s" % p["id"], A, B))
    return rows, out


def _widths(g, w, a):
    return ([] if g is None else [(-a, -float(g))]) + [
        (0.0, None if w is None else float(w))
    ]


def decide(A, B, dim):
    """pairs.py's exact first failing clause (0 = within) per GROUND role (merged,
    reference) and t of 5.4.
    """
    w = PR.within3d_any if dim == 3 else PR.within2d
    return [
        [w(A, B, t, role)[1] for t in PR.TOLERANCES_R] for role in (PR.MERGED, PR.REFERENCE)
    ]


def write(path, dim, rows, vectors=None, canary_rows=None):
    """One pair file: rows = [(name, source, A, B, reference's decision per t: 1 / 0, or
    None)], the problems stored once each (by identity), the decisions made here; vectors
    = clause_vectors' rows (2D); canary_rows = canary()'s.
    """
    import numpy as np

    table, index = [], {}
    for r in rows:
        for P in r[2:4]:
            if id(P) not in index:
                index[id(P)] = len(table)
                table.append(P)
    names = [r[0].encode() for r in rows]
    z = PR.pack3d(table) if dim == 3 else PR.pack2d(table)
    z.update(
        tolerances_R=np.array(PR.TOLERANCES_R, np.float64),
        pair_a=np.array([index[id(r[2])] for r in rows], np.int32),
        pair_b=np.array([index[id(r[3])] for r in rows], np.int32),
        pair_source=np.array(
            [(SOURCES3D if dim == 3 else SOURCES2D).index(r[1]) for r in rows], np.uint8
        ),
        pair_cause=np.array([decide(r[2], r[3], dim) for r in rows], np.uint8).reshape(
            -1, 2, 5
        ),
        pair_ref=np.array(
            [[-1] * 5 if r[4] is None else r[4] for r in rows], np.int8
        ).reshape(-1, 5),
        name_off=np.array(PR._csr(names), np.int64),
        name=np.frombuffer(b"".join(names), np.uint8),
    )
    if vectors is not None:
        z.update(
            cv=np.array([r[:4] for r in vectors], np.float64).reshape(-1, 4),
            cv_others=np.array([r[4] for r in vectors], np.uint8),
            cv_cause=np.array([r[5] for r in vectors], np.uint8),
        )
    if canary_rows is not None:
        z.update(canary=np.array(canary_rows, np.float64).reshape(-1, 5))
    np.savez_compressed(path, **z)
    return z


def canary(n=256, seed=20261203):
    """THE CONTRACTION CANARY's rows (L1; mutation m13): x0, y0, x1, y1 and x0 y0 + x1 y1
    with each product rounded (plain Python floats are never fused), kept only where BOTH
    fused forms fma(x0, y0, x1 y1) and fma(x1, y1, x0 y0) (rounded once, here by
    fractions) give other bits: a unit compiled with contraction fails on them.
    """
    import random

    rng, rows = random.Random(seed), []
    while len(rows) < n:
        x0, y0, x1, y1 = (
            rng.uniform(-1.0, 1.0) * 2.0 ** rng.randint(-8, 8) for _ in range(4)
        )
        plain = x0 * y0 + x1 * y1
        f1, f2 = float(PR.F(x0) * PR.F(y0) + PR.F(x1 * y1)), float(
            PR.F(x1) * PR.F(y1) + PR.F(x0 * y0)
        )
        if plain != f1 and plain != f2:
            rows.append((x0, y0, x1, y1, plain))
    return rows
