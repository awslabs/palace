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
        for name, x in (
            ("Pythagorean tie", dx),
            ("just beyond the Pythagorean tie", math.nextafter(dx, 1.0)),
        ):
            B = add_piece(plain3d(), (x, dy), (2.0 * x, dy), PR.OTHER, 7, CUT_R - 1.0)
            out.append((name, A, B))
    out += near_ties3d(t)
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
        ("domain's large end inside", 2.0**100),
        ("domain's large end outside", 2.0**101),
    ):
        A = add_piece(plain3d(), (3.0, 6.0), (x, 6.0), PR.OTHER, 7, CUT_R)
        out.append((name, A, A))
    out.append(("halving at the rounding's end", *halving_at_rounding()))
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
