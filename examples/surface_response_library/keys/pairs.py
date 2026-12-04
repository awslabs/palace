# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE PYTHON TWIN OF THE LOOKUP'S DISTANCE (package P6, design note 4b: 5.1-5.4; errata
E1, E2).

within3d is K4 (base 13's problem.within) and within2d its 2D reading (sections2d's
cover_ref.within2d with role 'k4' and plan.py's curvature and wall clauses, the images of
E2 (c), last the narrow-feature clause of E1), EVERY COMPARISON DECIDED EXACTLY (5.3): a
binary64 evaluation with its a-priori forward error bound (Higham: an expression of depth
k is off by at most gamma_k times its evaluation on absolute values), and inside the
bound Python fractions on the same binary64 values. The product's C++
(palace/models/identificationv2problems) decides inside its own bound by expansions: both
give the decision OF THE EXACT INPUTS, and the shared pair set
(test/data/identificationv2/keys/) holds them equal (test L1). THE INPUT DOMAIN: every
coordinate-like input zero or of magnitude in [2^-100, 2^100]; outside it a pair is
refused, cause 'input'. Problems are plain dicts (see Problem3D / SectionProblem in the
header): 3D lengths in R in each reading's frame; a section problem's in its unit, t =
t_R x R exactly.
"""

import json
import math
from fractions import Fraction

EPS = 2.0**-53
T_MAX_R = 0.05  # KEY_T_MAX_R (constants row 6)
FINDER_QUANTUM_R = 1e-7  # KEY_FINDER_QUANTUM_R (row 9)
MIN_SPLIT = 1.0 / 64  # KEY_MIN_SPLIT (row 7)
PRUNE_BOUND = (
    2.0**-32
)  # K5's prune: its forward error, a multiple of 1 + X + MODEL_CUT_R (row 32)
DOMAIN = (2.0**-100, 2.0**100)  # the exact predicates' input domain (row 32's argument)
SERVED, OWN, GROUND, OTHER = 0, 1, 2, 3
SUBSTRATE, UNREAD = -1, -9
MERGED, REFERENCE = 0, 1  # GROUND's role: the product's merge, the reference's (test only)
# The kind's code of a 3D problem: its index in the schema's seven model kinds, in the
# library builder's order (devcut/entry.py KIND_OF_V1); the C++ states it beside
# Problem3D::kind. Compared only for equality.
KINDS = (
    "corner-single-vertex",
    "corner-compound",
    "corner-fillet",
    "window-plain",
    "window-port",
    "window-facing-other",
    "window-junction-gap",
)
PROBES = [(x, y) for x in (-8.0, -4.0, -1.5, 1.5, 4.0, 8.0) for y in (-3.0, -1.0, 1.0, 3.0)]
PROBES.append((0.0, 0.0))
GRID = [(-16.0 + 2.0 * i, -6.0 + 2.0 * j) for i in range(17) for j in range(7)]
CAUSES3D = (
    "within",
    "input",
    "discrete",
    "facing gap",
    "groups",
    "occupancy",
    "pieces A->B",
    "pieces B->A",
    "narrow content",
    "gap-rel",
    "strip-rel",
    "approach-rel",
)
CAUSES2D = (
    "within",
    "input",
    "discrete",
    "gap",
    "groups",
    "occupancy",
    "own ends",
    "facing ends",
    "curvature",
    "wall offsets",
    "images",
    "narrow content",
    "gap-rel",
    "gap-t",
    "strip-rel",
    "strip-t",
)
NARROW = ("none", "content", "other-element", "gap-rel", "gap-t", "strip-rel", "strip-t")

F = Fraction


def _sign(value, mag, depth, exact):
    """The exact sign of a polynomial in binary64 inputs: value its binary64 evaluation,
    mag its evaluation on the absolute values of the first differences of inputs (each
    exact to one rounding), depth the expression's depth counting those differences;
    inside 4 depth EPS mag of zero, exact() (Fractions) decides.
    """
    bound = 4.0 * depth * EPS * mag
    if value > bound:
        return 1
    if value < -bound:
        return -1
    global exact_path_count
    exact_path_count += 1
    e = exact()
    return (e > 0) - (e < 0)


# How many signs the fractions decided (the pair set selection's fraction-decided pairs).
exact_path_count = 0


def in_domain(x):
    m = abs(x)
    return x == 0.0 or DOMAIN[0] <= m <= DOMAIN[1]


def sign_dot(a, b, c, d):
    """The sign of (b - a) . (d - c): the direction clause on unnormalised directions."""
    u0, u1, v0, v1 = b[0] - a[0], b[1] - a[1], d[0] - c[0], d[1] - c[1]
    p, q = u0 * v0, u1 * v1

    def exact():
        return (F(b[0]) - F(a[0])) * (F(d[0]) - F(c[0])) + (F(b[1]) - F(a[1])) * (
            F(d[1]) - F(c[1])
        )

    return _sign(p + q, abs(p) + abs(q), 3, exact)


def point_within(p, q, r1, r2):
    """|p - q|^2 <= (r1 - r2)^2, exactly (r1 >= r2)."""
    dx, dy, r = p[0] - q[0], p[1] - q[1], r1 - r2
    v, m = dx * dx + dy * dy - r * r, dx * dx + dy * dy + r * r

    def exact():
        ex, ey, er = F(p[0]) - F(q[0]), F(p[1]) - F(q[1]), F(r1) - F(r2)
        return ex * ex + ey * ey - er * er

    return _sign(v, m, 4, exact) <= 0


def seg_within(p, a, b, r1, r2):
    """d(p, [a, b]) <= r1 - r2 (r1 >= r2), exactly: the end cases by the exact signs of
    (p - a) . (b - a) and (p - b) . (b - a), the interior by |w|^2 L2 - s^2 <= r^2 L2.
    """
    if (a[0] == b[0] and a[1] == b[1]) or sign_dot(a, p, a, b) <= 0:
        return point_within(p, a, r1, r2)
    if sign_dot(b, p, a, b) >= 0:
        return point_within(p, b, r1, r2)
    wx, wy, dx, dy, r = p[0] - a[0], p[1] - a[1], b[0] - a[0], b[1] - a[1], r1 - r2
    W, L2, s, sm = (
        wx * wx + wy * wy,
        dx * dx + dy * dy,
        wx * dx + wy * dy,
        abs(wx * dx) + abs(wy * dy),
    )
    v, m = W * L2 - s * s - r * r * L2, W * L2 + sm * sm + r * r * L2

    def exact():
        ex, ey, fx, fy = (
            F(p[0]) - F(a[0]),
            F(p[1]) - F(a[1]),
            F(b[0]) - F(a[0]),
            F(b[1]) - F(a[1]),
        )
        er, eL = F(r1) - F(r2), fx * fx + fy * fy
        es = ex * fx + ey * fy
        return (ex * ex + ey * ey) * eL - es * es - er * er * eL

    return _sign(v, m, 6, exact) <= 0


def depth_at_least(p, s, cut, t):
    """THE DEPTH CLAUSE: MODEL_CUT_R - d(p, S) >= t, exactly (s: the reading's
    polylines).
    """
    if not cut >= t:
        return False
    for poly in s:
        if len(poly) == 1 and point_within(p, poly[0], cut, t):
            return True
        for k in range(len(poly) - 1):
            if seg_within(p, poly[k], poly[k + 1], cut, t):
                return True
    return False


def longer_than(p0, p1, h):
    """|p1 - p0| > h, exactly (the subdivision's end at t x KEY_MIN_SPLIT)."""
    dx, dy = p1[0] - p0[0], p1[1] - p0[1]

    def exact():
        ex, ey = F(p1[0]) - F(p0[0]), F(p1[1]) - F(p0[1])
        return ex * ex + ey * ey - F(h) * F(h)

    return _sign(dx * dx + dy * dy - h * h, dx * dx + dy * dy + h * h, 3, exact) > 0


def _seg_distance(p, a, b):
    """The plain binary64 distance from p to [a, b] (the prune's and the finder's number
    only).
    """
    dx, dy = b[0] - a[0], b[1] - a[1]
    L2 = dx * dx + dy * dy
    u = (
        min(max(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2, 0.0), 1.0)
        if L2 > 0.0
        else 0.0
    )
    return math.hypot(p[0] - (a[0] + u * dx), p[1] - (a[1] + u * dy))


def stretch_distance(p, s):
    return min(
        _seg_distance(p, poly[k], poly[min(k + 1, len(poly) - 1)])
        for poly in s
        for k in range(len(poly))
    )


def pruned(p0, p1, s, smax, cut, t):
    """K5's PRUNE, decided conservatively (5.3): dropped only when 0.5 (d0 + d1 + L) plus
    its forward error bound lies below t; keeping a sub-piece decides nothing.
    """
    d0, d1 = cut - stretch_distance(p0, s), cut - stretch_distance(p1, s)
    L = math.hypot(p1[0] - p0[0], p1[1] - p0[1])
    X = max(smax, abs(p0[0]), abs(p0[1]), abs(p1[0]), abs(p1[1]))
    return 0.5 * (d0 + d1 + L) + PRUNE_BOUND * (1.0 + X + cut) < t


def role_label(lab, role):
    return lab + 1 if role == MERGED and lab % 4 == GROUND else lab


def role_occupancy(o, role):
    return OTHER if role == MERGED and o == GROUND else o


def piece_covered(ra, k, rb, partners, smax, cut, t):
    """One piece of A against B's pieces of its label: every point at depth >= t within t
    of a partner less than 90 deg away; by subdivision (K5). None when a sub-piece's
    rounded midpoint equals one of its ends: the piece cannot be halved, its pair is
    refused by name as input (rulings P6-R42, P6-R45).
    """
    a, b = ra["a"][k], ra["b"][k]
    ok = [q for q in partners if sign_dot(a, b, rb["a"][q], rb["b"][q]) > 0]
    h = t * 0.015625
    work = [(a, b)]
    while work:
        p0, p1 = work.pop()
        if pruned(p0, p1, ra["s"], smax, cut, t):
            continue
        any0 = any1 = both = False
        for q in ok:
            w0 = seg_within(p0, rb["a"][q], rb["b"][q], t, 0.0)
            w1 = seg_within(p1, rb["a"][q], rb["b"][q], t, 0.0)
            any0, any1, both = any0 or w0, any1 or w1, both or (w0 and w1)
        if (not any0 and depth_at_least(p0, ra["s"], cut, t)) or (
            not any1 and depth_at_least(p1, ra["s"], cut, t)
        ):
            return False
        if not both and longer_than(p0, p1, h):
            m = (0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]))
            if (m[0] == p0[0] and m[1] == p0[1]) or (m[0] == p1[0] and m[1] == p1[1]):
                return None
            work += [(m, p1), (p0, m)]
    return True


def covered(A, ra, B, rb, t, role):
    """K4 (iii) from A to B; a label of A at depth >= t with no piece of B refuses at
    once; the first piece not covered (False) or undecidable (None) gives the answer.
    """
    labels = sorted(
        {role_label(l, role) for l, d in zip(A["lab"], A["maxdepth"]) if d >= t}
    )
    smax = max((abs(x) for poly in ra["s"] for node in poly for x in node), default=0.0)
    for l in labels:
        partners = [q for q, m in enumerate(B["lab"]) if role_label(m, role) == l]
        if not partners:
            return False
        for k, (m, d) in enumerate(zip(A["lab"], A["maxdepth"])):
            if d >= t and role_label(m, role) == l:
                c = piece_covered(ra, k, rb, partners, smax, A["cut"], t)
                if c is not True:
                    return c
    return True


def probe_depths(P, r, t):
    return [depth_at_least(q, r["s"], P["cut"], t) for q in PROBES]


def non_own_conductors(P, t, role):
    """(n GROUND, n OTHER) non-own conductors at depth >= t (pieces; the FIRST reading's
    probes decided at t: row 19); merged: (0, their sum).
    """
    c = {x for x, d in zip(P["cond"], P["maxdepth"]) if d >= t}
    r = P["readings"][0]
    deep = probe_depths(P, r, t)
    for k in range(2 * len(PROBES)):
        if deep[k // 2] and r["dn"][k] > t and r["occ"][k] >= 0:
            c.add(r["oc"][k])
    ng = sum(1 for x in c if x not in P["own"] and x in P["ground"])
    no = sum(1 for x in c if x not in P["own"] and x not in P["ground"])
    return (ng, no) if role == REFERENCE else (0, ng + no)


def check_problem3d(P):
    """The arrays' own checks (the header's CheckProblem3D): '' when they hold."""
    n = len(P["lab"])
    if len(P["cond"]) != n or len(P["maxdepth"]) != n:
        return "pieces"
    if not 1 <= len(P["own"]) <= 2 or not P["readings"]:
        return "own or readings"
    if not (P["cut"] > 0.0 and in_domain(P["cut"])) or not (
        math.isnan(P["dz"]) or in_domain(P["dz"])
    ):
        return "cut or dz"
    if any(l >= 8 for l in P["lab"]) or any(math.isnan(d) for d in P["maxdepth"]):
        return "labels or depths"
    if not all(math.isfinite(x) for x in P["profile"]):
        return "profile"
    for r in P["readings"]:
        if (
            len(r["a"]) != n
            or len(r["b"]) != n
            or not r["s"]
            or any(len(q) == 0 for q in r["s"])
        ):
            return "reading sizes"
        xs = [x for v in (r["a"], r["b"]) for pt in v for x in pt]
        xs += [x for poly in r["s"] for pt in poly for x in pt]
        if not all(in_domain(x) for x in xs):
            return "domain"
        for o, d in zip(r["occ"], r["dn"]):
            if o not in (UNREAD, SUBSTRATE, 0, 1, 2, 3) or math.isnan(d) or d < 0.0:
                return "probes"
    return ""


def _abs_within(x, y, r):
    """|x - y| <= r (binary64 r), exactly."""
    d = x - y
    m = abs(d) + abs(r)

    def ex(u, v):
        return lambda: F(u) - F(v) - F(r)

    return _sign(d - r, m, 2, ex(x, y)) <= 0 and _sign(-d - r, m, 2, ex(y, x)) <= 0


def within3d(A, ia, B, ib, t, role=MERGED):
    """K4 (5.1): (within, cause index into CAUSES3D) for reading ia of A and ib of B at t
    (R).
    """
    if (
        not (t > 0.0 and in_domain(t))
        or not (0 <= ia < len(A["readings"]))
        or not (0 <= ib < len(B["readings"]))
        or check_problem3d(A)
        or check_problem3d(B)
    ):
        return False, 1
    if (
        A["kind"] != B["kind"]
        or tuple(A["profile"]) != tuple(B["profile"])
        or math.isnan(A["dz"]) != math.isnan(B["dz"])
        or len(A["own"]) != len(B["own"])
    ):
        return False, 2
    if not math.isnan(A["dz"]) and not _abs_within(A["dz"], B["dz"], t):
        return False, 3
    if non_own_conductors(A, t, role) != non_own_conductors(B, t, role):
        return False, 4
    ra, rb = A["readings"][ia], B["readings"][ib]
    da, db = probe_depths(A, ra, t), probe_depths(B, rb, t)
    for k in range(2 * len(PROBES)):
        both = da[k // 2] and db[k // 2] and ra["dn"][k] > t and rb["dn"][k] > t
        if both and ra["occ"][k] != UNREAD and rb["occ"][k] != UNREAD:
            if role_occupancy(ra["occ"][k], role) != role_occupancy(rb["occ"][k], role):
                return False, 5
    ab = covered(A, ra, B, rb, t, role)
    if ab is not True:
        return False, 1 if ab is None else 6
    ba = covered(B, rb, A, ra, t, role)
    if ba is not True:
        return False, 1 if ba is None else 7
    n = narrow3d(A, ra, B, rb, t, role)
    return (True, 0) if n == 0 else (False, n)


def within3d_any(A, B, t, role=MERGED):
    """Some reading pair within t (5.1), in (i_a, i_b) order; else the last pair's cause."""
    out = (False, 1)
    for ia in range(len(A["readings"])):
        for ib in range(len(B["readings"])):
            out = within3d(A, ia, B, ib, t, role)
            if out[0] or out[1] == 1:
                return out
    return out


# ---- THE NARROW-FEATURE CLAUSE ON A 3D KEY (CLAUSE-3D v3; P6-R52, P6-R56, P6-R59) ----

# The clause's domain: S0's expansions hold its signs (degree <= 8) on inputs x 2^31.
CLAUSE3D_MAX = 2.0**90
GAP_C, STRIP_C = (176, 177), (53, 54)  # TS-R6: c / eps; 1 + eps / c = 177 / 176, 54 / 53


def _xe(a, u, X):
    """(xi, eta) of X in the frame of a served piece (start a, vector u), exactly."""
    dx, dy = F(X[0]) - F(a[0]), F(X[1]) - F(a[1])
    return dx * u[0] + dy * u[1], u[0] * dy - u[1] * dx


def _frame_pieces(r, lab, a, u, L2):
    """The own-sheet pieces (label < 4) of reading r whose xi-range meets [0, |u|^2], in the
    frame: (index, label, xi_C, eta_C, xi_D, eta_D).
    """
    out = []
    for e, l in enumerate(lab):
        if l >= 4:
            continue
        C, D = _xe(a, u, r["a"][e]), _xe(a, u, r["b"][e])
        if min(C[0], D[0]) <= L2 and max(C[0], D[0]) >= 0:
            out.append((e, l) + C + D)
    return out


def _side(v, sl, s):
    """The sign near x, on the side s (+1 right, -1 left), of a value v at x of slope sl."""
    return (v > 0) - (v < 0) or (s * sl > 0) - (s * sl < 0)


def _dist_key(v, sl, s):
    """|value| near x on the side s as an order: (|v|, the slope of |value| away from x)."""
    return abs(v), s * _side(v, sl, s) * sl


def _nearest(items):
    """The objects of least key in [(key, object)] (all tied ones)."""
    m = min((k for k, _ in items), default=None)
    return [o for k, o in items if k == m]


def _crossings(P, x, s):
    """The pieces of P crossed by the cut line on the side s of x (u.v != 0): (piece, its
    height's value at x, its slope).
    """
    out = []
    for p in P:
        lo, hi = min(p[2], p[4]), max(p[2], p[4])
        if lo < hi and (lo <= x < hi if s > 0 else lo < x <= hi):
            sl = (p[5] - p[3]) / (p[4] - p[2])
            out.append((p, p[3] + (x - p[2]) * sl, sl))
    return out


def _orient(a, b, c):
    """The sign of (b - a) x (c - a), exactly."""
    p, q = (b[0] - a[0]) * (c[1] - a[1]), (b[1] - a[1]) * (c[0] - a[0])

    def exact():
        return (F(b[0]) - F(a[0])) * (F(c[1]) - F(a[1])) - (F(b[1]) - F(a[1])) * (
            F(c[0]) - F(a[0])
        )

    return _sign(p - q, abs(p) + abs(q), 3, exact)


def _segments_within(a, b, c, d, t):
    """d([a, b], [c, d]) <= t, exactly: a proper crossing, or an end within t of the other
    segment (S0's distance clause).
    """
    if _orient(a, b, c) * _orient(a, b, d) < 0 and _orient(c, d, a) * _orient(c, d, b) < 0:
        return True
    ends = ((a, c, d), (b, c, d), (c, a, b), (d, a, b))
    return any(seg_within(p, q0, q1, t, 0.0) for p, q0, q1 in ends)


def _faces(p, c, sense):
    """THE FACING RULE (CLAUSE-3D v3, 1): the frame piece p faces along u (sense 1) or
    against it (sense -1) within the width's angle acos(c0 / c1): sense u.v > 0 and
    c1^2 (u.v)^2 >= c0^2 |u|^2 |v|^2, exactly (degree 4; u.v, u x v are p's dxi, deta).
    """
    (c0, c1), dxi, deta = c, p[4] - p[2], p[5] - p[3]
    return sense * dxi > 0 and c1 * c1 * dxi * dxi >= c0 * c0 * (dxi * dxi + deta * deta)


def _partners(f, vf, slf, XB, ra, rb, t, s, role, c):
    """B's far partners of A's far piece f: the crossings of f's label facing against u,
    less than 90 deg from f, whose segment is within t of f's, nearest the far point.
    """
    fa, fb, out = ra["a"][f[0]], ra["b"][f[0]], []
    for p, v, sl in XB:
        if _faces(p, c, -1) and role_label(p[1], role) == role_label(f[1], role):
            ca, cb = rb["a"][p[0]], rb["b"][p[0]]
            if sign_dot(fa, fb, ca, cb) > 0 and _segments_within(fa, fb, ca, cb, t):
                out.append((_dist_key(v - vf, sl - slf, s), (v, sl)))
    return _nearest(out)


def _below_d(w2, c, t2):
    """THE D GATE on a pass's own squared width w2 (CLAUSE-3D v2 6, v3 6; one helper for the
    facing widths and the closest approach): w2 < (c0 t)^2 strictly (t2 = t^2 in w2's
    units): a width at D or above is t's alone.
    """
    return w2 < c[0] * c[0] * t2


def _rel_fails(wa2, wb2, c):
    """THE RELATIVE TEST on squared widths (CLAUSE-3D v2 6, v3 6; one helper for the facing
    widths and the closest approach): 176 max > 177 min (54 : 53 a strip); both zero: holds.
    """
    k0, k1 = c[0] * c[0], c[1] * c[1]
    return k0 * wb2 > k1 * wa2 or k0 * wa2 > k1 * wb2


def _narrow_at(PA, PB, ra, rb, t, role, x, s, tu2, fails):
    """The test at the test point x on its side s (CLAUSE-3D v3: v2's 1.2-1.6 with the
    facing rule, each width with its own angle); tu2 = t^2 |u|^2; the failing causes go to
    fails.
    """
    XA, XB = _crossings(PA, x, s), _crossings(PB, x, s)
    for side, c, cause in ((-1, GAP_C, 9), (1, STRIP_C, 10)):
        foot = [
            (_dist_key(v, sl, s), (v, sl))
            for p, v, sl in XB
            if p[1] == SERVED and _faces(p, c, 1)
        ]
        foot = _nearest(foot)
        if not foot or foot[0][0] * foot[0][0] > tu2:
            continue
        far = [
            (_dist_key(v, sl, s), (p, v, sl))
            for p, v, sl in XA
            if _faces(p, c, -1) and _side(v, sl, s) == side
        ]
        for f, vf, slf in _nearest(far):
            if not _below_d(vf * vf, c, tu2):
                continue
            for vc, slc in _partners(f, vf, slf, XB, ra, rb, t, s, role, c):
                for vq, slq in foot:
                    dv = vc - vq
                    if _side(dv, slc - slq, s) == -side:
                        fails.add(8)
                    elif _rel_fails(vf * vf, dv * dv, c):
                        fails.add(cause)


def _narrow_pass(A, ra, B, rb, t, role, fails):
    """One pass (A's served pieces against B): every test point of every served piece of
    positive length whose two ends are at depth >= t.
    """
    for k, lk in enumerate(A["lab"]):
        a, b = ra["a"][k], ra["b"][k]
        if lk != SERVED or (a[0] == b[0] and a[1] == b[1]):
            continue
        cut, S = A["cut"], ra["s"]
        if not (depth_at_least(a, S, cut, t) and depth_at_least(b, S, cut, t)):
            continue
        u = (F(b[0]) - F(a[0]), F(b[1]) - F(a[1]))
        L2 = u[0] * u[0] + u[1] * u[1]
        PA = _frame_pieces(ra, A["lab"], a, u, L2)
        PB = _frame_pieces(rb, B["lab"], a, u, L2)
        xs = sorted({x for p in PA + PB for x in (p[2], p[4]) if 0 < x < L2} | {F(0), L2})
        tu2 = F(t) * F(t) * L2
        for i, x in enumerate(xs):
            for s in (-1, 1)[i == 0 : 2 - (i == len(xs) - 1)]:
                _narrow_at(PA, PB, ra, rb, t, role, x, s, tu2, fails)


def _end_foot(p, a, b):
    """The nearest point of [a, b] to p: (p, a, None) an end, (p, a, b) a foot inside."""
    if (a[0] == b[0] and a[1] == b[1]) or sign_dot(a, p, a, b) <= 0:
        return (p, a, None)
    return (p, b, None) if sign_dot(b, p, a, b) >= 0 else (p, a, b)


def _nm(x, conv=float):
    """(N, M, |N|'s magnitude) of the squared distance N / M of _end_foot's x in conv's
    arithmetic: |p - a|^2 / 1 to an end, ((b - a) x (p - a))^2 / |b - a|^2 to a foot.
    """
    p, a, b = x
    wx, wy = conv(p[0]) - conv(a[0]), conv(p[1]) - conv(a[1])
    if b is None:
        n = wx * wx + wy * wy
        return n, conv(1), n
    ux, uy = conv(b[0]) - conv(a[0]), conv(b[1]) - conv(a[1])
    return (ux * wy - uy * wx) ** 2, ux * ux + uy * uy, (abs(ux * wy) + abs(uy * wx)) ** 2


def _closer(x, y):
    """x's squared distance below y's, exactly (degree 6)."""
    (nx, mx, ax), (ny, my, ay) = _nm(x), _nm(y)

    def exact():
        (ex, fx, _), (ey, fy, _) = _nm(x, F), _nm(y, F)
        return ex * fy - ey * fx

    return _sign(nx * my - ny * mx, ax * my + ay * mx, 6, exact) < 0


def _approach(P, r):
    """THE CLOSEST APPROACH (CLAUSE-3D v3 6): the least squared distance (a Fraction)
    between reading r's served pieces and the own-sheet pieces of any other conductor
    (GROUND, OTHER), 0 where two meet; None when the key has none of either.
    """
    S = [(r["a"][k], r["b"][k]) for k, l in enumerate(P["lab"]) if l == SERVED]
    O = [(r["a"][k], r["b"][k]) for k, l in enumerate(P["lab"]) if l in (GROUND, OTHER)]
    best = None
    for a, b in S:
        for c, d in O:
            if _orient(a, b, c) * _orient(a, b, d) < 0 and (
                _orient(c, d, a) * _orient(c, d, b) < 0
            ):
                return F(0)  # a proper crossing
            for x in (
                _end_foot(a, c, d),
                _end_foot(b, c, d),
                _end_foot(c, a, b),
                _end_foot(d, a, b),
            ):
                if best is None or _closer(x, best):
                    best = x
    if best is None:
        return None
    n, m, _ = _nm(best, F)
    return n / m


def narrow3d(A, ra, B, rb, t, role=MERGED):
    """THE NARROW-FEATURE CLAUSE ON A 3D KEY (CLAUSE-3D v3; rulings P6-R52, P6-R56, P6-R59):
    the two layouts compared on the same cut line, both ways, between edges that face each
    other within the width's angle (acos(176 / 177) a gap, acos(53 / 54) a strip). 0 when
    it holds, else the cause index into CAUSES3D: 1 (a coordinate or t beyond the clause's
    domain), then the first of 8 (narrow content), 9 (gap-rel), 10 (strip-rel), 11
    (approach-rel: the closest approach to another conductor, v3 6) met in the pair.
    """
    xs = [x for r in (ra, rb) for v in (r["a"], r["b"]) for pt in v for x in pt]
    if not t <= CLAUSE3D_MAX or any(abs(x) > CLAUSE3D_MAX for x in xs):
        return 1
    fails = set()
    _narrow_pass(A, ra, B, rb, t, role, fails)
    _narrow_pass(B, rb, A, ra, t, role, fails)
    qa, qb = _approach(A, ra), _approach(B, rb)
    if qa is not None and qb is not None:  # one key NONE: no test (K4's), as a partner's
        for q0, q1 in ((qa, qb), (qb, qa)):  # each key's pass on its own approach
            if _below_d(q0, GAP_C, F(t) * F(t)) and _rel_fails(q0, q1, GAP_C):
                fails.add(11)
    return min(fails, default=0)


# ---- THE 2D READING (5.2 with E1, E2) ----


def _lin2(u, v, tR, R):
    """The exact sign of u - v - tR R."""
    p = tR * R
    return _sign(u - v - p, abs(u) + abs(v) + abs(p), 2, lambda: F(u) - F(v) - F(tR) * F(R))


def within_t2(x, y, tR, R):
    """|x - y| <= t_R R, exactly."""
    return _lin2(x, y, tR, R) <= 0 and _lin2(y, x, tR, R) <= 0


def role_kind2d(k, role):
    return OTHER if role == MERGED and k == GROUND else k


def ends2d(S, role):
    """Per sheet the ends (x, side, label) inside the box (cover_ref.prep); SERVED for
    the own edge (sheet 0, x == 0, side +1, the own group).
    """
    ends = ([], [])
    for j in (0, 1):
        for x0, x1, k, gr in zip(S["x0"][j], S["x1"][j], S["kind"][j], S["group"][j]):
            lab = role_kind2d(k, role)
            if -S["a"] < x0 < S["a"]:
                served = j == 0 and x0 == 0.0 and gr == S["own_group"]
                ends[j].append((x0, 1, SERVED if served else lab))
            if -S["a"] < x1 < S["a"]:
                ends[j].append((x1, -1, lab))
    return ends


def group_counts2d(S, tR, role):
    """cover_ref.groups with role 'k4' at depth a - |x| >= t (exactly); merged: (0, sum)."""
    ground, other = set(), set()
    for j in (0, 1):
        for x0, x1, k, gr in zip(S["x0"][j], S["x1"][j], S["kind"][j], S["group"][j]):
            deep = _lin2(S["a"], x0, tR, S["R"]) > 0 and _lin2(x1, -S["a"], tR, S["R"]) > 0
            if deep and k == GROUND and gr != S["own_group"]:
                ground.add(gr)
            elif deep and k == OTHER:
                other.add(gr)
    return (len(ground), len(other)) if role == REFERENCE else (0, len(ground) + len(other))


def occupancy2d(S, j, x, role):
    for x0, x1, k in zip(S["x0"][j], S["x1"][j], S["kind"][j]):
        if x0 < x < x1:
            return role_kind2d(k, role)
    return SUBSTRATE


def ends_cover(EA, EB, a, tR, R):
    return all(
        _lin2(a, abs(x), tR, R) < 0
        or any(s2 == s and l2 == l and within_t2(x, x2, tR, R) for x2, s2, l2 in EB)
        for x, s, l in EA
    )


def narrow_widths(S):
    """(g or None, w or None) read exactly on the canonical problem (E1; E2 (d))."""
    g = w = None
    for x0, x1 in zip(S["x0"][0], S["x1"][0]):
        if -S["a"] < x1 < 0.0 and (g is None or -x1 < g):
            g = -x1
        if x0 == 0.0 and x1 < S["a"]:
            w = x1
    return g, w


def _rel_within(d, d2, c):
    """c |d - d'| <= min(d, d'), exactly (c = 176 for a gap, 53 for a strip: eps /
    c_TS-R6).
    """
    m = min(d, d2)

    def side(u, v):
        x = c * (u - v)
        return _sign(x - m, abs(x) + abs(m), 3, lambda: F(c) * (F(u) - F(v)) - F(m)) <= 0

    return side(d, d2) and side(d2, d)


def narrow_clause(wa, wb, others_within_t, tR, R):
    """CLAUSE.md (d) decided exactly: the first failing in CLAUSE.md (f)'s order
    (NARROW).
    """
    (ga, sa), (gb, sb) = wa, wb
    if (ga is None) != (gb is None) or (sa is None) != (sb is None):
        return 1
    if not others_within_t:
        return 2
    if ga is not None and not _rel_within(ga, gb, 176.0):
        return 3
    if ga is not None and not within_t2(ga, gb, tR, R):
        return 4
    if sa is not None and not _rel_within(sa, sb, 53.0):
        return 5
    if sa is not None and not within_t2(sa, sb, tR, R):
        return 6
    return 0


def check_section(S):
    """The arrays' own checks (the header's CheckSectionProblem): '' when they hold."""
    num = [S["R"], S["a"], S["kappa"]] + ([S["g"]] if S["facing"] else [])
    if not (S["R"] > 0.0 and S["a"] > 0.0) or not all(in_domain(x) for x in num):
        return "R, a, kappa or g"
    if S["facing"] == math.isnan(S["g"]) or (not S["facing"] and S["x0"][1]):
        return "facing"
    own_edge = False
    for j in (0, 1):
        rows = list(zip(S["x0"][j], S["x1"][j], S["kind"][j], S["group"][j]))
        if (
            not len(S["x0"][j])
            == len(S["x1"][j])
            == len(S["kind"][j])
            == len(S["group"][j])
        ):
            return "sizes"
        for i, (x0, x1, k, gr) in enumerate(rows):
            if not (
                in_domain(x0)
                and in_domain(x1)
                and x0 < x1
                and x0 >= -S["a"]
                and x1 <= S["a"]
            ):
                return "interval"
            if (i > 0 and not rows[i - 1][1] < x0) or k not in (OWN, GROUND, OTHER):
                return "order or kind"
            own_edge = own_edge or (
                j == 0 and x0 == 0.0 and k == OWN and gr == S["own_group"]
            )
    if not own_edge:
        return "own edge"
    for sheet, x_w, side, depth in S["walls"]:
        if (
            sheet not in (0, 1)
            or side not in (1, -1)
            or not (in_domain(x_w) and in_domain(depth))
        ):
            return "wall"
    for x, h, q in S["images"]:
        if q not in (1, -1) or not (in_domain(x) and in_domain(h)):
            return "image"
    return ""


def section_from_smp(m):
    """A canonical SMP (sections2d/smp.py, smp-1 or smp-2) as the 2D problem's arrays:
    disc is cover_ref.prep's (profile, layers, eps_sub, a, R as sorted JSON), the
    intervals of each sheet with their kind and group, kappa and the steps (sheet 0 own,
    1 facing) of smp-2, no image (E2 (c): no SMP holds one today). An interval whose kind
    is not its group's is refused, but for the own group's intervals labelled OWN
    (cover_ref.groups never counts the own group).
    """
    kinds = {g_["id"]: g_["kind"] for g_ in m["groups"]}
    code = {"OWN": OWN, "GROUND": GROUND, "OTHER": OTHER}
    sheets = [m["own"], m["facing"]["intervals"] if m["facing"] else []]
    og = [gr for x0, _, k, gr in m["own"] if x0 == 0.0 and k == "OWN"][0]
    if any(
        kinds[gr] != k and not (k == "OWN" and gr == og)
        for s in sheets
        for _, _, k, gr in s
    ):
        raise ValueError("an interval's kind is not its group's")
    disc = json.dumps(
        [m["profile"], m["layers"], m["eps_sub"], m["a"], m["R"]], sort_keys=True
    )
    return dict(
        disc=disc,
        R=m["R"],
        a=m["a"],
        facing=m["facing"] is not None,
        g=m["facing"]["g"] if m["facing"] else math.nan,
        x0=[[r[0] for r in s] for s in sheets],
        x1=[[r[1] for r in s] for s in sheets],
        kind=[[code[r[2]] for r in s] for s in sheets],
        group=[[r[3] for r in s] for s in sheets],
        own_group=og,
        kappa=m.get("kappa", 0.0),
        images=[],
        walls=[
            ({"own": 0, "facing": 1}[w[0]], w[1], w[2], w[3]) for w in m.get("walls", [])
        ],
    )


def _images_cover(A, B, tR, R):
    return all(
        any(
            q == q2 and within_t2(x, x2, tR, R) and within_t2(h, h2, tR, R)
            for x2, h2, q2 in B["images"]
        )
        for x, h, q in A["images"]
    )


def _curvature_side(u, v, a, tR, R):
    """(u - v) a^2 - 2 tR R <= 0, exactly."""
    d, p = u - v, 2.0 * tR * R
    x = d * a * a
    return (
        _sign(
            x - p,
            abs(x) + abs(p),
            4,
            lambda: (F(u) - F(v)) * F(a) * F(a) - 2 * F(tR) * F(R),
        )
        <= 0
    )


def within2d(A, B, tR, role=MERGED):
    """THE 2D DISTANCE (5.2, E1, E2): (within, cause index into CAUSES2D), t = t_R x R."""
    if not (tR > 0.0 and in_domain(tR)) or check_section(A) or check_section(B):
        return False, 1
    wa, wb = sorted(A["walls"], key=lambda w: (w[0], w[2], w[3], w[1])), sorted(
        B["walls"], key=lambda w: (w[0], w[2], w[3], w[1])
    )
    steps = [(w[0], w[2], w[3]) for w in wa] == [(w[0], w[2], w[3]) for w in wb]
    par = sorted(q for _, _, q in A["images"]) == sorted(q for _, _, q in B["images"])
    if (
        A["disc"] != B["disc"]
        or A["R"] != B["R"]
        or A["a"] != B["a"]
        or A["facing"] != B["facing"]
        or not steps
        or not par
    ):
        return False, 2
    R, a = A["R"], A["a"]
    if A["facing"] and not within_t2(A["g"], B["g"], tR, R):
        return False, 3
    if group_counts2d(A, tR, role) != group_counts2d(B, tR, role):
        return False, 4
    ea, eb = ends2d(A, role), ends2d(B, role)
    sheets = 2 if A["facing"] else 1
    for j in range(sheets):
        for x in (-R, 0.0, R):
            near = any(within_t2(x, e[0], tR, R) for e in ea[j] + eb[j])
            if not near and occupancy2d(A, j, x, role) != occupancy2d(B, j, x, role):
                return False, 5
    for j in range(sheets):
        if not (ends_cover(ea[j], eb[j], a, tR, R) and ends_cover(eb[j], ea[j], a, tR, R)):
            return False, 6 + j
    if not (
        _curvature_side(A["kappa"], B["kappa"], a, tR, R)
        and _curvature_side(B["kappa"], A["kappa"], a, tR, R)
    ):
        return False, 8
    if not all(within_t2(u[1], v[1], tR, R) for u, v in zip(wa, wb)):
        return False, 9
    if not (_images_cover(A, B, tR, R) and _images_cover(B, A, tR, R)):
        return False, 10
    n = narrow_clause(narrow_widths(A), narrow_widths(B), True, tR, R)
    # 'other-element' (2) is not returned here (every other element held above): as the C++
    # does, it would refuse as input.
    return (True, 0) if n == 0 else (False, {1: 11, 2: 1, 3: 12, 4: 13, 5: 14, 6: 15}[n])


# ---- THE PAIR SET'S FILES (pairs3d.npz, pairs2d.npz: the C++ unit case reads the same
# arrays) ----

TOLERANCES_R = (
    0.001,
    0.005,
    0.0175,
    0.02,
    0.05,
)  # 5.4's five t (0.0175 = t - t / 8 at 0.02)


def _csr(rows):
    off = [0]
    for r in rows:
        off.append(off[-1] + len(r))
    return off


def pack3d(problems):
    """The 3D problems as the file's arrays (CSR; reading r's pieces are rows of r_ab)."""
    import numpy as np

    R = [r for P in problems for r in P["readings"]]
    polys = [poly for r in R for poly in r["s"]]
    return dict(
        p_kind=np.array([P["kind"] for P in problems], np.uint8),
        p_profile=np.array([P["profile"] for P in problems], np.float64).reshape(-1, 5),
        p_dz=np.array([P["dz"] for P in problems], np.float64),
        p_cut=np.array([P["cut"] for P in problems], np.float64),
        p_piece_off=np.array(_csr([P["lab"] for P in problems]), np.int64),
        p_own_off=np.array(_csr([P["own"] for P in problems]), np.int64),
        p_own=np.array([x for P in problems for x in P["own"]], np.int32),
        p_ground_off=np.array(_csr([P["ground"] for P in problems]), np.int64),
        p_ground=np.array([x for P in problems for x in P["ground"]], np.int32),
        p_read_off=np.array(_csr([P["readings"] for P in problems]), np.int64),
        k_lab=np.array([x for P in problems for x in P["lab"]], np.uint8),
        k_cond=np.array([x for P in problems for x in P["cond"]], np.int32),
        k_maxdepth=np.array([x for P in problems for x in P["maxdepth"]], np.float64),
        r_O=np.array([r["O"] for r in R], np.float64).reshape(-1, 2),
        r_M=np.array([r["M"] for r in R], np.float64).reshape(-1, 4),
        r_piece_off=np.array(_csr([r["a"] for r in R]), np.int64),
        r_ab=np.array(
            [a + b for r in R for a, b in zip(r["a"], r["b"])], np.float64
        ).reshape(-1, 4),
        r_poly_off=np.array(_csr([r["s"] for r in R]), np.int64),
        s_node_off=np.array(_csr(polys), np.int64),
        s_nodes=np.array([n for poly in polys for n in poly], np.float64).reshape(-1, 2),
        r_occ=np.array([r["occ"] for r in R], np.int8).reshape(-1, 2 * len(PROBES)),
        r_dn=np.array([r["dn"] for r in R], np.float64).reshape(-1, 2 * len(PROBES)),
        r_oc=np.array([r["oc"] for r in R], np.int32).reshape(-1, 2 * len(PROBES)),
    )


def unpack3d(z):
    """The file's arrays -> 3D problems (plain floats and tuples, as within3d reads
    them).
    """
    z = {k: z[k] for k in z.keys()}  # an NpzFile read once
    off = lambda k: [int(x) for x in z[k]]  # noqa: E731
    po, ow, gr, ro, rp, rpl, sn = (
        off(k)
        for k in (
            "p_piece_off",
            "p_own_off",
            "p_ground_off",
            "p_read_off",
            "r_piece_off",
            "r_poly_off",
            "s_node_off",
        )
    )
    nodes = [tuple(map(float, n)) for n in z["s_nodes"]]
    ab = [tuple(map(float, x)) for x in z["r_ab"]]
    reads = []
    for i in range(len(rp) - 1):
        rows = ab[rp[i] : rp[i + 1]]
        reads.append(
            dict(
                O=tuple(map(float, z["r_O"][i])),
                M=tuple(map(float, z["r_M"][i])),
                a=[x[:2] for x in rows],
                b=[x[2:] for x in rows],
                s=[nodes[sn[j] : sn[j + 1]] for j in range(rpl[i], rpl[i + 1])],
                occ=[int(x) for x in z["r_occ"][i]],
                dn=[float(x) for x in z["r_dn"][i]],
                oc=[int(x) for x in z["r_oc"][i]],
            )
        )
    out = []
    for p in range(len(po) - 1):
        out.append(
            dict(
                kind=int(z["p_kind"][p]),
                profile=tuple(map(float, z["p_profile"][p])),
                dz=float(z["p_dz"][p]),
                cut=float(z["p_cut"][p]),
                lab=[int(x) for x in z["k_lab"][po[p] : po[p + 1]]],
                cond=[int(x) for x in z["k_cond"][po[p] : po[p + 1]]],
                maxdepth=[float(x) for x in z["k_maxdepth"][po[p] : po[p + 1]]],
                own=[int(x) for x in z["p_own"][ow[p] : ow[p + 1]]],
                ground=[int(x) for x in z["p_ground"][gr[p] : gr[p + 1]]],
                readings=reads[ro[p] : ro[p + 1]],
            )
        )
    return out


def pack2d(sections):
    """The 2D problems as the file's arrays (CSR; disc as UTF-8 bytes; intervals by
    (problem, sheet) row 2 p + j).
    """
    import numpy as np

    S, rows = sections, [(P, j) for P in sections for j in (0, 1)]
    disc = [P["disc"].encode() for P in S]
    col = lambda key, typ: np.array(
        [x for P, j in rows for x in P[key][j]], typ
    )  # noqa: E731
    return dict(
        q_disc_off=np.array(_csr(disc), np.int64),
        q_disc=np.frombuffer(b"".join(disc), np.uint8),
        q_R=np.array([P["R"] for P in S], np.float64),
        q_a=np.array([P["a"] for P in S], np.float64),
        q_facing=np.array([P["facing"] for P in S], np.uint8),
        q_g=np.array([P["g"] for P in S], np.float64),
        q_own_group=np.array([P["own_group"] for P in S], np.int32),
        q_kappa=np.array([P["kappa"] for P in S], np.float64),
        q_iv_off=np.array(_csr([P["x0"][j] for P, j in rows]), np.int64),
        iv_x0=col("x0", np.float64),
        iv_x1=col("x1", np.float64),
        iv_kind=col("kind", np.uint8),
        iv_group=col("group", np.int32),
        q_wall_off=np.array(_csr([P["walls"] for P in S]), np.int64),
        wall=np.array(
            [[w[0], w[1], w[2], w[3]] for P in S for w in P["walls"]], np.float64
        ).reshape(-1, 4),
        q_image_off=np.array(_csr([P["images"] for P in S]), np.int64),
        image=np.array([list(m) for P in S for m in P["images"]], np.float64).reshape(
            -1, 3
        ),
    )


def unpack2d(z):
    """The file's arrays -> 2D problems (plain floats and ints, as within2d reads them)."""
    z = {k: z[k] for k in z.keys()}  # an NpzFile read once
    off = lambda k: [int(x) for x in z[k]]  # noqa: E731
    do, io, wo, mo = (
        off("q_disc_off"),
        off("q_iv_off"),
        off("q_wall_off"),
        off("q_image_off"),
    )
    disc, out = bytes(z["q_disc"]), []
    for p in range(len(do) - 1):
        rows = [range(io[2 * p + j], io[2 * p + j + 1]) for j in (0, 1)]
        out.append(
            dict(
                disc=disc[do[p] : do[p + 1]].decode(),
                R=float(z["q_R"][p]),
                a=float(z["q_a"][p]),
                facing=bool(z["q_facing"][p]),
                g=float(z["q_g"][p]),
                own_group=int(z["q_own_group"][p]),
                kappa=float(z["q_kappa"][p]),
                x0=[[float(z["iv_x0"][i]) for i in r] for r in rows],
                x1=[[float(z["iv_x1"][i]) for i in r] for r in rows],
                kind=[[int(z["iv_kind"][i]) for i in r] for r in rows],
                group=[[int(z["iv_group"][i]) for i in r] for r in rows],
                walls=[
                    (int(w[0]), float(w[1]), int(w[2]), float(w[3]))
                    for w in z["wall"][wo[p] : wo[p + 1]]
                ],
                images=[
                    (float(m[0]), float(m[1]), int(m[2]))
                    for m in z["image"][mo[p] : mo[p + 1]]
                ],
            )
        )
    return out
