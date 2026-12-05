# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""RULE F1: THE FRAME a model problem's cut is built in (design note P10b+c 3.1), MADE EXACT (ruling P6-R78; the lane's
FRAME-F1X.md): origin = the problem's O; axes = the layout's own axes at the member (the DOMINANT metal-edge direction modulo
90 deg, by length) or, when no direction holds 1 / DOMINANT_SHARE_INV of the length, the problem's own chord frame; of the 8
frames of that square symmetry (4 turns x mirror) the one whose canonical description is smallest. ONLY CORRECTLY ROUNDED
OPERATIONS (+ - x / sqrt, floor, round half to even, the correctly rounded sum crsum) IN A STATED ORDER, on plain
floats: no trig, no library sum, no matrix product; the product's twin (identificationv2keys.cpp FrameF1) gives the same
bits on any host."""
import math

import numpy as np

N_BINS = 8192             # the pseudo-angle's bins: centres b / 8192, edges (2 i + 1) / 2^14, an edge in the bin above it
PEAK_HALF = 1             # the peak: the largest sum of the weights of 2 x PEAK_HALF + 1 neighbouring bins
SHARE_HALF = 8            # the share's and the first mean's window (bins): +-0.060 deg at 0 deg, twice that at 45 deg
MEAN_HALF = 7             # the second mean's window (bins): +-0.052 deg at 0 deg
DOMINANT_SHARE_INV = 5.0  # a layout axis iff 5 x (the window's length) >= the length (a share of exactly 1/5 has one)
DESC_Q_R = 1e-3           # the canonical description's snap (in R)


def rot(a):
    """the plane rotation by a (radians): NOT USED BY RULE F1 (which reads no trig); kept for its callers' tests
    (tests/test_clip.py)."""
    return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])


def crsum(xs):
    """CR-SUM: the correctly rounded value (nearest, ties to even) of the EXACT sum of the finite floats xs, one bit pattern
    in any order: Shewchuk's non-overlapping partials with CPython's half-even correction (math.fsum's algorithm, written out
    so that both twins run the same steps; tests/test_frame_exact.py holds it equal to math.fsum)."""
    p = []
    for x in xs:
        x, i = float(x), 0
        for y in p:
            if abs(x) < abs(y):
                x, y = y, x
            hi = x + y
            lo = y - (hi - x)
            if lo != 0.0:
                p[i] = lo
                i += 1
            x = hi
        del p[i:]
        if x != 0.0:
            p.append(x)
    if not p:
        return 0.0
    n, hi, lo = len(p) - 1, p[-1], 0.0
    while n > 0:
        x, y, n = hi, p[n - 1], n - 1
        hi = x + y
        lo = y - (hi - x)
        if lo != 0.0:
            break
    if n > 0 and ((lo < 0.0 and p[n - 1] < 0.0) or (lo > 0.0 and p[n - 1] > 0.0)):
        y = lo * 2.0
        x = hi + y
        if y == x - hi:
            hi = x
    return hi


def fold(dx, dy):
    """the direction (dx, dy) turned by the exact quarter turn into u > 0, v >= 0 (a zero written +0), or None for (0, 0):
    the same for the 4 quarter turns of the layout; a mirror swaps u and v."""
    if dx > 0.0 and dy >= 0.0:
        u, v = dx, dy
    elif dx <= 0.0 and dy > 0.0:
        u, v = dy, -dx
    elif dx < 0.0 and dy <= 0.0:
        u, v = -dx, -dy
    elif dx >= 0.0 and dy < 0.0:
        u, v = -dy, dx
    else:
        return None
    return u + 0.0, v + 0.0


def pseudo_bin(u, v):
    """the pseudo-angle p = v / (u + v) of a folded direction and its UNWRAPPED bin bb in 0 .. N_BINS (bin bb mod N_BINS;
    an edge (2 i + 1) / 2^14 in the bin above it): x = p N exact, its floor and fraction exact."""
    p = v / (u + v)
    x = p * N_BINS
    j = math.floor(x)
    return p, (j + 1 if x - j >= 0.5 else j)


def _pieces(A, B):
    """per piece with a direction: its folded (u, v), its weight sqrt(u u + v v) and its unwrapped bin."""
    out = []
    for (ax, ay), (bx, by) in zip(np.asarray(A, float).tolist(), np.asarray(B, float).tolist()):
        f = fold(bx - ax, by - ay)
        if f is not None:
            out.append((f[0], f[1], math.sqrt(f[0] * f[0] + f[1] * f[1]), pseudo_bin(*f)[1]))
    return out


def _near(P, c, half):
    """the pieces of bins c - half .. c + half (mod N_BINS), each IMAGED NEAR c by an exact turn across the wrap:
    (u, v, w) as it is, (v, -u, w) from above the wrap, (-v, u, w) from below it."""
    out = []
    for u, v, w, bb in P:
        if (bb - c + half) % N_BINS <= 2 * half:
            d = bb - c
            out.append((v, -u, w) if d > N_BINS // 2 else ((-v, u, w) if d < -(N_BINS // 2) else (u, v, w)))
    return out


def _axis(near):
    """the normalised length-weighted sum of the unit directions (= the sum of the imaged vectors), folded."""
    ax, ay = crsum([q[0] for q in near]), crsum([q[1] for q in near])
    n = math.sqrt(ax * ax + ay * ay)
    return fold(ax / n, ay / n)


def layout_axes(A, B):
    """FRAME-F1X steps 3-7 (a): the layout axes (folded unit vectors e1) of the pieces (A, B) (plan, (n, 2)): one, or
    several at equal largest peak sums (choose_frame takes one by the description), or none (no direction holds the share)."""
    P = _pieces(A, B)
    bins = {}
    for q in P:
        bins.setdefault(q[3] % N_BINS, []).append(q[2])
    H = {}
    for b in bins:
        for c in range(b - PEAK_HALF, b + PEAK_HALF + 1):
            c %= N_BINS
            if c not in H:
                H[c] = crsum([w for k in range(c - PEAK_HALF, c + PEAK_HALF + 1) for w in bins.get(k % N_BINS, ())])
    W, top, axes = crsum([q[2] for q in P]), max(H.values(), default=None), []
    for c in sorted(k for k, h in H.items() if h == top):
        near = _near(P, c, SHARE_HALF)
        if DOMINANT_SHARE_INV * crsum([q[2] for q in near]) < W:
            continue
        e = _axis(near)
        near = _near(P, pseudo_bin(*e)[1] % N_BINS, MEAN_HALF)
        e1 = _axis(near) if near else e
        if e1 not in axes:
            axes.append(e1)
    return axes


def candidate_frames(axis, chord):
    """the 8 frames (2 x 2 rows e1, e2; a reflection when det < 0) of the square symmetry about the layout axis (a folded
    unit vector: rows (ex, ey), (-ey, ex)), or about the chord frame (its det +1 reading) when axis is None: the base turned
    k x 90 deg (each row (a, b) -> (b, -a), exact), k = 0..3, each followed by its mirror (e1 negated)."""
    if axis is not None:
        m = [axis[0], axis[1], -axis[1], axis[0]]
    else:
        m = [float(x) for x in np.asarray(chord, float).ravel()]
        if (m[0] * m[3]) - (m[1] * m[2]) < 0.0:
            m = [-m[0], -m[1], m[2], m[3]]
    out = []
    for k in range(4):
        out += [np.array([[m[0], m[1]], [m[2], m[3]]]), np.array([[-m[0], -m[1]], [m[2], m[3]]])]
        m = [m[1], -m[0], m[3], -m[2]]
    return out


def in_frame(x, y, O, m):
    """a plan point (um) in the frame (O, M) (m: M row-major), in the stated order (FRAME-F1X 9):
    X = ((x - Ox) M0) + ((y - Oy) M1), Y = ((x - Ox) M2) + ((y - Oy) M3)."""
    dx, dy = x - O[0], y - O[1]
    return (dx * m[0]) + (dy * m[1]), (dx * m[2]) + (dy * m[3])


def description(A, B, lab, O, M, R):
    """the canonical description of the pieces in frame (O, M): sorted (label, a, b), each coordinate
    round((X / R) / DESC_Q_R) half to even (metal on the left: a piece is reversed under a reflection)."""
    m, O, R = [float(x) for x in np.asarray(M, float).ravel()], [float(x) for x in np.ravel(O)], float(R)
    rev = (m[0] * m[3]) - (m[1] * m[2]) < 0.0
    rows = []
    for a, b, lab_k in zip(np.asarray(A, float).tolist(), np.asarray(B, float).tolist(), np.asarray(lab).tolist()):
        qa, qb = (tuple(round((c / R) / DESC_Q_R) for c in in_frame(P[0], P[1], O, m)) for P in (a, b))
        rows.append((int(lab_k),) + (qb + qa if rev else qa + qb))
    return sorted(rows)



def choose_frame(A, B, lab, O, chord, R):
    """rule F1 (FRAME-F1X): the build frame M of a problem with pieces (A, B, lab), origin O and chord frame `chord` ->
    (M, info). Of several layout axes (equal peaks, 7 (a)) the one whose smallest description is smallest, then the one of
    smallest pseudo-angle; of the 8 candidates the smallest description, the first of equals (the ties counted)."""
    O, best, axes = np.asarray(O, float), None, layout_axes(A, B)
    for e in axes or [None]:
        frames = candidate_frames(e, chord)
        keys = [description(A, B, lab, O, M, R) for M in frames]
        j = min(range(len(frames)), key=lambda i: keys[i])
        rank = (keys[j], 0.0 if e is None else pseudo_bin(*e)[0])
        if best is None or rank < best[0]:
            best = (rank, e, frames, keys, j)
    _, e, frames, keys, j = best
    m = [float(x) for x in frames[j].ravel()]
    return frames[j], {"axis": "layout" if e is not None else "chord", "axis_e1": None if e is None else list(e),
                       "axes": len(axes), "mirror": bool((m[0] * m[3]) - (m[1] * m[2]) < 0.0), "e1": m[:2],
                       "ties": int(sum(k == keys[j] for k in keys)) - 1}


def clip_frame(M):
    """P10BC-R43 (the blind-route lane's clipped cut, BR-R5): the frame of a cut that leaves the device = the signed
    permutation of M's determinant nearest to M (largest Frobenius product; the first on a tie), so that each side of the
    device's axis-aligned plan box the cut is clipped at is a plane of the model's box."""
    c = [np.array(m, float) for m in ([[1, 0], [0, 1]], [[0, -1], [1, 0]], [[-1, 0], [0, -1]], [[0, 1], [-1, 0]])]
    if np.linalg.det(M) < 0:
        c = [m @ np.diag([1.0, -1.0]) for m in c]
    return max(c, key=lambda m: float(np.sum(m * np.asarray(M, float))))
