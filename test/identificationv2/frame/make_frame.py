# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE SHARED FRAME FIXTURE (P6 design note 7.6 (f); rulings P6-R28 (3), ME-R41 (3), P6-R76
Q5, P6-R78): synthetic model problems (the note's F1-F5; lane P6a's A1 many pieces, A2 a bin
edge, X1-X3 the flip cases of P6-R77, H1-H2 the snaps' half-points, E1 a direction exactly on
a bin edge) and, for each, rule F1's
frame as FRAME-F1X makes it exact (devcut/frame.py choose_frame, candidate_frames, in_frame)
and the K record's box in FRAME-F1X 10's stated arithmetic (devcut/cut.py model_cut_um,
WALL_MOVES_UM; devcut/localdev.py snap: the ends of the snapped claim segments longer than
1e-9 um, grown by g + w, unclipped); and the CR-SUM cases (terms, math.fsum). Written to
test/data/identificationv2/frame/cases.json; read BIT FOR BIT by the C++ unit cases
(test-identificationv2keys.cpp) and by devcut's Python test
(devcut/tests/test_frame_fixture.py). F6 and F7 of the note (K on the box, the guard's tie)
left with the K sentence (ME-R41 (3)).

    python test/identificationv2/frame/make_frame.py [--check]
"""

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, *[os.pardir] * 3))
sys.path.insert(0, os.path.join(ROOT, "examples", "surface_response_library"))
OUT = os.path.join(ROOT, "test", "data", "identificationv2", "frame", "cases.json")

import numpy as np  # noqa: E402

from devcut import cut, frame, localdev  # noqa: E402

R_UM = 1.9


def turned(points, deg, about=(0.0, 0.0)):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return [
        [about[0] + c * (x - about[0]) - s * (y - about[1]),
         about[1] + s * (x - about[0]) + c * (y - about[1])]
        for x, y in points
    ]


def polyline_pieces(nodes, label):
    return [nodes[i] + nodes[i + 1] for i in range(len(nodes) - 1)], [label] * (len(nodes) - 1)


def case_corner(name, deg):
    """F1 / F2: a convex 90-deg corner of one metal with a second conductor's edge near it
    (OTHER), its served stretch S (SERVED) and its chord frame; turned by deg."""
    S = turned([[-6.0, 0.0], [0.0, 0.0], [0.0, 7.0]], deg)
    other = turned([[-8.0, -2.5], [3.0, -2.5], [3.0, 9.0]], deg)
    own = turned([[-6.0, 0.0], [-9.0, 0.0]], deg)
    ab, lab = polyline_pieces(S, 0)
    for nodes, l in ((own, 1), (other, 3)):
        a, b = polyline_pieces(nodes, l)
        ab += a
        lab += b
    e1 = np.subtract(S[-1], S[0])
    e1 = e1 / np.linalg.norm(e1)
    chord = [e1[0], e1[1], -e1[1], e1[0]]
    O = [(S[0][0] + S[-1][0]) / 2.0, (S[0][1] + S[-1][1]) / 2.0]
    return dict(name=name, ab=ab, lab=lab, O=O, chord=chord, S=[S])


def case_chord():
    """F3: no direction holds 0.2 of the length (a 36-gon of equal sides): the chord frame."""
    ring = [[5.0 * math.cos(math.radians(10 * k + 3)), 5.0 * math.sin(math.radians(10 * k + 3))]
            for k in range(37)]
    ab, lab = polyline_pieces(ring, 1)
    S = ring[:6]
    a, b = polyline_pieces(S, 0)
    e1 = np.subtract(S[-1], S[0])
    e1 = e1 / np.linalg.norm(e1)
    return dict(name="F3-chord", ab=a + ab, lab=b + lab, O=[0.0, 0.0],
                chord=[e1[0], e1[1], -e1[1], e1[0]], S=[S])


def case_equal_bins():
    """F4: two directions of exactly equal length (3, 4) and (4, 3) (36.87 and 53.13 deg
    modulo 90): the bin of the smaller angle."""
    ab = [[0.0, 0.0, 3.0, 4.0], [1.0, -1.0, 5.0, 2.0]]
    S = [[0.0, 0.0], [3.0, 4.0]]
    return dict(name="F4-equal-bins", ab=ab, lab=[0, 1], O=[1.5, 2.0],
                chord=[0.6, 0.8, -0.8, 0.6], S=[S])


def case_symmetric():
    """F5: a description equal under mirrors and turns (a square ring about O): ties."""
    sq = [[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0], [-2.0, -2.0]]
    ab, lab = polyline_pieces(sq, 1)
    return dict(name="F5-symmetric", ab=ab, lab=lab, O=[0.0, 0.0],
                chord=[1.0, 0.0, 0.0, 1.0], S=[[[-2.0, -2.0], [2.0, -2.0]]])


def expected(case):
    """rule F1 (FRAME-F1X) and the K record's box by the builder's code and FRAME-F1X 10's stated
    arithmetic (frame.in_frame, localdev.snap); the corners in S0's stated order (x0, y0), (x0, y1),
    (x1, y0), (x1, y1), corner = O + x e1 + y e2."""
    ab = np.asarray(case["ab"], float)
    A, B, lab = ab[:, :2], ab[:, 2:], np.asarray(case["lab"])
    O, chord = [float(x) for x in case["O"]], np.asarray(case["chord"], float).reshape(2, 2)
    R = float(case["R_um"])
    M, info = frame.choose_frame(A, B, lab, O, chord, R)
    axis = None if info["axis_e1"] is None else tuple(info["axis_e1"])
    frames = frame.candidate_frames(axis, chord)
    j = next(i for i, F in enumerate(frames) if F.tobytes() == M.tobytes())
    Mf = [float(x) for x in M.ravel()]
    ends = []
    for s in case["S"]:
        P = [[float(v) for v in localdev.snap(np.array(frame.in_frame(x, y, O, Mf)))] for x, y in s]
        for a, b in zip(P[:-1], P[1:]):
            if math.sqrt((b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1])) > 1e-9:
                ends += [a, b]
    g, w = cut.model_cut_um(R), cut.WALL_MOVES_UM
    xs, ys = [e[0] for e in ends], [e[1] for e in ends]
    box = [(min(xs) - g) - w, (max(xs) + g) + w, (min(ys) - g) - w, (max(ys) + g) + w]
    corners = []
    for x in box[:2]:
        for y in box[2:]:
            corners += [O[0] + ((x * Mf[0]) + (y * Mf[2])), O[1] + ((x * Mf[1]) + (y * Mf[3]))]
    return dict(candidate=j, ties=int(info["ties"]), axis=info["axis"], axis_e1=info["axis_e1"],
                axes=int(info["axes"]), M=Mf, box=box, w=float(w), corners=corners)


def case_many():
    """A1 (lane P6a's, a planted mutation's guard): 40 pieces of unequal lengths at 0.0001 to
    0.004 deg: the axis is the normalised sum of 40 vectors, so its last bits are CR-SUM's (a
    running or a pairwise sum differs above 8 terms), read by the bit-for-bit compare of M."""
    ab = []
    for k in range(40):
        a = math.radians(0.0001 * (1 + (7 * k) % 40))
        L = 0.3 + 0.37 * ((11 * k) % 13) + 1e-3 * k
        x, y = 0.5 * k, 0.25 * (k % 5)
        ab.append([x, y, x + L * math.cos(a), y + L * math.sin(a)])
    S = [ab[0][:2], ab[0][2:]]
    return dict(name="A1-pairwise-sums", ab=ab, lab=[0] + [1] * 39, O=[10.0, 0.5],
                chord=[1.0, 0.0, 0.0, 1.0], S=[S])


def case_bin_edge():
    """A2 (lane P6a's, a planted mutation's guard): two unit pieces on either side of the bin
    edge at 20 deg of the old rule outweigh one piece of 1.5 at 45 deg only when the peak sums
    neighbouring bins (FRAME-F1X 3): the axis is 20 deg, not 45."""
    ab = []
    for k, deg in enumerate((19.9995, 20.0005, 45.003)):
        L, a = (1.0, 1.0, 1.5)[k], math.radians(deg)
        ab.append([0.0, 3.0 * k, L * math.cos(a), 3.0 * k + L * math.sin(a)])
    return dict(name="A2-bin-edge", ab=ab, lab=[0, 1, 3], O=[0.0, 3.0],
                chord=[1.0, 0.0, 0.0, 1.0], S=[[ab[0][:2], ab[0][2:]]])


def case_families(name, vectors, labels):
    """one piece a direction family (vectors: their (dx, dy)), side by side; the first SERVED."""
    ab = [[2.0 * k, 0.5 * k, 2.0 * k + dx, 0.5 * k + dy] for k, (dx, dy) in enumerate(vectors)]
    return dict(name=name, ab=ab, lab=labels, O=[1.0, 0.25], chord=[1.0, 0.0, 0.0, 1.0],
                S=[[ab[0][:2], ab[0][2:]]])


def half_point(x0, f):
    """the double nearest x0 (by ulps) at which f is exactly a half-integer."""
    lo = hi = x0
    for _ in range(1 << 16):
        for x in (lo, hi):
            v = f(x)
            if v - math.floor(v) == 0.5:
                return x
        lo, hi = math.nextafter(lo, -math.inf), math.nextafter(hi, math.inf)
    raise SystemExit("no half-point near %r" % x0)


def case_half_points():
    """H1, H2 (FRAME-F1X 7 (c), (e)): a Manhattan layout (R = 2 um, O = 0) with a piece's end on a
    half-point of the description's 1e-3-R snap and a claim node on a half-point of the box's
    1e-6-um snap: half to even in both twins (a rounding away from zero differs there)."""
    xd = half_point(0.003, lambda x: (x / 2.0) / 1e-3)
    xb = half_point(2.5e-6, lambda x: x / 1e-6)
    ab = [[0.0, 0.0, 10.0, 0.0], [0.0, 1.0, xd, 1.0], [0.0, 2.0, 0.0, 2.0 + xd]]
    S = [[[xb, -1.0], [4.0, -1.0], [4.0, 3.0 + xb]]]
    return [dict(name="H1-description-half-point", ab=ab, lab=[0, 1, 3], O=[0.0, 0.0],
                 chord=[1.0, 0.0, 0.0, 1.0], S=[[ab[0][:2], ab[0][2:]]], R_um=2.0),
            dict(name="H2-box-half-point", ab=ab, lab=[0, 1, 3], O=[0.0, 0.0],
                 chord=[1.0, 0.0, 0.0, 1.0], S=S, R_um=2.0)]


def case_edge():
    """E1 (FRAME-F1X 2, 7 (f)): a piece whose pseudo-angle is EXACTLY the bin edge 15 / 2^14 (dy /
    (dx + dy) with dx + dy = 1 / 4), beside a Manhattan family: closed above, it lies in bin 8,
    inside the first window and outside the second (bins 0 +- 7). Its mirror image lies on the
    mirrored edge, closed above too, inside the second window: the named exception of the 8
    images (mirror_exception: the tests read its 4 turns only)."""
    ab = [[0.0, 0.0, 10.0, 0.0], [0.0, 1.0, 16369.0 / 65536.0, 1.0 + 15.0 / 65536.0]]
    return dict(name="E1-direction-on-a-bin-edge", ab=ab, lab=[0, 1], O=[5.0, 0.5],
                chord=[1.0, 0.0, 0.0, 1.0], S=[[ab[0][:2], ab[0][2:]]], mirror_exception=True)


def flip_cases():
    """X1-X3 (rulings P6-R77, P6-R78): the cases whose frame turned with a library's last bit under
    the old rule. X1 two families of equal drawn length at 0 and 30 deg; X2 five families of
    length exactly 25 (each exactly a fifth of the length: every peak ties and holds the share);
    X3 two families of length exactly 5 at 0 deg and at slope 3/4 (equal peaks: 7 (a))."""
    c30, s30 = math.cos(math.radians(30.0)), math.sin(math.radians(30.0))
    return [case_families("X1-equal-families-0-30", [(4.0, 0.0), (4.0 * c30, 4.0 * s30)], [0, 1]),
            case_families("X2-five-families-share-a-fifth",
                          [(25.0, 0.0), (24.0, 7.0), (20.0, 15.0), (15.0, 20.0), (7.0, 24.0)],
                          [0, 1, 1, 3, 3]),
            case_families("X3-exact-tie-0-and-3-4", [(5.0, 0.0), (4.0, 3.0)], [0, 3])]


# THE CR-SUM CASES (FRAME-F1X 0): terms and math.fsum's correctly rounded sum, read by both twins.
SUMS = [[1.0, 1e100, 1.0, -1e100], [0.1] * 10, [1e16, 1.0, 1e-16], [2.0 ** 53, 1.0, -(2.0 ** -60)],
        [2.0 ** 53, 1.0, 2.0 ** -60], [1.0, 2.0 ** -53, 2.0 ** -106], [-0.5, 0.25, 1e-300, -1e-300],
        [3.0, -3.0], [], [25.0, 25.0, 25.0, 25.0, 25.0], [1.0 / 3.0, 2.0 / 3.0, -1.0, 1e-17]]


def cases():
    out = [case_corner("F1-manhattan", 0.0), case_corner("F2-turned-30", 30.0),
           case_chord(), case_equal_bins(), case_symmetric(), case_many(), case_bin_edge()]
    out += flip_cases() + case_half_points() + [case_edge()]
    for c in out:
        c.setdefault("R_um", R_UM)
        c["ab"] = [[float(x) for x in p] for p in c["ab"]]
        c["chord"] = [float(x) for x in c["chord"]]
        c["O"] = [float(x) for x in c["O"]]
        c["S"] = [[[float(x) for x in n] for n in s] for s in c["S"]]
        c["expected"] = expected(c)
    return out


def text():
    sums = [dict(terms=t, crsum=math.fsum(t)) for t in SUMS]
    assert all(frame.crsum(s["terms"]) == s["crsum"] for s in sums)
    doc = {"schema": "p6a-frame-fixture-2", "cases": cases(), "sums": sums}
    return json.dumps(doc, indent=1) + "\n"


def main():
    t = text()
    if "--check" in sys.argv[1:]:
        with open(OUT) as f:
            same = f.read() == t
        print("frame fixture", "equal" if same else "DIFFERS")
        return 0 if same else 1
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        f.write(t)
    print("wrote", OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
