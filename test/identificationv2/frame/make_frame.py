# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE SHARED FRAME FIXTURE (P6 design note 7.6 (f); rulings P6-R28 (3), ME-R41 (3), P6-R76
Q5): seven synthetic model problems (the note's F1-F5; A1, A2 lane P6a's: numpy's pairwise
sums, a bin edge) and, for each, rule F1's frame and the builder's
box by the library builder's own code (devcut/frame.py choose_frame and candidate_frames;
devcut/cut.py model_cut_um, WALL_MOVES_UM; devcut/localdev.py snap), the box formed as the
3D plan's lists of record formed it (the ends of the snapped claim segments longer than
1e-9 um, grown by g + w, unclipped). Written to test/data/identificationv2/frame/cases.json;
read by the C++ unit case (test-identificationv2keys.cpp) and by devcut's Python test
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
    """rule F1 and the box by the builder's code; the corners in S0's stated order
    (x0, y0), (x0, y1), (x1, y0), (x1, y1), corner = O + x e1 + y e2."""
    ab = np.asarray(case["ab"], float)
    A, B, lab = ab[:, :2], ab[:, 2:], np.asarray(case["lab"])
    O, chord = np.asarray(case["O"], float), np.asarray(case["chord"], float).reshape(2, 2)
    M, info = frame.choose_frame(A, B, lab, O, chord, R_UM)
    phi = frame.layout_axis(A, B)
    frames = frame.candidate_frames(phi, chord)
    j = next(i for i, F in enumerate(frames) if np.array_equal(F, M))
    S = [localdev.snap((np.asarray(s, float) - O) @ M.T) for s in case["S"]]
    ends = np.array([q for s in S for a, b in zip(s[:-1], s[1:])
                     if np.linalg.norm(b - a) > 1e-9 for q in (a, b)])
    g, w = cut.model_cut_um(R_UM), cut.WALL_MOVES_UM
    box = [float(ends[:, 0].min() - g - w), float(ends[:, 0].max() + g + w),
           float(ends[:, 1].min() - g - w), float(ends[:, 1].max() + g + w)]
    Mf = [float(x) for x in M.ravel()]
    corners = []
    for x in box[:2]:
        for y in box[2:]:
            corners += [O[0] + (x * Mf[0] + y * Mf[2]), O[1] + (x * Mf[1] + y * Mf[3])]
    return dict(candidate=j, ties=int(info["ties"]), axis=info["axis"],
                phi=None if phi is None else float(phi), M=Mf, box=box, w=float(w),
                corners=[float(c) for c in corners])


def case_many():
    """A1 (lane P6a's, a planted mutation's guard): 40 pieces of unequal lengths at 0.0001 to
    0.004 deg: the axis is the weighted mean itself (c = 0), so its last bits are those of
    numpy's pairwise sums (above 8 terms not a running sum's), read by phi's exact compare."""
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
    edge at 20 deg outweigh one piece of 1.5 at 45 deg only when a bin counts with its
    neighbour (h + roll(h, 1)): the axis is 20 deg, not 45."""
    ab = []
    for k, deg in enumerate((19.9995, 20.0005, 45.003)):
        L, a = (1.0, 1.0, 1.5)[k], math.radians(deg)
        ab.append([0.0, 3.0 * k, L * math.cos(a), 3.0 * k + L * math.sin(a)])
    return dict(name="A2-bin-edge", ab=ab, lab=[0, 1, 3], O=[0.0, 3.0],
                chord=[1.0, 0.0, 0.0, 1.0], S=[[ab[0][:2], ab[0][2:]]])


def cases():
    out = [case_corner("F1-manhattan", 0.0), case_corner("F2-turned-30", 30.0),
           case_chord(), case_equal_bins(), case_symmetric(), case_many(), case_bin_edge()]
    for c in out:
        c["R_um"] = R_UM
        c["ab"] = [[float(x) for x in p] for p in c["ab"]]
        c["chord"] = [float(x) for x in c["chord"]]
        c["O"] = [float(x) for x in c["O"]]
        c["S"] = [[[float(x) for x in n] for n in s] for s in c["S"]]
        c["expected"] = expected(c)
    return out


def text():
    return json.dumps({"schema": "p6a-frame-fixture-1", "cases": cases()}, indent=1) + "\n"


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
