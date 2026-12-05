# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE SHARED FRAME FIXTURE, the builder's side (P6 design note 7.6 (f); rulings P6-R28 (3),
P6-R76 Q5, P6-R78: rule F1 made exact, the lane's FRAME-F1X.md): rule F1 (frame.py) and the
K record's box (cut.py's numbers, localdev's snap, frame.in_frame's stated order) re-made on
the synthetic cases of test/data/identificationv2/frame/cases.json equal the stored values
BIT FOR BIT; the product's FrameF1, KRecordOf and CrSum read the same file
(test/unit/test-identificationv2keys.cpp). frame.crsum is math.fsum's correctly rounded sum;
the eight plane images of every case give one box. A change of either side's rule fails its
own suite before the two drift.
"""

import importlib.util
import json
import math
import os
import random
import unittest

import numpy as np

from devcut import frame

ROOT = os.path.normpath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), *[os.pardir] * 4)
)
MAKER = os.path.join(ROOT, "test", "identificationv2", "frame", "make_frame.py")
DATA = os.path.join(ROOT, "test", "data", "identificationv2", "frame", "cases.json")


def _maker():
    spec = importlib.util.spec_from_file_location("make_frame", MAKER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _image(k, s, P):
    """the plane image (quarter turn)^k o (mirror x -> -x)^s of the points P (exact)."""
    P = np.array(P, float).reshape(-1, 2)
    P = np.c_[-P[:, 0], P[:, 1]] if s else P
    for _ in range(k):
        P = np.c_[-P[:, 1], P[:, 0]]
    return P


def _back(k, s, P):
    P = np.array(P, float).reshape(-1, 2)
    for _ in range(k):
        P = np.c_[P[:, 1], -P[:, 0]]
    return np.c_[-P[:, 0], P[:, 1]] if s else P


class TestFrameFixture(unittest.TestCase):
    def test_stored_cases_remade(self):
        with open(DATA) as f:
            stored = f.read()
        self.assertEqual(_maker().text(), stored)

    def test_cases_cover_the_rule(self):
        with open(DATA) as f:
            cases = json.load(f)["cases"]
        got = {c["name"]: c["expected"] for c in cases}
        self.assertEqual(len(got), 19)
        self.assertEqual(got["W3-axes-tie-by-p"]["axes"], 2)
        self.assertEqual(got["H3-snap-division-apart"]["ties"], 7)
        self.assertEqual([got["D1-domain-frame"], got["D2-domain-box"]],
                         [dict(refused="FRAME-DOMAIN", at=a) for a in ("frame", "box")])
        self.assertEqual(got["F3-chord"]["axis"], "chord")
        self.assertEqual(got["F4-equal-bins"]["axis"], "layout")
        self.assertGreater(got["F5-symmetric"]["ties"], 0)
        self.assertNotEqual(got["F1-manhattan"]["M"], got["F2-turned-30"]["M"])
        self.assertEqual(got["X2-five-families-share-a-fifth"]["axes"], 5)
        self.assertEqual(got["X3-exact-tie-0-and-3-4"]["axes"], 2)

    def test_crsum_is_the_correctly_rounded_sum(self):
        rng = random.Random(7)
        for _ in range(3000):
            xs = [rng.choice((1, -1)) * rng.random() * 10.0 ** rng.randint(-30, 30)
                  for _ in range(rng.randint(0, 30))]
            xs += [-x for x in xs[: len(xs) // 3]]
            rng.shuffle(xs)
            self.assertEqual(frame.crsum(xs), math.fsum(xs))

    def test_the_box_function_is_the_stored_box(self):
        """M2 of the frame review: frame.k_box (the plan tool's box function too) gives the stored
        box bit for bit; the C++ KRecordOf reads the same stored box (test-identificationv2keys)."""
        with open(DATA) as f:
            cases = json.load(f)["cases"]
        for c in cases:
            e = c["expected"]
            if "refused" in e:
                continue
            box = frame.k_box(c["S"], c["O"], e["M"], c["R_um"])
            self.assertEqual([x.hex() for x in box], [x.hex() for x in e["box"]], c["name"])

    def test_eight_images_one_box(self):
        mk = _maker()
        for c in mk.cases():
            if "refused" in c["expected"]:
                continue
            ref = None
            for s in (0, 1):
                for k in range(4):
                    ab = np.asarray(c["ab"], float)
                    A, B = _image(k, s, ab[:, :2]), _image(k, s, ab[:, 2:])
                    S = [_image(k, s, q)[::-1] if s else _image(k, s, q) for q in c["S"]]
                    g = dict(c, ab=(np.c_[B, A] if s else np.c_[A, B]).tolist(),
                             O=_image(k, s, c["O"])[0].tolist(), S=[q.tolist() for q in S],
                             chord=_image(k, s, np.reshape(c["chord"], (2, 2))).ravel().tolist())
                    corners = np.reshape(mk.expected(g)["corners"], (4, 2))
                    back = sorted(map(tuple, _back(k, s, corners).tolist()))
                    box = [(a.hex(), b.hex()) for a, b in back]
                    ref = box if ref is None else ref
                    self.assertEqual(box, ref, (c["name"], k, s))


if __name__ == "__main__":
    unittest.main()
