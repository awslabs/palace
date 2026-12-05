# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""keys/key13b_arrays.py: the reference's readings as the pair set's dicts (ruling P6-R41)
with the one value it re-makes (ruling P6-R89 (b)): a non-zero reading coordinate below the
input domain (|x| < 2^-100 R, pairs.DOMAIN) is +0.0, as the product's transform writes it
(identificationv2keys.cpp ProblemOf); every other value, a signed zero among them, as
stored. The case of the a1 review: a square pad turned by 90 deg whose nodes come from cos
and sin reads a coordinate of 4.9e-33 R. No reference is needed (a reading is a mapping).
"""

import math
import unittest

from keys import key13b_arrays as KA
from keys import pairs as PR

LO = 2.0**-100


def reading(a, b, s):
    """a reading as the reference stores it (the fields reading_arrays reads)."""
    return dict(
        O=[1.0, 2.0],
        M=[[0.0, -1.0], [1.0, 0.0]],
        a=a,
        b=b,
        s=s,
        occ=[[0, 1]],
        dn=[[0.5, 0.25]],
        oc=[[3, -1]],
    )


def signs(points):
    """the sign bits of every coordinate (-1.0 for a negative zero)."""
    return [math.copysign(1.0, v) for pt in points for v in pt]


class TestTheFlush(unittest.TestCase):
    def test_the_turned_pad_reads_the_clean_pads_reading(self):
        t = 4.9e-33
        turned = reading(
            [(t, 1.0), (-1.0, t)], [(1.0, -t), (2.5, 3.0)], [[(0.0, 1.0), (-t, -1.0)]]
        )
        clean = reading(
            [(0.0, 1.0), (-1.0, 0.0)], [(1.0, 0.0), (2.5, 3.0)], [[(0.0, 1.0), (0.0, -1.0)]]
        )
        got, want = KA.reading_arrays(turned), KA.reading_arrays(clean)
        self.assertEqual(got, want)
        for k in ("a", "b"):
            self.assertEqual(signs(got[k]), signs(want[k]))
        self.assertEqual(signs(got["s"][0]), signs(want["s"][0]))
        self.assertTrue(all(PR.in_domain(v) for pt in got["a"] + got["b"] for v in pt))

    def test_the_bound_and_the_values_kept(self):
        below = math.nextafter(LO, 0.0)
        r = KA.reading_arrays(
            reading(
                [(LO, -LO), (below, -below)],
                [(-0.0, 1.26e-27), (0.0, 2.0**100)],
                [[(2.0**-99, -0.0)]],
            )
        )
        self.assertEqual(r["a"], [(LO, -LO), (0.0, 0.0)])
        self.assertEqual(signs(r["a"]), [1.0, -1.0, 1.0, 1.0])  # -below -> +0.0
        self.assertEqual(r["b"], [(-0.0, 1.26e-27), (0.0, 2.0**100)])
        self.assertEqual(signs(r["b"]), [-1.0, 1.0, 1.0, 1.0])  # a signed zero as stored
        self.assertEqual(r["s"], [[(2.0**-99, -0.0)]])
        self.assertEqual(signs(r["s"][0]), [1.0, -1.0])

    def test_the_rest_of_a_reading_as_stored(self):
        r = KA.reading_arrays(reading([(1e-40, 0.5)], [(0.25, 1e-40)], [[(1e-40, 1e-40)]]))
        self.assertEqual((r["O"], r["M"]), ([1.0, 2.0], [0.0, -1.0, 1.0, 0.0]))
        self.assertEqual((r["occ"], r["dn"], r["oc"]), ([0, 1], [0.5, 0.25], [3, -1]))
        self.assertEqual((r["a"], r["b"], r["s"]), ([(0.0, 0.5)], [(0.25, 0.0)], [[(0.0, 0.0)]]))


if __name__ == "__main__":
    unittest.main()
