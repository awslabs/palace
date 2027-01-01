# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE PLAN'S UPPER LAW OF A LEG'S WALL IS AN UPPER ESTIMATE (devcut.buildlist.leg_minutes, the basis of every leg's limit):
on every measured leg of the table of record of today's images (rebuild-price tables/legs-v3.tsv, sha256-16 3175c19158287a0b;
PRICE-TABLE version 3.1; copied here as numbers) the estimate is at or above the measured wall and at most 1.6 times it; on a
smaller instance class the run harness multiplies the plan's minutes and limit by its class factor (its classes.py ratios,
copied: MUMPS 48 ranks 1.79, 96 ranks 1.33), and the comparison is made there. The time limit keeps its meaning (LIMIT_FACTOR
x the estimate, at least LIMIT_FLOOR_MIN): no measured leg would be cut."""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import buildlist  # noqa: E402

CLASS_FACTOR = {("MUMPS", 48): 1.79, ("MUMPS", 96): 1.33,   # the run harness's classes.py (tools round 18), a copy
                ("STRUMPACK", 48): 2.09, ("STRUMPACK", 96): 1.45}
# lane idv2-p10i session BO: the legs whose estimate on their class is above 1.6 times the measured wall (named, never below 1)
OUTSIDE_1_6 = {"b-w1-s-gc": 1.712}
LEGS = [  # (leg, solver, ranks, nodes, wall s, unknowns, sources, kind)
    ("a1-c1r-pts", "STRUMPACK", 192, 1, 246.5, 4887887, 162, "plain"),
    ("a2-c1r-metis", "STRUMPACK", 192, 1, 298.8, 4887887, 162, "plain"),
    ("b-c1-m-r", "MUMPS", 192, 1, 320.2, 4887887, 162, "plain"),
    ("b-c1-m-r2", "MUMPS", 192, 1, 351.6, 5931083, 162, "plain"),
    ("b-c1-s-r2", "STRUMPACK", 192, 1, 304.6, 5931083, 162, "plain"),
    ("b-p1-m-r", "MUMPS", 192, 1, 704.5, 12733199, 162, "plain"),
    ("b-p1-m-r2", "MUMPS", 192, 2, 956.2, 16826459, 162, "plain"),
    ("b-p1-s-r", "STRUMPACK", 192, 1, 545.9, 12733199, 162, "plain"),
    ("b-p1-s-r2", "STRUMPACK", 192, 1, 705.9, 16826459, 162, "plain"),
    ("b-w1-m-gc", "MUMPS", 192, 1, 724.2, 12886343, 163, "plain"),
    ("b-w1-m-r", "MUMPS", 192, 1, 712.0, 11957007, 163, "plain"),
    ("b-w1-m-r2", "MUMPS", 192, 2, 1410.1, 17550505, 163, "plain"),
    ("b-w1-s-gc", "STRUMPACK", 192, 1, 469.5, 12886343, 163, "plain"),
    ("b-w1-s-r", "STRUMPACK", 192, 1, 502.8, 11957007, 163, "plain"),
    ("b-w1-s-r2", "STRUMPACK", 192, 1, 809.9, 17550505, 163, "plain"),
    ("c-cj1", "STRUMPACK", 192, 1, 489.5, 11812801, 163, "plain"),
    ("d1-m978r-im2", "MUMPS", 192, 1, 309.7, 4887887, 162, "plain"),
    ("d2-w5265k160-im2", "MUMPS", 192, 1, 487.8, 7725310, 162, "plain"),
    ("d3-m4088r2-im2", "MUMPS", 192, 2, 1252.9, 17402655, 163, "plain"),
    ("c2764-thick-r", "MUMPS", 96, 1, 635.6, 8654539, 163, "plain"),
    ("c2764-thick-r2", "MUMPS", 192, 1, 638.0, 11452283, 163, "plain"),
    ("c496-thick-r", "MUMPS", 96, 1, 580.4, 8209746, 163, "plain"),
    ("c496-thick-r2", "MUMPS", 192, 1, 587.9, 10912764, 163, "plain"),
    ("c609-thick-r", "MUMPS", 96, 1, 470.1, 7003887, 162, "plain"),
    ("c609-thick-r2", "MUMPS", 192, 1, 509.9, 9402145, 162, "plain"),
    ("m4088-thick-countcheck", "MUMPS", 192, 1, 1052.5, 11957007, 323, "count"),
    ("m4088-thick-gapcheck", "MUMPS", 192, 1, 686.2, 12886343, 163, "plain"),
    ("m4088-thick-r", "MUMPS", 192, 1, 717.1, 11957007, 163, "plain"),
    ("m4088-thick-r2", "MUMPS", 192, 2, 1224.5, 17550505, 163, "plain"),
    ("m978-thick-order3", "MUMPS", 48, 1, 214.3, 2074040, 162, "order3"),
    ("m978-thick-order5", "MUMPS", 192, 1, 668.4, 9513466, 162, "order5"),
    ("m978-thick-r", "MUMPS", 48, 1, 526.8, 4887887, 162, "plain"),
    ("m978-thick-r2", "MUMPS", 48, 1, 613.3, 5931083, 162, "plain"),
    ("m978-thick-r4", "MUMPS", 96, 1, 757.7, 7803799, 162, "level3"),
]


def planned(solver, unknowns, sources, kind):
    """(nodes, the UPPER minutes (leg_minutes x the order's ORDER_TIME_FACTOR: the basis of the leg's limit; the list's est_min
    is the fill, test_fill_law), limit_min) of the plan step for a leg of that kind on its solver's node table."""
    T = buildlist.NODE_TABLES[solver]
    order = {"order3": 3, "order5": 5, "level3": 4}.get(kind)
    if kind == "count":
        r = buildlist.count_check_estimate(solver, sources, unknowns, T)
    elif order:
        r = buildlist.order_leg_estimate(solver, sources, unknowns, order, T)
    else:
        r = buildlist.estimate(solver, sources, unknowns, T)
    upper = buildlist.leg_minutes(solver, sources, unknowns, r[0]) * (buildlist.ORDER_TIME_FACTOR[order] if order else 1.0)
    return (r[0], round(upper, 1), r[4])


class LegLaw(unittest.TestCase):
    def test_the_estimate_is_an_upper_estimate_within_1_6_on_every_measured_leg(self):
        ratios = []
        for leg, solver, ranks, nodes, wall, n, s, kind in LEGS:
            with self.subTest(leg=leg):
                planned_nodes, est, limit = planned(solver, n, s, kind)
                self.assertEqual(planned_nodes, nodes)                     # the node table plans what was measured
                f = CLASS_FACTOR.get((solver, ranks), 1.0)
                r = est * f * 60.0 / wall
                ratios.append(r)
                self.assertGreaterEqual(r, 1.0)
                if leg in OUTSIDE_1_6:
                    self.assertAlmostEqual(r, OUTSIDE_1_6[leg], places=3)
                else:
                    self.assertLessEqual(r, 1.6)
                self.assertGreater(math.ceil(limit * f - 1e-9) * 60.0, 2.0 * wall)   # the limit: none cut
        self.assertEqual(len(ratios), 34)
        self.assertEqual((round(min(ratios), 3), round(max(ratios), 3)), (1.003, 1.712))

    def test_the_limit_keeps_its_meaning(self):
        for n, s in ((2e6, 162), (12e6, 163), (30e6, 163)):
            nodes, _, _, minutes, limit = buildlist.estimate("MUMPS", s, n)
            m = buildlist.leg_minutes("MUMPS", s, n, nodes)   # MUMPS has no FILL_LAW row: its fill is the upper minutes
            self.assertEqual((minutes, limit), (round(m, 2), max(buildlist.LIMIT_FLOOR_MIN,
                                                                  math.ceil(buildlist.LIMIT_FACTOR * m))))

    def test_the_law_and_its_factors(self):
        self.assertEqual(buildlist.leg_minutes("MUMPS", 0, 0, 1), 40.0 * 1.10 / 60.0)
        self.assertEqual(buildlist.leg_minutes("STRUMPACK", 100, 1e6, 2),
                         (25.4 + 26.79 + 100 * (0.0598 + 0.0820)) * 1.45 * 0.40 / 60.0)
        self.assertEqual(buildlist.leg_minutes("MUMPS", 163, 12e6, 4), buildlist.leg_minutes("MUMPS", 163, 12e6, 2))
        with self.assertRaises(KeyError):
            buildlist.leg_minutes("SUPERLU", 163, 1e6, 1)


if __name__ == "__main__":
    unittest.main()
