# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE LEG ESTIMATE'S CLASS FACTORS ON THE REBUILD'S OWN PATH (lane idv2-p10i session BO; devcut.buildlist LEG_LAW_UPPER and
TWO_NODE_FACTOR): the 15 STRUMPACK legs the rehearsal ran on the build image at the plan's classes (48 and 96 ranks, one
192-rank node, two nodes; the walls by the ledger: node-h x 3,600 / nodes; copied here as numbers) against the estimate on
the class each ran on (the plan's est_min x the run harness's class factor, test_leg_law.CLASS_FACTOR). The estimate is never
below the measured wall (the driver's limits come from it) and at most 1.6 times it but on four named legs. IN SAMPLE: these
legs and test_leg_law's 34 are the ones the factors were fitted on."""
import math
import os
import sys
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import buildlist  # noqa: E402
from devcut.tests.test_leg_law import CLASS_FACTOR, LEGS, planned  # noqa: E402

REHEARSAL = [  # (leg, solver, ranks a node, nodes, wall s, unknowns, sources, kind)
    ("rh1-e26821-thick-r", "STRUMPACK", 192, 2, 500.4, 24873006, 163, "plain"),
    ("rh1-e26821-thick-r2", "STRUMPACK", 192, 2, 692.5, 31907342, 163, "plain"),
    ("rh1-d13012-thick-r", "STRUMPACK", 96, 1, 562.7, 6581803, 162, "plain"),
    ("rh1-d13012-thick-r2", "STRUMPACK", 96, 1, 746.6, 7993171, 162, "plain"),
    ("rh1-d13012-thick-countcheck", "STRUMPACK", 192, 1, 508.3, 6581803, 322, "count"),
    ("rh1-b13170-thick-r", "STRUMPACK", 48, 1, 468.7, 4239271, 162, "plain"),
    ("rh1-b13170-thick-r2", "STRUMPACK", 48, 1, 643.0, 5206223, 162, "plain"),
    ("rh1-c5166-thick-r", "STRUMPACK", 96, 1, 366.5, 6348305, 162, "plain"),
    ("rh1-c5166-thick-r2", "STRUMPACK", 96, 1, 524.5, 8561237, 162, "plain"),
    ("rh1-c5166-thick-countcheck", "STRUMPACK", 192, 1, 331.2, 6348305, 322, "count"),
    ("rh1-a12693-thick-r", "STRUMPACK", 48, 1, 528.1, 6105848, 163, "plain"),
    ("rh1-a12693-thick-r2", "STRUMPACK", 96, 1, 579.6, 9012492, 163, "plain"),
    ("rh1-a12693-thick-gapcheck", "STRUMPACK", 96, 1, 403.6, 7052018, 163, "plain"),
    ("rh1-c3652-thick-r", "STRUMPACK", 96, 1, 459.4, 7229539, 162, "plain"),
    ("rh1-c3652-thick-r2", "STRUMPACK", 192, 1, 412.9, 9949877, 162, "plain"),
]
OUTSIDE_1_6 = {"rh1-c5166-thick-r": 1.662, "rh1-c5166-thick-countcheck": 1.667, "rh1-a12693-thick-r": 1.615,
               "rh1-a12693-thick-gapcheck": 1.660}


# THE TABLE THE REHEARSAL'S LEGS WERE PLANNED AND RUN BY (STRUMPACK's before decision 2595, whose limits hold only for the
# form built next): each leg is read on the class it ran on
TABLE_OF_THE_REHEARSAL = dict(buildlist.NODE_TABLE, bytes_per_unknown=[68000, 66000, 92000])


def on_class(leg):
    """(the node table's nodes, the estimate on the leg's class over its measured wall, the limit on the class in minutes)."""
    name, solver, ranks, nodes, wall, n, s, kind = leg
    with mock.patch.dict(buildlist.NODE_TABLES, {"STRUMPACK": TABLE_OF_THE_REHEARSAL}):
        planned_nodes, est, limit = planned(solver, n, s, kind)
    f = CLASS_FACTOR.get((solver, ranks), 1.0)
    return planned_nodes, est * f * 60.0 / wall, math.ceil(limit * f - 1e-9)


class RehearsalLegs(unittest.TestCase):
    def test_never_below_the_measured_and_within_1_6_but_on_four_named_legs(self):
        ratios = {}
        for leg in REHEARSAL:
            with self.subTest(leg=leg[0]):
                nodes, r, limit = on_class(leg)
                self.assertEqual(nodes, leg[3])                            # the node table plans what was measured
                self.assertGreaterEqual(r, 1.0)
                if leg[0] in OUTSIDE_1_6:
                    self.assertAlmostEqual(r, OUTSIDE_1_6[leg[0]], places=3)
                else:
                    self.assertLessEqual(r, 1.6)
                self.assertGreater(limit * 60.0, 2.0 * leg[4])             # the limit on the class: none cut
                ratios[leg[0]] = r
        self.assertEqual((round(min(ratios.values()), 3), round(max(ratios.values()), 3)), (1.002, 1.667))

    def test_the_binding_legs(self):
        # the one-node factor is held by the corner on 96 ranks (its wall 2.09 x the law against the harness's 1.45); the
        # two-node factor by the larger two-node leg: each the smallest multiple of 0.05 that keeps its leg at or above 1
        r = {leg[0]: on_class(leg)[1] for leg in REHEARSAL}
        self.assertLess(r["rh1-d13012-thick-r2"] * (1.40 / 1.45), 1.0)
        self.assertLess(r["rh1-e26821-thick-r2"] * (0.35 / 0.40), 1.0)
        self.assertEqual((buildlist.LEG_LAW_UPPER["STRUMPACK"], buildlist.TWO_NODE_FACTOR["STRUMPACK"]), (1.45, 0.40))

    def test_the_two_node_factor_is_for_two_nodes_only(self):
        """P10BC-R165 (3) m2: STRUMPACK's 0.40 is measured on two nodes only; three and four nodes keep the factor of
        before (1.35) until a leg is measured there; MUMPS 1.35 on two nodes or more as before."""
        self.assertEqual(buildlist.MORE_NODE_FACTOR, {"MUMPS": 1.35, "STRUMPACK": 1.35})
        one = buildlist.leg_minutes("STRUMPACK", 160, 30e6, 1)
        for nodes, f in ((2, 0.40), (3, 1.35), (4, 1.35)):
            self.assertAlmostEqual(buildlist.leg_minutes("STRUMPACK", 160, 30e6, nodes), one * f, places=9)
        self.assertAlmostEqual(buildlist.leg_minutes("MUMPS", 160, 30e6, 3), buildlist.leg_minutes("MUMPS", 160, 30e6, 2))

    def test_mumps_is_unchanged_and_every_measured_leg_counted(self):
        self.assertEqual((buildlist.LEG_LAW_UPPER["MUMPS"], buildlist.TWO_NODE_FACTOR["MUMPS"]), (1.10, 1.35))
        self.assertEqual((len(LEGS), len(REHEARSAL)), (34, 15))


if __name__ == "__main__":
    unittest.main()
