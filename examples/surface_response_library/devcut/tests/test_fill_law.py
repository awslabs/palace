# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FILL ESTIMATE (devcut.buildlist.FILL_LAW, fill_minutes; devcut.leglaw.fit): the list's est_min is the legs' median,
the minutes by which the run harness fills a job; the limit (limit_min) stays the upper law's. Ten legs of the ended library
build (numbers copied from its own list rows: unknowns, sources, nodes, est_min and limit_min as planned then): the nodes and
the limit are today's, est_min is the fill. The fit re-makes a known law from legs made by it."""
import math
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import buildlist, leglaw  # noqa: E402
from devcut.tests.test_leg_law import CLASS_FACTOR, LEGS  # noqa: E402

BUILT = [  # (leg kind, unknowns, sources, nodes, est_min as planned, limit_min as planned)
    ("r", 3654756, 162, 1, 4.4, 30), ("r2", 7517469, 162, 1, 8.1, 30), ("r", 12284855, 162, 1, 12.7, 39),
    ("r2", 19575206, 162, 1, 19.8, 60), ("countcheck", 14920518, 322, 1, 20.3, 61), ("order3", 1555673, 162, 1, 2.4, 30),
    ("order5", 11219881, 162, 2, 5.4, 30), ("r4", 12315710, 163, 1, 14.7, 45), ("gapcheck", 9255617, 163, 1, 9.8, 30),
    ("order5", 25813020, 162, 3, 40.1, 121)]


def planned(kind, n, s):
    T = buildlist.NODE_TABLES["STRUMPACK"]
    if kind == "countcheck":
        return buildlist.count_check_estimate("STRUMPACK", s, n, T)
    if kind in ("order3", "order5", "r4"):
        return buildlist.order_leg_estimate("STRUMPACK", s, n, {"order3": 3, "order5": 5, "r4": 4}[kind], T)
    return buildlist.estimate("STRUMPACK", s, n, T)


class FillLaw(unittest.TestCase):
    def test_the_fill_is_the_tables_power_alone(self):
        """two fitted numbers (a scale and a power): the leg's sources, nodes and Order do not enter the fill."""
        self.assertEqual(buildlist.FILL_LAW, {"STRUMPACK": {"k_s": 11.76, "p": 1.1353}})
        one = 11.76 * 12.0 ** 1.1353 / 60.0
        self.assertAlmostEqual(buildlist.fill_minutes("STRUMPACK", 12e6), one, places=12)
        T = buildlist.NODE_TABLES["STRUMPACK"]
        est = {buildlist.estimate("STRUMPACK", s, 12e6, T)[3] for s in (162, 323)}
        est |= {buildlist.order_leg_estimate("STRUMPACK", 162, 12e6, o, T)[3] for o in (3, 4, 5)}
        est |= {buildlist.count_check_estimate("STRUMPACK", 323, 12e6, T)[3]}
        self.assertEqual(est, {round(one, 2)})
        self.assertEqual(buildlist.estimate("STRUMPACK", 162, 40e6, T)[::3], (2, round(buildlist.fill_minutes(
            "STRUMPACK", 40e6), 2)))                                          # two nodes: the same power

    def test_est_min_is_the_fill_the_nodes_and_the_limit_are_todays(self):
        for kind, n, s, nodes, old_est, old_limit in BUILT:
            with self.subTest(kind=kind, n=n):
                got_nodes, _, _, est, limit = planned(kind, n, s)
                self.assertEqual((got_nodes, limit), (nodes, old_limit))          # the node table and the limit: today's
                self.assertEqual(est, round(buildlist.fill_minutes("STRUMPACK", n), 2))
                self.assertTrue(1.5 <= old_est / est <= 10.5, old_est / est)       # today's estimate: 1.5 to 10 times it

    def test_a_solver_without_a_fill_row_keeps_the_upper_minutes(self):
        self.assertNotIn("MUMPS", buildlist.FILL_LAW)
        self.assertEqual(buildlist.estimate("MUMPS", 163, 8e6)[3], round(buildlist.leg_minutes("MUMPS", 163, 8e6, 1), 2))
        self.assertEqual(buildlist.order_leg_estimate("MUMPS", 163, 5e6, 4, buildlist.NODE_TABLE)[3],
                         round(buildlist.leg_minutes("MUMPS", 163, 5e6, 1) * buildlist.ORDER_TIME_FACTOR[4], 2))

    def test_the_fill_belongs_to_the_image_it_was_measured_on(self):
        """the upper law's own legs (older images, test_leg_law): their STRUMPACK walls are 2.1 to 4.2 times the fill."""
        for leg, solver, ranks, nodes, wall, n, s, kind in LEGS:
            if solver == "STRUMPACK":
                fill = buildlist.fill_minutes(solver, n) * CLASS_FACTOR.get((solver, ranks), 1.0) * 60.0
                self.assertTrue(2.1 <= wall / fill <= 4.2, (leg, wall / fill))


def made(k=10.0, p=1.2, ratio=None, reader=None, off=1.0):
    """legs whose walls ARE the power (no spread): 30 one-node Order-4 legs at 192 ranks, 10 at 48 and 10 at 96; and 20 legs
    outside the power's own, their walls OFF times the power: 4 on two nodes, 1 on three, 5 of twice the sources, 5 at Order
    3 and 5 at Order 5 (at 192 ranks); reader factors READER a class."""
    ratio = ratio or {48: 2.4, 96: 1.6, 192: 1.0}
    reader = reader or {48: 2.0, 96: 1.5, 192: 1.0}
    rows = []

    def leg(rpn, nodes, n, s, o, f=1.0):
        rows.append({"ranks_per_node": rpn, "nodes": nodes, "unknowns": n * 1e6, "sources": s, "order": o,
                     "wall_s": ratio[rpn] ** (nodes == 1) * k * n ** p * f,
                     "reader_factor": reader[rpn] if nodes == 1 else 1.0})
    for i in range(30):
        leg(192, 1, 9.6 + 0.25 * i, 162, 4)
    for i in range(10):
        leg(48, 1, 2.0 + 0.4 * i, 162, 4)
        leg(96, 1, 6.2 + 0.3 * i, 162, 4)
    for i in range(5):
        leg(192, 2 + (i == 4), 18.0 + 2 * i, 162, 4, off)
        leg(192, 1, 10.0 + i, 323, 4, off)
        leg(192, 1, 3.0 + i, 162, 3, off)
        leg(192, 1, 8.0 + i, 162, 5, off)
    return rows


class Fit(unittest.TestCase):
    def test_the_fit_re_makes_the_power_its_legs_were_made_by(self):
        t = leglaw.fit(made())
        f = t["fill"]
        self.assertEqual(sorted(f), ["k_s", "p"])                  # a scale and a power: FILL_LAW's two numbers
        self.assertAlmostEqual(f["p"], 1.2, places=9)
        self.assertAlmostEqual(f["k_s"], 10.0, places=7)          # 50 of the 70 legs read at their own class: the median 1
        self.assertAlmostEqual(t["median_over_law"], 1.0, places=9)
        for c, want in ((48, 2.4), (96, 1.6), (192, 1.0)):
            self.assertAlmostEqual(t["ratio"][c], want, places=9)

    def test_legs_off_the_power_enter_the_fills_median_only(self):
        """the 20 legs on two and three nodes, of twice the sources and of Orders 3 and 5 at 1.3 times the power: the power
        and the ratios stay; the median of the 70 legs as read moves to the 96-rank legs' 1.6 / 1.5."""
        t = leglaw.fit(made(off=1.3))
        self.assertAlmostEqual(t["fill"]["p"], 1.2, places=9)
        for c, want in ((48, 2.4), (96, 1.6), (192, 1.0)):
            self.assertAlmostEqual(t["ratio"][c], want, places=9)
        self.assertAlmostEqual(t["median_over_law"], 1.6 / 1.5, places=9)
        self.assertAlmostEqual(t["fill"]["k_s"], 10.0 * 1.6 / 1.5, places=7)

    def test_the_fill_is_the_median_as_the_reader_reads_it(self):
        """every leg read at half its class's ratio: the fill doubles (the median of measured / (law x reader) is 2)."""
        t = leglaw.fit(made(reader={48: 1.2, 96: 0.8, 192: 0.5}))
        self.assertAlmostEqual(t["median_over_law"], 2.0, places=9)
        self.assertAlmostEqual(t["fill"]["k_s"], 20.0, places=6)

    def test_no_one_node_order_4_leg_at_192_ranks_is_refused(self):
        with self.assertRaises(ValueError) as e:
            leglaw.fit([x for x in made() if x["ranks_per_node"] != 192 or x["nodes"] != 1 or x["order"] != 4])
        self.assertIn("NO-LEGS", str(e.exception))

    def test_the_file_needs_its_columns(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "legs.tsv")
            with open(p, "w") as f:
                f.write("\t".join(leglaw.COLUMNS[:-1]) + "\n1\t1\t1\t1\t4\t1\n")
            with self.assertRaises(ValueError) as e:
                leglaw.read(p)
            self.assertIn("reader_factor", str(e.exception))


if __name__ == "__main__":
    unittest.main()
