# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""AN OWN STRETCH SHORTER THAN THE CUT'S S (ruling P10BC-R159; the product's P6-R117: a corner owner's own stretch is its
turn run alone; S with its class arms stays the cut's geometry). The configure step's own slot is formed from the problem's
OWNED ROWS (build_library.owned_sub_slots -> configure.problem_owned, sub_slots), never from S: a corner whose own run is
the middle third of S gets slot 0 = exactly that run; the arms' edges fall into the other slot (the slots still partition
the claim plane's edges, P10BC-R57); the cell key names the owned slot; an owned row with an end off S is REFUSED OWNED-S.
THE SLOT IS THE REPRESENTATIVE'S RUN: a member whose mapped run is longer splits nothing beyond it (its extra edge is in
the other slot: device cells with no stored cell, counted raw by the product as ruled); recorded here, not changed."""
import csv
import json
import os
import tempfile
import unittest
from unittest import mock

import numpy as np

from devcut import build_library, configure
from devcut.tests.test_configure import DRIVE, MANIFEST
from devcut.tests.test_sub_slots import SQUARE, dev

S = [[0.0, 10.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 10.0, 0.0, 0.0]]   # the corner's S: both arms, 20 um (build frame)
THIRD = 20.0 / 3.0 - 10.0 / 3.0                                          # the middle third: 10/3 um along each arm
RUN = [((0.0, 10.0 / 3.0), (0.0, 0.0)), ((0.0, 0.0), (10.0 / 3.0, 0.0))]


def problem(run, members):
    rows = [[g, 1, 0, "Signature", 1.9] + dev(a) + [0.0] + dev(b) + [0.0] for g in (1, 2, 3) for a, b in run]
    return {"owned": rows, "members": [{"member": u, "stretch": dev(s)} for u, s in members.items()], "t_R": 0.02, "R": 1.9}


class OwnRun(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        m = self.m = self.tmp.name
        w = os.path.join(m, "mesh", "w0000")
        os.makedirs(w)
        for path, obj in ((os.path.join(m, "row.json"), {"windows": [{"z": 0.0, "claim_segments": S}]}),
                          (os.path.join(m, "frame.json"), {"O": [3.0, -2.0], "M": [[0.0, 1.0], [-1.0, 0.0]]}),
                          (os.path.join(w, "facts.json"), {"box": [-2.0, -2.0, 12.0, 12.0]}),
                          (os.path.join(w, "pset-thick.json"), SQUARE), (os.path.join(w, "thick-base.json"), {"attributes": MANIFEST})):
            with open(path, "w") as f:
                json.dump(obj, f)

    def tearDown(self):
        self.tmp.cleanup()

    def configure(self, P):
        owned, members = build_library.owned_sub_slots(self.m, P)
        run = {"mesh": {"base": "/m/thick-base.msh2"}, "traces": "/t", "ownership": "/o.csv"}
        with mock.patch.object(configure, "present_attributes", return_value=set(range(3, 10))):
            rec = configure.write_legs(self.m, DRIVE, [("thick-r", "base")], run, os.path.join(self.m, "lib"), 1.9, owned,
                                       members, cell_legs=["thick-r"])
        with open(os.path.join(self.m, "lib", "ownership.csv")) as f:
            rows = [r for r in csv.DictReader(f) if r["Group"] == "1"]
        with open(os.path.join(self.m, "lib", "thick-r", "config.json")) as f:
            cfg = json.load(f)
        return rec, rows, cfg

    def test_the_own_slot_is_exactly_the_run_and_the_arms_fall_into_the_other_slot(self):
        rec, rows, cfg = self.configure(problem(RUN, {"rep": [[0.0, 10.0 / 3.0], [0.0, 0.0], [10.0 / 3.0, 0.0]]}))
        seg = lambda r: [round(float(r[k]), 6) for k in ("X0", "Y0", "X1", "Y1")]  # noqa: E731  (snapped: 1e-6 um)
        own = [seg(r) for r in rows if r["Slot"] == "0"]
        self.assertEqual(own, [[0.0, round(10.0 / 3.0, 6), 0.0, 0.0], [0.0, 0.0, round(10.0 / 3.0, 6), 0.0]])
        L = lambda rs: sum(np.hypot(s[2] - s[0], s[3] - s[1]) for s in rs)  # noqa: E731
        self.assertAlmostEqual(L(own), 2 * THIRD, places=5)
        other = [seg(r) for r in rows if r["Slot"] == "1"]
        arm = [s for s in other if abs(s[0]) < 1e-9 and abs(s[2]) < 1e-9 and min(s[1], s[3]) >= 10.0 / 3.0 - 1e-5]
        self.assertAlmostEqual(L(arm), 10.0 - 10.0 / 3.0, places=5)        # the arm beyond the run: the other slot's
        self.assertAlmostEqual(L(other), 40.0 - 2 * THIRD, places=5)       # the square's perimeter less the run: a partition
        self.assertEqual((rec["owned_slots"], rec["slots"], rec["cell"]["legs"]), (1, [2, len(other)], ["thick-r"]))
        self.assertEqual(cfg["Solver"]["Electrostatic"]["CellMatrix"]["OwnedSlots"], [0])

    def test_a_member_with_a_longer_run_splits_nothing_beyond_the_representatives(self):
        rec, rows, _ = self.configure(problem(RUN, {"rep": [[0.0, 10.0 / 3.0], [0.0, 0.0], [10.0 / 3.0, 0.0]],
                                                    "m2": [[0.0, 5.0], [0.0, 0.0], [5.0, 0.0]]}))
        self.assertEqual((rec["owned_slots"], rec["members"]), (1, {"m2": [0], "rep": [0]}))   # one owner set: one sub-slot
        self.assertFalse([r for r in rows if r["Slot"] == "0" and max(float(r["X1"]), float(r["Y0"])) > 10.0 / 3.0 + 1e-9])

    def test_an_owned_row_with_an_end_off_s_is_refused_by_name(self):
        off = [((0.0, 10.0 / 3.0), (0.0, 0.0)), ((0.0, 0.0), (3.0, -0.5))]
        with self.assertRaises(build_library.StepRefused) as x:
            build_library.owned_sub_slots(self.m, problem(off, {}))
        self.assertTrue(str(x.exception).startswith("OWNED-S"), str(x.exception))


if __name__ == "__main__":
    unittest.main()
