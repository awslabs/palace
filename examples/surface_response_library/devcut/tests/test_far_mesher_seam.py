# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FAR RECIPE'S SEAM IN THE WINDOW MESHER (devcut/mesher.jl: the 17th and 18th job tokens, far_plane_sizes and the
per-plane thick meshes): the package's synthetic two-plane problem, its facing sheet notched by a 1.5-um gap (a quarter of
it, 0.375 um, caps faced-sheet's columns at 1.5 t: a column factor that is no power of two), cut and meshed by its worker
at the base recipe in the three far forms (law, faced-sheet, today's far mesh), each with the cure's ends. Per plane: the
cure's ends on the own plane's mesh alone; the rows at r times the record's row factor, a power of two; the columns at t
times the record's column factor; under the law each plane's law at its own distance from the claim (0 on the own plane,
the planes' spacing on the faced one); faced-sheet's own plane = today's far mesh's, byte for byte; the thin mesh the same
in the three forms. Needs julia with the window mesher's environment (devcut.tests.mesher_env); about 2 minutes, one core."""
import hashlib
import json
import math
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import cut, localdev, mesh, recipe, window  # noqa: E402
from devcut.tests import mesher_env, synth  # noqa: E402

FORMS = (recipe.FAR_LAW, recipe.FAR_FACED_SHEET, recipe.FAR_TODAY)
NOTCHED = synth.RECTS[:3] + [(1, 0, (-30, 30, 10, 13)), (1, 0, (-30, -20, 10, 30)), (1, 0, (-30, 30, 14.5, 30))]
# the facing sheet as one piece with a notch 1.5 um wide (y 13 to 14.5) open to the right


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load(path):
    with open(path) as f:
        return json.load(f)


@unittest.skipUnless(mesher_env.READY, mesher_env.WHY)
class FarMesherSeam(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with mock.patch.object(synth, "RECTS", NOTCHED):
            dev, P = synth.device(), synth.problem()
        cls.tmp = tempfile.TemporaryDirectory()
        d = os.path.join(cls.tmp.name, "m")
        cut.cut_problem(localdev.Device(dev), P, d, "far")
        cls.wd = wd = os.path.join(d, "w")
        window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, wd, cut.PAD_UM, P["R"])
        cls.facts = load(os.path.join(wd, "facts.json"))
        cls.nums = recipe.numbers(cls.facts, "base")
        cls.ends = os.path.join(d, "slot-ends.json")   # the claim's two end points: the cure's ends of this test
        with open(cls.ends, "w") as f:
            json.dump({"ends": [cls.facts["claim_pts"][0][:2], cls.facts["claim_pts"][-1][:2]], "owned_slots": 1}, f)
        w = mesh.Worker(open(os.path.join(cls.tmp.name, "worker.log"), "a", buffering=1))
        cls.done = {}
        try:
            for form in FORMS:
                cls.done[form] = w.job(wd, form, cls.nums, mesh.JOB_TIMEOUT_S, z_interval_max_um=recipe.WALL_DZ_MAX_R * P["R"],
                                       far_form=form, cure_ends=cls.ends)
        finally:
            w.stop()
        cls.own = next(q["name"] for q in cls.facts["planes"] if abs(q["z"] - cls.facts["claim_z"]) < 1e-6)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def plane(self, form, p):
        return load(os.path.join(self.wd, "thick-%s-plane-%s.json" % (form, p)))

    def job(self, form):
        return load(os.path.join(self.wd, "mesh-%s.json" % form))

    def test_every_form_meshes_both_planes(self):
        self.assertEqual((self.done, self.own), ({f: "DONE" for f in FORMS}, "L1"))
        for form in FORMS:
            self.assertTrue(self.job(form)["thick"]["per_plane"], form)

    def test_the_per_plane_records_of_the_far_forms(self):   # far_plane_sizes on the notched facing sheet
        want = {recipe.FAR_LAW: {"L1": (0.0, 1.0, 1.0), "L2": (4.8, 1.0, 1.0)},   # the quarter-gap clause touches the
                recipe.FAR_FACED_SHEET: {"L1": (0.0, 1.0, 1.0), "L2": (4.8, 2.0, 1.5)}}   # law: its factor cut to 2^0
        for form, planes in want.items():
            rec = self.job(form)["far_planes"]
            self.assertEqual({p: (v["dz_um"], v["row_factor"], v["column_factor"]) for p, v in rec.items()}, planes, form)
            self.assertEqual((rec["L1"]["narrowest_gap_um"], rec["L2"]["narrowest_gap_um"]), (8.0, 1.5), form)
        self.assertNotIn("far_planes", self.job(recipe.FAR_TODAY))

    def test_each_plane_s_mesh_takes_its_own_rows_and_columns(self):   # rows r 2^k, columns t times the column factor
        r, t = self.nums[0], self.nums[1]
        for form in FORMS:
            rec = self.job(form).get("far_planes") or {p: {"row_factor": 1.0, "column_factor": 1.0} for p in ("L1", "L2")}
            for p in ("L1", "L2"):
                m, f = self.plane(form, p), rec[p]
                with self.subTest(form=form, plane=p):
                    self.assertTrue(math.log2(f["row_factor"]).is_integer())
                    self.assertAlmostEqual(m["radial_target_um"], r * f["row_factor"], places=12)
                    self.assertAlmostEqual(m["tangential_target_um"], t * f["column_factor"], places=12)
        self.assertEqual((self.plane(recipe.FAR_FACED_SHEET, "L2")["radial_target_um"],
                          self.plane(recipe.FAR_FACED_SHEET, "L2")["tangential_target_um"]), (2 * r, 1.5 * t))

    def test_the_cure_s_ends_are_the_own_plane_s_alone(self):
        for form in FORMS:
            cure = {p: self.plane(form, p)["band"].get("cure") for p in ("L1", "L2")}
            with self.subTest(form=form):
                self.assertIsNone(cure["L2"])   # the faced plane's mesh takes no end
                self.assertEqual((cure["L1"]["ends"], cure["L1"]["matched"], cure["L1"]["unmatched"]), (2, 2, 0))
            self.assertEqual(self.job(form)["cure_ends"], 2)

    def test_under_the_law_each_plane_takes_its_own_distance(self):   # the faced plane's law at the planes' spacing
        law = {p: self.plane(recipe.FAR_LAW, p)["band"].get("far_law") for p in ("L1", "L2")}
        self.assertEqual((law["L1"]["dz_um"], law["L2"]["dz_um"]), (0.0, 4.8))
        self.assertLess(law["L2"]["stations"], law["L2"]["stations_today"])   # the faced plane coarsened along its edges
        for form in (recipe.FAR_FACED_SHEET, recipe.FAR_TODAY):
            self.assertEqual([self.plane(form, p)["band"].get("far_law") for p in ("L1", "L2")], [None, None], form)

    def test_faced_sheet_keeps_today_s_own_plane_and_no_form_moves_the_thin_mesh(self):
        h = {(f, p): sha(os.path.join(self.wd, "thick-%s-plane-%s.msh2" % (f, p))) for f in FORMS for p in ("L1", "L2")}
        self.assertEqual(h[(recipe.FAR_FACED_SHEET, "L1")], h[(recipe.FAR_TODAY, "L1")])   # the own plane: today + cure
        self.assertEqual(len({h[(f, "L2")] for f in FORMS}), 3)   # the faced plane: one mesh a form
        self.assertNotEqual(h[(recipe.FAR_LAW, "L1")], h[(recipe.FAR_TODAY, "L1")])   # the law on the own plane
        self.assertEqual(len({sha(os.path.join(self.wd, "thin-%s.msh2" % f)) for f in FORMS}), 1)


if __name__ == "__main__":
    unittest.main()
