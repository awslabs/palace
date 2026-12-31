# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FAR RECIPE'S SEAM IN THE WINDOW MESHER (devcut/mesher.jl: the 17th to 19th job tokens, far_plane_sizes and the
per-plane thick meshes): the package's synthetic two-plane problem, its facing sheet notched by a 1.5-um gap (a quarter of
it, 0.375 um, caps faced-sheet's columns at 1.5 t: a column factor that is no power of two), cut and meshed by its worker
at the base recipe in the three far forms (law, faced-sheet, today's far mesh), each with the cure's ends. Per plane: the
cure's ends on the own plane's mesh alone; the rows at r times the record's row factor, a power of two; the columns at t
times the record's column factor; under the law each plane's law at its own distance from the claim (0 on the own plane,
the planes' spacing on the faced one); faced-sheet's own plane = today's far mesh's, byte for byte; the thin mesh the same
in the three forms. THE ONE-PLANE BRANCH (FarMesherSeamOnePlane: the facing sheet over the whole box, one plan mesh): in law
and faced-sheet the cure's ends reach that mesh (two matched, a third off every curve listed), its record's shortest
interval is the mesh's, the law reaches it under the law alone. A job with the 19th token (the attempt's r for the cure's
fold) writes a mesh record with the keys of a job without it. Needs julia with the window mesher's environment
(devcut.tests.mesher_env); about 3 minutes, one core."""
import hashlib
import json
import math
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import cut, localdev, mesh, msh2, recipe, window  # noqa: E402
from devcut.tests import mesher_env, synth  # noqa: E402

FORMS = (recipe.FAR_LAW, recipe.FAR_FACED_SHEET, recipe.FAR_TODAY)
NOTCHED = synth.RECTS[:3] + [(1, 0, (-30, 30, 10, 13)), (1, 0, (-30, -20, 10, 30)), (1, 0, (-30, 30, 14.5, 30))]
# the facing sheet as one piece with a notch 1.5 um wide (y 13 to 14.5) open to the right
ONE_PLANE = synth.RECTS[:3] + [(1, 0, (-30, 30, -30, 30))]   # the facing sheet over the whole box: one plan mesh
OFF_UM = 1.0e-3   # a third end this far off every curve: unmatched


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load(path):
    with open(path) as f:
        return json.load(f)


def interval_beside(path, a, b):
    """(the shorter of the two intervals beside the station at the end A, whether A is a node) along the edge through A
    towards B, from the nodes of the mesh file PATH on that line (every layer of the band repeats the edge's stations)."""
    a, b = np.asarray(a[:2], float), np.asarray(b[:2], float)
    u, d = (b - a) / np.linalg.norm(b - a), msh2.read(path).xyz[:, :2] - a
    s = np.unique(np.round(d[np.abs(d[:, 0] * u[1] - d[:, 1] * u[0]) < 1e-7] @ u, 9))
    return float(min(s[s > 1e-9].min(), -s[s < -1e-9].max())), bool(np.any(np.abs(s) <= 1e-9))


def cure_interval(path, pts):
    """(the shortest interval beside the claim's two ends, PTS the claim's points, in the mesh file PATH, both ends nodes)."""
    got = [interval_beside(path, pts[0], pts[1]), interval_beside(path, pts[-1], pts[-2])]
    return min(g[0] for g in got), all(g[1] for g in got)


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
            cls.fold = w.job(wd, "fold", cls.nums, mesh.JOB_TIMEOUT_S, z_interval_max_um=recipe.WALL_DZ_MAX_R * P["R"],
                             far_form=recipe.FAR_FACED_SHEET, cure_ends=cls.ends, cure_r_um=0.5 * float(cls.nums[0]))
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
                short, nodes = cure_interval(os.path.join(self.wd, "thick-%s-plane-L1.msh2" % form), self.facts["claim_pts"])
                self.assertTrue(nodes and short > 0)   # each end a node; the record's shortest interval = the mesh's
                self.assertAlmostEqual(cure["L1"]["shortest_interval_um"], short, places=9)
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

    def test_the_attempt_s_fold_r_leaves_the_mesh_record_as_without_it(self):   # the 19th token: read, never recorded
        rec, ref = self.job("fold"), self.job(recipe.FAR_FACED_SHEET)   # (the attempt's r is the build record's own)
        self.assertEqual((self.fold, sorted(rec)), ("DONE", sorted(ref)))
        self.assertNotIn("cure_fold_r_um", rec)


@unittest.skipUnless(mesher_env.READY, mesher_env.WHY)
class FarMesherSeamOnePlane(unittest.TestCase):
    """THE ONE-PLANE BRANCH (devcut/mesher.jl: one plan mesh, the law and the cure passed to it): the same problem with the
    facing sheet over the whole box (no edge in it), meshed in law and faced-sheet with the claim's two ends and a third
    end OFF_UM off every curve."""
    @classmethod
    def setUpClass(cls):
        with mock.patch.object(synth, "RECTS", ONE_PLANE):
            dev, P = synth.device(), synth.problem()
        cls.tmp = tempfile.TemporaryDirectory()
        d = os.path.join(cls.tmp.name, "m")
        cut.cut_problem(localdev.Device(dev), P, d, "far")
        cls.wd = wd = os.path.join(d, "w")
        window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, wd, cut.PAD_UM, P["R"])
        cls.facts = load(os.path.join(wd, "facts.json"))
        a, b = (np.asarray(q[:2], float) for q in cls.facts["claim_pts"][:2])
        off = a + OFF_UM * np.array([(b - a)[1], -(b - a)[0]]) / np.linalg.norm(b - a)   # across the edge at the end
        cls.ends = os.path.join(d, "slot-ends.json")
        with open(cls.ends, "w") as f:
            json.dump({"ends": [cls.facts["claim_pts"][0][:2], cls.facts["claim_pts"][-1][:2], off.tolist()], "owned_slots": 1}, f)
        w, cls.done = mesh.Worker(open(os.path.join(cls.tmp.name, "worker.log"), "a", buffering=1)), {}
        try:
            for form in (recipe.FAR_LAW, recipe.FAR_FACED_SHEET):
                cls.done[form] = w.job(wd, form, recipe.numbers(cls.facts, "base"), mesh.JOB_TIMEOUT_S, far_form=form,
                                       z_interval_max_um=recipe.WALL_DZ_MAX_R * P["R"], cure_ends=cls.ends)
        finally:
            w.stop()

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def band(self, form):
        return load(os.path.join(self.wd, "thick-%s.json" % form))["band"]

    def test_one_plan_mesh_in_both_forms(self):
        self.assertEqual(self.done, {recipe.FAR_LAW: "DONE", recipe.FAR_FACED_SHEET: "DONE"})
        for form in self.done:
            job = load(os.path.join(self.wd, "mesh-%s.json" % form))
            self.assertFalse(job["thick"].get("per_plane"), form)
            self.assertEqual(job["cure_ends"], 3, form)

    def test_the_cure_s_ends_reach_the_one_plan_mesh(self):   # the claim's two ends matched, the third listed
        for form in self.done:
            c = self.band(form)["cure"]
            with self.subTest(form=form):
                self.assertEqual((c["ends"], c["matched"], c["unmatched"]), (3, 2, 1))
                self.assertAlmostEqual(c["unmatched_ends"][0]["distance_um"], OFF_UM, places=9)
                self.assertGreaterEqual(c["cut_stations"], 1)
                short, nodes = cure_interval(os.path.join(self.wd, "thick-%s.msh2" % form), self.facts["claim_pts"])
                self.assertTrue(nodes and short > 0)
                self.assertAlmostEqual(c["shortest_interval_um"], short, places=9)

    def test_the_law_reaches_the_one_plan_mesh_under_the_law_alone(self):
        law = self.band(recipe.FAR_LAW).get("far_law")
        self.assertEqual((law["dz_um"], law["stations"] <= law["stations_today"]), (0.0, True))
        self.assertIsNone(self.band(recipe.FAR_FACED_SHEET).get("far_law"))


if __name__ == "__main__":
    unittest.main()
