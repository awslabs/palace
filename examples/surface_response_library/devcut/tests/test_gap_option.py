# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""NL-R12, R13, R15 (the junction-gap class's ONE recipe; HANDOVER-RECIPE.md of the nested-levels lane): the fixed gap
('fixed': the level-r size gap / 4 at every level; the GAP-BAND refusal at r before any mesh), the gap check leg at the
base level with the B8 sizes halved (the mesher's divisor 2.0; GAP-BAND alike), the third level over the cell cap (CAP)
and the build list of a model of the class (the refusal JGAP-OPEN lifted: the check leg last)."""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, buildlist, entry, jgap, mesh, msh2, recipe  # noqa: E402
from devcut.tests.test_row_law import KeywordWorker, line_of  # noqa: E402

R = 1.9


def local(gap):
    """one B8 box of a gap GAP um wide (its size gap / 4, as window.local_zones gives it)."""
    return [{"Plane": "L1", "Box": [0.0, 0.0, 1.0, 1.0], "Size": gap / 4.0, "Margin": max(gap, 0.25), "Gap": gap}]


def base_of(gap, cls=True):
    """base_and_retry on a planted cut (one B8 gap GAP um wide; of the class CLS), its attempts recorded, not meshed."""
    calls = []

    def attempt(w, dev, d, tag, numbers, R, row_law="today", gap_field=None):
        calls.append((tag, row_law, gap_field))
        return {"tag": tag, "gates": {"pass": True, "failed": []}}
    with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh, "attempt", side_effect=attempt), \
            mock.patch.object(mesh.jgap, "junction_gap_class", return_value={"class": cls}):
        for name, obj in (("facts.json", {"planes": []}), ("pset-thick.json", {"Planes": [], "LocalSizes": local(gap)})):
            with open(os.path.join(d, name), "w") as f:
                json.dump(obj, f)
        return mesh.base_and_retry(mock.Mock(far=None), None, d, R), calls   # today's recipe: no far form


class GapOption(unittest.TestCase):
    def test_the_class_has_one_recipe_and_the_scaled_option_is_gone(self):
        self.assertEqual((recipe.JGAP_GAP_FIELD, recipe.GAP_CHECK_TAG, recipe.GAP_CHECK_DIVISOR, recipe.GAP_CHECK_BARS,
                          recipe.JGAP_MA_UNCERTAINTY, recipe.JGAP_CAP_LEVEL),
                         ("fixed", "gapcheck", 2.0, {"SA": 5e-3, "MS": 5e-3}, 0.07, "cr4"))
        for gone in ("JGAP_GAP_OPTIONS", "JGAP_CLASS_OPEN", "gap_field"):
            self.assertFalse(hasattr(recipe, gone), gone)
        self.assertEqual(recipe.constants()["gap_check"]["words"], "an indicator, not a bound")

    def test_the_job_line_carries_the_gap_field_last(self):
        self.assertEqual(line_of(gap_field=2.0)[8:], ["0", "0", "today", "NaN", "2.0"])
        self.assertEqual(line_of(row_law="nested", vertex_ladder_um=0.01, gap_field="fixed")[8:],
                         ["0", "0", "nested", "0.01", "fixed"])

    def test_gap_band_a_planted_0_035_um_gap_at_10_nm_is_refused_and_0_121_builds(self):
        rec, calls = base_of(0.035)
        self.assertEqual((calls, rec["final"], rec["attempts"][0]["gates"]["failed"]), ([], "FAIL", ["GAP-BAND"]))
        self.assertEqual(rec["attempts"][0]["gap_band"][0]["gap_um"], 0.035)
        b = {"base": rec, "levels": []}
        n = build.number(b, "SINGLE_VERTEX")
        self.assertEqual((n["reason"], n["word"], n["cause_chain"]), ("MESH-GATE", "GAP-BAND", "r:GAP-BAND"))
        self.assertEqual(entry.build_cause(dict(b, built=False, number=n)), ("MESH-GATE", ["r:GAP-BAND"]))
        rec, calls = base_of(0.121)
        self.assertEqual((calls, rec["final"], rec["gap_field"]), ([("base", "today", "fixed")], "PASS", "fixed"))

    def test_a_cut_not_of_the_class_keeps_todays_field(self):
        rec, calls = base_of(0.035, cls=False)
        self.assertEqual((calls, rec["gap_field"]), ([("base", "nested", None)], None))

    def test_a_level_takes_the_options_field_at_its_level(self):
        w = KeywordWorker()
        a = build.level(w, None, "/nonexistent", "cr2", (0.005, 0.25, 0.25, 0.5), "base", R, gap_field=2.0)
        self.assertEqual((w.calls, a["gap_field"]), ([("cr2", {"gap_field": 2.0, "z_interval_max_um": 1.9})], 2.0))

    def test_n2_is_the_gap_over_the_median_floor_edge_in_its_boxes(self):
        X = np.array([[0.1, 0.1, 0.0], [0.11, 0.1, 0.0], [0.1, 0.11, 0.0], [5.0, 5.0, 0.0], [5.5, 5.0, 0.0],
                      [5.0, 5.5, 0.0], [0.1, 0.1, -1.0]])
        tri = np.array([[0, 1, 2], [3, 4, 5], [0, 1, 6]])
        m = msh2.Mesh("t", "", X, tri, np.array([6, 6, 6]), np.zeros((0, 4), int), np.zeros(0, int), {})
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "pset-thick.json"), "w") as f:
                json.dump({"LocalSizes": local(0.121)}, f)
            with open(os.path.join(d, "thick-base.json"), "w") as f:
                json.dump({"attributes": {"substrate_air": {"attribute": 6, "dimension": 2}}}, f)
            with mock.patch.object(jgap.msh2, "read", return_value=m):
                got = jgap.gap_counts(d, "base")
        med = float(np.median([0.01, np.hypot(0.01, 0.01), 0.01]))
        self.assertEqual(got[0]["floor_triangles"], 1)       # the far triangle and the vertical one are not the gap's floor
        self.assertAlmostEqual(got[0]["N2"], 0.121 / med, places=12)


class GapCheckLeg(unittest.TestCase):
    A0 = {"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5], "gap_field": "fixed", "row_law": "today"}

    def leg(self, gap):
        w = KeywordWorker()
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "pset-thick.json"), "w") as f:
                json.dump({"LocalSizes": local(gap)}, f)
            return build.gap_check_leg(w, None, d, self.A0, "base", R), w.calls

    def test_the_check_leg_is_the_base_numbers_with_the_b8_sizes_halved(self):
        L, calls = self.leg(0.121)                           # gap / 8 = 0.0151 um >= r 0.01: meshed (the worker's word)
        self.assertEqual((calls, L["tag"], L["recipe"], L["gap_field"]), ([("gapcheck", {"gap_field": 2.0, "z_interval_max_um": 1.9})], "gapcheck",
                                                                         self.A0["recipe"], 2.0))
        self.assertAlmostEqual(L["boxes"][0]["size_um"], 0.121 / 8, places=15)
        self.assertAlmostEqual(L["boxes"][0]["ratio"], 0.121 / 8 / 0.01, places=12)

    def test_a_gap_whose_eighth_falls_below_r_is_refused_gap_band_by_the_check_alone(self):
        L, calls = self.leg(0.07)                            # gap / 4 = 0.0175 builds the base; gap / 8 = 0.00875 < r
        self.assertEqual((calls, L["gates"]["failed"], L["gap_band"][0]["gap_um"]), ([], ["GAP-BAND"], 0.07))
        rec = {"base": {"final": "PASS", "attempts": [dict(self.A0, gates={"pass": True, "failed": []})]}, "levels": [],
               "gap_check": L}
        self.assertEqual((build.cause(rec), build.number(rec, "WINDOW")["cause_chain"]),
                         ("gapcheck:GAP-BAND", "r:PASS -> gapcheck:GAP-BAND"))

    def test_the_third_level_over_the_cap_is_no_cause(self):
        ok = {"pass": True, "failed": []}
        rec = {"base": {"final": "PASS", "attempts": [dict(self.A0, gates=ok)]}, "gap_check": {"tag": "gapcheck", "gates": ok},
               "levels": [{"tag": "cr2", "gates": ok}, {"tag": "cr4", "gates": {"pass": False, "failed": ["G8"]},
                                                         "cap": {"reason": "CAP", "thick_tets": 5.4e6, "built": None}}]}
        self.assertIsNone(build.cause(rec))
        rec["levels"][1].pop("cap")
        self.assertEqual(build.cause(rec), "cr4:G8")


def model_of(cls, cr4_failed):
    """build_model on a planted cut (the base passing, the worker and level mocked: cr2 passes, cr4 fails CR4_FAILED, the
    gap check passes); of the class CLS. Returns (the build record, the level calls (tag, gap_field))."""
    calls = []

    def level(w, dev, d, tag, numbers, from_tag, R, gap_stations=False, **kw):
        calls.append((tag, kw.get("gap_field")))
        failed = list(cr4_failed) if tag == "cr4" else []
        return {"tag": tag, "gates": {"pass": not failed, "failed": failed}, "thick_tets": 5.4e6 if failed else 1e6}
    a0 = {"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5], "gap_field": "fixed" if cls else None,
          "gates": {"pass": True, "failed": []}}
    base = {"final": "PASS", "final_tag": "base", "attempts": [a0], "junction_gap": {"class": cls, "by_sentence": cls}}
    with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
            mock.patch.object(build.mesh, "Worker") as worker, mock.patch.object(build.window, "main"), \
            mock.patch.object(build.mesh, "base_and_retry", return_value=base), \
            mock.patch.object(build, "level", side_effect=level), \
            mock.patch.object(build.records, "lock_check", return_value={}):
        worker.return_value.gmsh = {}
        os.makedirs(os.path.join(d, "mesh", "w0000"))
        for name, obj in (("facts.json", {"planes": []}), ("pset-thick.json", {"Planes": [], "LocalSizes": local(0.121)})):
            with open(os.path.join(d, "mesh", "w0000", name), "w") as f:
                json.dump(obj, f)
        return build.build_model(d, R, "WINDOW", list(recipe.PROFILE_OF_RECORD), ("cr2", "cr4")), calls


class ClassBuild(unittest.TestCase):
    def test_a_model_of_the_class_its_boolean_fixed_levels_gap_check_and_cap(self):
        rec, calls = model_of(True, ["G8"])
        self.assertEqual(calls, [("cr2", "fixed"), ("cr4", "fixed"), ("gapcheck", 2.0)])
        self.assertEqual((rec["junction_gap_class"], rec["built"], rec["levels"][1]["cap"]["reason"], rec["gap_check"]["tag"]),
                         (True, True, "CAP", "gapcheck"))

    def test_a_model_not_of_the_class_has_no_check_and_its_cr4_over_the_cap_fails(self):
        rec, calls = model_of(False, ["G8"])
        self.assertEqual((calls, rec["junction_gap_class"], rec["built"], rec["cause"], "gap_check" in rec),
                         ([("cr2", None), ("cr4", None)], False, False, "cr4:G8", False))
        rec, _ = model_of(True, ["G7", "G8"])                 # G8 with another failure: no CAP, the model fails
        self.assertEqual((rec["built"], "cap" in rec["levels"][1]), (False, False))


class ClassBuildList(unittest.TestCase):
    def test_a_model_of_the_class_has_its_build_list_with_the_check_leg_last(self):
        """the refusal JGAP-OPEN is lifted (NL-R16): the class's list holds its levels and its gap check leg."""
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "lib"))
            with open(os.path.join(d, "lib", "legs.json"), "w") as f:
                json.dump({"legs": [{"name": n, "tag": t, "sources": 163} for n, t in
                                    (("thick-r", "base"), ("thick-r2", "cr2"), ("thick-gapcheck", "gapcheck"))]}, f)
            with open(os.path.join(d, "build.json"), "w") as f:
                json.dump({"base": {"junction_gap": {"class": True}}, "sizes": [{"tag": t, "thick_tets": 1e6, "thick_counts": {
                    "V": 170000, "E": 1200000, "F": 2000000, "T": 1000000}} for t in ("base", "cr2", "gapcheck")]}, f)
            rows = buildlist.model_rows(d, "p", "/p.json", "3d/k")
        self.assertEqual([(r["name"], r["level"]) for r in rows], [("p-thick-r", 0), ("p-thick-r2", 1), ("p-thick-gapcheck", 2)])
        self.assertFalse(hasattr(buildlist, "OpenClassRefused"))


class B11ForTheClass(unittest.TestCase):
    """P10BC-R78: the class's recipe is today's rows with rule B11 on at every level: an attempt of the class meshes with the
    gap stations (the B8 sizes bind inside the band), its levels and its gap check leg inherit them; a cut not of the class
    keeps B11 off unless its tag is P10c's gapgrade."""

    def job_kw(self, tag, gap_field):
        got = {}
        w = mock.Mock(far=None)   # the far recipe: none (mesh.Worker's default)
        w.job.side_effect = lambda d, t, numbers, timeout, gap_stations=False, **kw: got.update(b11=gap_stations, **kw) or "NO-MESH"
        with tempfile.TemporaryDirectory() as d:
            rec = mesh.attempt(w, None, d, tag, (0.01, 0.25, 0.25, 0.5), 1.9, gap_field=gap_field)
        return got, rec["gap_stations"]

    def test_the_attempts(self):
        self.assertIs(recipe.JGAP_GAP_STATIONS, True)
        self.assertEqual(recipe.constants()["jgap_gap_stations"], True)
        for tag, gf, want in (("base", "fixed", True), ("half", "fixed", True), ("base", None, False), ("gapgrade", None, True)):
            got, recorded = self.job_kw(tag, gf)
            self.assertEqual((got["b11"], recorded, got.get("gap_field")), (want, want, gf), (tag, gf))

    def test_the_levels_and_the_check_leg_inherit_b11(self):
        seen = []
        lv = lambda *a, **kw: seen.append((a[3], a[7], kw.get("gap_field"))) or {"gates": {"pass": True, "failed": []}}  # noqa: E731
        a0 = {"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5], "gap_stations": True, "gap_field": "fixed"}
        with mock.patch.object(build, "level", side_effect=lv):
            build.passing_level(None, None, "/d", "cr2", (0.005,), a0, "base", 1.9, "fixed")
            build.passing_level(None, None, "/d", "gapcheck", (0.01,), a0, "base", 1.9, recipe.GAP_CHECK_DIVISOR)
        self.assertEqual(seen, [("cr2", True, "fixed"), ("gapcheck", True, 2.0)])


if __name__ == "__main__":
    unittest.main()
