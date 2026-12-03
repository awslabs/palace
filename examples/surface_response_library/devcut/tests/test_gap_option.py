# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R48 with JG-R15, JG-R18 and NL-R9 (the nested-levels copy's gap_size_div and gap_size_fixed, commits 2bec14c,
d44812d, ported): THE JUNCTION-GAP CLASS'S GAP FIELD, two options of its open recipe ('scaled': the B8 size halved a level;
'fixed': the level-r size at every level), neither the default; the GAP-BAND refusal at r (a planted 0.035-um gap at
r = 10 nm refused, a 0.121-um gap builds); the ray-independent count N2 in the record; a build list of record holding a
model of the class refused JGAP-OPEN while the class is open."""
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


def base_of(gap, option, cls=True):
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
        return mesh.base_and_retry(None, None, d, R, option), calls


class GapOption(unittest.TestCase):
    def test_the_two_options_and_none(self):
        self.assertEqual([recipe.gap_field(o, t) for o in (None, "scaled", "fixed") for t in ("base", "cr2", "cr4")],
                         [None, None, None, 1.0, 2.0, 4.0, "fixed", "fixed", "fixed"])
        with self.assertRaises(ValueError):
            recipe.gap_field("gap/8", "base")
        self.assertEqual((recipe.JGAP_GAP_OPTIONS, recipe.JGAP_CLASS_OPEN), (("scaled", "fixed"), True))

    def test_the_job_line_carries_the_gap_field_last(self):
        self.assertEqual(line_of(gap_field=2.0)[8:], ["0", "0", "today", "NaN", "2.0"])
        self.assertEqual(line_of(row_law="nested", vertex_ladder_um=0.01, gap_field="fixed")[8:],
                         ["0", "0", "nested", "0.01", "fixed"])

    def test_gap_band_a_planted_0_035_um_gap_at_10_nm_is_refused_and_0_121_builds(self):
        for option in ("scaled", "fixed"):
            rec, calls = base_of(0.035, option)
            self.assertEqual((calls, rec["final"], rec["attempts"][0]["gates"]["failed"]), ([], "FAIL", ["GAP-BAND"]))
            self.assertEqual(rec["attempts"][0]["gap_band"][0]["gap_um"], 0.035)
            b = {"base": rec, "levels": []}
            n = build.number(b, "SINGLE_VERTEX")
            self.assertEqual((n["reason"], n["word"], n["cause_chain"]), ("MESH-GATE", "GAP-BAND", "r:GAP-BAND"))
            self.assertEqual(entry.build_cause(dict(b, built=False, number=n)), ("MESH-GATE", ["r:GAP-BAND"]))
            rec, calls = base_of(0.121, option)
            self.assertEqual((calls, rec["final"]), ([("base", "today", recipe.gap_field(option, "base"))], "PASS"))

    def test_no_option_or_no_class_is_todays_field(self):
        rec, calls = base_of(0.035, None)
        self.assertEqual((calls, rec["gap_option"]), ([("base", "today", None)], None))
        rec, calls = base_of(0.035, "scaled", cls=False)
        self.assertEqual((calls, rec["gap_option"]), ([("base", "nested", None)], None))

    def test_a_level_takes_the_options_field_at_its_level(self):
        w = KeywordWorker()
        a = build.level(w, None, "/nonexistent", "cr2", (0.005, 0.25, 0.25, 0.5), "base", R, gap_field=2.0)
        self.assertEqual((w.calls, a["gap_field"]), ([("cr2", {"gap_field": 2.0})], 2.0))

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


class OpenClass(unittest.TestCase):
    def test_a_build_list_of_record_of_a_model_of_the_class_is_refused_jgap_open(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "lib"))
            with open(os.path.join(d, "lib", "legs.json"), "w") as f:
                json.dump({"legs": [{"name": "r", "tag": "base", "sources": 83}]}, f)
            for cls in (True, False):
                with open(os.path.join(d, "build.json"), "w") as f:
                    json.dump({"base": {"junction_gap": {"class": cls}}, "sizes": [{"tag": "base", "thick_tets": 1e6}]}, f)
                rows = lambda **kw: buildlist.model_rows(d, "p", "/p.json", "3d/k", **kw)  # noqa: E731
                if cls:
                    with self.assertRaisesRegex(buildlist.OpenClassRefused, "JGAP-OPEN"):
                        rows()
                    self.assertEqual(len(rows(of_record=False)), 1)    # a test library's list
                    with mock.patch.object(recipe, "JGAP_CLASS_OPEN", False):
                        self.assertEqual(len(rows()), 1)              # the switch the supervisor's ruling flips
                else:
                    self.assertEqual(len(rows()), 1)


if __name__ == "__main__":
    unittest.main()
