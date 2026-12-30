# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10c: the junction-gap class (5.1: S2.4's sentence on the cut's metal alone; the port clause withdrawn, P10BC-R41) and the
gapgrade retry's trigger bounded by the class (5.4; M15), on synthetic cuts: one plane, a ground strip and an island strip
GAP um apart (R = 1.9 um), the facts' rays across that gap."""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, jgap, mesh, recipe  # noqa: E402

R = 1.9


def cut(gap, wide=None):
    """the polygon set and the facts of a cut whose ground and island are GAP um apart (the rays at
    x = 4.0, 5.0, 6.0), + a ray across a second gap WIDE um wide (to a third conductor) when given."""
    polys = [{"Conductor": "ground", "Outer": [[0, 0], [10, 0], [10, 4], [0, 4]], "Holes": []},
             {"Conductor": "island", "Outer": [[0, 4 + gap], [10, 4 + gap], [10, 8], [0, 8]], "Holes": []}]
    rays = [{"width": gap, "ends": [[x, 4.0], [x, 4.0 + gap]]} for x in (4.0, 5.0, 6.0)]
    if wide is not None:
        polys.append({"Conductor": "lead", "Outer": [[10 + wide, 0], [14, 0], [14, 4], [10 + wide, 4]], "Holes": []})
        rays.append({"width": wide, "ends": [[10.0, 2.0], [10.0 + wide, 2.0]]})
    facts = {"planes": [{"name": "L1", "narrowest": {"gap": {"width": gap, "ends": rays[0]["ends"], "rays": rays}}}]}
    return {"Planes": [{"Name": "L1", "Polygons": polys}]}, facts


def square(gap):
    """a lumped port's square over the cut's gap (an old cut's facts 'port_squares' entry)."""
    return [[3.5, 4.0], [6.5, 4.0], [6.5, 4.0 + gap], [3.5, 4.0 + gap]]


G4_ONLY = {"pass": False, "failed": ["G4"], "G4": [{"plane": "L1", "pass": False}]}


class TestClass(unittest.TestCase):
    def test_the_sentence_on_the_cut(self):
        for gap, want in ((0.2 * R, True), (0.249 * R, True), (0.251 * R, False), (0.4 * R, False)):
            pset, _ = cut(gap)
            c = jgap.junction_gap_class(pset, R)
            self.assertEqual((c["class"], c["by_sentence"]), (want, want), gap)
            self.assertAlmostEqual(c["planes"]["L1"]["over_R"], gap / R, places=12)
            self.assertEqual(c["planes"]["L1"]["pair"], ["ground", "island"])

    def test_p10bc_r41_a_port_square_over_a_0_40_R_gap_no_longer_takes_the_class(self):
        """M14 withdrawn (P10BC-R41): the record has no port field; an old cut's facts with a port square over the gap
        give no gapgrade."""
        pset, facts = cut(0.4 * R)
        c = jgap.junction_gap_class(pset, R)
        self.assertEqual((c["class"], c["by_sentence"]), (False, False))
        self.assertFalse([k for k in c if "port" in k])
        self.assertFalse(hasattr(recipe, "JGAP_K"))   # P10BC-R85 (3): the class's own count is the one count
        old = dict(facts, port_squares=[square(0.4 * R)])
        self.assertFalse(jgap.gapgrade_trigger(G4_ONLY, old, pset, dict(c, **{"class": True}), R))

    def test_one_conductor_is_never_the_class_by_the_sentence(self):
        pset, _ = cut(0.1 * R)
        for q in pset["Planes"][0]["Polygons"]:
            q["Conductor"] = "ground"  # a notch of one conductor, 0.1 R wide: not two conductors
        self.assertFalse(jgap.junction_gap_class(pset, R)["class"])


def retry(gap, g=G4_ONLY, wide=None):
    pset, facts = cut(gap, wide)
    c = jgap.junction_gap_class(pset, R)
    return recipe.retry_tag(g["failed"], jgap.gapgrade_trigger(g, facts, pset, c, R))


class TestTrigger(unittest.TestCase):
    def test_gapgrade_where_every_failing_ray_lies_in_a_gap_of_the_class(self):
        self.assertEqual(retry(0.1 * R), "gapgrade")  # across two conductors < 0.25 R apart
        self.assertEqual(retry(0.1 * R, wide=0.2 * R), "gapgrade")  # the second gap is of the class too

    def test_m15_a_failing_ray_outside_every_gap_of_the_class_gives_no_gapgrade(self):
        self.assertEqual(retry(0.1 * R, wide=0.4 * R), "half")  # 0.4 R to a third conductor
        self.assertEqual(retry(0.1 * R, wide=0.3 * R), "half")

    def test_a_same_conductor_slit_gives_no_gapgrade_in_a_model_of_the_class(self):  # MINOR-3 (a review survivor)
        pset, facts = cut(0.1 * R)
        for q in pset["Planes"][0]["Polygons"]:
            q["Conductor"] = "ground"  # the 0.1-R gap is a slit of ONE conductor
        c = dict(jgap.junction_gap_class(pset, R), **{"class": True})  # of the class by the sentence elsewhere
        self.assertFalse(jgap.gapgrade_trigger(G4_ONLY, facts, pset, c, R))

    def test_no_gapgrade_outside_the_class_or_for_another_failure(self):
        self.assertEqual(retry(0.4 * R), "half")  # G4 fails, the model is not of the class
        for failed, want in ((["G7"], "half"), (["G4", "G7"], "half"), (["G4", "G6"], None), (["NO-MESH"], None)):
            g = dict(G4_ONLY, failed=failed)
            self.assertEqual(retry(0.1 * R, g=g), want, failed)
        self.assertIsNone(recipe.retry_tag(["G6"], True))

    def test_the_gapgrade_recipe_is_the_base_numbers_with_rule_b11(self):
        self.assertEqual(recipe.RECIPES["gapgrade"], recipe.RECIPES["base"])
        self.assertEqual(recipe.GAP_STATIONS_TAGS, frozenset({"gapgrade"}))
        self.assertEqual(recipe.JGAP_DEPARTURE, "D-jgap-1")


class TestBuildRecord(unittest.TestCase):
    def test_m14_the_class_and_d_jgap_1_on_every_built_model_of_the_class(self):
        for gap, built, want in ((0.1 * R, True, ["D-jgap-1"]), (0.1 * R, False, []), (0.4 * R, True, [])):
            base = {"junction_gap": jgap.junction_gap_class(cut(gap)[0], R), "junction_gap_trigger": False}
            rec, dep = build.junction_gap_record(base, built)
            cls = gap < 0.25 * R
            self.assertEqual((rec["class"], dep), (cls, want))
            self.assertNotIn("K_160_by_class", rec)   # P10BC-R85 (3): no K of the class
            self.assertNotIn("by_port", rec)  # P10BC-R41
        self.assertEqual(build.junction_gap_record(None, False), (None, []))  # no base record: no class read


class FakeWorker:
    """records the B11 flag of every mesh job; the job ends TIMEOUT (nothing meshed, the gates not reached)."""
    region_size_max_um = None   # P10BC-R100: no cap rung (mesh.Worker's default)
    wall_end_extent_um = None   # BF-R11, R14: no wall-end bound (mesh.Worker's default)
    far = None   # the far recipe: none (mesh.Worker's default)
    join_next_seeds, first_failure, gated = (), None, mesh.Worker.gated   # the seed way's rule (mesh.Worker's defaults)

    def __init__(self):
        self.flags, self.gmsh = [], {}

    def job(self, d, tag, numbers, timeout, gap_stations=False, z_interval_max_um=None):
        self.flags.append((tag, gap_stations))
        return "TIMEOUT"


class TestWorkerFlag(unittest.TestCase):
    def test_rule_b11_goes_to_the_worker_in_gapgrade_and_its_levels_only(self):
        w = FakeWorker()
        for tag in ("base", "half", "gapgrade"):
            self.assertEqual(mesh.attempt(w, None, "/nonexistent", tag, recipe.RECIPES[tag], R)["gap_stations"],
                             tag == "gapgrade")
        build.level(w, None, "/nonexistent", "cr2", recipe.RECIPES["base"], "gapgrade", R, True)
        build.level(w, None, "/nonexistent", "cr4", recipe.RECIPES["base"], "base", R)
        self.assertEqual(w.flags, [("base", False), ("half", False), ("gapgrade", True), ("cr2", True), ("cr4", False)])


def levels_of(level_failed, gap, a0_b11=False, helps=True):
    """P10b-3 fix (iv): the corner level cr2 that build_model makes after a passing base attempt (A0_B11: one with rule
    B11), the worker mocked: the level fails LEVEL_FAILED (with B11 it passes if HELPS) and writes its gate record; the
    cut's facts and thick set (a ground and an island GAP um apart) and the base's passing record planted."""
    calls = []

    def level(w, dev, d, tag, numbers, from_tag, R, gap_stations=False, vertex_zones=False, capped_cell_width=False):
        calls.append(gap_stations)
        failed = [] if gap_stations and helps else list(level_failed)
        with open(os.path.join(d, "gates-%s.json" % tag), "w") as f:
            json.dump(dict(G4_ONLY, failed=failed, G4=[{"plane": "L1", "pass": "G4" not in failed}]), f)
        return {"tag": tag, "gates": {"pass": not failed, "failed": failed}}
    a0 = {"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5], "gap_stations": a0_b11, "gates": {"pass": True, "failed": []}}
    pset, facts = cut(gap)
    with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
            mock.patch.object(build.mesh, "Worker") as worker, mock.patch.object(build.window, "main"), \
            mock.patch.object(build.mesh, "base_and_retry", return_value={"final": "PASS", "final_tag": "base",
                                                                          "attempts": [a0]}), \
            mock.patch.object(build, "level", side_effect=level), \
            mock.patch.object(build.records, "lock_check", return_value={}):
        worker.return_value.gmsh = {}
        w0 = os.path.join(d, "mesh", "w0000")
        os.makedirs(w0)
        for name, obj in (("facts", facts), ("pset-thick", pset), ("gates-base", dict(G4_ONLY, failed=[], G4=[]))):
            with open(os.path.join(w0, name + ".json"), "w") as f:
                json.dump(obj, f)
        rec = build.build_model(d, R, "PORT", list(recipe.PROFILE_OF_RECORD))
    return calls, rec["levels"], rec["built"]


class TestLevelGapgrade(unittest.TestCase):
    def test_a_level_failing_g4_alone_in_a_gap_of_the_class_takes_b11_once(self):
        calls, levels, built = levels_of(["G4"], 0.18 * R)  # m3033's 0.344-um gap between two conductors
        self.assertEqual((calls, built, levels[0]["first"]["gates"]["failed"]), ([False, True], True, ["G4"]))

    def test_no_level_retry_outside_the_trigger_or_a_second_time(self):
        for failed, gap, a0_b11 in ((["G4"], 0.4 * R, False), (["G4", "G7"], 0.18 * R, False), (["G8"], 0.18 * R, False),
                                    (["G4"], 0.18 * R, True)):
            calls, levels, built = levels_of(failed, gap, a0_b11, helps=False)
            self.assertEqual((calls, built, "first" in levels[0]), ([a0_b11], False, False), (failed, gap, a0_b11))


if __name__ == "__main__":
    unittest.main()
