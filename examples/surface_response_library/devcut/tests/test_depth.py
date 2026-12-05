# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R85 (1) (ME-R41 (1), decision 2535): THE DEPTH OF A 3D MODEL: the window keeps Z_KEEP 3 R + the pad beyond every
plane (4.41 R at R = 1.9 um), the fixed ladder 3.0 .. 10.0 R in steps of 0.5 R walked only where the graded sweep refuses
the depth (its box-face refusal), the depth kept and the refused rungs in the build record; the cut's crop the top rung's.
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build, cut, localdev, mesh, recipe, window  # noqa: E402
from devcut.tests import synth, test_row_law  # noqa: E402

SWEEP = os.path.join(HERE, "..", "..", "..", "cpw3d_surface", "window_validation", "graded_sweep.jl")


def window_at(root, zkeep_r):
    """the synthetic problem's window at the rung ZKEEP_R: its facts."""
    d = os.path.join(root, "z%s" % zkeep_r)
    cut.cut_problem(localdev.Device(synth.device()), synth.problem(), d, "depth")
    window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, os.path.join(d, "w"), cut.PAD_UM, synth.R,
                zkeep_r)
    with open(os.path.join(d, "w", "facts.json")) as f:
        return json.load(f)


def refusal(tag):
    """an attempt the graded sweep refused at the box's depth (the mesher's own words)."""
    return {"tag": tag, "gates": {"pass": False, "failed": ["NO-MESH"]}, "mesh": {"thick": {"ok": False, "error": (
        "Graded sweep: row 7 of 8 would end on a box face (its range reaches beyond [-12.5, 3.0] um)")}}}


def ladder(outcomes):
    """build_model with the meshing planted: OUTCOMES[k] the base attempt at the k-th rung (the last repeats); returns
    (the record, the rungs window.main was asked)."""
    asked = []

    def base(w, dev, d, R):
        a = outcomes[min(len(asked) - 1, len(outcomes) - 1)]
        return {"final": "PASS" if a["gates"]["pass"] else "FAIL", "final_tag": "base" if a["gates"]["pass"] else None,
                "attempts": [a], "junction_gap": {"class": False, "by_sentence": False}}
    with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
            mock.patch.object(build.mesh, "Worker") as worker, \
            mock.patch.object(build.window, "main", side_effect=lambda *a: asked.append(a[6])), \
            mock.patch.object(build.mesh, "base_and_retry", side_effect=base), \
            mock.patch.object(build.records, "lock_check", return_value={}):
        worker.return_value.gmsh = {}
        return build.build_model(d, synth.R, "PLAIN", list(recipe.PROFILE_OF_RECORD), ()), asked


PASS = {"tag": "base", "gates": {"pass": True, "failed": []}}


class Depth(unittest.TestCase):
    def test_the_ladder_is_three_to_ten_R_by_half_R(self):
        self.assertEqual(recipe.DEPTH_LADDER_R, tuple(3.0 + 0.5 * k for k in range(15)))
        self.assertEqual((recipe.DEPTH_LADDER_R[0], recipe.DEPTH_LADDER_R[-1]), (3.0, 10.0))

    def test_the_refusal_named_is_the_graded_sweeps_own(self):
        with open(SWEEP) as f:
            self.assertIn(recipe.SWEEP_DEPTH_REFUSAL, f.read())

    def test_the_window_keeps_the_lateral_cut_beyond_its_plane(self):
        with tempfile.TemporaryDirectory() as t:
            f3, f10 = window_at(t, 3.0), window_at(t, 10.0)
        zp = max(p["z"] for p in f3["planes"])   # the box's top: the highest plane + its depth
        self.assertEqual((f3["z_keep_R"], f10["z_keep_R"]), (3.0, 10.0))
        self.assertAlmostEqual(f3["z"][1] - zp, 3.0 * synth.R + cut.PAD_UM, places=9)    # 4.41 R at R = 1.9 um
        self.assertGreater(f10["z"][1], f3["z"][1])                                   # today's B1' (the device's top bounds it
        self.assertLessEqual(f10["z"][1] - zp, 10.0 * synth.R + cut.PAD_UM)            # on this synthetic chip)
        self.assertEqual(f3["box"], f10["box"])                                          # the plan box does not move

    def test_the_crop_is_the_top_rungs(self):
        planes = [{"z": 0.0, "facing": "up"}]
        self.assertEqual(window.widest_z(planes, 0.0, 1.9, 2.68, -500.0, 500.0)[1], 10.0 * 1.9 + 2.68)

    def test_a_depth_the_sweep_accepts_is_kept(self):
        rec, asked = ladder([PASS])
        self.assertEqual((asked, rec["depth"]["z_keep_R"], rec["depth"]["refused"], rec["built"]), ([3.0], 3.0, [], True))

    def test_a_refused_depth_steps_to_the_next_rung_that_the_sweep_accepts(self):
        rec, asked = ladder([refusal("base"), refusal("base"), PASS])
        self.assertEqual(asked, [3.0, 3.5, 4.0])
        self.assertEqual((rec["depth"]["z_keep_R"], [r["z_keep_R"] for r in rec["depth"]["refused"]]), (4.0, [3.0, 3.5]))
        self.assertAlmostEqual(rec["depth"]["depth_um"], 4.0 * synth.R + cut.PAD_UM, places=12)
        self.assertIn("box face", rec["depth"]["refused"][0]["error"])
        self.assertEqual(build.depth_ladder_count([rec, {"depth": {"refused": []}}]), 1)

    def test_another_failure_never_steps_the_ladder(self):
        g7 = {"tag": "base", "gates": {"pass": False, "failed": ["G7"]}}
        rec, asked = ladder([g7])
        self.assertEqual((asked, rec["depth"]["refused"], rec["built"]), ([3.0], [], False))

    def test_a_refusal_at_the_top_rung_ends_the_model_not_built_by_depth(self):   # P10BC-R97 (3), MINOR-2
        rec, asked = ladder([refusal("base")])
        self.assertEqual(asked, list(recipe.DEPTH_LADDER_R))
        self.assertEqual((rec["depth"]["z_keep_R"], len(rec["depth"]["refused"]), rec["built"]), (None, 15, False))
        self.assertEqual(rec["depth"]["refused"][-1]["z_keep_R"], recipe.DEPTH_LADDER_R[-1])   # the top rung's own refusal
        self.assertEqual((rec["cause"], rec["number"]["word"], rec["number"]["cause"]), ("DEPTH", "DEPTH", "DEPTH"))
        self.assertEqual(build.depth_ladder_count([rec]), 0)                                 # no rung kept: not counted
        from devcut import entry
        self.assertEqual(entry.build_cause(rec)[0], "MESH-GATE")                            # X2's cause; the chain names DEPTH

    def test_a_refusal_at_a_level_is_read(self):
        rec = {"base": {"attempts": [PASS]}, "levels": [dict(PASS, tag="cr2", first=refusal("cr2"))]}
        self.assertEqual(build.depth_refusal(rec)["tag"], "cr2")
        self.assertIsNone(build.depth_refusal({"base": {"attempts": [PASS]}, "levels": []}))


class WallBound(unittest.TestCase):
    """P10BC-R85 (2): the z levels of every thick mesh subdivided to at most WALL_DZ_MAX_R R (the mesher's 14th token)."""

    def test_the_bound_is_one_R_and_in_R(self):
        w = test_row_law.KeywordWorker()
        for r in (1.9, 2.5):
            a = mesh.attempt(w, None, "/nonexistent", "base", recipe.RECIPES["base"], r, row_law="nested")
            L = build.level(w, None, "/nonexistent", "cr2", (0.005, 0.25, 0.25, 0.5), "base", r)
            self.assertEqual((a["z_interval_max_um"], L["z_interval_max_um"]), (recipe.WALL_DZ_MAX_R * r,) * 2)
        self.assertEqual(recipe.WALL_DZ_MAX_R, 1.0)
        self.assertEqual([kw["z_interval_max_um"] for _, kw in w.calls], [1.9, 1.9, 2.5, 2.5])

    def test_the_job_line_writes_every_token_before_the_bound(self):
        line_of = test_row_law.line_of
        self.assertEqual(line_of(z_interval_max_um=1.9)[8:], ["0", "0", "today", "NaN", "NaN", "1.9"])
        self.assertEqual(line_of(row_law="nested", vertex_ladder_um=0.01, gap_field="fixed", z_interval_max_um=1.9)[8:],
                         ["0", "0", "nested", "0.01", "fixed", "1.9"])
        self.assertEqual(line_of(capped_cell_width=True, gap_field=2.0, z_interval_max_um=2.5)[8:],
                         ["0", "1", "today", "NaN", "2.0", "2.5"])
        self.assertEqual(len(line_of()), 8)   # no bound: the line as before

    def test_the_recheck_re_makes_a_mesh_with_its_recorded_bound(self):
        self.assertEqual(build.records.job_keywords({"z_interval_max_um": 1.9, "row_law": "today"}),
                         {"z_interval_max_um": 1.9})
        self.assertEqual(build.records.job_keywords({"row_law": "today"}), {})


@unittest.skipUnless(__import__("shutil").which("julia"), "needs Julia and the window mesher's environment")
class WallBoundAtADeeperRung(unittest.TestCase):   # P10BC-R97 (1), MAJOR-1: the band columns at the wall capped too
    def test_the_metal_edges_across_the_wall_meet_the_bound_at_rung_4(self):
        from devcut import gates, msh2
        dev, P = synth.device(), synth.problem()
        with tempfile.TemporaryDirectory() as root:
            w = mesh.Worker(open(os.path.join(root, "worker.log"), "a", buffering=1))
            try:
                for zr in (3.0, 4.0):
                    d = os.path.join(root, "z%g" % zr)
                    cut.cut_problem(localdev.Device(dev), P, d, "wall")
                    wd = os.path.join(d, "w")
                    window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, wd, cut.PAD_UM, P["R"], zr)
                    with open(os.path.join(wd, "facts.json")) as f:
                        nums = recipe.numbers(json.load(f), "base")
                    bound = recipe.WALL_DZ_MAX_R * P["R"]
                    cap = recipe.wall_cap_um(recipe.WALL_CAP_LADDER_K[0], P["R"])   # P10BC-R100: the first cap rung
                    self.assertEqual(w.job(wd, "base", nums, mesh.JOB_TIMEOUT_S, z_interval_max_um=bound,
                                           region_size_max_um=cap), "DONE")
                    with open(os.path.join(wd, "mesh-base.json")) as f:
                        m = json.load(f)
                    if m["thick"].get("per_plane") and m["thick"]["ok"]:
                        self.assertTrue(mesh.join(wd, "base", w.gmsh, bound)["ok"], zr)   # the join on the same bound
                    with open(os.path.join(wd, "thick-base.json")) as f:
                        g = gates.wall_bound(msh2.read(os.path.join(wd, "thick-base.msh2")), json.load(f), P["R"],
                                             recipe.WALL_DZ_MAX_R)
                    with self.subTest(rung=zr):
                        self.assertTrue(g["pass"] and g["triangles"] > 0, g)
            finally:
                w.stop()


if __name__ == "__main__":
    unittest.main()
