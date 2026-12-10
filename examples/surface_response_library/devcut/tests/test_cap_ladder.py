# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R98, R100: THE CAP LADDER. The one wall bound holds for both extents of every wall triangle; the region's plan size
max of every thick mesh is c_k x the bound (c_k = 2^(-k/2), k = 1, 2, 3); a build walks to the next rung ONLY when the gate
WALL-EXTENT's in-plane reading fails; every rung refused: NOT-BUILT by the mesh gate, cause WALL-EXTENT; the ladder nests
inside the depth ladder; no ladder (None): no cap, today's job line. BF-R11, R14: only where every rung is refused in
plane, the ladder again from its first rung with the wall-end bound (the 16th token); every walk that builds today, as today.
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build, recipe  # noqa: E402
from devcut.tests import mesher_env, synth, test_depth, test_row_law  # noqa: E402


def wall(failed):
    """a gate record of one thick mesh whose WALL-EXTENT failed by the readings FAILED ('z', 'axis_xy')."""
    return {"WALL-EXTENT": {"longest_z_R": 1.5 if "z" in failed else 0.9, "axis_xy_R": 1.3 if "axis_xy" in failed else 0.8,
                            "longest_any_R": 1.6, "failed_extents": list(failed), "pass": not failed}}


def wall_only_gate(d, tag, dev, R):
    """the real WALL-EXTENT on the real mesh (the synthetic device has no G6 inputs), as gates.main writes its record."""
    from devcut import gates, msh2
    with open(os.path.join(d, "thick-%s.json" % tag)) as f:
        g = gates.wall_bound(msh2.read(os.path.join(d, "thick-%s.msh2" % tag)), json.load(f), R, recipe.WALL_DZ_MAX_R)
    res = {"WALL-EXTENT": g, "failed": [] if g["pass"] else ["WALL-EXTENT"], "pass": g["pass"]}
    with open(os.path.join(d, "gates-%s.json" % tag), "w") as f:
        json.dump(res, f)
    return res


def walk(outcomes, ladder=recipe.WALL_CAP_LADDER_K, lose=False, ends=None):
    """build_model with the meshing planted: OUTCOMES[i] = (the base's gate failures, its WALL-EXTENT failed readings) of
    the i-th build (the last repeats); LOSE: the gate record removed after it is written (a lost file); ENDS: a list that
    takes each build's worker's wall-end bound (BF-R14; None: none); returns (the record, the caps each build's worker was
    given, the rungs asked)."""
    caps, asked = [], []

    def base(w, dev, d, R):
        fails, ext = outcomes[min(len(caps) - 1, len(outcomes) - 1)]
        with open(os.path.join(d, "gates-base.json"), "w") as f:
            json.dump(wall([] if ext == "DEPTH" else ext), f)
        if lose:
            os.remove(os.path.join(d, "gates-base.json"))
        a = {"tag": "base", "gates": {"pass": not fails, "failed": list(fails)}}
        if ext == "DEPTH":
            a = test_depth.refusal("base")
        return {"final": "FAIL" if fails else "PASS", "final_tag": None if fails else "base", "attempts": [a],
                "junction_gap": {"class": False, "by_sentence": False}}

    def worker(log, region_size_max_um=None, wall_end_extent_um=None):
        caps.append(region_size_max_um)
        if ends is not None:
            ends.append(wall_end_extent_um)
        return mock.MagicMock(gmsh={})

    with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
            mock.patch.object(build.mesh, "Worker", side_effect=worker), \
            mock.patch.object(build.window, "main", side_effect=lambda *a: asked.append(a[6])), \
            mock.patch.object(build.mesh, "base_and_retry", side_effect=base), \
            mock.patch.object(build.records, "lock_check", return_value={}), \
            mock.patch.object(recipe, "WALL_CAP_LADDER_K", ladder):
        return build.build_model(d, synth.R, "PLAIN", list(recipe.PROFILE_OF_RECORD), ()), caps, asked


class CapLadder(unittest.TestCase):
    def test_the_rungs_are_the_rulings_in_R(self):
        self.assertEqual(recipe.WALL_CAP_LADDER_K, (1, 2, 3))
        for R in (1.9, 2.5):
            self.assertEqual([recipe.wall_cap_um(k, R) for k in (1, 2, 3)],
                             [2.0 ** -0.5 * R, 0.5 * R, 2.0 ** -1.5 * R])
        self.assertAlmostEqual(recipe.wall_cap_um(1, 1.9), 1.3435, places=4)   # the ruling's 1.34, 0.95, 0.67 um
        self.assertEqual(recipe.constants()["wall_cap_ladder"], {"k": [1, 2, 3], "c_k": "2^(-k/2)", "basis": "SEARCH"})

    def test_a_first_rung_failing_in_plane_walks_to_the_next(self):
        rec, caps, asked = walk([(["WALL-EXTENT"], ["axis_xy"]), ([], [])])
        c1, c2 = recipe.wall_cap_um(1, synth.R), recipe.wall_cap_um(2, synth.R)
        self.assertEqual((rec["built"], caps, asked), (True, [c1, c2], [3.0, 3.0]))   # the inputs re-made at each rung
        self.assertEqual((rec["wall_cap"]["k"], rec["wall_cap"]["region_size_max_um"]), (2, c2))
        self.assertEqual(rec["wall_cap"]["refused"], [{"k": 1, "region_size_max_um": c1,
                                                       "meshes": [{"tag": "base", "axis_xy_R": 1.3}]}])
        self.assertEqual(rec["wall_cap"]["extents"]["base"]["failed_extents"], [])

    def test_a_first_rung_that_passes_is_kept(self):
        rec, caps, _ = walk([([], [])])
        self.assertEqual((rec["built"], caps, rec["wall_cap"]["k"], rec["wall_cap"]["refused"]),
                         (True, [recipe.wall_cap_um(1, synth.R)], 1, []))

    def test_the_z_reading_or_another_gate_never_walks_the_ladder(self):
        for fails, ext in ((["WALL-EXTENT"], ["z"]), (["G7"], [])):
            rec, caps, _ = walk([(fails, ext), ([], [])])
            self.assertEqual((rec["built"], len(caps), rec["wall_cap"]["k"]), (False, 1, 1))
            self.assertEqual(rec["cause"], "r:" + "+".join(fails))

    def test_every_rung_refused_is_not_built_by_the_mesh_gate(self):
        rec, caps, _ = walk([(["WALL-EXTENT"], ["z", "axis_xy"])])   # BF-R14: the ladder twice, the second with the bound
        self.assertEqual((rec["built"], rec["cause"], len(caps), rec["wall_cap"]["k"]), (False, "WALL-EXTENT", 6, None))
        self.assertEqual([r["k"] for r in rec["wall_cap"]["refused"]], [1, 2, 3, 1, 2, 3])
        bound = recipe.WALL_DZ_MAX_R * synth.R
        self.assertEqual([r.get("wall_end_extent_um") for r in rec["wall_cap"]["refused"]], [None] * 3 + [bound] * 3)
        n = rec["number"]
        self.assertEqual((n["reason"], n["word"], n["cause"]), ("MESH-GATE", "WALL-EXTENT", "WALL-EXTENT"))
        self.assertIn("the 3 cap rungs refused in plane", n["cause_chain"])
        self.assertIn("and again with the wall-end bound %g um" % bound, n["cause_chain"])

    def test_a_model_main_builds_at_rung_2_after_a_rung_1_wall_refusal_is_untouched(self):
        """BF-R14: the first walk is today's walk: rung 1 refused in plane, rung 2 builds: no worker is given the wall-end
        bound, the record carries no retry, the refusal is listed as today's."""
        ends = []
        rec, caps, _ = walk([(["WALL-EXTENT"], ["axis_xy"]), ([], [])], ends=ends)
        c1, c2 = recipe.wall_cap_um(1, synth.R), recipe.wall_cap_um(2, synth.R)
        self.assertEqual((rec["built"], caps, ends, rec["wall_cap"]["k"]), (True, [c1, c2], [None, None], 2))
        self.assertNotIn("retry", rec["wall_cap"])
        self.assertEqual(rec["wall_cap"]["refused"], [{"k": 1, "region_size_max_um": c1,
                                                       "meshes": [{"tag": "base", "axis_xy_R": 1.3}]}])

    def test_every_rung_refused_in_plane_is_walked_again_from_rung_1_with_the_wall_end_bound(self):
        ends, bound = [], recipe.WALL_DZ_MAX_R * synth.R
        rec, caps, _ = walk([(["WALL-EXTENT"], ["axis_xy"])] * 3 + [([], [])], ends=ends)
        c = [recipe.wall_cap_um(k, synth.R) for k in (1, 2, 3)]
        self.assertEqual((rec["built"], caps, ends), (True, c + c[:1], [None] * 3 + [bound]))
        self.assertEqual((rec["wall_cap"]["k"], rec["wall_cap"]["region_size_max_um"]), (1, c[0]))
        self.assertEqual(rec["wall_cap"]["retry"], {"wall_end_extent_um": bound, "after": "every rung refused in plane"})
        self.assertEqual([(r["k"], "wall_end_extent_um" in r) for r in rec["wall_cap"]["refused"]],
                         [(1, False), (2, False), (3, False)])

    def test_the_window_is_cleared_before_every_rung_after_the_first_and_before_the_retrys_first(self):   # MINORS 217
        ends, seen = [], []
        with mock.patch.object(build, "clear_window", side_effect=lambda d: seen.append((len(ends), ends[-1]))):
            rec, caps, _ = walk([(["WALL-EXTENT"], ["axis_xy"])] * 3 + [([], [])], ends=ends)
        bound = recipe.WALL_DZ_MAX_R * synth.R
        self.assertEqual((rec["built"], ends), (True, [None] * 3 + [bound]))
        self.assertEqual(seen, [(1, None), (2, None), (3, None)])   # (the builds made before the clear, the last one's bound)

    def test_a_z_refusal_or_another_gate_in_the_first_walk_is_never_retried(self):
        for fails, ext in ((["WALL-EXTENT"], ["z"]), (["G7"], [])):
            ends = []
            rec, caps, _ = walk([(["WALL-EXTENT"], ["axis_xy"])] * 2 + [(fails, ext)], ends=ends)
            self.assertEqual((rec["built"], len(caps), ends, rec["wall_cap"]["k"]), (False, 3, [None] * 3, 3))
            self.assertNotIn("retry", rec["wall_cap"])

    def test_the_depth_ladder_decides_first(self):
        rec, caps, asked = walk([(["NO-MESH"], "DEPTH"), ([], [])])
        c1 = recipe.wall_cap_um(1, synth.R)
        self.assertEqual((rec["built"], caps, asked), (True, [c1, c1], [3.0, 3.5]))   # the next depth, the first cap rung
        self.assertEqual((rec["depth"]["z_keep_R"], rec["wall_cap"]["k"]), (3.5, 1))
        self.assertEqual(set(rec["depth"]["refused"][0]), {"tag", "error", "z_keep_R"})   # today's walk: no retry named

    def test_a_depth_refusal_met_in_the_wall_end_retry_names_the_retry_on_its_row(self):
        """MINORS 216 (BF-R20): every rung refused in plane, the retry's first rung refused at the depth: the next depth walks
        main's ladder first (its first rung builds, no bound, no retry); the depth-refusal row carries the bound and the
        retry's name."""
        ends, bound = [], recipe.WALL_DZ_MAX_R * synth.R
        rec, caps, asked = walk([(["WALL-EXTENT"], ["axis_xy"])] * 3 + [(["NO-MESH"], "DEPTH"), ([], [])], ends=ends)
        self.assertEqual((rec["built"], ends, asked), (True, [None] * 3 + [bound, None], [3.0] * 4 + [3.5]))
        self.assertNotIn("retry", rec["wall_cap"])
        row = rec["depth"]["refused"][0]
        self.assertEqual((row["z_keep_R"], row["retry"], row["wall_end_extent_um"]), (3.0, ["wall_cap.retry"], bound))
        self.assertNotIn("wall_row_um", row)

    def test_no_ladder_no_cap(self):
        rec, caps, _ = walk([([], [])], ladder=None)
        self.assertEqual((rec["built"], caps, "wall_cap" in rec), (True, [None], False))

    def test_a_wall_extent_failure_without_its_gate_record_is_a_fault_never_the_ladders_end(self):
        """P10BC-R169b: the walk reads the extents of a mesh failing WALL-EXTENT from its gate record (build.readings):
        absent, it is a lost file (an OSError), never 'no in-plane reading' (which would end the ladder NOT-BUILT)."""
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(build.readings(d, "base"), {"tag": "base"})   # a mesh the gates never read: no record
            self.assertRaises(FileNotFoundError, build.readings, d, "base", True)
        self.assertRaises(FileNotFoundError, walk, [(["WALL-EXTENT"], ["axis_xy"])], lose=True)   # the walk's own read
        self.assertEqual(walk([(["G7"], [])], lose=True)[0]["number"]["word"], "G7")   # another gate: its word stands


class JobLine(unittest.TestCase):
    def test_the_15th_token_only_with_a_cap_after_every_token_before_it(self):
        line_of = test_row_law.line_of
        self.assertEqual(line_of(z_interval_max_um=1.9, region_size_max_um=1.3435)[8:],
                         ["0", "0", "today", "NaN", "NaN", "1.9", "1.3435"])
        self.assertEqual(len(line_of(z_interval_max_um=1.9)), 14)   # no cap: the line as before
        with self.assertRaises(ValueError):
            line_of(region_size_max_um=1.3435)                       # the 15th follows the 14th

    def test_the_16th_token_only_with_a_wall_end_bound_after_every_token_before_it(self):   # BF-R11, R14
        line_of = test_row_law.line_of
        self.assertEqual(line_of(z_interval_max_um=1.9, region_size_max_um=1.3435, wall_end_extent_um=1.9)[8:],
                         ["0", "0", "today", "NaN", "NaN", "1.9", "1.3435", "1.9"])
        self.assertEqual(len(line_of(z_interval_max_um=1.9, region_size_max_um=1.3435)), 15)   # none: today's line
        with self.assertRaises(ValueError):
            line_of(z_interval_max_um=1.9, wall_end_extent_um=1.9)   # the 16th follows the 15th

    def test_attempt_level_and_recheck_carry_the_workers_rung(self):
        w = test_row_law.KeywordWorker()
        w.region_size_max_um = 0.95
        a = build.mesh.attempt(w, None, "/nonexistent", "base", recipe.RECIPES["base"], 1.9)
        L = build.level(w, None, "/nonexistent", "cr2", (0.005, 0.25, 0.25, 0.5), "base", 1.9)
        self.assertEqual((a["region_size_max_um"], L["region_size_max_um"]), (0.95, 0.95))
        self.assertEqual([kw["region_size_max_um"] for _, kw in w.calls], [0.95, 0.95])
        self.assertEqual(build.records.job_keywords(a), {"z_interval_max_um": 1.9, "region_size_max_um": 0.95})
        w0 = test_row_law.KeywordWorker()
        a0 = build.mesh.attempt(w0, None, "/nonexistent", "base", recipe.RECIPES["base"], 1.9)
        self.assertEqual(("region_size_max_um" in a0, w0.calls[0][1].get("region_size_max_um", "absent")), (False, "absent"))
        self.assertEqual(("wall_end_extent_um" in a0, w0.calls[0][1].get("wall_end_extent_um", "absent")), (False, "absent"))

    def test_attempt_level_and_recheck_carry_the_workers_wall_end_bound(self):   # BF-R11, R14
        w = test_row_law.KeywordWorker()
        w.region_size_max_um, w.wall_end_extent_um = 0.95, 1.9
        a = build.mesh.attempt(w, None, "/nonexistent", "base", recipe.RECIPES["base"], 1.9)
        L = build.level(w, None, "/nonexistent", "cr2", (0.005, 0.25, 0.25, 0.5), "base", 1.9)
        self.assertEqual((a["wall_end_extent_um"], L["wall_end_extent_um"]), (1.9, 1.9))
        self.assertEqual([kw["wall_end_extent_um"] for _, kw in w.calls], [1.9, 1.9])
        self.assertEqual(build.records.job_keywords(a), {"z_interval_max_um": 1.9, "region_size_max_um": 0.95,
                                                          "wall_end_extent_um": 1.9})


@unittest.skipUnless(mesher_env.READY, mesher_env.WHY)
class CapLadderOnTheMesher(unittest.TestCase):   # P10BC-R100: the ladder walked on a synthetic model whose first rung fails
    def test_a_first_rung_failing_in_plane_walks_to_a_rung_that_builds(self):
        from devcut import cut, gates, localdev

        # k = -40: a cap of 2^20 R, above the mesher's 30 um (today's mesh: its top face's in-plane extent 5.8 R fails);
        # k = 2 builds (0.68 R; the recipe's k = 1 reads 1.003 R on this model, too near the bound for a test's rung)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(gates, "main", side_effect=wall_only_gate), \
                mock.patch.object(recipe, "DEPTH_LADDER_R", (3.0,)), mock.patch.object(recipe, "WALL_CAP_LADDER_K", (-40, 2)):
            cut.cut_problem(localdev.Device(synth.device()), synth.problem(), d, "cap")
            rec = build.build_model(d, synth.R, "PLAIN", list(recipe.PROFILE_OF_RECORD), ())
        c = rec["wall_cap"]
        self.assertEqual((rec["built"], c["k"], c["region_size_max_um"]), (True, 2, recipe.wall_cap_um(2, synth.R)))
        self.assertEqual([(r["k"], [m["tag"] for m in r["meshes"]]) for r in c["refused"]], [(-40, ["base"])])
        self.assertGreater(c["refused"][0]["meshes"][0]["axis_xy_R"], 1.0)
        w = c["extents"]["base"]
        self.assertTrue(w["axis_xy_R"] <= 1.0 and w["longest_z_R"] <= 1.0 and w["failed_extents"] == [], w)
        self.assertEqual(rec["base"]["attempts"][0]["region_size_max_um"], recipe.wall_cap_um(2, synth.R))

    def test_every_rung_refused_is_retried_with_the_bound_on_the_mesher(self):
        """BF-R11, R14: the one rung k = -40 refused in plane (the top face, not a wall end: the retry cannot cure it): the
        same rung again with the wall-end bound, the 16th token parsed by the real worker (its own record names it)."""
        from devcut import cut, localdev

        bound = recipe.WALL_DZ_MAX_R * synth.R
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "main", side_effect=wall_only_gate), \
                mock.patch.object(recipe, "DEPTH_LADDER_R", (3.0,)), mock.patch.object(recipe, "WALL_CAP_LADDER_K", (-40,)):
            cut.cut_problem(localdev.Device(synth.device()), synth.problem(), d, "cap")
            rec = build.build_model(d, synth.R, "PLAIN", list(recipe.PROFILE_OF_RECORD), ())
        c = rec["wall_cap"]
        self.assertEqual((rec["built"], rec["cause"], c["k"]), (False, "WALL-EXTENT", None))
        self.assertEqual([(r["k"], r.get("wall_end_extent_um")) for r in c["refused"]], [(-40, None), (-40, bound)])
        self.assertEqual(c["retry"], {"wall_end_extent_um": bound, "after": "every rung refused in plane"})
        a = rec["base"]["attempts"][0]
        self.assertEqual((a["wall_end_extent_um"], a["mesh"]["wall_end_extent_um"]), (bound, bound))

    def test_the_retrys_rung_meshes_with_its_cap_on_the_16_token_line(self):   # MINORS 217 (BF-R20, review MINOR-3)
        """the first walk's one rung k = 2 (a cap that acts: 0.68 R) read as refused in plane (planted); the retry's same rung
        meshed by the real worker and gated by the real WALL-EXTENT: the mesher's own record of the 16-token line names the
        rung's cap and the bound, and the cap acts (the in-plane extent within the bound, 5.8 R without a cap)."""
        from devcut import cut, localdev

        def first_walk_refused(d, tag, dev, R):
            with open(os.path.join(d, "mesh-%s.json" % tag)) as f:
                if "wall_end_extent_um" in json.load(f):   # a mesh of the retry: the real gate
                    return wall_only_gate(d, tag, dev, R)
            res = dict(wall(["axis_xy"]), failed=["WALL-EXTENT"], **{"pass": False})
            with open(os.path.join(d, "gates-%s.json" % tag), "w") as f:
                json.dump(res, f)
            return res

        bound, cap = recipe.WALL_DZ_MAX_R * synth.R, recipe.wall_cap_um(2, synth.R)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "main", side_effect=first_walk_refused), \
                mock.patch.object(recipe, "DEPTH_LADDER_R", (3.0,)), mock.patch.object(recipe, "WALL_CAP_LADDER_K", (2,)):
            cut.cut_problem(localdev.Device(synth.device()), synth.problem(), d, "cap")
            rec = build.build_model(d, synth.R, "PLAIN", list(recipe.PROFILE_OF_RECORD), ())
        c, a = rec["wall_cap"], rec["base"]["attempts"][0]
        self.assertEqual((rec["built"], c["k"], c["retry"]["wall_end_extent_um"]), (True, 2, bound))
        self.assertEqual((a["mesh"]["region_size_max_um"], a["mesh"]["wall_end_extent_um"]), (cap, bound))
        self.assertTrue(c["extents"]["base"]["axis_xy_R"] <= 1.0, c["extents"]["base"])
