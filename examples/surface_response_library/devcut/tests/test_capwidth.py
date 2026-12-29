# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10b-3 RULE CAPPED-CELL-WIDTH (devcut.capwidth; lane idv2-p10b3 FIX-NOTE s.10b): the one retry where G1 alone failed
on the thick mesh alone, at the base and at a corner level, with the thick mesher's keyword capped_cell_width."""
import itertools
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build, capwidth, mesh, recipe  # noqa: E402

R = 1.9


def gates_record(failed, thick=True, thin=True):
    return {"failed": failed, "G1": {"thick": {"pass": thick}, "thin": {"pass": thin}}}


class TheTrigger(unittest.TestCase):
    def test_g1_alone_on_the_thick_mesh_alone(self):
        self.assertTrue(capwidth.thick_only_g1(gates_record(["G1"], thick=False)))
        self.assertFalse(capwidth.thick_only_g1(gates_record(["G1"], thick=False, thin=False)))  # the thin fails too
        self.assertFalse(capwidth.thick_only_g1(gates_record(["G1", "G7"], thick=False)))
        self.assertFalse(capwidth.thick_only_g1(gates_record(["G7"])))

    def test_retry_fires_reads_the_gate_record_of_the_tag(self):
        """the record absent (a lost file after a G1 the gates wrote) is an OSError, never 'no retry' (P10BC-R169b)."""
        for rec, fires in ((gates_record(["G1"], thick=False), True), (gates_record(["G1"], thick=False, thin=False),
                                                                        False)):
            with tempfile.TemporaryDirectory() as d:
                with open(os.path.join(d, "gates-cr2.json"), "w") as f:
                    json.dump(rec, f)
                self.assertEqual(capwidth.retry_fires(d, "cr2"), fires)
                self.assertRaises(FileNotFoundError, capwidth.retry_fires, d, "base")

    def test_the_retry_tag(self):
        self.assertEqual(recipe.retry_tag(["G1"], False, False, True), "capwidth")
        self.assertIsNone(recipe.retry_tag(["G1"], False, False, False))  # not fired: no retry, as before
        self.assertEqual(recipe.retry_tag(["G7"], False, True, True), "vzone")
        self.assertEqual(recipe.retry_tag(["G1", "G7"], False, False, True), None)
        self.assertEqual(recipe.numbers({"planes": []}, "capwidth"), recipe.numbers({"planes": []}, "base"))


class JobLine(unittest.TestCase):
    def test_the_tenth_token_only_when_on(self):
        lines = []
        for vz, cw in ((False, False), (False, True), (True, True)):
            w = mesh.Worker.__new__(mesh.Worker)
            w.p, w.done = mock.Mock(), mock.Mock()
            w.p.poll.return_value = None
            w.done.wait.side_effect = lambda t: setattr(w, "seen", True) or True   # the worker's DONE line
            kw = {"capped_cell_width": True} if cw else {}
            self.assertEqual(w.job("/d", "cr2", (0.005, 0.25, 0.25, 0.5), 1.0, vertex_zones=vz, **kw), "DONE")
            lines.append(w.p.stdin.write.call_args[0][0])
        self.assertEqual(lines[0], "/d cr2 0.005 0.25 0.25 0.5 %r 0\n" % recipe.VERTEX_COLUMN_Z_RATIO)  # today's line
        self.assertEqual(lines[1], lines[0][:-1] + " 0 1\n")
        self.assertEqual(lines[2], lines[0][:-1] + " 1 1\n")


def levels_of(base_tag, level_failed, fires=True):
    """the corner levels build_model makes after a passing BASE_TAG attempt, the worker mocked: each level's first mesh
    fails LEVEL_FAILED (one with the keyword passes); returns [(the calls' capped_cell_width)], the levels, built."""
    calls = []

    def level(w, dev, d, tag, numbers, from_tag, R, gap_stations=False, vertex_zones=False, capped_cell_width=False):
        calls.append(capped_cell_width)
        failed = [] if capped_cell_width else list(level_failed)
        return {"tag": tag, "gates": {"pass": not failed, "failed": failed}}
    a0 = {"tag": base_tag, "recipe": [0.01, 0.25, 0.25, 0.5], "gap_stations": False, "gates": {"pass": True, "failed": []}}
    if base_tag == "capwidth":
        a0["capped_cell_width"] = True
    base = {"final": "PASS", "final_tag": base_tag, "attempts": [a0]}
    with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
            mock.patch.object(build.mesh, "Worker") as worker, mock.patch.object(build.window, "main"), \
            mock.patch.object(build.mesh, "base_and_retry", return_value=base), \
            mock.patch.object(build, "level", side_effect=level), \
            mock.patch.object(build.capwidth, "retry_fires", return_value=fires) as rf, \
            mock.patch.object(build.records, "lock_check", return_value={}):
        worker.return_value.gmsh = {}
        rec = build.build_model(d, R, "PLAIN", list(recipe.PROFILE_OF_RECORD))
    return calls, rec["levels"], rf.call_count, rec["built"]


class LevelRetry(unittest.TestCase):
    def test_a_level_failing_g1_alone_takes_the_keyword_once(self):
        calls, levels, nrf, built = levels_of("base", ["G1"])
        self.assertEqual((calls, nrf, built), ([False, True], 1, True))
        self.assertEqual((levels[0]["first"]["gates"]["failed"], levels[0]["gates"]["pass"]), (["G1"], True))

    def test_not_fired_or_another_failure_ends_the_model_as_before(self):
        for failed, fires in ((["G1"], False), (["G8"], True), (["G1", "G7"], True)):
            calls, levels, nrf, built = levels_of("base", failed, fires)
            self.assertEqual((calls, built, "first" in levels[0]), ([False], False, False))

    def test_the_levels_of_a_capwidth_attempt_keep_the_keyword(self):
        calls, levels, nrf, built = levels_of("capwidth", ["G1"])
        self.assertEqual((calls, nrf, built), ([True], 0, True))


class BaseRetry(unittest.TestCase):
    def test_the_base_failing_g1_alone_on_the_thick_mesh_alone_is_retried_with_the_keyword(self):
        for thin, want in ((True, ["base", "capwidth"]), (False, ["base"])):
            tags = []

            def attempt(w, dev, d, tag, numbers, R, row_law="today", gap_field=None):
                tags.append(tag)
                self.assertEqual(row_law, "nested")  # NL-R7: the base and its retry under the row law of record
                if tag == "base":
                    with open(os.path.join(d, "gates-base.json"), "w") as f:
                        json.dump(gates_record(["G1"], thick=False, thin=thin), f)
                    return {"tag": tag, "gates": {"pass": False, "failed": ["G1"]}}
                return {"tag": tag, "gates": {"pass": True, "failed": []}}
            with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh, "attempt", side_effect=attempt), \
                    mock.patch.object(mesh.jgap, "junction_gap_class", return_value={"class": False}):
                for name in ("facts.json", "pset-thick.json"):
                    with open(os.path.join(d, name), "w") as f:
                        json.dump({"planes": []}, f)
                rec = mesh.base_and_retry(mock.Mock(far=None), None, d, R)   # today's recipe: no far form
            self.assertEqual((tags, rec["final"], rec.get("capped_cell_width", False)),
                             (want, "PASS" if thin else "FAIL", thin))


class RecordingWorker:
    """a fake mesh.Worker for the real build.level: records each job's keywords, meshes nothing (ends TIMEOUT)."""
    gmsh = {}
    region_size_max_um = None   # P10BC-R100: no cap rung (mesh.Worker's default)
    wall_end_extent_um = None   # BF-R11, R14: no wall-end bound (mesh.Worker's default)
    far = None   # the far recipe: none (mesh.Worker's default)
    join_next_seeds, first_failure, gated = (), None, mesh.Worker.gated   # the seed way's rule (mesh.Worker's defaults)

    def __init__(self):
        self.jobs = []

    def job(self, d, tag, numbers, timeout, **kw):
        self.jobs.append(kw)
        return "TIMEOUT"


class LevelForwarding(unittest.TestCase):
    def test_the_real_level_sends_each_keyword_exactly_when_asked_and_records_what_it_sent(self):
        for gs, vz, cw in itertools.product((False, True), repeat=3):
            w = RecordingWorker()
            with tempfile.TemporaryDirectory() as d:
                rec = build.level(w, None, d, "cr2", recipe.RECIPES["half"], "base", R, gs, vertex_zones=vz,
                                  capped_cell_width=cw)
            sent = dict({"gap_stations": gs}, **({"vertex_zones": True} if vz else {}),
                        **({"capped_cell_width": True} if cw else {}),
                        z_interval_max_um=recipe.WALL_DZ_MAX_R * R)   # P10BC-R85 (2): the wall bound in every level
            self.assertEqual(w.jobs, [sent])  # each keyword exactly when asked; none extra when off
            for k in ("gap_stations", "vertex_zones", "capped_cell_width"):
                self.assertEqual(bool(rec.get(k)), bool(sent.get(k)), k)  # the record says what was sent


if __name__ == "__main__":
    unittest.main()
