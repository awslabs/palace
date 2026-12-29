# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""NL-R7 THE ROW LAW (the nested-levels lane's keyword row_law and its held vertex ladder, ported from its copy, commits
6817394, 624f5d0, b3f3a89): the worker's job line carries the law (11th field) and the ladder's r (12th) only when not
today's; every attempt of a cut outside the junction-gap class meshes nested rows with the ladder at the attempt's own r,
the junction-gap class today's rows (its recipe is open, NL-R9); a corner level keeps the passing attempt's law with the
ladder held at that attempt's r; the attempt and level records carry both."""
import io
import json
import os
import sys
import tempfile
import threading
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, mesh, recipe  # noqa: E402

R = 1.9


class Stdin:
    def __init__(self, w):
        self.w, self.lines = w, []

    def write(self, s):
        self.lines.append(s)

    def flush(self):
        self.w.seen = True  # the job's DONE line at once (the worker's own record: mesh.Worker._read)
        self.w.done.set()


class Proc:
    def __init__(self, w):
        self.stdin = Stdin(w)

    def poll(self):
        return None


def line_of(**kw):
    """the real mesh.Worker.job's line for a base-recipe job with keywords KW (no process: its stdin captured)."""
    w = mesh.Worker(io.StringIO())
    w.done, w.p = threading.Event(), None
    w.p = Proc(w)
    assert w.job("D", "base", recipe.RECIPES["base"], 5.0, **kw) == "DONE"
    return w.p.stdin.lines[0].split()


class KeywordWorker:
    gmsh = {}
    region_size_max_um = None   # P10BC-R100: no cap rung (mesh.Worker's default)
    wall_end_extent_um = None   # BF-R11, R14: no wall-end bound (mesh.Worker's default)
    far = None   # the far recipe: none (mesh.Worker's default)
    join_next_seeds, first_failure, gated = (), None, mesh.Worker.gated   # the seed way's rule (mesh.Worker's defaults)

    def __init__(self):
        self.calls = []

    def job(self, d, tag, numbers, timeout, gap_stations=False, **kw):
        self.calls.append((tag, kw))
        return "TIMEOUT"


class RowLaw(unittest.TestCase):
    def test_the_job_line_carries_the_law_and_the_ladder_only_when_not_todays(self):
        self.assertEqual(len(line_of()), 8)
        self.assertEqual(line_of(vertex_zones=True)[8:], ["1"])
        self.assertEqual(line_of(capped_cell_width=True)[8:], ["0", "1"])
        self.assertEqual(line_of(row_law="nested", vertex_ladder_um=0.01)[8:], ["0", "0", "nested", "0.01"])
        self.assertEqual(line_of(vertex_zones=True, row_law="nested", vertex_ladder_um=0.005)[8:],
                         ["1", "0", "nested", "0.005"])

    def test_the_law_of_record_and_the_open_class(self):
        self.assertEqual((recipe.ROW_LAW, recipe.row_law(False), recipe.row_law(True)), ("nested", "nested", "today"))

    def test_every_attempt_takes_the_law_with_the_ladder_at_its_own_r(self):
        w = KeywordWorker()
        got = [mesh.attempt(w, None, "/nonexistent", tag, recipe.RECIPES[tag], R, row_law=law)
               for tag, law in (("base", "nested"), ("half", "nested"), ("base", "today"))]
        self.assertEqual(w.calls, [("base", {"row_law": "nested", "vertex_ladder_um": 0.01, "z_interval_max_um": 1.9}),
                                   ("half", {"row_law": "nested", "vertex_ladder_um": 0.005, "z_interval_max_um": 1.9}), ("base", {"z_interval_max_um": 1.9})])
        self.assertEqual([(a["row_law"], a["vertex_ladder_um"]) for a in got],
                         [("nested", 0.01), ("nested", 0.005), ("today", None)])

    def test_a_level_passes_the_law_through_and_records_it(self):
        w = KeywordWorker()
        a = build.level(w, None, "/nonexistent", "cr2", (0.005, 0.25, 0.25, 0.5), "base", R, row_law="nested",
                        vertex_ladder_um=0.01)
        b = build.level(w, None, "/nonexistent", "cr2", (0.005, 0.25, 0.25, 0.5), "base", R)
        self.assertEqual(w.calls, [("cr2", {"row_law": "nested", "vertex_ladder_um": 0.01, "z_interval_max_um": 1.9}), ("cr2", {"z_interval_max_um": 1.9})])
        self.assertEqual([(x["row_law"], x["vertex_ladder_um"]) for x in (a, b)], [("nested", 0.01), ("today", None)])

    def test_the_fake_worker_build_holds_the_ladder_at_the_passing_attempts_r(self):
        """build_model's corner levels after a nested base attempt at r = 0.01 um: cr2 (r/2) and cr4 (r/4) take the
        law and the ladder held at 0.01 um."""
        calls = []

        def level(w, dev, d, tag, numbers, from_tag, R, gap_stations=False, vertex_zones=False, capped_cell_width=False,
                  **kw):
            calls.append((tag, numbers[0], kw))
            return {"tag": tag, "gates": {"pass": True, "failed": []}}
        a0 = {"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5], "gap_stations": False, "row_law": "nested",
              "vertex_ladder_um": 0.01, "gates": {"pass": True, "failed": []}}
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
                mock.patch.object(build.mesh, "Worker") as worker, mock.patch.object(build.window, "main"), \
                mock.patch.object(build.mesh, "base_and_retry", return_value={"final": "PASS", "final_tag": "base",
                                                                              "attempts": [a0]}), \
                mock.patch.object(build, "level", side_effect=level), \
                mock.patch.object(build.records, "lock_check", return_value={}):
            worker.return_value.gmsh = {}
            os.makedirs(os.path.join(d, "mesh", "w0000"))
            with open(os.path.join(d, "mesh", "w0000", "facts.json"), "w") as f:
                json.dump({"planes": []}, f)
            build.build_model(d, R, "SINGLE_VERTEX", list(recipe.PROFILE_OF_RECORD), levels=("cr2", "cr4"))
        held = {"row_law": "nested", "vertex_ladder_um": 0.01}
        self.assertEqual(calls, [("cr2", 0.005, held), ("cr4", 0.0025, held)])

    def test_the_recheck_remakes_every_mesh_at_its_recorded_law_ladder_and_keywords(self):
        """devcut.records.recheck calls the worker as the build did: a nested base at its ladder, a today's attempt with
        none, a vertex-zone level with the held ladder, a gap field (the real proof's m5684: a recheck at today's law
        made both nested thick meshes DIFFER)."""
        steps = {"base": {"attempts": [
            {"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5], "mesh_status": "DONE", "row_law": "nested", "vertex_ladder_um": 0.01},
            {"tag": "gapgrade", "recipe": [0.01, 0.25, 0.25, 0.5], "mesh_status": "DONE", "gap_stations": True, "row_law": "today",
             "vertex_ladder_um": None, "gap_field": 1.0}]}, "meshes": {}, "levels": [
            {"tag": "cr2", "recipe": [0.005, 0.25, 0.25, 0.5], "mesh_status": "DONE", "row_law": "nested", "vertex_ladder_um": 0.01,
             "vertex_zones": True}, {"tag": "cr4", "recipe": [0.0025, 0.25, 0.25, 0.5], "mesh_status": "FAIL"}]}
        w = KeywordWorker()
        w.stop = lambda: None
        with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh, "Worker", return_value=w):
            os.makedirs(os.path.join(d, "mesh", "w0000"))
            with open(os.path.join(d, "build.json"), "w") as f:
                json.dump(steps, f)
            build.records.recheck(d)
        self.assertEqual(w.calls, [("base", {"row_law": "nested", "vertex_ladder_um": 0.01}), ("gapgrade", {"gap_field": 1.0}),
                                   ("cr2", {"vertex_zones": True, "row_law": "nested", "vertex_ladder_um": 0.01})])


if __name__ == "__main__":
    unittest.main()
