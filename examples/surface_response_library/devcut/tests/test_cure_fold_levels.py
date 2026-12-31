# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE CUT'S CURE AT A JOINT, ONE ANSWER AN END AT EVERY LEVEL OF A MODEL: every level takes the r of the attempt it is made
from for the cure's fold (mesh.attempt sets it; Worker.job's 19th token where it is not the ladder's r; the recheck
re-makes it from the build record); build.json far.cure lists the fold form's ends once (at_vertex)."""
import json
import os
import tempfile
import unittest
from unittest import mock

from devcut import build, mesh, records

BASE, HALF = (0.01, 0.25, 0.25, 0.5), (0.005, 0.125, 0.125, 0.25)
FAR = {"form": "law", "ends": "/m/slot-ends.json"}


def line(numbers, **kw):
    """the job line Worker.job writes for NUMBERS and KW (a worker that answers DONE)"""
    w = mesh.Worker.__new__(mesh.Worker)
    w.p, w.done = mock.Mock(), mock.Mock()
    w.p.poll.return_value = None
    w.done.wait.side_effect = lambda t: setattr(w, "seen", True) or True
    assert w.job("/d", "cr2", numbers, 1.0, z_interval_max_um=1.9, far_form="law", cure_ends="/m/e.json", **kw) == "DONE"
    return w.p.stdin.write.call_args[0][0]


class TestTheNineteenthToken(unittest.TestCase):
    def test_written_only_where_the_attempt_s_r_is_not_the_ladder_s(self):
        plain = line(HALF)
        self.assertTrue(plain.endswith(" law /m/e.json\n"))
        self.assertEqual(line(HALF, cure_r_um=0.01), plain[:-1] + " 0.01\n")   # a level whose ladder is not held
        self.assertEqual(line(BASE, cure_r_um=0.01), line(BASE))                 # the base: its own r
        held = dict(row_law="nested", vertex_ladder_um=0.01)
        self.assertEqual(line(HALF, cure_r_um=0.01, **held), line(HALF, **held))   # the held ladder is the base's r
        self.assertEqual(line(HALF, cure_r_um=None), plain)


class TestTheAttemptsRAtEveryLevel(unittest.TestCase):
    def run_step(self, fn):
        w = mock.Mock(far=dict(FAR), region_size_max_um=None, wall_end_extent_um=None)

        def record(w_, job, d, tag):
            job()
            return "NO-WORKER", {}, None
        with mock.patch.object(mesh, "mesher_record", record):
            fn(w)
        return w

    def test_the_attempt_sets_it_and_its_levels_carry_it(self):
        w = self.run_step(lambda w: mesh.attempt(w, {}, "/d", "base", BASE, 1.9))
        self.assertEqual(w.far["cure_r_um"], 0.01)
        self.assertEqual(w.job.call_args.kwargs["cure_r_um"], 0.01)
        w2 = self.run_step(lambda w: (w.far.update(cure_r_um=0.01),
                                      build.level(w, {}, "/d", "cr2", HALF, "base", 1.9)))
        self.assertEqual(w2.job.call_args.kwargs["cure_r_um"], 0.01)   # the finer level reads the base's r

    def test_the_recheck_re_makes_a_level_with_its_attempt_s_r(self):
        step = {"tag": "cr2", "from_tag": "base", "recipe": list(HALF), "far_form": "law", "cure_ends": "/m/e.json"}
        self.assertEqual(records.job_keywords(step, 0.01)["cure_r_um"], 0.01)
        self.assertNotIn("cure_r_um", records.job_keywords(step))
        with tempfile.TemporaryDirectory() as m:
            os.makedirs(os.path.join(m, "mesh", "w0000"))
            b = {"base": {"attempts": [{"tag": "base", "recipe": list(BASE), "mesh_status": "DONE", "far_form": "law",
                                        "cure_ends": "/m/e.json"}]}, "levels": [dict(step, mesh_status="DONE")],
                 "meshes": {}}
            with open(os.path.join(m, "build.json"), "w") as f:
                json.dump(b, f)
            seen = []
            fake = mock.Mock()
            fake.job.side_effect = lambda d, tag, r, t, **kw: seen.append((tag, kw.get("cure_r_um"))) or "FAILED"
            with mock.patch.object(mesh, "Worker", return_value=fake):
                try:
                    records.recheck(m)
                except Exception:   # noqa: BLE001  (the rest of the recheck reads meshes this case does not make)
                    pass
            self.assertEqual(seen, [("base", 0.01), ("cr2", 0.01)])


class TestTheRecordOnce(unittest.TestCase):
    def test_a_fold_form_end_once_over_the_meshes(self):
        u = {"x": 1.0, "y": 0.0, "distance_um": 0.006, "vertex": [1.0, 0.006], "fold_bound_um": 0.01}
        cure = lambda mesh_name: {"ends": 1, "matched": 0, "unmatched": 1, "unmatched_ends": [u]}
        with tempfile.TemporaryDirectory() as d:
            ends = os.path.join(d, "slot-ends.json")
            with open(ends, "w") as f:
                json.dump({"ends": [[1.0, 0.0]]}, f)
            for tag in ("base", "cr2"):
                with open(os.path.join(d, "thick-%s.json" % tag), "w") as f:
                    json.dump({"band": {"cure": cure(tag)}}, f)
            out = build.cure_record(d, ends, [{"tag": "base", "mesh_status": "DONE"}, {"tag": "cr2", "mesh_status": "DONE"}])
        self.assertEqual(out["unmatched"], 2)
        self.assertEqual(out["at_vertex"], [{k: u[k] for k in ("x", "y", "vertex", "distance_um", "fold_bound_um")}])
        with tempfile.TemporaryDirectory() as d:   # an end off metal alone (a build without a fold): no at_vertex key
            ends = os.path.join(d, "slot-ends.json")
            with open(ends, "w") as f:
                json.dump({"ends": [[2.0, 3.0]]}, f)
            with open(os.path.join(d, "thick-base.json"), "w") as f:
                json.dump({"band": {"cure": {"ends": 1, "matched": 0, "unmatched": 1,
                                              "unmatched_ends": [{"x": 2.0, "y": 3.0, "distance_um": 3.0}]}}}, f)
            out = build.cure_record(d, ends, [{"tag": "base", "mesh_status": "DONE"}])
        self.assertEqual(sorted(out), ["ends", "ends_per_mesh", "matched", "meshes", "shortest_interval_um", "unmatched",
                                       "unmatched_ends", "without_record"])


if __name__ == "__main__":
    unittest.main()
