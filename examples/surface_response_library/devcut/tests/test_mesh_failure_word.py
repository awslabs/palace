# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""BF-R12, BF-R18 (a): THE SAME MESHER FAILURE READS THE SAME WORD ON EVERY ROUTE. A leg the mesher's own record reports
failed (the same text twice, in two worker processes) ends its attempt or level NOT-BUILT by NO-MESH: no file of that leg is
read after it (the junction-gap class's gap count of an attempt; the gates of a level whose thin leg failed), so the prepare
ends with a word, never a fault. The worker is a hand-made fake that writes the mesher's record (no mesh is made)."""
import errno
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, mesh, prepare, recipe  # noqa: E402

R = 1.9
NUMBERS = (0.01, 0.25, 0.25, 0.5)
BAND = "Band quad at (1.0, 2.0) is not strictly convex (partition 4); the fronts collide (quad (1.0, 2.0), (1.1, 2.0))"


class RecordWorker:
    """a mesh worker whose every job writes the mesher's record mesh-TAG.json with LEGS ({side: error text or None}) and an
    empty mesh file for each leg that is ok (a two-plane thick leg: PER_PLANE, its plane L1's text); ends DONE."""
    region_size_max_um, wall_end_extent_um, join_front, far = None, None, False, None
    join_seed, join_next_seeds = None, ()   # today's ways (no seed set, none left)
    first_failure, gated = None, mesh.Worker.gated   # the seed way's rule, as mesh.Worker keeps it

    def __init__(self, legs, per_plane=False):
        self.legs, self.per_plane, self.gmsh, self.jobs, self.stops = legs, per_plane, {}, 0, 0

    def job(self, d, tag, numbers, timeout, gap_stations=False, **kw):
        self.jobs += 1
        rec = {s: {"ok": e is None, "error": e, "wall_s": 1.0, "hwm_mb": 1.0} for s, e in self.legs.items()}
        if self.per_plane:
            rec["thick"]["per_plane"] = True
            if self.legs["thick"] is None:   # both planes meshed: the join makes thick-TAG.msh2
                open(os.path.join(d, "thick-%s-plane-L1.msh2" % tag), "w").close()
            else:
                rec["thick"]["error"] = "L1: " + self.legs["thick"]
        for s, e in self.legs.items():
            if e is None and not (s == "thick" and self.per_plane):
                open(os.path.join(d, "%s-%s.msh2" % (s, tag)), "w").close()
        with open(os.path.join(d, "mesh-%s.json" % tag), "w") as f:
            json.dump(rec, f)
        return "DONE"

    def stop(self):
        self.stops += 1


def folder(d):
    """the cut's facts and thick polygon set the gates read first (a hand-made one-plane cut; one gap box)."""
    with open(os.path.join(d, "facts.json"), "w") as f:
        json.dump({"id": 7}, f)
    with open(os.path.join(d, "pset-thick.json"), "w") as f:
        json.dump({"Planes": [], "LocalSizes": [{"Plane": "L1", "Gap": 0.12, "Size": 0.03, "Box": [0, 0, 1, 1]}]}, f)


class AttemptOfTheClass(unittest.TestCase):
    def test_a_plane_refused_by_the_mesher_twice_reads_no_mesh_and_no_gap_count(self):
        w = RecordWorker({"thick": BAND, "thin": None}, per_plane=True)
        with tempfile.TemporaryDirectory() as d:
            folder(d)
            rec = mesh.attempt(w, None, d, "base", NUMBERS, R, gap_field="fixed")   # rb3d-r00441's form: a fault before
        self.assertEqual(rec["gates"], {"pass": False, "failed": ["NO-MESH"]})
        self.assertNotIn("gap_counts", rec)
        self.assertEqual((w.jobs, rec["mesh_repeat"]["first"], rec["mesh_repeat"]["second"]),
                         (2, {"thick": "L1: " + BAND}, {"thick": "L1: " + BAND}))
        b = {"base": {"final": "FAIL", "attempts": [rec]}, "levels": []}
        self.assertEqual((build.cause(b), prepare.no_mesh_unproved(b)), ("r:NO-MESH", False))   # the word, proved

    def test_a_thick_mesh_the_record_holds_still_takes_its_gap_count(self):
        w = RecordWorker({"thick": None, "thin": None})
        with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh.gates, "main", return_value={
                "pass": False, "failed": ["G4"]}), mock.patch.object(mesh.jgap, "gap_counts", return_value=["N2"]) as gc:
            folder(d)
            rec = mesh.attempt(w, None, d, "base", NUMBERS, R, gap_field="fixed")
        self.assertEqual((rec["gates"]["failed"], rec["gap_counts"], gc.call_count), (["G4"], ["N2"], 1))


class LevelLegs(unittest.TestCase):
    def level(self, legs, per_plane=False, join=None):
        w = RecordWorker(legs, per_plane)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.mesh, "join", return_value=join):
            folder(d)
            return build.level(w, None, d, "cr2", NUMBERS, "base", R)

    def test_a_thin_leg_refused_twice_at_a_level_reads_no_mesh_not_gate_error(self):
        rec = self.level({"thick": None, "thin": BAND})
        self.assertEqual(rec["gates"], {"pass": False, "failed": ["NO-MESH"]})
        self.assertEqual(rec["mesh_repeat"]["first"], rec["mesh_repeat"]["second"])

    def test_a_thick_leg_refused_is_no_mesh_and_a_refused_join_keeps_its_word(self):
        self.assertEqual(self.level({"thick": BAND, "thin": None}, per_plane=True)["gates"]["failed"], ["NO-MESH"])
        refused = {"ok": False, "error": "JoinError('a hand-made refusal')", "record": {}}
        self.assertEqual(self.level({"thick": None, "thin": None}, True, refused)["gates"]["failed"], ["JOIN"])
        self.assertEqual(self.level({"thick": None, "thin": BAND}, True, refused)["gates"]["failed"], ["JOIN"])


class LevelException(unittest.TestCase):
    def test_an_exception_in_a_corner_level_is_recorded_as_the_bases_and_read_as_a_fault(self):
        a0 = {"tag": "base", "recipe": list(NUMBERS), "gates": {"pass": True, "failed": []}}
        passed = {"final": "PASS", "final_tag": "base", "attempts": [a0]}
        boom = RuntimeError("the mesh worker did not start (a hand-made end)")
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
                mock.patch.object(build.mesh, "Worker") as worker, mock.patch.object(build.window, "main"), \
                mock.patch.object(build.mesh, "base_and_retry", return_value=passed), \
                mock.patch.object(build, "level", side_effect=boom), \
                mock.patch.object(build.records, "lock_check", return_value={}):
            worker.return_value.gmsh = {}
            os.makedirs(os.path.join(d, "mesh", "w0000"))
            folder(os.path.join(d, "mesh", "w0000"))
            rec = build.build_model(d, R, "PORT", list(recipe.PROFILE_OF_RECORD))   # before: the exception escaped
            with self.assertRaises(prepare.Fault) as x:
                prepare.not_built(d)
        self.assertEqual((rec["built"], rec["cause"]), (False, "BUILD-ERROR"))
        self.assertIn("RuntimeError: the mesh worker did not start", rec["error"])
        self.assertIn("RuntimeError: the mesh worker did not start", str(x.exception))

    def test_a_host_fault_in_a_corner_level_stays_the_hosts(self):
        """review 3 MINOR-1 (its case r3_level_oserror.py): a full disk or a memory error inside a level is re-raised, not
        recorded as BUILD-ERROR: prepare.main reads an OSError as the host's (PREPARE FAULT OSERROR), a MemoryError ends it."""
        a0 = {"tag": "base", "recipe": list(NUMBERS), "gates": {"pass": True, "failed": []}}
        passed = {"final": "PASS", "final_tag": "base", "attempts": [a0]}
        for boom in (OSError(errno.ENOSPC, "No space left on device"), MemoryError("host out of memory")):
            with self.subTest(boom=type(boom).__name__), tempfile.TemporaryDirectory() as d, \
                    mock.patch.object(build.gates, "DeviceIndex"), mock.patch.object(build.mesh, "Worker") as worker, \
                    mock.patch.object(build.window, "main"), mock.patch.object(build.mesh, "base_and_retry", return_value=passed), \
                    mock.patch.object(build, "level", side_effect=boom), mock.patch.object(build.records, "lock_check", return_value={}):
                worker.return_value.gmsh = {}
                os.makedirs(os.path.join(d, "mesh", "w0000"))
                folder(os.path.join(d, "mesh", "w0000"))
                with self.assertRaises(type(boom)):
                    build.build_model(d, R, "PORT", list(recipe.PROFILE_OF_RECORD))
                self.assertTrue(worker.return_value.stop.called)


if __name__ == "__main__":
    unittest.main()
