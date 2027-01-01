# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""The Gmsh pin (ruling P10BC-R24): the lock file names the Gmsh of every byte-equality record, the lock check
compares the mesh worker's Gmsh with it, and a worker with another Gmsh is refused by name (cause GMSH, nothing
meshed)."""
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, mesh, records  # noqa: E402
from devcut.tests import mesher_env  # noqa: E402

LOCKED = records.lock_check()["lock"]["gmsh"]
IMAGE = mesher_env.image_line()   # a worker from a fresh image (devcut.mesh.check_image)
FAKE_WORKER = ("import sys; print('GMSH_VERSION %s'); print('" + IMAGE + "'); print('READY'); sys.stdout.flush(); "
               "sys.stdin.read()")


def fake_worker(version):
    real = subprocess.Popen
    return mock.patch.object(mesh.subprocess, "Popen",
                             lambda cmd, **kw: real([sys.executable, "-c", FAKE_WORKER % version], **kw))


class TestGmshPin(unittest.TestCase):
    def test_the_lock_names_the_gmsh_of_the_window_mesher_project(self):
        self.assertEqual(LOCKED, "4.15.2")
        with open(os.path.join(mesh.WINDOW_MESHER, "Project.toml")) as f:
            self.assertIn('gmsh_jll = "=%s"' % LOCKED, f.read())

    def test_the_lock_check_compares_the_worker_gmsh(self):
        self.assertNotIn("gmsh", records.lock_check(LOCKED)["differs"])
        self.assertIn("gmsh", records.lock_check("4.15.4")["differs"])
        self.assertEqual(records.check_gmsh(LOCKED)["have"]["gmsh"], LOCKED)
        for other in ("4.15.4", None):
            with self.assertRaisesRegex(records.GmshRefused, "^GMSH: the mesh worker's Gmsh"):
                records.check_gmsh(other)

    def test_a_worker_with_another_gmsh_is_refused_and_stopped(self):
        with tempfile.TemporaryFile("w+") as log, fake_worker("4.15.4"):
            w = mesh.Worker(log)
            with self.assertRaises(records.GmshRefused):
                w.start()
            self.assertIsNone(w.p)
        with tempfile.TemporaryFile("w+") as log, fake_worker(LOCKED):
            w = mesh.Worker(log)
            w.start()
            self.assertEqual(w.gmsh["GMSH_VERSION"], LOCKED)
            w.stop()

    def test_the_build_of_a_refused_gmsh_is_a_stamp_number_and_nothing_is_meshed(self):
        refused = records.GmshRefused("GMSH: the mesh worker's Gmsh 4.15.4 is not the lock file's gmsh==4.15.2")
        patches = (mock.patch.object(build.gates, "DeviceIndex"), mock.patch.object(build.window, "main"),
                   mock.patch.object(build.mesh, "base_and_retry", side_effect=refused))
        with tempfile.TemporaryDirectory() as d, patches[0], patches[1], patches[2]:
            rec = build.build_model(d, 1.9, "PLAIN", [0.1, 0.05, 90.0, 0.0, 0.0])
            self.assertFalse(rec["built"])
            self.assertEqual((rec["cause"], rec["number"]["reason"], rec["number"]["word"]), ("GMSH", "STAMP", "GMSH"))
            self.assertEqual((rec["meshes"], rec["levels"]), ({}, []))
            self.assertFalse([f for _, _, fs in os.walk(d) for f in fs if f.endswith(".msh2")])


if __name__ == "__main__":
    unittest.main()
