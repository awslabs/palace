# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE JOIN'S MODEL FOLDER (ruling P10BC-R49): devcut.mesh.join runs devcut.join in its own process from the package's
directory, so a model folder given relative to the caller's directory is made absolute first. The join's process is a
stand-in that, like the real one, resolves the folder against its own working directory."""
import json
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import mesh  # noqa: E402


def fake_join(args, cwd=None, **kw):
    """the join process: DIR (args[5]) read from its working directory CWD; the record written there, rc 0; rc 1 if none."""
    d = os.path.join(cwd, args[5])
    if not os.path.isdir(d):
        return subprocess.CompletedProcess(args, 1, "", "no such folder: %s" % d)
    with open(os.path.join(d, "join-%s.json" % args[6]), "w") as f:
        json.dump({"ok": True, "error": None, "record": {}}, f)
    return subprocess.CompletedProcess(args, 0, "", "")


class TestJoinFolder(unittest.TestCase):
    def test_a_relative_model_folder_is_joined(self):
        here = os.getcwd()
        with tempfile.TemporaryDirectory() as top, mock.patch.object(mesh.subprocess, "run", side_effect=fake_join):
            os.makedirs(os.path.join(top, "model", "w0000"))
            os.chdir(top)
            try:
                r = mesh.join(os.path.join("model", "w0000"), "cr2", {"GMSH_LIBPATH": "", "GMSH_LIB": ""})
            finally:
                os.chdir(here)
            self.assertTrue(r["ok"], r)
            self.assertTrue(os.path.exists(os.path.join(top, "model", "w0000", "join-cr2.json")))


if __name__ == "__main__":
    unittest.main()
