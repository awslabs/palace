# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""scripts/check-identificationv2-builders: it finds every subpackage's tests, runs them."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
SCRIPT = REPO / "scripts" / "check-identificationv2-builders"
HEADER = "# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.\n"
PASSING = HEADER + (
    "import unittest\n\n\nclass T(unittest.TestCase):\n"
    "    def test_a(self):\n        pass\n"
)
FAILING = PASSING.replace("pass", "self.fail('planted')")
SKIPPED = PASSING.replace("pass", "self.skipTest('planted')")
PARTLY_SKIPPED = PASSING + "\n    def test_b(self):\n        self.skipTest('planted')\n"


def run(library, *args):
    env = dict(os.environ, PYTHON=sys.executable)
    return subprocess.run(
        ["bash", str(SCRIPT), *args, str(library)],
        capture_output=True,
        text=True,
        env=env,
        timeout=300,
    )


def subpackage(root, name, tests=PASSING, init=True, tests_init=True):
    d = Path(root) / name
    (d / "tests").mkdir(parents=True)
    if init:
        (d / "__init__.py").write_text(HEADER)
    if tests_init:
        (d / "tests" / "__init__.py").write_text(HEADER)
    if tests is not None:
        (d / "tests" / "test_planted.py").write_text(tests)


class CheckScriptTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_every_subpackage_is_found_and_run(self):
        subpackage(self.root, "alpha")
        subpackage(self.root, "beta")
        (self.root / "data").mkdir()
        out = run(self.root)
        self.assertEqual(out.returncode, 0, out.stdout + out.stderr)
        self.assertIn("All 2 builder subpackages pass their tests", out.stdout)
        self.assertIn("alpha (1 tests)", out.stdout)
        self.assertIn("beta (1 tests)", out.stdout)
        self.assertEqual(run(self.root, "--list").stdout.split(), ["alpha", "beta"])
        self.assertFalse(list(self.root.rglob("__pycache__")))

    def test_a_failing_test_fails_the_check(self):
        subpackage(self.root, "alpha")
        subpackage(self.root, "beta", tests=FAILING)
        out = run(self.root)
        self.assertEqual(out.returncode, 1)
        self.assertIn("the tests of beta failed", out.stdout)
        self.assertIn("1 of 2 builder subpackages failed: beta", out.stdout)

    def test_a_subpackage_whose_every_test_is_skipped_fails_the_check(self):
        subpackage(self.root, "alpha")
        subpackage(self.root, "beta", tests=SKIPPED)
        out = run(self.root)
        self.assertEqual(out.returncode, 1, out.stdout)
        self.assertIn("every test of beta was skipped (1 of 1)", out.stdout)
        self.assertIn("1 of 2 builder subpackages failed: beta", out.stdout)
        partly = self.root / "partly"
        partly.mkdir()
        subpackage(partly, "gamma", tests=PARTLY_SKIPPED)
        out = run(partly)
        self.assertEqual(out.returncode, 0, out.stdout)
        self.assertIn("gamma (2 tests)", out.stdout)

    def test_what_cannot_run_fails_the_check(self):
        cases = (
            (dict(), "no builder subpackage found"),
            (dict(init=False), "holds tests/ but no __init__.py"),
            (dict(tests_init=False), "no tests/__init__.py"),
            (dict(tests=None), "no tests/test_*.py"),
        )
        for i, (kw, word) in enumerate(cases):
            root = self.root / str(i)
            root.mkdir()
            if kw:
                subpackage(root, "gamma", **kw)
            with self.subTest(word=word):
                out = run(root)
                self.assertEqual(out.returncode, 1)
                self.assertIn(word, out.stdout)

    def test_an_interpreter_without_numpy_is_an_error(self):
        subpackage(self.root, "alpha")
        env = dict(os.environ, PYTHON=str(self.root / "no-such-python"))
        out = subprocess.run(
            ["bash", str(SCRIPT), str(self.root)], capture_output=True, text=True, env=env
        )
        self.assertEqual(out.returncode, 1)
        self.assertIn("cannot import numpy and scipy", out.stdout)

    def test_the_repository_holds_this_subpackage(self):
        out = run(REPO / "examples" / "surface_response_library", "--list")
        self.assertEqual(out.returncode, 0)
        self.assertIn("limit", out.stdout.split())


FAKE_JULIA = (
    "#!/bin/bash\n[[ $1 == --project=. && -f Project.toml ]] || exit 3\n"
    'grep -q planted-fail "$2" && { echo \'Test Failed at planted\'; exit 1; }\necho "$2" >> ran.txt\n'
)


class CheckScriptJuliaTest(unittest.TestCase):
    """P10BC-R73 (the review's MINOR-3): the window mesher's Julia tests are run by the check when julia is found."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.lib = self.root / "lib"
        subpackage(self.lib, "alpha")
        self.mesher = (
            self.root / "cpw3d_surface" / "window_validation"
        )  # the default: LIBRARY_DIR/../cpw3d_surface/..
        self.mesher.mkdir(parents=True)
        (self.mesher / "Project.toml").write_text("")
        for name in ("test_a.jl", "test_b.jl"):
            (self.mesher / name).write_text("# planted\n")
        self.julia = self.root / "fake-julia"
        self.julia.write_text(FAKE_JULIA)
        self.julia.chmod(0o755)

    def tearDown(self):
        self.tmp.cleanup()

    def run_with(self, julia):
        env = dict(os.environ, PYTHON=sys.executable, JULIA=str(julia))
        env.pop("MESHER_DIR", None)
        return subprocess.run(
            ["bash", str(SCRIPT), str(self.lib)],
            capture_output=True,
            text=True,
            env=env,
            timeout=300,
        )

    def test_every_julia_test_runs_in_the_pinned_project_when_julia_is_found(self):
        out = self.run_with(self.julia)
        self.assertEqual(out.returncode, 0, out.stdout + out.stderr)
        self.assertIn("The 2 Julia tests of the window mesher pass (", out.stdout)
        self.assertEqual(
            (self.mesher / "ran.txt").read_text().split(), ["test_a.jl", "test_b.jl"]
        )
        self.assertEqual(
            out.stdout.splitlines()[-1],
            "All 1 builder subpackages pass their tests: alpha (1 tests)",
        )

    def test_a_failing_julia_test_fails_the_check(self):
        (self.mesher / "test_b.jl").write_text("# planted-fail\n")
        out = self.run_with(self.julia)
        self.assertEqual(out.returncode, 1)
        self.assertIn(
            "the Julia test test_b.jl of the window mesher failed (exit 1)", out.stdout
        )
        self.assertIn("  Test Failed at planted", out.stdout)
        self.assertIn(
            "1 of 2 Julia tests of the window mesher failed: test_b.jl", out.stdout
        )

    def test_without_julia_the_julia_tests_are_named_as_skipped(self):
        out = self.run_with(self.root / "no-such-julia")
        self.assertEqual(out.returncode, 0, out.stdout + out.stderr)
        self.assertIn(
            "SKIPPED: the Julia tests of the window mesher (julia not found as '%s'): test_a.jl test_b.jl"
            % (self.root / "no-such-julia"),
            out.stdout,
        )
        self.assertEqual(
            out.stdout.splitlines()[-1],
            "All 1 builder subpackages pass their tests: alpha (1 tests)",
        )
        self.assertFalse((self.mesher / "ran.txt").exists())

    def test_the_repository_default_folder_holds_the_row_law_test(self):
        default = (
            REPO
            / "examples"
            / "surface_response_library"
            / ".."
            / "cpw3d_surface"
            / "window_validation"
        )
        self.assertTrue((default / "test_row_law.jl").is_file())
        self.assertTrue((default / "Project.toml").is_file())


if __name__ == "__main__":
    unittest.main()
