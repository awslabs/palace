# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""Run with PALACE_BIN pointing to the built executable and mpiexec on PATH."""

import json
import os
import re
from pathlib import Path
import subprocess
import tempfile
import unittest


class ConvergenceReportTest(unittest.TestCase):
    def check_terminals(self, ranks, max_iterations):
        example = Path(__file__).resolve().parents[2] / "examples" / "spheres"
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            # Reuse the example's JSON-with-comments and its real two-terminal mesh.
            config = json.loads(
                re.sub(r"//[^\n]*", "", (example / "spheres.json").read_text())
            )
            config["Model"]["Mesh"] = str(example / "mesh" / "spheres.msh")
            config["Domains"].pop("Postprocessing")
            config["Boundaries"].pop("Postprocessing")
            config["Solver"]["Order"] = 1
            config["Solver"]["Electrostatic"]["Save"] = 0
            config["Solver"]["Linear"]["MaxIts"] = max_iterations
            (work / "case.json").write_text(json.dumps(config))
            command = [os.environ.get("PALACE_BIN", "palace"), "case.json"]
            if ranks > 1:
                command = [
                    os.environ.get("MPIEXEC", "mpiexec"),
                    "-n",
                    str(ranks),
                    *command,
                ]
            result = subprocess.run(
                command, cwd=work, text=True, capture_output=True, timeout=180
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            meta = json.loads((work / "postpro" / "palace.json").read_text())
            self.assertEqual(meta["Problem"]["MPISize"], ranks)
            if max_iterations == 100:
                self.assertNotIn("ConvergenceFailures", meta)
                return
            failures = meta["ConvergenceFailures"]
            self.assertCountEqual([f["Output"]["Terminal"] for f in failures], [1, 2])
            for f in failures:
                self.assertEqual(f["Check"], "LinearSolve")
                self.assertEqual(f["RelativeTolerance"], 1e-8)
                self.assertGreater(f["ReferenceNorm"], 0)
                self.assertGreater(
                    f["ResidualNorm"],
                    max(
                        f["AbsoluteTolerance"],
                        f["RelativeTolerance"] * f["ReferenceNorm"],
                    ),
                )

    def test_serial(self):
        for iterations in (1, 100):
            with self.subTest(iterations=iterations):
                self.check_terminals(1, iterations)

    def test_mpi(self):
        for iterations in (1, 100):
            with self.subTest(iterations=iterations):
                self.check_terminals(2, iterations)


if __name__ == "__main__":
    unittest.main()
