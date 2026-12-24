# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""Run with PALACE_BIN set to an ARPACK, sparse-direct and SUNDIALS 7 build, and mpiexec on PATH."""

import json
import os
import re
import subprocess
import tempfile
import unittest
from pathlib import Path


class ConvergenceReportTest(unittest.TestCase):
    root = Path(__file__).resolve().parents[2]

    def config(self, source, mesh):
        config = json.loads(re.sub(r"//[^\n]*", "", (self.root / source).read_text()))
        config["Model"]["Mesh"] = str(self.root / mesh)
        config["Problem"]["Output"] = "postpro"
        return config

    def run_case(self, config, ranks, expect_abort=False):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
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
                command,
                check=False,
                cwd=work,
                text=True,
                capture_output=True,
                timeout=180,
            )
            log = result.stdout + result.stderr
            if expect_abort:
                self.assertNotEqual(result.returncode, 0, log[-5000:])
            else:
                self.assertEqual(result.returncode, 0, log[-5000:])
            meta = json.loads((work / "postpro" / "palace.json").read_text())
            self.assertEqual(meta["Problem"]["MPISize"], ranks)
            return meta, log

    def check_terminals(self, ranks, max_iterations):
        config = self.config(
            "examples/spheres/spheres.json", "examples/spheres/mesh/spheres.msh"
        )
        config["Domains"].pop("Postprocessing")
        config["Boundaries"].pop("Postprocessing")
        config["Solver"]["Order"] = 1
        config["Solver"]["Electrostatic"]["Save"] = 0
        config["Solver"]["Linear"]["MaxIts"] = max_iterations
        meta, _ = self.run_case(config, ranks)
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

    def test_fixed_time_steps(self):
        config = self.config(
            "examples/coaxial/coaxial_matched.json", "examples/coaxial/mesh/coaxial.msh"
        )
        config["Solver"]["Order"] = 1
        config["Solver"]["Transient"].update(MaxTime=0.015, SaveStep=0)
        for method in ("GeneralizedAlpha", "RungeKutta"):
            config["Solver"]["Transient"]["Type"] = method
            for ranks in (1, 2):
                for iterations in (1, 100):
                    with self.subTest(
                        method=method, ranks=ranks, iterations=iterations
                    ):
                        config["Solver"]["Linear"]["MaxIts"] = iterations
                        meta, _ = self.run_case(config, ranks)
                        failures = meta.get("ConvergenceFailures", [])
                        if iterations == 100:
                            self.assertFalse(failures)
                            continue
                        implicit = [
                            f for f in failures if f["Output"]["System"] == "Implicit"
                        ]
                        self.assertEqual(
                            [f["Output"]["TimeStep"] for f in implicit], [1, 2, 3]
                        )
                        self.assertEqual(
                            [f["FailedSolves"] for f in implicit],
                            [2 if method == "RungeKutta" else 1] * 3,
                        )
                        for f in failures:
                            self.assertEqual(f["Check"], "TransientLinearSolve")
                            self.assertEqual(f["RelativeTolerance"], 1e-8)
                            self.assertGreaterEqual(f["FailedSolves"], 1)
                            self.assertAlmostEqual(
                                f["Output"]["TimeNs"], 0.005 * f["Output"]["TimeStep"]
                            )
                            self.assertGreater(
                                f["ResidualNorm"],
                                max(f["ReferenceNorm"] * 1e-8, f["AbsoluteTolerance"]),
                            )

    def test_adaptive_time_steps(self):
        config = self.config(
            "examples/coaxial/coaxial_matched.json", "examples/coaxial/mesh/coaxial.msh"
        )
        config["Solver"]["Order"] = 1
        transient = config["Solver"]["Transient"]
        transient.update(MaxTime=0.015, SaveStep=0, Excitation="Sinusoidal")
        for method in ("ARKODE", "CVODE"):
            for ranks in (1, 2):
                for tol in (1e-4, 1e-24):
                    with self.subTest(method=method, ranks=ranks, tol=tol):
                        transient.update(Type=method, RelTol=tol, AbsTol=tol * 0.01)
                        abort = tol < 1e-10
                        meta, log = self.run_case(config, ranks, expect_abort=abort)
                        if abort:
                            f = meta["AbortedSolve"]
                            self.assertEqual(f["Check"], "TransientIntegration")
                            self.assertEqual(f["Integrator"], method)
                            self.assertEqual(f["RelativeTolerance"], tol)
                            self.assertEqual(f["AbsoluteTolerance"], tol * 0.01)
                            self.assertLess(f["ReturnCode"], 0)
                            self.assertGreater(f["Output"]["TargetTimeNs"], 0)
                        else:
                            self.assertNotIn("ConvergenceFailures", meta)
                            self.assertNotIn("AbortedSolve", meta)
                            retries = re.search(
                                r"Number of error test failures: (\d+)", log
                            )
                            self.assertIsNotNone(retries)
                            if method == "ARKODE":
                                self.assertGreater(int(retries[1]), 0)

    def test_wave_port(self):
        config = self.config(
            "test/data/regression/input/coaxial/coaxial_lumped_wave.json",
            "examples/coaxial/mesh/coaxial.msh",
        )
        config["Solver"]["Order"] = 1
        config["Solver"]["Driven"]["Samples"][0]["MaxFreq"] = 5
        config["Solver"]["Driven"].pop("Save")
        port = config["Boundaries"]["WavePort"][0]
        port.pop("VoltagePath")
        for ranks in (1, 2):
            for tol in (1e-8, 1e-20):
                with self.subTest(ranks=ranks, tol=tol):
                    port.update(KSPTol=tol, MaxIts=1 if tol < 1e-8 else 30)
                    meta, _ = self.run_case(config, ranks)
                    failures = meta.get("ConvergenceFailures", [])
                    if tol == 1e-8:
                        self.assertFalse(failures)
                        continue
                    port_failures = [
                        f for f in failures if f["Check"] == "WavePortLinearSolve"
                    ]
                    self.assertEqual(len(port_failures), 1, failures)
                    f = port_failures[0]
                    self.assertEqual(f["Output"]["WavePort"], 2)
                    self.assertAlmostEqual(f["Output"]["FrequencyGHz"], 5.0)
                    self.assertEqual(f["RelativeTolerance"], tol)
                    self.assertGreater(
                        f["ResidualNorm"],
                        max(tol * f["ReferenceNorm"], f["AbsoluteTolerance"]),
                    )

    def test_adaptive_certification(self):
        config = self.config(
            "test/data/regression/input/cube/lumped_adaptive_loose.json",
            "test/data/lumpedport_mesh/cube_mesh_3_2_1_tet.msh",
        )
        config["Solver"]["Driven"]["AdaptiveConvergenceMemory"] = 1
        for ranks in (1, 2):
            with self.subTest(ranks=ranks):
                meta, log = self.run_case(config, ranks)
                self.assertIn("not certified (solve stopped)", log)
                self.assertFalse(
                    any(
                        f["Check"] == "LinearSolve"
                        for f in meta.get("ConvergenceFailures", [])
                    )
                )

    def test_partial_eigenmodes(self):
        config = self.config(
            "test/data/regression/input/cavity2d/eigenmode_partial.json",
            "examples/cavity2d/mesh/cavity2d.msh",
        )
        config["Solver"]["Eigenmode"]["Save"] = 0
        for ranks in (1, 2):
            with self.subTest(ranks=ranks):
                meta, _ = self.run_case(config, ranks)
                (check,) = [
                    f
                    for f in meta["ConvergenceFailures"]
                    if f["Check"] == "EigenmodeCount"
                ]
                self.assertEqual(check["Requested"], 20)
                self.assertLess(check["Converged"], 20)
                self.assertEqual(check["RelativeTolerance"], 1e-9)

    def test_no_converged_eigenmodes(self):
        config = self.config(
            "test/data/regression/input/cavity2d/eigenmode_partial.json",
            "examples/cavity2d/mesh/cavity2d.msh",
        )
        config["Solver"]["Order"] = 1
        config["Solver"]["Eigenmode"].update(N=1, MaxSize=3, Tol=1e-14, Save=0)
        for ranks in (1, 2):
            with self.subTest(ranks=ranks):
                meta, _ = self.run_case(config, ranks, expect_abort=True)
                self.assertEqual(
                    meta["AbortedSolve"],
                    {
                        "Check": "EigenmodeCount",
                        "Converged": 0,
                        "Requested": 1,
                        "RelativeTolerance": 1e-14,
                    },
                )

    def test_magnetostatic(self):
        config = self.config(
            "examples/coaxial/coaxial_magnetostatic_pec.json",
            "examples/coaxial/mesh/coaxial.msh",
        )
        config["Solver"]["Order"] = 1
        config["Solver"]["Linear"]["MaxIts"] = 1
        for ranks in (1, 2):
            with self.subTest(ranks=ranks):
                meta, _ = self.run_case(config, ranks)
                (check,) = meta["ConvergenceFailures"]
                self.assertEqual(check["Check"], "LinearSolve")
                self.assertEqual(check["RelativeTolerance"], 1e-10)
                self.assertGreater(
                    check["ResidualNorm"],
                    check["RelativeTolerance"] * check["ReferenceNorm"],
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
