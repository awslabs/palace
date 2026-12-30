# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""Run with PALACE_BIN set to an ARPACK, sparse-direct and SUNDIALS 7 build, and mpiexec on PATH."""

import json
import os
import re
import subprocess
import tempfile
import unittest
from contextlib import nullcontext
from pathlib import Path


class ConvergenceReportTest(unittest.TestCase):
    root = Path(__file__).resolve().parents[2]

    def config(self, source, mesh):
        config = json.loads(re.sub(r"//[^\n]*", "", (self.root / source).read_text()))
        config["Model"]["Mesh"] = str(self.root / mesh)
        config["Problem"]["Output"] = "postpro"
        return config

    def run_case(self, config, ranks, expect_abort=False, directory=None):
        with (
            tempfile.TemporaryDirectory()
            if directory is None
            else nullcontext(directory)
        ) as temp_dir:
            work = Path(temp_dir)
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
            if expect_abort:
                self.assertNotIn("ConvergenceFailures", meta)
                return meta, log
            checks = meta["ConvergenceFailures"]
            self.assertIsInstance(checks, list)
            self.assertEqual(len(checks), len({f["Check"] for f in checks}))
            for f in checks:
                columns = list(f["Output"].values())
                size = len(f.get("Error", f.get("Reason", [])))
                self.assertGreater(size, 0)
                for column in columns:
                    self.assertIsInstance(column, list)
                    self.assertEqual(len(column), size)
                self.assertNotEqual("Reason" in f, "Error" in f)
                if "Error" in f:
                    self.assertIn("Tolerance", f)
                for key, values in f.items():
                    if key in ("Check", "Output"):
                        continue
                    if key == "Tolerance" and not isinstance(values, list):
                        continue
                    self.assertIsInstance(values, list)
                    self.assertEqual(len(values), size)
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
            self.assertEqual(meta["ConvergenceFailures"], [])
            return
        (f,) = meta["ConvergenceFailures"]
        self.assertEqual(f["Check"], "LinearSolve")
        self.assertEqual(f["Output"]["Terminal"], [1, 2])
        self.assertEqual(f["Tolerance"], 1e-8)
        self.assertEqual(set(f), {"Check", "Output", "Error", "Tolerance"})
        for value in f["Error"]:
            self.assertEqual(value, float(f"{value:.12e}"))
        self.assertTrue(all(err > f["Tolerance"] for err in f["Error"]))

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
                        failures = meta["ConvergenceFailures"]
                        if iterations == 100:
                            self.assertFalse(failures)
                            continue
                        (f,) = failures
                        self.assertEqual(f["Check"], "TransientLinearSolve")
                        self.assertEqual(f["Tolerance"], 1e-8)
                        self.assertEqual(f["Output"], {})
                        self.assertEqual(
                            f["FailedSolves"], [6 if method == "RungeKutta" else 3]
                        )
                        self.assertTrue(all(err > f["Tolerance"] for err in f["Error"]))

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
                            self.assertNotIn("ConvergenceFailures", meta)
                        else:
                            self.assertEqual(meta["ConvergenceFailures"], [])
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
                    failures = meta["ConvergenceFailures"]
                    if tol == 1e-8:
                        self.assertFalse(failures)
                        continue
                    port_failures = [
                        f for f in failures if f["Check"] == "WavePortLinearSolve"
                    ]
                    self.assertEqual(len(port_failures), 1, failures)
                    f = port_failures[0]
                    self.assertEqual(f["Output"]["WavePort"], [2])
                    self.assertAlmostEqual(f["Output"]["FrequencyGHz"][0], 5.0)
                    self.assertEqual(f["Tolerance"], tol)
                    self.assertGreater(f["Error"][0], tol)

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
                        f["Check"] in ("LinearSolve", "AdaptiveSampleLinearSolve")
                        for f in meta["ConvergenceFailures"]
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
                self.assertEqual(check["Output"]["Requested"], [20])
                self.assertLess(check["Output"]["Converged"][0], 20)
                self.assertTrue(check["Reason"][0])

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
                        "Output": {"Requested": [1], "Converged": [0]},
                        "Reason": ["No eigenmodes converged"],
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
                self.assertIn("SurfaceCurrent", check["Output"])
                self.assertEqual(check["Tolerance"], 1e-10)
                self.assertGreater(check["Error"][0], check["Tolerance"])

    def test_adaptive_samples_and_synthesis_anchor(self):
        config = self.config(
            "test/data/regression/input/cube/lumped_adaptive_loose.json",
            "test/data/lumpedport_mesh/cube_mesh_3_2_1_tet.msh",
        )
        config["Solver"]["Linear"]["MaxIts"] = 1
        config["Solver"]["Driven"].update(
            AdaptiveMaxSamples=4, AdaptiveCircuitSynthesis=True
        )
        config["Boundaries"]["LumpedPort"][0].update(SynthesisAnchor=True, L=1e-9)
        for ranks in (1, 2):
            with self.subTest(ranks=ranks):
                meta, log = self.run_case(config, ranks)
                checks = {f["Check"]: f for f in meta["ConvergenceFailures"]}
                self.assertIn("anchor solve of lumped port 1", log)
                self.assertEqual(set(checks), {"AdaptiveSweep"})
                self.assertEqual(checks["AdaptiveSweep"]["Output"], {"Excitation": [1]})

    def test_restart(self):
        folder = "test/data/regression/input/floquet_absorbing"
        config = self.config(
            f"{folder}/floquet_absorbing_adaptive.json",
            f"{folder}/mesh/floquet_absorbing.msh",
        )
        solver = config["Solver"]
        solver["Order"] = 1
        solver["Linear"]["MaxIts"] = 1
        solver["Driven"].pop("AdaptiveTol")
        for ranks in (1, 2):
            with self.subTest(ranks=ranks), tempfile.TemporaryDirectory() as temp_dir:
                solver["Driven"]["Restart"] = 1
                solver["Driven"]["Samples"][0]["MaxFreq"] = 2.75
                solver["Linear"]["MaxIts"] = 1
                first, _ = self.run_case(config, ranks, directory=temp_dir)
                solver["Driven"]["Restart"] = 3
                solver["Driven"]["Samples"][0]["MaxFreq"] = 3.5
                solver["Linear"]["MaxIts"] = 200
                second, _ = self.run_case(config, ranks, directory=temp_dir)
                self.assertTrue(second["ConvergenceFailures"])
                self.assertEqual(
                    first["ConvergenceFailures"], second["ConvergenceFailures"]
                )
                for check in second["ConvergenceFailures"]:
                    self.assertEqual(check["Output"]["FrequencyGHz"], [2.5, 2.75])

    def test_restart_recomputes_tail(self):
        folder = "test/data/regression/input/floquet_absorbing"
        config = self.config(
            f"{folder}/floquet_absorbing_adaptive.json",
            f"{folder}/mesh/floquet_absorbing.msh",
        )
        solver = config["Solver"]
        solver["Order"] = 1
        solver["Linear"]["MaxIts"] = 1
        solver["Driven"]["AdaptiveMaxSamples"] = 3
        with tempfile.TemporaryDirectory() as directory:
            first, _ = self.run_case(config, 1, directory=directory)
            # Keep only the first two CSV rows. The old metadata still describes
            # the entire adaptive sweep, including the three rows we recompute.
            for path in (Path(directory) / "postpro").glob("*.csv"):
                lines = path.read_text().splitlines(keepends=True)
                path.write_text("".join(lines[:3]))
            solver["Driven"].pop("AdaptiveTol")
            solver["Driven"].pop("AdaptiveMaxSamples")
            solver["Driven"]["Restart"] = 3
            solver["Linear"]["MaxIts"] = 200
            second, _ = self.run_case(config, 1, directory=directory)
            (correction,) = second["ConvergenceFailures"]
            self.assertEqual(correction["Check"], "FloquetCorrection")
            self.assertEqual(correction["Output"]["FrequencyGHz"], [2.5, 2.75])
            original = next(
                f
                for f in first["ConvergenceFailures"]
                if f["Check"] == "FloquetCorrection"
            )
            self.assertEqual(correction["Error"], original["Error"][:2])

    def test_floquet_correction(self):
        folder = "test/data/regression/input/floquet_absorbing"
        config = self.config(
            f"{folder}/floquet_absorbing_adaptive.json",
            f"{folder}/mesh/floquet_absorbing.msh",
        )
        config["Solver"]["Order"] = 1
        config["Solver"]["Linear"]["MaxIts"] = 1
        driven = config["Solver"]["Driven"]
        for adaptive in (True, False):
            if adaptive:
                driven["AdaptiveMaxSamples"] = 3
            else:
                driven.pop("AdaptiveTol")
                driven.pop("AdaptiveMaxSamples")
            for ranks in (1, 2):
                with self.subTest(ranks=ranks, adaptive=adaptive):
                    meta, _ = self.run_case(config, ranks)
                    checks = {f["Check"]: f for f in meta["ConvergenceFailures"]}
                    self.assertIn(
                        "AdaptiveSweep" if adaptive else "LinearSolve", checks
                    )
                    correction = checks["FloquetCorrection"]
                    self.assertEqual(correction["Output"]["Excitation"], [1] * 5)
                    self.assertEqual(correction["Output"]["Field"], ["Solution"] * 5)
                    self.assertEqual(
                        correction["Output"]["FrequencyGHz"],
                        [2.5, 2.75, 3.0, 3.25, 3.5],
                    )
                    self.assertTrue(
                        all(e > correction["Tolerance"] for e in correction["Error"])
                    )

    def test_plane_wave_fields_share_one_row(self):
        folder = "test/data/regression/input/dielectric_slab"
        config = self.config(
            f"{folder}/farfield_planewave.json", f"{folder}/mesh/slab.msh"
        )
        config["Boundaries"]["Periodic"]["FloquetReferenceFrequency"] = 2.0
        config["Domains"]["Materials"][1]["Permittivity"] = 25.0
        solver = config["Solver"]
        solver["Order"] = 1
        solver["Linear"]["MaxIts"] = 1
        solver["Driven"].update(MaxFreq=2.4, FreqStep=0.1, SaveStep=0)
        for adaptive in (False, True):
            if adaptive:
                solver["Driven"].update(AdaptiveTol=1e-6, AdaptiveMaxSamples=3)
            for ranks in (1, 2):
                with self.subTest(adaptive=adaptive, ranks=ranks):
                    meta, _ = self.run_case(config, ranks)
                    checks = {f["Check"]: f for f in meta["ConvergenceFailures"]}
                    output = checks["FloquetCorrection"]["Output"]
                    self.assertEqual(output["FrequencyGHz"], [2.0, 2.1, 2.2, 2.3, 2.4])
                    self.assertEqual(output["Excitation"], [1] * 5)
                    self.assertEqual(output["Field"], ["Total"] * 3 + ["Scattered"] * 2)

    def test_eigenmode_floquet_correction(self):
        folder = "test/data/regression/input/floquet_absorbing"
        config = self.config(
            f"{folder}/floquet_absorbing_eigen.json",
            f"{folder}/mesh/floquet_absorbing.msh",
        )
        # Close the cavity and limit the inner solve to exercise both fallback
        # reasons and numerical discrepancies on a lossy eigenproblem.
        config["Boundaries"].pop("Absorbing")
        config["Boundaries"]["PEC"]["Attributes"].append(6)
        config["Domains"]["Materials"][0]["LossTan"] = 0.01
        config["Solver"]["Order"] = 1
        config["Solver"]["Eigenmode"].update(N=2, Tol=1e-4, MaxIts=5)
        for ranks in (1, 2):
            for iterations in (1, 6):
                with self.subTest(ranks=ranks, iterations=iterations):
                    config["Solver"]["Linear"].update(Type="Jacobi", MaxIts=iterations)
                    meta, _ = self.run_case(config, ranks)
                    checks = {f["Check"]: f for f in meta["ConvergenceFailures"]}
                    self.assertEqual(
                        checks["FloquetCorrection"]["Output"], {"Mode": [1, 2]}
                    )
                    if iterations == 1:
                        balance = checks["EnergyBalance"]
                        self.assertEqual(balance["Output"], {"Mode": [1, 2]})
                        self.assertTrue(
                            all("Im(f) and Q" in reason for reason in balance["Reason"])
                        )
                    else:
                        balance = checks["EigenvalueEnergyBalance"]
                        self.assertTrue(
                            all(e > balance["Tolerance"] for e in balance["Error"])
                        )

    def test_eigenmode_wave_port(self):
        config = self.config(
            "test/data/regression/input/coaxial/coaxial_lumped_wave.json",
            "examples/coaxial/mesh/coaxial.msh",
        )
        config["Problem"]["Type"] = "Eigenmode"
        solver = config["Solver"]
        solver.pop("Driven")
        solver.update(
            Order=1, Eigenmode={"N": 1, "Target": 5.0, "Save": 0, "Tol": 1e-6}
        )
        boundaries = config["Boundaries"]
        boundaries.pop("LumpedPort")
        boundaries["PEC"]["Attributes"].append(3)
        port = boundaries["WavePort"][0]
        port.pop("VoltagePath")
        port.pop("Excitation")
        port.update(KSPTol=1e-20, MaxIts=1)
        for ranks in (1, 2):
            with self.subTest(ranks=ranks):
                meta, _ = self.run_case(config, ranks)
                checks = {f["Check"]: f for f in meta["ConvergenceFailures"]}
                self.assertNotIn("EigenmodeLinearSolve", checks)
                self.assertEqual(
                    checks["WavePortLinearSolve"]["Output"],
                    {"Mode": [1], "WavePort": [2]},
                )

    def test_synthesis_residuals(self):
        config = self.config(
            "test/data/regression/input/coaxial/wave_conductivity_synth.json",
            "examples/coaxial/mesh/coaxial.msh",
        )
        config["Solver"]["Order"] = 1
        config["Solver"]["Driven"].update(AdaptiveTol=1e-12, AdaptiveMaxSamples=4)
        for ranks in (1, 2):
            with self.subTest(ranks=ranks):
                meta, log = self.run_case(config, ranks)
                checks = {f["Check"]: f for f in meta["ConvergenceFailures"]}
                self.assertIn("synthesis residual", log)
                self.assertNotIn("CircuitSynthesis", checks)
                self.assertIn("AdaptiveSweep", checks)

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
