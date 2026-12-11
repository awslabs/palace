# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R106 (1), AM-R5: THE 3D LEGS' SOLVER SETTING (devcut.recipe.LINEAR_SOLVER_3D). The default writes every
configuration as before, byte for byte but the KSPType (BS2-R3: devcut.recipe.KSP_TYPE_3D) and the BlockSolveSize (AC-R2:
devcut.recipe.BLOCK_SOLVE_SIZE_3D); STRUMPACK changes the Type and adds
the explicit PT-Scotch ordering, nothing else;
the leg's record names its solver; the plan takes the second node table by it (a table file of another solver refused)."""
import hashlib
import json
import os
import tempfile
import unittest
from unittest import mock

from devcut import buildlist, configure, recipe
from devcut.tests.test_configure import DRIVE, DRIVE4, MANIFEST
from devcut.tests.test_sub_slots import SQUARE

BOX = [0.0, 0.0, 1.0, 1.0]
# sha256 of json.dumps(config, indent=1) made on p10i fbba178501 (before the setting; KSPType CG): two drive sets, and one
# keyed leg
BEFORE = ((DRIVE, 2, None, "36b0037943a5481add4aa9cc2f4479f3809995d9538b79fd121fcc0ded68e304"),
          (DRIVE4, 2, None, "eabf655593c761da5065b6b1b2ceb8cae254cbab1564bbbc3b16a0a5db79ce3b"),
          (DRIVE, 3, [0, 1], "3911e99b39d8313b0e994da8a9def52bc85a01d9dcb604e9730c03ff680dfe74"))


def cfg(drive, n, cell=None):
    return configure.leg_config(drive, MANIFEST, set(range(3, 12)), "/m/thick-base.msh2", "/t", "/o.csv", BOX, 0.0, 1.9, n,
                                cell=cell)


class SolverSetting(unittest.TestCase):
    def test_the_default_is_mumps_and_writes_the_configurations_as_before_but_the_ksp_type(self):
        """BS2-R3: the KSPType FGMRES in its place (the block's second key); AC-R2: the BlockSolveSize in its place (the
        Electrostatic block's fourth key); MINORS-OWED 219: the Tol 1e-12 in its place (the block's third key); with CG
        and 1e-10 put back and the size taken out, the bytes of before."""
        self.assertEqual(recipe.LINEAR_SOLVER_3D, "MUMPS")
        for drive, n, cell, sha in BEFORE:
            c = cfg(drive, n, cell)
            self.assertEqual(list(c["Solver"]["Linear"].items())[1], ("KSPType", "FGMRES"))
            c["Solver"]["Linear"]["KSPType"] = "CG"
            self.assertEqual(list(c["Solver"]["Linear"].items())[2], ("Tol", 1e-12))
            c["Solver"]["Linear"]["Tol"] = 1e-10
            self.assertEqual(list(c["Solver"]["Electrostatic"].items())[3], ("BlockSolveSize", 54))
            del c["Solver"]["Electrostatic"]["BlockSolveSize"]
            self.assertEqual(hashlib.sha256(json.dumps(c, indent=1).encode()).hexdigest(), sha)

    def test_strumpack_changes_the_type_and_adds_the_explicit_ptscotch_ordering_only(self):
        a = cfg(DRIVE, 3, [0])
        with mock.patch.object(recipe, "LINEAR_SOLVER_3D", "STRUMPACK"):
            b = cfg(DRIVE, 3, [0])
        la, lb = a["Solver"].pop("Linear"), b["Solver"].pop("Linear")
        self.assertEqual(a, b)                                      # every other block of the leg as the default's
        self.assertEqual(lb, dict(la, Type="STRUMPACK", ColumnOrdering="PTScotch"))
        self.assertEqual(list(lb), list(la) + ["ColumnOrdering"])
        self.assertEqual(configure.LINEAR["Type"], "MUMPS")          # the default block is never changed in place

    def test_another_solver_is_refused(self):
        with mock.patch.object(recipe, "LINEAR_SOLVER_3D", "SuperLU"):
            with self.assertRaises(ValueError):
                cfg(DRIVE, 2)


def configured(m, solver, counts):
    """a one-leg model folder configured by write_legs under SOLVER (its mesh's attributes as MANIFEST's), then its
    build.json with the r level's mesh COUNTS (the plan's input); returns lib/legs.json's record."""
    w = os.path.join(m, "mesh", "w0000")
    os.makedirs(w)
    claim = [[0.0, 10.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 10.0, 0.0, 0.0]]
    for path, obj in ((os.path.join(m, "row.json"), {"windows": [{"z": 0.0, "claim_segments": claim}]}),
                      (os.path.join(w, "facts.json"), {"box": [-2.0, -2.0, 12.0, 12.0]}),
                      (os.path.join(w, "pset-thick.json"), SQUARE), (os.path.join(w, "thick-base.json"), {"attributes": MANIFEST}),
                      (os.path.join(m, "build.json"), {"base": {}, "sizes": [{"tag": "base", "thick_tets": 4e6,
                                                                               "thick_counts": counts}]})):
        with open(path, "w") as f:
            json.dump(obj, f)
    run = {"mesh": {"base": "/m/thick-base.msh2"}, "traces": "/t", "ownership": "/o.csv"}
    with mock.patch.object(recipe, "LINEAR_SOLVER_3D", solver), \
            mock.patch.object(configure, "present_attributes", return_value=set(range(3, 10))):
        return configure.write_legs(m, DRIVE, [("thick-r", "base")], run, os.path.join(m, "lib"), 1.9)


# H1 unknowns at Order 4 = V + 3 E + 3 F + T: 17.0 M (one STRUMPACK node, two of MUMPS) and 34.0 M (two, three)
N17 = {"V": 1000000, "E": 3000000, "F": 1000000, "T": 4000000}
N34 = {k: 2 * v for k, v in N17.items()}


class RecordAndTable(unittest.TestCase):
    def test_the_legs_record_names_the_solver_and_the_config_carries_it(self):
        for solver in recipe.LINEAR_SOLVERS_3D:
            with tempfile.TemporaryDirectory() as m:
                rec = configured(m, solver, N17)
                with open(os.path.join(m, "lib", "thick-r", "config.json")) as f:
                    sol = json.load(f)["Solver"]
                lin = sol["Linear"]
            self.assertEqual((rec["legs"][0]["solver"], lin["Type"], lin.get("ColumnOrdering")),
                             (solver, solver, "PTScotch" if solver == "STRUMPACK" else None))
            # AC2-R10 (m4): the record names the leg's tolerance and block size as its configuration writes them
            self.assertEqual((rec["legs"][0]["tol"], rec["legs"][0]["block_solve_size"], lin["Tol"],
                              sol["Electrostatic"]["BlockSolveSize"]), (recipe.LINEAR_TOL_3D, recipe.BLOCK_SOLVE_SIZE_3D) * 2)

    def test_the_plan_takes_the_node_table_of_the_legs_solver(self):
        got = {}
        for solver in recipe.LINEAR_SOLVERS_3D:
            for name, counts in (("17M", N17), ("34M", N34)):
                with tempfile.TemporaryDirectory() as m:
                    configured(m, solver, counts)
                    r = buildlist.model_rows(m, "p", "/p.json", "3d/k")[0]
                got[solver, name] = (r["layout"], r["peak_gb"], r["unknowns"])
        self.assertEqual(got, {("MUMPS", "17M"): ("r8g.48xlarge:2:192", 620.5, 17000000),
                               ("MUMPS", "34M"): ("r8g.48xlarge:3:192", 1042.7, 34000000),
                               ("STRUMPACK", "17M"): ("r8g.48xlarge:1:192", 714.0, 17000000),
                               ("STRUMPACK", "34M"): ("r8g.48xlarge:2:192", 824.5, 34000000)})

    def test_a_table_of_another_solver_is_refused_and_a_leg_recorded_before_the_setting_is_mumps(self):
        with tempfile.TemporaryDirectory() as m:
            configured(m, "STRUMPACK", N17)
            with self.assertRaisesRegex(ValueError, "SOLVER-TABLE"):     # the harness's table of today: MUMPS's
                buildlist.model_rows(m, "p", "/p.json", "3d/k", node_table=dict(buildlist.NODE_TABLE))
            r = buildlist.model_rows(m, "p", "/p.json", "3d/k", node_table=dict(buildlist.NODE_TABLE_STRUMPACK,
                                                                                    solver="STRUMPACK"))[0]
            self.assertEqual(r["layout"], "r8g.48xlarge:1:192")
        with tempfile.TemporaryDirectory() as m:
            configured(m, "MUMPS", N17)
            lp = os.path.join(m, "lib", "legs.json")
            with open(lp) as f:
                rec = json.load(f)
            del rec["legs"][0]["solver"]
            with open(lp, "w") as f:
                json.dump(rec, f)
            self.assertEqual(buildlist.model_rows(m, "p", "/p.json", "3d/k")[0]["layout"], "r8g.48xlarge:2:192")

    def test_the_strumpack_table_reaches_the_measured_sizes(self):
        """decision 2595 (the third speed study's CLASS-TABLE.md): one node to 28.48 M, two to 49.3 M; three nodes (MUMPS's
        92 kB: 39.0 M) are never chosen below two, so above 49.3 M a leg is a MEASUREMENT-LEG; the small classes 9.19 and
        15.94 M (they hold on an image of this code or later: the solver released after the loop, the Cholesky fronts, the
        block solve)."""
        largest = [max(n for n in range(k * 10**6, (k + 1) * 10**6, 1000) if buildlist.leg_nodes(
            n, buildlist.NODE_TABLE_STRUMPACK)[0] == nodes) for k, nodes in ((28, 1), (49, 2))]
        self.assertEqual([round(n / 1e6, 2) for n in largest], [28.48, 49.32])
        self.assertEqual(buildlist.leg_nodes(49330000, buildlist.NODE_TABLE_STRUMPACK), (4, "MEASUREMENT-LEG"))
        for layout, (m, n) in buildlist.SMALL_CLASSES_STRUMPACK.items():   # 3/4 of the class's memory (the harness's types)
            gb = {"r8g.12xlarge:1:48": 398.4, "r8g.24xlarge:1:96": 796.9}[layout]
            self.assertAlmostEqual(n, 0.75 * gb * 1e9 / m, delta=0.05e6)


if __name__ == "__main__":
    unittest.main()
