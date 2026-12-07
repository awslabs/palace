# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""AC-R2: THE 3D LEGS' BLOCK SOLVE (devcut.recipe.BLOCK_SOLVE_SIZE_3D). Solver.Electrostatic.BlockSolveSize 54 in every 3D
leg under both solvers (the corner levels, the element-order legs, the gap check and the count check), after the response
keys and before a cell key; the legs meet the key's conditions at load (STRUMPACK or MUMPS, one multigrid level, FGMRES, no
archive mode, no correction); the sections have no such key; the recipe versions do not move and the build record names the
size. Synthetic folders only."""
import inspect
import json
import os
import shutil
import tempfile
import unittest
from unittest import mock

from devcut import buildlist, configure, recipe
from devcut.tests.test_configure import DRIVE, DRIVE4
from devcut.tests.test_ksp_type import LEGS
from devcut.tests.test_solver_setting import N17, configured
from sections2d import build as build2d
from sections2d import config2d

RESPONSE = ["Save", "ResponseMatrix", "AggregateResponseMatrix", "BlockSolveSize"]


class TheConstant(unittest.TestCase):
    def test_the_size_and_the_record(self):
        self.assertEqual(recipe.BLOCK_SOLVE_SIZE_3D, 54)
        self.assertEqual((recipe.RECIPE_VERSION, recipe.RECIPE_VERSION_V2), ("p10b-recipe-11", "p10b-recipe-12"))
        c = recipe.constants()
        self.assertEqual((c["recipe_version"], c["ksp_type_3d"], c["block_solve_size_3d"]),
                         ("p10b-recipe-11", "FGMRES", 54))

    def test_every_solver_block_meets_the_keys_conditions(self):
        for solver in recipe.LINEAR_SOLVERS_3D:
            b = configure.linear_block(solver)
            self.assertIn(b["Type"], ("STRUMPACK", "MUMPS"), solver)   # SuperLU is refused with the key
            self.assertEqual((b["KSPType"], b["MGMaxLevels"]), ("FGMRES", 1), solver)
            self.assertNotIn("InitialGuess", b, solver)   # Palace's default: an initial guess

    def test_the_sections_have_no_block_key(self):
        for module in (config2d, build2d):
            self.assertNotIn("BlockSolveSize", inspect.getsource(module), module.__name__)


class EveryLeg(unittest.TestCase):
    def test_every_3d_leg_carries_the_key_under_both_solvers(self):
        tags = sorted({t for _, t in LEGS})
        for solver in recipe.LINEAR_SOLVERS_3D:
            with tempfile.TemporaryDirectory() as m:
                configured(m, solver, N17)
                w = os.path.join(m, "mesh", "w0000")
                for t in tags:
                    if t != "base":
                        shutil.copy(os.path.join(w, "thick-base.json"), os.path.join(w, "thick-%s.json" % t))
                run = {"mesh": {t: "/m/thick-%s.msh2" % t for t in tags}, "traces": "/t", "ownership": "/o.csv"}
                legs = LEGS + [(buildlist.COUNT_CHECK_LEG, "base", DRIVE4, "/t-countcheck")]
                with mock.patch.object(configure, "present_attributes", return_value=set(range(3, 10))):
                    configure.write_legs(m, DRIVE, legs, run, os.path.join(m, "lib2"), 1.9,
                                         cell_legs=["thick-r", "thick-r2"], solver=solver,
                                         entry_version={"version": 2, "source": "row"})
                for name, *_ in legs:
                    with open(os.path.join(m, "lib2", name, "config.json")) as f:
                        text = f.read()
                    es = json.loads(text)["Solver"]["Electrostatic"]
                    cell = ["CellMatrix"] if name in ("thick-r", "thick-r2") else []
                    self.assertEqual(list(es), RESPONSE + cell, (solver, name))   # the order: a configuration's bytes
                    self.assertEqual(es["BlockSolveSize"], 54, (solver, name))
                    for refused in ("ResponseArchive", "ResponseCorrection"):
                        self.assertNotIn(refused, text, (solver, name))


if __name__ == "__main__":
    unittest.main()
