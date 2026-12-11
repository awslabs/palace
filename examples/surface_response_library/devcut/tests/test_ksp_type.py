# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""BS2-R3: THE 3D LEGS' KRYLOV WRAPPER (devcut.recipe.KSP_TYPE_3D). KSPType FGMRES in the Solver.Linear block of every 3D leg
under both solvers (the corner levels, the element-order legs, the gap check and the count check), the sections' own block
untouched (CG); the recipe versions moved with it (p10b-recipe-11, a version-2 build p10b-recipe-12) and the build record
names the wrapper. Synthetic folders only."""
import json
import os
import shutil
import tempfile
import unittest
from unittest import mock

from devcut import buildlist, configure, recipe
from devcut.tests.test_configure import DRIVE, DRIVE4
from devcut.tests.test_solver_setting import N17, configured
from sections2d import config2d

BLOCK = {"Type": "MUMPS", "KSPType": "FGMRES", "Tol": 1e-12, "MaxIts": 1000, "EstimatorTol": 1.0, "EstimatorMaxIts": 5,
         "EstimatorMG": False, "MGMaxLevels": 1}
BLOCKS = {"MUMPS": BLOCK, "STRUMPACK": dict(BLOCK, Type="STRUMPACK", ColumnOrdering="PTScotch")}
# every kind of 3D leg a model can have (devcut.build_library.step_configure): (leg, the mesh tag it runs on)
LEGS = ([("thick-r", "base"), ("thick-r2", "cr2"), (buildlist.THIRD_LEVEL_LEG, "cr4"), (buildlist.GAP_CHECK_LEG, "gapcheck")]
        + [(x, "base") for x in buildlist.ORDER_LEGS])


class TheBlock(unittest.TestCase):
    def test_the_linear_block_of_each_solver_is_pinned_key_for_key_in_order(self):
        self.assertEqual(recipe.KSP_TYPE_3D, "FGMRES")
        self.assertEqual(recipe.LINEAR_SOLVERS_3D, ("MUMPS", "STRUMPACK"))
        for solver in recipe.LINEAR_SOLVERS_3D:
            b = configure.linear_block(solver)
            self.assertEqual(list(b.items()), list(BLOCKS[solver].items()), solver)   # the order: a configuration's bytes
        self.assertEqual(configure.LINEAR["KSPType"], configure.LINEAR_STRUMPACK["KSPType"])

    def test_the_sections_block_is_untouched(self):
        self.assertEqual(config2d.LINEAR["KSPType"], "CG")

    def test_the_recipe_versions_moved_and_the_build_record_names_the_wrapper(self):
        self.assertEqual((recipe.RECIPE_VERSION, recipe.RECIPE_VERSION_V2), ("p10b-recipe-11", "p10b-recipe-12"))
        c = recipe.constants()
        self.assertEqual((c["recipe_version"], c["ksp_type_3d"]), ("p10b-recipe-11", "FGMRES"))


class EveryLeg(unittest.TestCase):
    def test_a_version_2_configure_writes_the_key_in_every_leg_under_both_solvers(self):
        tags = sorted({t for _, t in LEGS})
        for solver in recipe.LINEAR_SOLVERS_3D:
            with tempfile.TemporaryDirectory() as m:
                configured(m, solver, N17)                     # the folder (its mesh records: thick-base.json)
                w = os.path.join(m, "mesh", "w0000")
                for t in tags:
                    if t != "base":
                        shutil.copy(os.path.join(w, "thick-base.json"), os.path.join(w, "thick-%s.json" % t))
                run = {"mesh": {t: "/m/thick-%s.msh2" % t for t in tags}, "traces": "/t", "ownership": "/o.csv"}
                legs = LEGS + [(buildlist.COUNT_CHECK_LEG, "base", DRIVE4, "/t-countcheck")]
                with mock.patch.object(configure, "present_attributes", return_value=set(range(3, 10))):
                    rec = configure.write_legs(m, DRIVE, legs, run, os.path.join(m, "lib2"), 1.9,
                                               cell_legs=["thick-r", "thick-r2"], solver=solver,
                                               entry_version={"version": 2, "source": "row"})
                self.assertEqual([x["name"] for x in rec["legs"]], [x[0] for x in legs])
                self.assertEqual(rec["cell"]["legs"], ["thick-r", "thick-r2"])
                for name, *_ in legs:
                    with open(os.path.join(m, "lib2", name, "config.json")) as f:
                        linear = json.load(f)["Solver"]["Linear"]
                    self.assertEqual(list(linear.items()), list(BLOCKS[solver].items()), (solver, name))


if __name__ == "__main__":
    unittest.main()
