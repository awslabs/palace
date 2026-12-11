# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""The far recipe (decision 2606): its names beside today's, its record, the plan that names it, the entry's name."""
import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from unittest import mock

from devcut import entry, mesh, recipe  # noqa: E402


class TestFarRecipeNames(unittest.TestCase):
    def test_today_is_the_default_and_its_record_has_no_far_numbers(self):
        self.assertEqual(recipe.constants(), recipe.constants(recipe.RECIPE_VERSION))
        self.assertNotIn("far", recipe.constants())
        self.assertEqual(recipe.constants()["recipe_version"], "p10b-recipe-11")

    def test_the_far_record_is_today_s_with_its_name_and_far_numbers_only(self):
        far = recipe.constants(recipe.RECIPE_VERSION_FAR)
        self.assertEqual(far.pop("far"), {"forms": ["law", "faced-sheet", "today"], "slope": 0.5, "bin_ratio": 2.0 ** 0.5,
                                          "sub_step_um": 0.05, "cure": "a column boundary at each owned stretch's end"})
        self.assertEqual(far, dict(recipe.constants(), recipe_version="p10b-recipe-13"))
        self.assertEqual(recipe.RECIPE_VERSIONS, {"p10b-recipe-11": "p10b-recipe-12", "p10b-recipe-13": "p10b-recipe-14"})

    def test_a_name_of_no_recipe_is_refused(self):
        with self.assertRaisesRegex(ValueError, "^RECIPE: 'p10b-recipe-12' is not a recipe of this builder"):
            recipe.constants("p10b-recipe-12")


class TestThePlanNamesTheRecipe(unittest.TestCase):
    def test_absent_is_today_s_and_the_far_name_is_read(self):
        self.assertEqual(recipe.recipe_of_plan({"samples_version": 1}), "p10b-recipe-11")
        self.assertEqual(recipe.recipe_of_plan({"recipe": "p10b-recipe-13"}), "p10b-recipe-13")

    def test_a_version_2_name_or_an_unknown_one_is_refused(self):
        for name in ("p10b-recipe-12", "p10b-recipe-14", "p10b-recipe-10", ""):
            with self.assertRaisesRegex(ValueError, "^RECIPE: the plan names"):
                recipe.recipe_of_plan({"recipe": name})


class TestTheEntrysName(unittest.TestCase):
    def name(self, meshed, version):
        with tempfile.TemporaryDirectory() as m:
            with open(os.path.join(m, "build.json"), "w") as f:
                json.dump({"recipe": {"recipe_version": meshed}}, f)
            row = {"problem": {k: 0 for k in entry.entrycheck.PROBLEM_BOX}} if version == 2 else None
            return entry.recipe_version_of(m, row)

    def test_each_recipe_names_its_own_pair(self):
        self.assertEqual([self.name("p10b-recipe-11", v) for v in (1, 2)], ["p10b-recipe-11", "p10b-recipe-12"])
        self.assertEqual([self.name("p10b-recipe-13", v) for v in (1, 2)], ["p10b-recipe-13", "p10b-recipe-14"])
        with self.assertRaisesRegex(entry.InputRefused, "^RECIPE: the model's meshes are p10b-recipe-12, this builder"):
            self.name("p10b-recipe-12", 1)


class TestTheFarJobLine(unittest.TestCase):
    def line(self, **kw):
        w = mesh.Worker.__new__(mesh.Worker)
        w.p, w.done = mock.Mock(), mock.Mock()
        w.p.poll.return_value = None
        w.done.wait.side_effect = lambda t: setattr(w, "seen", True) or True   # the worker's DONE line
        self.assertEqual(w.job("/d", "base", (0.01, 0.25, 0.25, 0.5), 1.0, z_interval_max_um=1.9, **kw), "DONE")
        return w.p.stdin.write.call_args[0][0]

    def test_the_17th_and_18th_tokens_follow_every_token_before_them(self):
        today = self.line(region_size_max_um=1.25)
        self.assertEqual(self.line(region_size_max_um=1.25, far_form="today", cure_ends="/m/slot-ends.json"),
                         today[:-1] + " NaN today /m/slot-ends.json\n")
        self.assertEqual(self.line(far_form="law"), self.line()[:-1] + " NaN NaN law -\n")


if __name__ == "__main__":
    unittest.main()
