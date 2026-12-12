# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""The far recipe: its names beside today's, its record, the plan that names it, the entry's name."""
import json
import os
import re
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from unittest import mock

from devcut import build_library, entry, localdev, mesh, recipe, window  # noqa: E402
from devcut.tests.test_far_form_tables import PRODUCT_TABLE, TABLES  # noqa: E402

PRODUCT = TABLES[PRODUCT_TABLE]   # the product's table as the tables' test names it (a change of table: PRODUCT_TABLE)


class TestFarRecipeNames(unittest.TestCase):
    def test_today_is_the_default_and_its_record_has_no_far_numbers(self):
        self.assertEqual(recipe.constants(), recipe.constants(recipe.RECIPE_VERSION))
        self.assertNotIn("far", recipe.constants())
        self.assertEqual(recipe.constants()["recipe_version"], "p10b-recipe-11")

    def test_the_far_record_is_today_s_with_its_name_and_far_numbers_only(self):
        far = recipe.constants(recipe.RECIPE_VERSION_FAR)
        self.assertEqual(far.pop("far"), {"forms": ["law", "faced-sheet", "today"], "slope": 0.5, "bin_ratio": 2.0 ** 0.5,
                                          "sub_step_um": 0.05, "cure": "a column boundary at each owned stretch's end",
                                          "table": [[list(k), PRODUCT[k]] for k in recipe.FAR_FORM_KEYS]})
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
    def name(self, meshed, version, table=None):
        with tempfile.TemporaryDirectory() as m:
            with open(os.path.join(m, "build.json"), "w") as f:   # the recipe record as the build writes it
                rec = recipe.constants(meshed) if meshed in (recipe.RECIPE_VERSION, recipe.RECIPE_VERSION_FAR) else {}
                if table is not None:
                    rec["far"]["table"] = table
                json.dump({"recipe": dict(rec, recipe_version=meshed)}, f)
            row = {"problem": {k: 0 for k in entry.entrycheck.PROBLEM_BOX}} if version == 2 else None
            return entry.recipe_version_of(m, row)

    def test_each_recipe_names_its_own_pair(self):
        self.assertEqual([self.name("p10b-recipe-11", v) for v in (1, 2)], ["p10b-recipe-11", "p10b-recipe-12"])
        self.assertEqual([self.name("p10b-recipe-13", v) for v in (1, 2)], ["p10b-recipe-13", "p10b-recipe-14"])
        with self.assertRaisesRegex(entry.InputRefused, "^RECIPE: the model's meshes are p10b-recipe-12, this builder"):
            self.name("p10b-recipe-12", 1)

    def test_one_table_a_recipe_version(self):   # a far build prepared under another table is refused, never stored
        other = next(t for t in TABLES.values() if t != recipe.FAR_FORM_TABLE)   # a table measured, not the product's
        for v in (1, 2):
            with self.assertRaisesRegex(entry.InputRefused, "^RECIPE: the model's far forms were chosen by the table"):
                self.name("p10b-recipe-13", v, recipe.far_table_record(other))
            with self.assertRaisesRegex(entry.InputRefused, r"^RECIPE: the model's far forms were chosen by the table \[\],"):
                self.name("p10b-recipe-13", v, [])   # a far build record with no table
        self.assertEqual(self.name("p10b-recipe-13", 2, recipe.far_table_record()), "p10b-recipe-14")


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


class TestFarForm(unittest.TestCase):
    """THE CLASS SWITCH: one function of (the class, holds a facing sheet) by one table (its tables: test_far_form_tables)."""

    def test_the_product_s_table_is_the_one_named(self):
        for (cls, holds), form in PRODUCT.items():
            self.assertEqual(recipe.far_form(cls, holds), form)

    def test_a_job_of_an_undecided_form_is_refused_never_today_s(self):
        w = mock.Mock(far={"recipe": recipe.RECIPE_VERSION_FAR, "ends": "/m/slot-ends.json"})
        with self.assertRaises(ValueError):
            mesh.far_job_keywords(w)
        w.far["form"] = "law"
        self.assertEqual(mesh.far_job_keywords(w), {"far_form": "law", "cure_ends": "/m/slot-ends.json"})

    def base(self, cls, holds, form=None):
        """base_and_retry under the far recipe on a planted cut (of the class CLS; a facing sheet: HOLDS), not meshed: the
        far form of every attempt's job and the base record's far."""
        seen = []
        w = mock.Mock(far=dict({"recipe": recipe.RECIPE_VERSION_FAR, "ends": "-"}, **({"form": form} if form else {})))

        def attempt(w, dev, d, tag, numbers, R, row_law="today", gap_field=None):
            seen.append(mesh.far_job_keywords(w)["far_form"])
            return {"tag": tag, "gates": {"pass": True, "failed": []}}
        sheets = [("L1", {}), ("L2", {})] if holds else []
        with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh, "attempt", side_effect=attempt), \
                mock.patch.object(mesh.jgap, "junction_gap_class", return_value={"class": cls}), \
                mock.patch.object(mesh.split_planes, "plane_sets", return_value=sheets):
            for name, obj in (("facts.json", {"planes": []}), ("pset-thick.json", {"Planes": []})):
                with open(os.path.join(d, name), "w") as f:
                    json.dump(obj, f)
            return seen, mesh.base_and_retry(w, None, d, 1.9)["far"]

    def test_the_switch_decides_before_the_base_attempt_and_records_the_facing_sheet(self):
        for cls, holds in ((True, False), (False, True)):
            want = PRODUCT[(cls, holds)]
            self.assertEqual(self.base(cls, holds), ([want], {"form": want, "holds_facing_sheet": holds}))
        self.assertEqual(self.base(True, True, form="today"), (["today"], {"form": "today", "holds_facing_sheet": True}))

    def test_the_mesher_s_numbers_are_the_recipe_s_and_rule_b8_s(self):
        here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        with open(os.path.join(here, "..", "..", "cpw3d_surface", "window_validation", "far_law.jl")) as f:
            law = f.read()
        with open(os.path.join(here, "mesher.jl")) as f:
            jl = f.read()

        def num(text, name):
            return float(re.search(r"^const %s = ([0-9.]+)" % name, text, re.M).group(1))
        self.assertEqual(num(law, "FAR_SLOPE"), recipe.FAR_SLOPE)
        self.assertEqual(num(law, "FAR_SUB_STEP_UM"), recipe.FAR_SUB_STEP_UM)
        self.assertEqual(num(law, "B8_DIVISOR"), window.B8_DIVISOR)
        self.assertEqual(num(law, "B8_GAP_UM"), window.B8_GAP)
        # the cure's tolerance: three readings rounded to the snap's quantum (far_law.jl's derivation), the quantum F1's
        self.assertEqual(float(re.search(r"^const PLAN_SNAP_UM = ([0-9.e-]+)", law, re.M).group(1)), localdev.SNAP_UM)
        self.assertIn("\nconst CURE_TOL_UM = 3.0 * PLAN_SNAP_UM / sqrt(2.0)\n", law)
        q = localdev.SNAP_UM   # the third reading: a vertex the window makes is rounded by window.ring at the same quantum
        made = [window.ring([[f * q, 0.0], [1.0, 0.0], [1.0, 1.0], [f * q, 0.0]])[0][0] for f in (0.4, 0.6)]
        self.assertEqual(made, [0.0, q])
        self.assertIn('const FAR_FORMS = ("%s")' % '", "'.join(recipe.FAR_FORMS), jl)
        # the band-top bins: bin j starts at t FAR_BIN_RATIO^j (the ratio recorded in build.json is the mesher's literal)
        self.assertIn("far_bin_size(j::Int, t::Float64, size_max::Float64) = min(size_max, t * 2.0^(j / 2))", law)
        self.assertIn("floor(Int, 2.0 * log2(max(hypot(b[1] - a[1], b[2] - a[2]), t) / t) + 1.0e-9)", law)
        self.assertEqual(recipe.FAR_BIN_RATIO, 2.0 ** (1 / 2))


class TestTheCuresInput(unittest.TestCase):
    """build_library.slot_ends: both plan ends of every segment of every owned sub-slot, once, sorted, at 9 decimals."""

    def ends(self, owned, claim=None):
        with tempfile.TemporaryDirectory() as m:
            with open(os.path.join(m, "row.json"), "w") as f:
                json.dump({"windows": [{"claim_segments": claim or []}]}, f)
            with mock.patch.object(build_library, "owned_sub_slots", return_value=(owned, None)):
                return entry.load(build_library.slot_ends(m, {}))

    def test_a_two_segment_slot_gives_its_three_points(self):
        L = [[(0.0, 0.0, 0.0, 5.0, 0.0, 0.0), (5.0, 0.0, 0.0, 5.0, 3.0000000004, 0.0)]]   # an L: two segments, one turn
        self.assertEqual(self.ends(L), {"ends": [[0.0, 0.0], [5.0, 0.0], [5.0, 3.0]], "owned_slots": 1})
        two = L + [[(9.0, 1.0, 0.0, 12.0, 1.0, 0.0)]]   # a second owned sub-slot: its two ends too
        self.assertEqual(self.ends(two)["ends"], [[0.0, 0.0], [5.0, 0.0], [5.0, 3.0], [9.0, 1.0], [12.0, 1.0]])

    def test_no_owned_rows_take_the_claim_s_segments(self):
        claim = [[1.0, 2.0, 0.0, 4.0, 2.0, 0.0], [4.0, 2.0, 0.0, 4.0, 7.0, 0.0]]
        self.assertEqual(self.ends(None, claim), {"ends": [[1.0, 2.0], [4.0, 2.0], [4.0, 7.0]], "owned_slots": 1})


if __name__ == "__main__":
    unittest.main()
