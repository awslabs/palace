# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FAR FORM'S TABLES. devcut.recipe.far_form is one function of (the cut's junction-gap class, whether it holds a
facing sheet: a faced plane with an edge in the box), read before the base attempt. The product holds ONE table
(recipe.FAR_FORM_TABLE, one line); the three tables measured are named HERE ONLY, every answer written out:
  cautious            the class takes faced-sheet, any other cut law;
  every-cut-faced     every cut faced-sheet (the own plane at today's mesh);
  by-the-facing-edge  faced-sheet where the cut is of the class or its facing sheet holds an edge; law where neither.
A change of the product's table is its one line in recipe.py and PRODUCT_TABLE here, and the recipe's version names with
them (a new table: new names); no key, plan or environment picks one.
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import itertools
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import mesh, recipe  # noqa: E402

FS, LAW = "faced-sheet", "law"
TABLES = {   # key: (of the junction-gap class, holds a facing sheet)
    "cautious": {(True, True): FS, (True, False): FS, (False, True): LAW, (False, False): LAW},
    "every-cut-faced": {(True, True): FS, (True, False): FS, (False, True): FS, (False, False): FS},
    "by-the-facing-edge": {(True, True): FS, (True, False): FS, (False, True): FS, (False, False): LAW},
}
PRODUCT_TABLE = "by-the-facing-edge"


def switched(cls, holds):
    """the form devcut.mesh.base_and_retry decides for a planted cut (of the class CLS; a facing sheet: HOLDS), not meshed."""
    w = mock.Mock(far={"recipe": recipe.RECIPE_VERSION_FAR, "ends": "-"})
    sheets = [("L1", {}), ("L2", {})] if holds else []
    with tempfile.TemporaryDirectory() as d, \
            mock.patch.object(mesh, "attempt", return_value={"tag": "base", "gates": {"pass": True, "failed": []}}), \
            mock.patch.object(mesh.jgap, "junction_gap_class", return_value={"class": cls}), \
            mock.patch.object(mesh.split_planes, "plane_sets", return_value=sheets):
        for name, obj in (("facts.json", {"planes": []}), ("pset-thick.json", {"Planes": []})):
            with open(os.path.join(d, name), "w") as f:
                json.dump(obj, f)
        return mesh.base_and_retry(w, None, d, 1.9)["far"]["form"]


class FarFormTables(unittest.TestCase):
    def test_the_product_holds_the_named_table_and_the_three_differ(self):
        self.assertEqual(recipe.FAR_FORM_TABLE, TABLES[PRODUCT_TABLE])
        self.assertEqual([n for n, t in TABLES.items() if t == recipe.FAR_FORM_TABLE], [PRODUCT_TABLE])
        self.assertEqual(len({tuple(sorted(t.items())) for t in TABLES.values()}), 3)

    def test_the_recipe_s_names_are_its_table_s(self):   # one table a recipe version: a new table takes new names
        self.assertEqual({recipe.RECIPE_VERSION_FAR: PRODUCT_TABLE, recipe.RECIPE_VERSION_FAR_V2: PRODUCT_TABLE},
                         {"p10b-recipe-13": "by-the-facing-edge", "p10b-recipe-14": "by-the-facing-edge"})

    def test_each_table_answers_each_pair(self):
        for name, table in TABLES.items():
            for cls, holds in itertools.product((True, False), repeat=2):
                with self.subTest(table=name, cls=cls, holds=holds):
                    self.assertEqual(recipe.far_form(cls, holds, table), table[(cls, holds)])

    def test_every_table_covers_the_four_pairs_with_built_forms_never_the_net_s(self):
        self.assertEqual(set(recipe.FAR_FORM_KEYS), set(itertools.product((True, False), repeat=2)))
        for table in TABLES.values():
            self.assertEqual(set(table), set(recipe.FAR_FORM_KEYS))
            self.assertLessEqual(set(table.values()), {recipe.FAR_LAW, recipe.FAR_FACED_SHEET})
        self.assertNotIn(recipe.FAR_TODAY, recipe.FAR_FORM_TABLE.values())

    def test_the_class_switch_follows_whichever_table_the_product_holds(self):
        for name, table in TABLES.items():
            with mock.patch.object(recipe, "FAR_FORM_TABLE", table):
                for cls, holds in itertools.product((True, False), repeat=2):
                    with self.subTest(table=name, cls=cls, holds=holds):
                        self.assertEqual(switched(cls, holds), table[(cls, holds)])


if __name__ == "__main__":
    unittest.main()
