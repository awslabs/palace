# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""A NOT-BUILT ENTRY ON A VERSION-2 PLAN ROW (ruling P10BC-R157 D; devcut.entry.entry_version_of): a model whose legs were
never configured (the build did not make it: no lib/legs.json, no cell record) takes its PLAN ROW's entry version (2 where
the row's problem holds the K record's box, R150's rule), is written NOT-BUILT under the version-2 recipe's name and read
by the tree's reference copy of the tool of record (READ). Before this rule such an entry was version 1 and its version-2
row refused FIELD-EXTRA. On a version-1 row it stays version 1, as before."""
import importlib.util
import os
import shutil
import tempfile
import unittest

from devcut import entry, recipe
from devcut.tests import synth_entry as se

_spec = importlib.util.spec_from_file_location("schema2_reference", os.path.join(
    os.path.dirname(__file__), "..", "..", "sections2d", "tests", "fixtures", "schema2_reference.py"))
REF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(REF)
BOX = dict(frame_M=[[1.0, 0.0], [0.0, 1.0]], frame_O=[0.0, 0.0], K_box=[0.0, 10.0, 0.0, 10.0])   # the plan's K record box


class NotBuiltVersion2(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.mdir, self.prob, _ = se.write_model(self.tmp, built=False)      # the build's NUMBER: MESH-GATE r:G7 -> half:G7
        shutil.rmtree(os.path.join(self.mdir, "drive"))
        shutil.rmtree(os.path.join(self.mdir, "lib"), ignore_errors=True)   # the configure step never ran
        os.makedirs(os.path.join(self.mdir, "mesh", "w0000"))
        se.dump(os.path.join(self.mdir, "mesh", "w0000", "facts.json"), {"box": [-2.5, -1, 3.0, 4.0], "z": [-21.68, 26.48]})
        se.dump(self.prob, dict(se.page_problem(), K_grow=0.25))   # the K record's box needs a width
        se.bind(self.mdir, self.prob)
        self.assertFalse(os.path.exists(os.path.join(self.mdir, "lib", "legs.json")))   # never configured

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def write(self, row_problem, rv):
        P = entry.read_problem(self.prob)
        self.store = os.path.join(self.tmp, "store")
        target = os.path.join(self.store, "3d", P["key"], rv, entry.profile_stamp(P["profile"]), "NONE", "b0001")
        plan = dict(se.PLAN, problem=row_problem, limit_form="NONE", legs=[])
        return entry.write_entry(self.prob, plan, [], os.path.join(self.mdir, "drive", "basis.npz"), target)

    def tool(self, name):
        """the tool's read of the stored build (READ or REFUSED <check>) against an index of its own stamps."""
        e = REF.load_json(os.path.join(self.store, name, "entry.json"))
        st = e["stamps"]
        idx = REF.new_index(st["interface_layers"], st["substrate_permittivity"], st["profile"],
                            mode_count=recipe.MODE_COUNT if e["entry_version"] == 2 else None)
        idx.update(MatchingRadius=st["R_um"], MatchingTolerance=st["t_R"], MetalLaw=st["metal_law"], CrackForm=st["crack_form"],
                   RuleVersion=st["rule_version"], Test=False, LimitForm={"form": "NONE", "exponents": None})
        try:
            REF.read_build(self.store, REF.index_row(self.store, name), idx, "3D", field="electrostatic", facts=[])
        except REF.Refused as r:
            return "REFUSED " + r.name
        return "READ"

    def test_a_version_2_row_gives_a_version_2_not_built_entry_the_tool_reads(self):
        row = dict(se.PLAN_PROBLEM, K_grow=0.25, **BOX)
        self.assertEqual((entry.entry_version_of(self.mdir, dict(se.PLAN, problem=row)), entry.entry_version_of(self.mdir)),
                         (2, 1))
        word, name, sha = self.write(row, recipe.RECIPE_VERSION_V2)
        e = entry.load(os.path.join(self.store, name, "entry.json"))
        self.assertEqual((word, sha, e["entry_version"], e["state"], e["not_built"]["cause"], e["K"]),
                         ("NOT-BUILT", "-", 2, "NOT-BUILT", "MESH-GATE", recipe.MODE_COUNT))
        self.assertEqual({k: e["problem"][k] for k in BOX}, BOX)
        self.assertEqual(self.tool(name), "READ")

    def test_a_version_1_row_stays_version_1_and_the_other_recipe_name_is_refused(self):
        word, name, _ = self.write(dict(se.PLAN_PROBLEM, K_grow=0.25), entry.RECIPE_VERSION)
        self.assertEqual((word, entry.load(os.path.join(self.store, name, "entry.json"))["entry_version"]), ("NOT-BUILT", 1))
        with self.assertRaises(entry.InputRefused):   # a version-2 row's entry under the version-1 recipe's name
            self.write(dict(se.PLAN_PROBLEM, K_grow=0.25, **BOX), entry.RECIPE_VERSION)


if __name__ == "__main__":
    unittest.main()
