# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE PLAN ROW NAMES ITS REPRESENTATIVE'S OWNER (ruling P10BC-R157 A; keys.plan3d.write): every row file carries 'owner',
the owner whose problem is the row's (a pooled plan's owner is the pooled preflight's: POOL.json's 'owners' maps it to its
set and its own owner), BESIDE the problem record, never inside it (the stored problem stays the row's problem bytes,
P10BC-R154 (6)); a pooled preflight's POOL.json is copied into the plan directory byte for byte, its sha256 in
plan-run.json. The builders' samples step routes each model to its set's device by it."""
import hashlib
import json
import os
import tempfile
import unittest

from keys import plan3d as PL
from keys import poolpreflight as PP
from keys.tests.test_cover3d import moved
from keys.tests.test_poolpreflight import preflight


def rows_of(plan):
    with open(os.path.join(plan, "build-list.tsv")) as f:
        lines = [x.rstrip("\n").split("\t") for x in f]
    return [dict(zip(lines[0], x)) for x in lines[1:]]


def load(path):
    with open(path) as f:
        return json.load(f)


class PlanRowOwner(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        t = self.tmp.name
        self.c1 = preflight(os.path.join(t, "c1"), [moved(0, 0.0, weight=1000), moved(2, 0.05, weight=7)])
        self.c2 = preflight(os.path.join(t, "c2"), [moved(0, 0.0, weight=2500), moved(1, 0.1, weight=11)],
                            mesh_sha256="2" * 64, config_sha256="3" * 64)

    def tearDown(self):
        self.tmp.cleanup()

    def test_a_pooled_plan_row_names_its_pooled_owner_beside_its_problem_and_the_pool_file_is_copied(self):
        t = self.tmp.name
        pool, plan = os.path.join(t, "pool"), os.path.join(t, "plan")
        self.assertEqual(PP.main(["--set", "chip1", self.c1, "--set", "chip2", self.c2, "--out", pool]), 0)
        self.assertEqual(PL.main(["--preflight", pool, "--out", plan]), 0)
        doc, rec = load(os.path.join(plan, PP.POOL_FILE)), load(os.path.join(plan, "plan-record.json"))
        with open(os.path.join(pool, PP.POOL_FILE), "rb") as f, open(os.path.join(plan, PP.POOL_FILE), "rb") as g:
            raw = f.read()
            self.assertEqual(g.read(), raw)
        self.assertEqual(load(os.path.join(plan, "plan-run.json"))["files_sha256"][PP.POOL_FILE], hashlib.sha256(raw).hexdigest())
        members = {r["key"]: r["members"] for r in rec["reps"]}
        labels = []
        for r in rows_of(plan):
            row = load(os.path.join(plan, r["plan_row"]))
            self.assertIn("owner", row)
            self.assertNotIn("owner", row["problem"])                 # beside the problem record, never in it
            self.assertIn(row["owner"], members[row["key"]])          # the representative is one of its members
            labels.append(doc["owners"][row["owner"]][0])
        self.assertEqual(sorted(labels), ["chip1", "chip1", "chip2"])  # the common corner's representative: chip1's

    def test_a_plan_of_a_preflight_without_a_pool_file_has_none_and_its_rows_name_their_owner(self):
        plan = os.path.join(self.tmp.name, "plan")
        self.assertEqual(PL.main(["--preflight", self.c1, "--out", plan]), 0)
        self.assertFalse(os.path.exists(os.path.join(plan, PP.POOL_FILE)))
        self.assertNotIn(PP.POOL_FILE, load(os.path.join(plan, "plan-run.json"))["files_sha256"])
        owners = sorted(load(os.path.join(plan, r["plan_row"]))["owner"] for r in rows_of(plan))
        self.assertEqual(owners, [0, 2])


if __name__ == "__main__":
    unittest.main()
