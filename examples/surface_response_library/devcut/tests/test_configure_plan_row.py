# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""P10BC-R150: THE PLAN OWNS THE ENTRY VERSION. configure reads the plan row of its problem (the plan directory's
build-list.tsv names it) and follows its version (a version-2 row holds the K record's box); an --entry-version the row
contradicts is refused before any leg: K-BOX (2 of a version-1 row) or ENTRY-VERSION (1 of a version-2 row); a problem
not in a plan directory: the option, else devcut.recipe.ENTRY_VERSION. Synthetic owners only."""

import io
import json
import os
import tempfile
import unittest
from unittest import mock

from devcut import build_library as BLD
from devcut import recipe
from keys import plan3d as PL
from keys import problem3d as P3
from keys.tests import synthetic3d as SY
from keys.tests.test_plan3d import population


def plan_dir(root, version):
    """A keys.plan3d plan of a synthetic population at ENTRY VERSION; returns (its directory, a problem file of it)."""
    pop = population(seed=5, n=8)
    P3.write_preflight(root, SY.meta(), pop, SY.tiers(pop))
    out = os.path.join(root, "plan")
    with mock.patch("sys.stdout", new_callable=io.StringIO):
        assert PL.main(["--preflight", root, "--out", out, "--entry-version", str(version)]) == 0
    probs = sorted(os.listdir(os.path.join(out, "problems")))
    return out, os.path.join(out, "problems", probs[0])


def configure(model, problem, *extra):
    with mock.patch("sys.stdout", new_callable=io.StringIO) as said:
        rc = BLD.main(["configure", "--model", model, "--problem", problem] + list(extra))
    return rc, said.getvalue()


class PlanRowVersion(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        t = self.tmp.name
        (self.p1, self.f1), (self.p2, self.f2) = plan_dir(os.path.join(t, "v1"), 1), plan_dir(os.path.join(t, "v2"), 2)
        self.model = os.path.join(t, "model")
        os.makedirs(self.model)
        with open(os.path.join(self.model, "build.json"), "w") as f:
            json.dump({"built": True, "base": {"final_tag": "r"}}, f)

    def tearDown(self):
        self.tmp.cleanup()

    def test_the_row_is_found_by_the_plan_s_list_and_its_version_read(self):
        key = os.path.basename(self.f2).split(".")[0]
        self.assertEqual(BLD.plan_row_of(self.f2)["key"], key)
        loose = os.path.join(self.tmp.name, "loose.problem.json")
        with open(self.f2) as f, open(loose, "w") as g:
            g.write(f.read())
        self.assertIsNone(BLD.plan_row_of(loose))  # not in a plan directory
        ns = lambda f, v: mock.Mock(problem=f, entry_version=v)  # noqa: E731
        self.assertEqual([BLD.entry_version_for(ns(f, v)) for f, v in ((self.f1, None), (self.f2, None), (self.f1, 1),
                                                                         (self.f2, 2), (loose, 1), (loose, None))],
                         [1, 2, 1, 2, 1, recipe.ENTRY_VERSION])

    def test_an_option_the_row_contradicts_is_refused_by_name_before_any_leg(self):
        for problem, asked, word in ((self.f1, "2", "K-BOX: "), (self.f2, "1", "ENTRY-VERSION: ")):
            rc, said = configure(self.model, problem, "--entry-version", asked)
            self.assertEqual((rc, said.split(" ")[:2]), (2, ["CONFIGURE", "REFUSED"]), said)
            self.assertIn(word, said)
            self.assertEqual(sorted(os.listdir(self.model)), ["build.json"])  # no drive set, no leg
        rc, said = configure(self.model, self.f1)  # the row's version: no refusal of the version (the next step's word)
        self.assertNotIn("K-BOX", said)
        self.assertNotIn("ENTRY-VERSION", said)


if __name__ == "__main__":
    unittest.main()
