# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""keys/poolpreflight.py (ruling P10BC-R146 (3)): the pooled preflight of several chips: one set alone planned by
keys.plan3d byte for byte as its source; two sets: the owners moved in label order, the bytes free of the order of
the --set options, a problem common to the sets ONE model whose weight is the sum, ranks unique; POOL.json names
its sources; a rule field that differs, a bad label, a set with refused problems: refused by name. Synthetic owners."""

import io
import json
import math
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from keys import plan3d as PL
from keys import poolpreflight as PP
from keys import problem3d as P3
from keys.tests import synthetic3d as SY
from keys.tests.test_cover3d import moved


def preflight(d, problems, **meta):
    P3.write_preflight(d, SY.meta(**meta), problems, SY.tiers(problems))
    return d


def files(out):
    got = {}
    for root, _, names in os.walk(out):
        for n in names:
            if n != "plan-run.json":
                with open(os.path.join(root, n), "rb") as f:
                    got[os.path.relpath(os.path.join(root, n), out)] = f.read()
    return got


def plan_files(pre_dir, out):
    assert PL.main(["--preflight", pre_dir, "--out", out]) == 0
    return files(out)


class PoolPreflight(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        t = self.tmp.name
        # chip1: the common corner (y 0) at owner 0 and its own one at owner 2 (owner 1: a section home, tier 1);
        # chip2: the common corner again (owner 0, another weight) and a corner of its own
        self.c1 = preflight(os.path.join(t, "c1"), [moved(0, 0.0, weight=1000), moved(2, 0.05, weight=7)])
        self.c2 = preflight(os.path.join(t, "c2"), [moved(0, 0.0, weight=2500), moved(1, 0.1, weight=11)],
                            mesh_sha256="2" * 64, config_sha256="3" * 64)

    def tearDown(self):
        self.tmp.cleanup()

    def run_cli(self, argv):
        with mock.patch("sys.stdout", new_callable=io.StringIO) as said:
            rc = PP.main(argv)
        return rc, said.getvalue()

    def test_one_set_alone_is_planned_byte_for_byte_as_its_source(self):
        out = os.path.join(self.tmp.name, "one")
        rc, said = self.run_cli(["--set", "chip1", self.c1, "--out", out])
        self.assertEqual(rc, 0, said)
        for k in PP.FILES:
            with open(os.path.join(out, k), "rb") as f, open(os.path.join(self.c1, k), "rb") as g:
                self.assertEqual(f.read(), g.read(), k)
        mine = plan_files(out, os.path.join(self.tmp.name, "plan-one"))
        with open(os.path.join(out, PP.POOL_FILE), "rb") as f:   # P10BC-R157 A: the plan step copies POOL.json beside
            self.assertEqual(mine.pop(PP.POOL_FILE), f.read())      # its files, byte for byte; the rest is the source's plan
        self.assertEqual(mine, plan_files(self.c1, os.path.join(self.tmp.name, "plan-src")))
        self.assertGreater(len(mine), 3)

    def test_two_sets_one_plan_the_common_corner_once_the_bytes_free_of_the_options_order(self):
        t = self.tmp.name
        ab, ba = os.path.join(t, "ab"), os.path.join(t, "ba")
        self.assertEqual(self.run_cli(["--set", "chip1", self.c1, "--set", "chip2", self.c2, "--out", ab])[0], 0)
        self.assertEqual(self.run_cli(["--set", "chip2", self.c2, "--set", "chip1", self.c1, "--out", ba])[0], 0)
        self.assertEqual(files(ab), files(ba))
        pre = P3.read_preflight(ab)
        self.assertEqual([P["owner"] for P in pre["problems"]], [0, 2, 3, 4])  # chip2's owners after chip1's 3
        with np.load(os.path.join(ab, "owners.npz")) as f:
            self.assertEqual(f["tier"].tolist(), [2, 1, 2, 2, 2])  # the sets' own tiers, concatenated
        with open(os.path.join(ab, PP.POOL_FILE)) as f:
            doc = json.load(f)
        self.assertEqual([(s["label"], s["offset"], s["owners"], s["problems"]) for s in doc["sets"]],
                         [("chip1", 0, 3, 2), ("chip2", 3, 2, 2)])
        self.assertEqual((doc["sets"][1]["mesh_sha256"], doc["sets"][1]["config_sha256"]), ("2" * 64, "3" * 64))
        self.assertEqual(doc["sets"][0]["files_sha256"]["owners.npz"], PP._sha256(os.path.join(self.c1, "owners.npz")))
        self.assertEqual(doc["owners"], [["chip1", 0], ["chip1", 1], ["chip1", 2], ["chip2", 0], ["chip2", 1]])
        res = PL.plan(pre)
        reps = [r for r in res["reps"] if not r["seed"]]
        self.assertEqual(sorted(r["rank"] for r in reps), [0, 1, 2])  # three models, ranks unique
        common = [r for r in reps if sorted(r["members"]) == [0, 3]]
        self.assertEqual(len(common), 1)
        self.assertEqual(sum(P["weight"] for P in pre["problems"] if P["owner"] in (0, 3)), 3500)  # exact integers

    def test_a_rule_field_that_differs_a_bad_label_and_refused_problems_are_refused_by_name(self):
        t = self.tmp.name
        for k, v in (("R_um", math.nextafter(SY.R_UM, 2.0)), ("t_R", 0.0200001), ("k_source", "PRODUCT"),
                     ("profile", dict(SY.meta()["profile"], OveretchDepth=0.06))):
            Q = moved(0, 0.0)
            if k == "profile":  # a set's problems carry its profile (the reader's PROFILE check)
                Q["profile"] = [v[n] for n in P3.PROFILE_NAMES]
            other = preflight(os.path.join(t, "x-" + k), [Q], **{k: v})
            rc, said = self.run_cli(["--set", "chip1", self.c1, "--set", "chip2", other, "--out", os.path.join(t, k)])
            self.assertEqual((rc, said.split(" (")[0]), (2, "POOLPREFLIGHT REFUSED-INPUT"), k)
            self.assertIn("(MISMATCH: %s: chip1 " % k, said)
            self.assertFalse(os.path.exists(os.path.join(t, k)))
        for label in ("a/b", "x" * 17, ""):
            rc, said = self.run_cli(["--set", label, self.c1, "--out", os.path.join(t, "lab")])
            self.assertEqual(rc, 2)
            self.assertIn("(LABEL: ", said)
        self.assertIn("(LABEL: ", self.run_cli(["--set", "c", self.c1, "--set", "c", self.c2, "--out", t + "/d"])[1])
        real = P3.read_preflight
        with mock.patch.object(P3, "read_preflight", lambda d: dict(real(d), refused=[(0, "PLANTED")])):
            rc, said = self.run_cli(["--set", "chip1", self.c1, "--out", os.path.join(t, "r")])
        self.assertIn("(REFUSED-PROBLEMS: set chip1", said)
        from devcut.entry import RULE_VERSION                 # P10BC-R163 (m3): the builders' one constant, not a literal
        for k, v in (("rule_version", RULE_VERSION + "-other"), ("preflight_version", P3.PREFLIGHT_VERSION + 1)):
            other = lambda d, k=k, v=v: dict(real(d), meta=dict(real(d)["meta"], **({k: v} if d == self.c2 else {})))  # noqa
            with mock.patch.object(P3, "read_preflight", other):   # past the reader's own check: the pool's MISMATCH
                rc, said = self.run_cli(["--set", "chip1", self.c1, "--set", "chip2", self.c2, "--out", os.path.join(t, k)])
            self.assertEqual((rc, said.split(" (")[0]), (2, "POOLPREFLIGHT REFUSED-INPUT"), k)
            self.assertIn("(MISMATCH: %s: chip1 " % k, said)
        for twin in (self.c1, shutil.copytree(self.c1, os.path.join(t, "copy"))):   # (m2): one preflight, two labels
            rc, said = self.run_cli(["--set", "chip1", self.c1, "--set", "chip2", twin, "--out", os.path.join(t, "twice")])
            self.assertEqual((rc, "(SET: sets chip1 and chip2 are one preflight" in said), (2, True), said)
        self.assertIn("(OUT: ", self.run_cli(["--set", "chip1", self.c1, "--out", self.c2])[1])

    def test_sheets_that_differ_in_the_last_bits_pool_and_each_problem_keeps_its_own_z(self):  # P10BC-R147 (a)
        t = self.tmp.name
        a, b, c = moved(0, 0.0, weight=5, dz=2.5), moved(0, 0.0, weight=6, dz=2.5), moved(1, 0.1, weight=8)
        b["zf"], b["dz"], c["sheet"] = 4.799999999999997, math.nextafter(2.5, 3.0), 1
        sheets2 = [dict(z=0.0, substrate_side=-1), dict(z=4.799999999999997, substrate_side=1)]
        d1, d2 = preflight(os.path.join(t, "s1"), [a]), preflight(os.path.join(t, "s2"), [b, c], sheets=sheets2)
        out = os.path.join(t, "pool")
        rc, said = self.run_cli(["--set", "chip1", d1, "--set", "chip2", d2, "--out", out])
        self.assertEqual(rc, 0, said)
        pre = P3.read_preflight(out)
        self.assertEqual(pre["meta"]["sheets"], SY.meta()["sheets"] + sheets2)  # appended in label order
        got = {P["owner"]: (P["sheet"], repr(P["z0"]), repr(P["zf"])) for P in pre["problems"]}
        self.assertEqual(got, {0: (0, "0.0", "4.8"), 1: (2, "0.0", "4.799999999999997"), 2: (3, "0.0", "nan")})
        common = [r for r in PL.plan(pre)["reps"] if sorted(r["members"]) == [0, 1]]
        self.assertEqual(len(common), 1)  # the same corner but for the last bits of its facing sheet: one model
        many = [dict(z=0.1 * k, substrate_side=-1) for k in range(64)]
        m1, m2 = (preflight(os.path.join(t, "m%d" % k), [moved(0, 0.0)], sheets=many,   # two chips (R163 (m2): not one twice)
                            **({"mesh_sha256": "2" * 64} if k == 2 else {})) for k in (1, 2))
        rc, said = self.run_cli(["--set", "chip1", m1, "--set", "chip2", m2, "--out", os.path.join(t, "m")])
        self.assertIn("(SHEETS: 128 sheets in the pool", said)


if __name__ == "__main__":
    unittest.main()
