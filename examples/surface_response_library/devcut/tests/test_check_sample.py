# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R104 (3), R106 (2): THE CHECK SAMPLE OF THE REBUILD (devcut.buildlist.check_sample, the step checksample): 32 built
3D models pooled over the chips, the first built model of each kind held, the rest over (chip, kind) in proportion by largest
remainder, each stratum's share by a seeded permutation; synthetic strata and model folders only."""
import collections
import io
import json
import os
import tempfile
import unittest
from contextlib import redirect_stdout

from devcut import build_library, buildlist, entry

# 100 built models: chip A 50 of corner-single then 30 of window-plain, chip B 20 of corner-single (list order)
STRATA = [("A", "corner-single")] * 50 + [("A", "window-plain")] * 30 + [("B", "corner-single")] * 20


class TheDraw(unittest.TestCase):
    def test_the_first_of_each_kind_is_held_and_the_strata_get_their_largest_remainder_quotas(self):
        picked, forced = buildlist.check_sample(STRATA)
        self.assertEqual((len(picked), forced, forced <= picked), (32, {0, 50}, True))
        # not forced: 49 / 29 / 20 of 98 for 30 places: 15.0, 8.88, 6.12 -> 15, 8, 6 and the one left to the largest remainder
        got = collections.Counter(STRATA[k] for k in picked)
        self.assertEqual(got, {("A", "corner-single"): 16, ("A", "window-plain"): 10, ("B", "corner-single"): 6})

    def test_the_draw_repeats_for_its_seed_and_moves_with_another(self):
        a, b = buildlist.check_sample(STRATA)[0], buildlist.check_sample(STRATA)[0]
        self.assertEqual(a, b)
        self.assertEqual(buildlist.check_sample(STRATA, seed=buildlist.CHECK_SAMPLE_SEED)[0], a)
        self.assertNotEqual(buildlist.check_sample(STRATA, seed=1)[0], a)
        self.assertEqual(collections.Counter(STRATA[k] for k in buildlist.check_sample(STRATA, seed=1)[0]),
                         collections.Counter(STRATA[k] for k in a))          # the quotas do not depend on the seed

    def test_fewer_built_than_the_size_are_all_held_and_too_many_kinds_are_refused(self):
        self.assertEqual(buildlist.check_sample(STRATA[:20])[0], set(range(20)))
        with self.assertRaisesRegex(ValueError, "CHECK-SAMPLE"):
            buildlist.check_sample([("A", "kind-%d" % k) for k in range(33)])


class TheStep(unittest.TestCase):
    def run_step(self, d, lines):
        lp, out = os.path.join(d, "list.tsv"), os.path.join(d, "sample.json")
        with open(lp, "w") as f:
            f.write("".join("%s\t%s\n" % x for x in lines))
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = build_library.main(["checksample", "--list", lp, "--out", out])
        return rc, buf.getvalue(), (entry.load(out) if rc == 0 else None)

    def test_every_listed_model_gets_its_row_and_cause(self):
        with tempfile.TemporaryDirectory() as d:
            lines = []
            for k, (chip, kind) in enumerate(STRATA + [("B", "window-plain")]):
                m = os.path.join(d, "m%03d" % k)
                os.makedirs(m)
                with open(os.path.join(m, "build.json"), "w") as f:
                    json.dump({"built": k != 100, "kind": kind, "meshes": {"thick-base.msh2": ["%064x" % k, 10],
                                                                         "thin-base.msh2": ["0" * 64, 5]}}, f)
                lines.append((chip, m))
            rc, out, s = self.run_step(d, lines)
            self.assertEqual((rc, out.split()[:2]), (0, ["CHECKSAMPLE", "OK"]))
            rows = s["models"]
            self.assertEqual((s["size"], s["seed"], len(rows), sum(r["sampled"] for r in rows)), (32, 20261205, 101, 32))
            self.assertEqual({r["cause"] for r in rows if not r["sampled"]}, {entry.NOT_SAMPLED, "NOT-BUILT"})
            self.assertEqual((rows[100]["cause"], rows[0]["forced"], rows[50]["forced"]), ("NOT-BUILT", True, True))
            self.assertEqual(rows[3]["meshes"], {"thick-base.msh2": ["%064x" % 3, 10]})   # the thick meshes of the first build
            rc, out, _ = self.run_step(os.path.join(d, "m000"), lines + lines[:1])           # a model listed twice
            self.assertEqual((rc, out.split()[:2]), (2, ["CHECKSAMPLE", "REFUSED"]))


if __name__ == "__main__":
    unittest.main()
