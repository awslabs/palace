# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""B1 (design sec-scale 3): the sections' build list of a synthetic station file and its plan."""

import hashlib
import io
import json
import os
import tempfile
import unittest
from unittest import mock

import numpy as np

from sections2d import build as B
from sections2d import buildlist as BL
from sections2d import plan as PL
from sections2d import smp as S
from sections2d import stations as STN
from sections2d import store as ST
from sections2d.tests import test_stations as TS
from sections2d.tests.test_build import chip
from sections2d.tests.test_smp import as_raw

EST_S = {"CURVED": 440, "STRAIGHT": 330, "NARROW": 310}  # P10BC-R168 (2): the 99th percentiles of the 485 x 0.50 (test_est_s)


def planned(tmp, seeds=0, extra=None, reverse=False):
    """(stations dir, record dir, PLAN.json, the fold) of test_stations' synthetic station file."""
    st_dir = TS.write(os.path.join(tmp, "st"), TS.synth())
    with open(os.path.join(st_dir, "header.json")) as f:
        n = json.load(f)["n_stations"]
    K, cause = np.full(n, 160, np.uint8), np.full(n, STN.K_CAUSES.index("UNDECIDED"), np.uint8)
    rec_dir = TS.write_record(os.path.join(tmp, "rec"), st_dir, K=K, K_cause=cause)
    st = STN.read(st_dir, S.R_UM, 0.02)
    STN.read_record(st, rec_dir)
    fold = STN.fold(st, BL.PROCESS)
    res = PL.plan(fold["smps"], fold["shas"], fold["weight"], 0.02 - 0.02 / 8)
    reps = [dict(r, seed=r["rank"] < seeds) for r in res["reps"]] + (extra or [])
    if reverse:  # ranks against the shas' order: a list in sha order is caught
        by_sha = sorted(reps, key=lambda r: r["sha"])
        reps = [dict(r, rank=len(reps) - 1 - k) for k, r in enumerate(by_sha)]
    path = os.path.join(tmp, "plan.json")
    with open(path, "w") as f:
        json.dump(dict(reps=reps[::-1], record=res["record"]), f)  # any order: the list sorts by rank
    return st_dir, rec_dir, path, fold


def run(st_dir, rec_dir, plan, out):
    with mock.patch("sys.stdout", new_callable=io.StringIO) as said:
        rc = BL.main(["--stations", st_dir, "--record", rec_dir, "--plan", plan, "--out", out])
    return rc, said.getvalue()


class BuildListTest(unittest.TestCase):
    def test_one_row_a_representative_in_rank_order_with_its_smp_beside_the_list(self):
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir, plan, fold = planned(tmp, reverse=True)
            out = os.path.join(tmp, "list", "SECTIONS.tsv")
            os.makedirs(os.path.dirname(out))
            rc, said = run(st_dir, rec_dir, plan, out)
            with open(out, "rb") as f:
                data = f.read()
            sha = hashlib.sha256(data).hexdigest()
            self.assertEqual(rc, 0)
            rows = BL.read(out)
            with open(plan, "rb") as f:
                plan_sha = hashlib.sha256(f.read()).hexdigest()
            self.assertEqual(said.splitlines()[0], "BUILDLIST OK %s rows=%d list_sha256=%s plan_sha256=%s" % (out, len(rows), sha,
                                                                                                    plan_sha))
            self.assertRegex(said, r"\nSTEP buildlist END rc=0 done=%d total=%d wall=\d+\n$" % (len(rows), len(rows)))
            self.assertEqual(data.decode().split("\n")[0], "\t".join(BL.COLUMNS))
            self.assertEqual(len(BL.COLUMNS), 17)
            self.assertEqual(BL.COLUMNS[-1], "sample")
            with open(plan) as f:
                reps = sorted(json.load(f)["reps"], key=lambda r: r["rank"])
            self.assertGreaterEqual(len(rows), 2)
            self.assertEqual([(r["model"], r["smp_sha256"]) for r in rows], [(str(p["rank"]), p["sha"]) for p in reps])
            for r in rows:
                with open(os.path.join(tmp, "list", r["smp"]), "rb") as f:
                    smp_bytes = f.read()
                smp = S.read(json.loads(smp_bytes))
                self.assertEqual(r["smp"], "smp/%s.smp.json" % r["smp_sha256"])
                self.assertEqual(hashlib.sha256(smp_bytes).hexdigest(), r["smp_sha256"])
                self.assertEqual((r["kind"], r["sample"], r["supersedes"]), ("section", "-", "-"))
                self.assertEqual((r["curved"], r["G"]), (str(int(smp.get("kappa", 0.0) != 0.0)), str(len(smp["groups"]))))
                self.assertEqual((r["K"], r["K_record"], r["K_cause"], r["K_grow"]), ("160", "160", "UNDECIDED", "0.0"))
                self.assertEqual((r["station_source"], r["substrate_side"]), (STN.SCHEMA_P3B, "-1"))
                self.assertEqual(r["metal_definition"], TS.MD["metal_definition"])
                self.assertEqual(r["entry"], ST.parent_of(smp, BL.library()))
                self.assertEqual(r["est_s"], str(EST_S[BL.kind_of(smp)]))
            self.assertEqual(run(st_dir, rec_dir, plan, out)[0], 0)  # equal inputs: equal bytes
            with open(out, "rb") as f:
                self.assertEqual(f.read(), data)

    def test_the_estimate_s_kind_is_read_from_the_model_s_curvature_of_either_sign(self):  # the review's X5
        station = dict(source=STN.SCHEMA_P3B, substrate_side=-1, K=160, K_cause="UNDECIDED", K_grow=0.0)
        station["metal_definition"] = "planted 1"
        cases = [(chip(), "NARROW"), (chip(own=[[0.0, 5.7, "sig"]]), "STRAIGHT")]
        cases += [(S.canonical(dict(as_raw(chip()), kappa=k)), "CURVED") for k in (0.05, -0.05)]  # convex, concave
        for smp, kind in cases:
            with self.subTest(kind=kind, kappa=smp.get("kappa", 0.0)):
                row = BL.row_of(0, smp, station, BL.library())
                self.assertEqual((row["est_s"], row["curved"]), (str(EST_S[kind]), str(int(kind == "CURVED"))))

    def test_a_seed_has_no_row_and_a_representative_not_folded_refuses_the_list(self):
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir, plan, _ = planned(tmp, seeds=1)
            out = os.path.join(tmp, "SECTIONS.tsv")
            self.assertEqual(run(st_dir, rec_dir, plan, out)[0], 0)
            self.assertNotIn("0", [r["model"] for r in BL.read(out)])
            ghost = [dict(sha="0" * 64, rank=99, seed=False)]
            st_dir, rec_dir, plan, _ = planned(os.path.join(tmp, "g"), extra=ghost)
            out = os.path.join(tmp, "g", "SECTIONS.tsv")
            rc, said = run(st_dir, rec_dir, plan, out)
            self.assertEqual((rc, os.path.exists(out)), (2, False))
            self.assertIn("BUILDLIST REFUSED-INPUT (REP-NOT-FOLDED: representative 000", said)

    def test_the_kinds_and_the_build_k(self):
        self.assertEqual(BL.kind_of(chip(own=[[0.0, 5.7, "sig"]])), "STRAIGHT")
        self.assertEqual(BL.kind_of(chip()), "NARROW")  # a gap of 2 um and a strip of 2.6 um in the box
        self.assertEqual(BL.kind_of(S.canonical(dict(as_raw(chip()), kappa=0.01))), "CURVED")
        self.assertEqual(B.build_K(None), B.MODE_COUNT)
        self.assertEqual(B.build_K({"K": 80}), B.MODE_COUNT)
        self.assertEqual(B.build_K({"K": 200}), 200)
        self.assertEqual(B.build_K({"K": 200}, K=80), 80)


if __name__ == "__main__":
    unittest.main()
