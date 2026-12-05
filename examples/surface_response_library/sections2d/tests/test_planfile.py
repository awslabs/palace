# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""P10S-R3: the chip's section plan file by a product step (python -m sections2d.planfile) on a
synthetic station file and record, read by the build list. Synthetic sections only."""

import hashlib
import io
import json
import os
import tempfile
import unittest
from unittest import mock

import numpy as np

from sections2d import buildlist as BL
from sections2d import plan as PL
from sections2d import planfile as PF
from sections2d import smp as S
from sections2d import stations as STN
from sections2d.tests import test_stations as TS


def station_files(tmp):
    """(stations dir, record dir) of test_stations' synthetic station file, K 160 UNDECIDED."""
    st_dir = TS.write(os.path.join(tmp, "st"), TS.synth())
    with open(os.path.join(st_dir, "header.json")) as f:
        n = json.load(f)["n_stations"]
    K, cause = np.full(n, 160, np.uint8), np.full(n, STN.K_CAUSES.index("UNDECIDED"), np.uint8)
    return st_dir, TS.write_record(os.path.join(tmp, "rec"), st_dir, K=K, K_cause=cause)


def run(main, argv):
    with mock.patch("sys.stdout", new_callable=io.StringIO) as said:
        rc = main(argv)
    return rc, said.getvalue()


class PlanFileTest(unittest.TestCase):
    def test_the_plan_file_is_plan_plan_s_cover_of_the_fold_and_the_list_reads_it_by_its_sha(self):
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir = station_files(tmp)
            out = os.path.join(tmp, "PLAN.json")
            rc, said = run(PF.main, ["--stations", st_dir, "--record", rec_dir, "--out", out])
            with open(out, "rb") as f:
                data = f.read()
            sha = hashlib.sha256(data).hexdigest()
            doc = json.loads(data)
            self.assertEqual(rc, 0, said)
            self.assertTrue(said.startswith("PLANFILE OK %s reps=%d " % (out, len(doc["reps"]))), said)
            self.assertIn(" sha256=%s " % sha, said)
            st = STN.read(st_dir, S.R_UM, 0.02)  # the same steps by hand: the fold, then plan.plan at t - t / 8
            STN.read_record(st, rec_dir)
            fold = STN.fold(st, BL.PROCESS)
            want = PL.plan(fold["smps"], fold["shas"], fold["weight"], 0.02 - 0.02 / 8)
            self.assertEqual(doc["reps"], want["reps"])
            self.assertGreaterEqual(len(doc["reps"]), 2)
            self.assertEqual((doc["radius_R"], doc["t_R"], doc["record"]["members"]), (0.0175, 0.02, len(fold["shas"])))
            self.assertFalse(set(PF.RUN_FIELDS) & set(doc["record"]))
            again = os.path.join(tmp, "again.json")  # equal inputs: equal bytes
            self.assertEqual(run(PF.main, ["--stations", st_dir, "--record", rec_dir, "--out", again])[0], 0)
            with open(again, "rb") as f:
                self.assertEqual(f.read(), data)
            listed = os.path.join(tmp, "list", "SECTIONS.tsv")
            os.makedirs(os.path.dirname(listed))
            rc, said = run(BL.main, ["--stations", st_dir, "--record", rec_dir, "--plan", out, "--out", listed])
            self.assertEqual(rc, 0, said)
            self.assertTrue(said.rstrip("\n").endswith(" plan_sha256=%s" % sha), said)
            self.assertEqual([r["smp_sha256"] for r in BL.read(listed)], [r["sha"] for r in doc["reps"]])

    def test_an_existing_file_and_a_missing_record_are_refused_by_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir = station_files(tmp)
            out = os.path.join(tmp, "PLAN.json")
            with open(out, "w") as f:
                f.write("{}")
            rc, said = run(PF.main, ["--stations", st_dir, "--record", rec_dir, "--out", out])
            self.assertEqual((rc, said.split("(")[0]), (2, "PLANFILE REFUSED-INPUT "))
            self.assertIn("OUT: ", said)
            rc, said = run(PF.main, ["--stations", st_dir, "--record", os.path.join(tmp, "none"), "--out", out + "2"])
            self.assertEqual((rc, said.split(" (")[0], os.path.exists(out + "2")), (2, "PLANFILE REFUSED-INPUT", False))


if __name__ == "__main__":
    unittest.main()
