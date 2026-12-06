# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""P10BC-R142 (2): ONE POOLED SECTION PLAN OF SEVERAL STATION SETS (python -m sections2d.planfile --set LABEL STATIONS
RECORD ...): a problem common to the sets is one model; ranks unique and the bytes free of the order of the sets; each
model names the quanta it serves per set; ONE SET ALONE is today's plan byte for byte; the build list and the node
command take the pooled plan. Synthetic station sets only (decision 2524)."""

import hashlib
import json
import os
import shutil
import tempfile
import unittest

import numpy as np

from sections2d import buildlist as BL
from sections2d import planfile as PF
from sections2d import stations as STN
from sections2d.tests import test_node_build as TN
from sections2d.tests import test_stations as TS
from sections2d.tests.test_mesh2d import needs_gmsh
from sections2d.tests.test_planfile import run, station_files

# main 4232667a07's plan file of test_planfile.station_files (one set), sha256: one set alone is this, byte for byte
TODAY_ONE_SET = "03730d3be474202c455fb31798cd550ce8a9119055e03b9442d101001b325320"
A = TS.A
MD_B = {"metal_definition": "p3b-conductors planted, set B"}  # set B's record differs: the common problem's is chip1's
# set B: the isolated edge of set A (stretch 0, three stations: a common problem) and an edge whose facing sheet is at
# 3.0 um, not 4.8 (stretch 1, two stations: a problem of set B alone)
OTHER_FACING = [(-A, -2.0, 1, TS.OTHER), (0.0, 2.6, 0, TS.SAME), (4.0, A, 1, TS.OTHER)]
ROWS_B = TS.ROWS[:3] + [(1, 1, 1.0, 1.3, 0, OTHER_FACING, 3.0, [(-A, A, 1, TS.OTHER)]),
                        (1, 1, 1.3, 1.5, 0, OTHER_FACING, 3.0, [(-A, A, 1, TS.OTHER)])]


def station_set(tmp, name, rows=TS.ROWS, walls=TS.WALLS, head=TS.MD):
    """(stations dir, record dir) of a synthetic station file of ROWS (test_stations.synth), K 160 UNDECIDED, its record's
    header HEAD (the definition of metal)."""
    st_dir = TS.write(os.path.join(tmp, name, "st"), TS.synth(rows=rows, walls=walls))
    with open(os.path.join(st_dir, "header.json")) as f:
        n = json.load(f)["n_stations"]
    K, cause = np.full(n, 160, np.uint8), np.full(n, STN.K_CAUSES.index("UNDECIDED"), np.uint8)
    return st_dir, TS.write_record(os.path.join(tmp, name, "rec"), st_dir, head=head, K=K, K_cause=cause)


def plan(tmp, name, argv):
    out = os.path.join(tmp, name + ".json")
    rc, said = run(PF.main, argv + ["--out", out])
    data = open(out, "rb").read() if rc == 0 else b""
    return rc, said, data


class PooledPlan(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.a, self.b = station_set(self.tmp, "a"), station_set(self.tmp, "b", ROWS_B, {}, MD_B)
        self.sets = ["--set", "chip1", *self.a, "--set", "chip2", *self.b]

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_one_set_alone_is_today_s_plan_byte_for_byte_in_either_form(self):
        with tempfile.TemporaryDirectory() as tmp:
            st_dir, rec_dir = station_files(tmp)
            for name, argv in (("old", ["--stations", st_dir, "--record", rec_dir]), ("one", ["--set", "c1", st_dir, rec_dir])):
                rc, said, data = plan(tmp, name, argv)
                self.assertEqual((rc, hashlib.sha256(data).hexdigest()), (0, TODAY_ONE_SET), said)

    def test_a_common_problem_is_one_model_ranks_unique_and_free_of_the_order_of_the_sets(self):
        rc, said, data = plan(self.tmp, "ab", self.sets)
        self.assertEqual(rc, 0, said)
        rc2, _, swapped = plan(self.tmp, "ba", self.sets[4:] + self.sets[:4])
        self.assertEqual((rc2, swapped), (0, data))  # the sets in label order, whatever the options' order
        doc, F = json.loads(data), BL.fold_sets([("chip1", *self.a), ("chip2", *self.b)])
        shas = [r["sha"] for r in doc["reps"]]
        self.assertEqual(len(shas), len(set(shas)))
        self.assertEqual(sorted(r["rank"] for r in doc["reps"]), list(range(len(shas))))
        one = [doc_of(PF.plan_file(*s)[0]) for s in (self.a, self.b)]
        self.assertEqual(set(shas), one[0] | one[1])  # every model of either set's own plan, a common one once
        self.assertEqual(len(one[0] & one[1]), 1)
        common = (one[0] & one[1]).pop()
        i = F["shas"].index(common)
        w1, w2 = int(F["weight"]["chip1"][i]), int(F["weight"]["chip2"][i])
        self.assertTrue(w1 > 0 and w2 > 0)
        rep = [r for r in doc["reps"] if r["sha"] == common][0]
        self.assertEqual(rep["serves"], {"chip1": w1, "chip2": w2})  # integer quanta: the sum is exact
        for s in doc["sets"]:
            self.assertEqual(sum(r["serves"].get(s["label"], 0) for r in doc["reps"]), s["weight"])
        self.assertEqual([s["label"] for s in doc["sets"]], ["chip1", "chip2"])
        self.assertEqual(len(set(F["shas"])), len(F["shas"]))  # a common problem is one problem of the pool
        self.assertEqual((doc["problems"], doc["problems_section"]), (len(F["shas"]), len(F["shas"])))
        self.assertEqual(doc["problems"], len(one[0] | one[1]))  # each problem here is its own model

    def test_labels_and_sets_are_refused_by_name(self):
        for argv, why in ((["--set", "a/b", *self.a], "LABEL: "), (["--set", "x" * 17, *self.a], "LABEL: "),
                          (["--set", "c1", *self.a, "--set", "c1", *self.b], "LABEL: "),
                          (["--set", "c1", *self.a, "--set", "c2", *self.a], "SET: "),
                          (["--set", "c1", *self.a, "--stations", self.b[0], "--record", self.b[1]], "SET: "), ([], "SET: ")):
            rc, said, _ = plan(self.tmp, "bad", argv)
            self.assertEqual((rc, said.split(" (")[0]), (2, "PLANFILE REFUSED-INPUT"), argv)
            self.assertIn("(" + why, said)

    @needs_gmsh
    def test_the_list_and_one_node_build_take_the_pooled_plan_into_one_store(self):
        rc, said, data = plan(self.tmp, "ab", self.sets)
        doc, pooled = json.loads(data), os.path.join(self.tmp, "ab.json")
        out = os.path.join(self.tmp, "list", "SECTIONS.tsv")
        os.makedirs(os.path.dirname(out))
        rc, said = run(BL.main, self.sets[4:] + self.sets[:4] + ["--plan", pooled, "--out", out])
        self.assertEqual(rc, 0, said)
        rows = BL.read(out)
        again = os.path.join(self.tmp, "list", "again.tsv")  # the options in the other order: the same bytes
        self.assertEqual(run(BL.main, self.sets + ["--plan", pooled, "--out", again])[0], 0)
        self.assertEqual(open(again, "rb").read(), open(out, "rb").read())
        common = [r for r in rows if len(json.loads(data)["reps"][int(r["model"])]["serves"]) == 2]
        self.assertEqual([r["metal_definition"] for r in common], [TS.MD["metal_definition"]])  # label order: chip1's
        want = sorted((x["rank"], x["sha"]) for x in doc["reps"])
        self.assertEqual([(int(r["model"]), r["smp_sha256"]) for r in rows], want)  # the plan's ranks: unique
        rc, said = run(BL.main, self.sets[:4] + ["--plan", pooled, "--out", out + "2"])  # one set of the two
        self.assertEqual((rc, said.split(" (")[0]), (2, "BUILDLIST REFUSED-INPUT"))
        self.assertIn("(SETS: the plan is of the sets ['chip1', 'chip2'], the list is given (one)", said)
        swapped = ["--set", "chip1", *self.b, "--set", "chip2", *self.a]        # P10BC-R163 (m1): the directories swapped
        rc, said = run(BL.main, swapped + ["--plan", pooled, "--out", out + "3"])  # under the plan's labels
        self.assertEqual((rc, said.split(" (")[0]), (2, "BUILDLIST REFUSED-INPUT"))
        self.assertIn("(SETS: the representative ", said)                       # equal counts: caught by a problem's set
        self.assertFalse(os.path.exists(out + "3"))
        row = os.path.join(self.tmp, "list", "row.json")
        with open(row, "w") as f:
            json.dump(rows[-1], f)
        store = os.path.join(self.tmp, "store")
        rc, line, _ = TN.node(TN.args(row, store, os.path.join(self.tmp, "w")))
        self.assertEqual((rc, line.split()[1]), (0, "STORED"), line)
        with open(os.path.join(store, TN.entries(store)[0], "entry.json")) as f:
            e = json.load(f)
        self.assertEqual((e["rank"], e["key"], e["entry_version"]), (want[-1][0], want[-1][1], 2))


def doc_of(doc):
    return {r["sha"] for r in doc["reps"]}


if __name__ == "__main__":
    unittest.main()
