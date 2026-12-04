# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""keys/plan3d.py: THE READING of a symmetric corner with an asymmetric box and its exact
tie (L10's plan side), the rule M (the first in rank; never a K-short representative), the
seeds (BUILT serves, NOT-BUILT not), the re-cover, the problem files read back by the tool
of record, and the plan record byte-equal under a shuffle and 1 / 4 processes (L8's plan
side). Synthetic owners only."""

import copy
import json
import os
import random
import tempfile
import unittest
from unittest import mock

from devcut import entry as DE
from keys import pairs as PR
from keys import pairset as PS
from keys import plan3d as PL
from keys import problem3d as P3
from keys.tests import synthetic3d as SY
from keys.tests.test_cover3d import moved

ROT = {0: [1.0, 0.0, 0.0, 1.0], 90: [0.0, 1.0, -1.0, 0.0], 180: [-1.0, 0.0, 0.0, -1.0]}
ROT[270] = [0.0, -1.0, 1.0, 0.0]


def four_readings(owner, O, base, box):
    """A corner symmetric under the quarter turns: four readings of one description, the
    reading k's frame turned by 90 k deg from base (deg) about O; the K record's box (x0,
    x1, y0, y1 um) in the frame of the turn base."""
    P = SY.place(PS.plain3d(), owner, O=O, M=ROT[base], box=box)
    r0 = P["readings"][0]
    P["readings"] = [
        dict(copy.deepcopy(r0), M=ROT[(base + 90 * k) % 360]) for k in range(4)
    ]
    return P


def plan_of(problems, store=None, nproc=1, meta=None):
    with tempfile.TemporaryDirectory() as d:
        P3.write_preflight(d, meta or SY.meta(), problems, SY.tiers(problems))
        pre = P3.read_preflight(d)
    return pre, PL.plan(pre, P3.read_store(store) if store else None, nproc)


def reading_of(res, owner):
    return [r["reading"] for r in res["rows"] if r["member"] == owner][0]


class TestReading(unittest.TestCase):
    def test_the_nearest_placed_box_then_the_canonical_order(self):
        rep = four_readings(0, (0.0, 0.0), 0, (-10.0, 30.0, -10.0, 10.0))
        mem = four_readings(1, (100.0, 0.0), 180, (-10.0, 30.0, -10.0, 10.0))
        mem["box"]["M"] = ROT[
            90
        ]  # its own box turned by 90 deg: the pairs j - i = 3 land on it
        matched = [(i, j) for i in range(4) for j in range(4)]
        self.assertTrue(all(PR.within3d(rep, i, mem, j, 0.02)[0] for i, j in matched))
        self.assertEqual(PL.reading(rep, mem, matched), ((0, 3), False))
        self.assertEqual(PL.reading(rep, mem, matched[::-1]), ((0, 3), False))
        square = four_readings(2, (100.0, 0.0), 180, (-10.0, 10.0, -10.0, 10.0))
        rsq = four_readings(3, (0.0, 0.0), 0, (-10.0, 10.0, -10.0, 10.0))
        self.assertEqual(PL.reading(rsq, square, matched[::-1]), ((0, 0), False))  # all tie
        self.assertEqual(
            PL.reading(dict(rep, box=None), mem, matched[::-1]), ((0, 0), True)
        )

    def test_the_plan_records_the_reading_and_maps_the_stretch(self):
        rep = four_readings(0, (0.0, 0.0), 0, (-10.0, 30.0, -10.0, 10.0))
        rep["weight"] = 10**6
        mem = four_readings(1, (100.0, 0.0), 180, (-10.0, 30.0, -10.0, 10.0))
        mem["box"]["M"] = ROT[90]
        pre, res = plan_of([rep, mem])
        key = res["reps"][0]["key"]
        self.assertEqual(reading_of(res, 1), [key, 0, 3])
        got = PL.mapped_stretches(res["problems"][key], pre["problems"][1], 0, 3)
        Mp, Op = PL.placement(rep["readings"][0], mem["readings"][3])
        for (name, poly), own in zip(got, pre["problems"][1]["owned"]):
            back = [PL.place(x, Mp, Op) for x in poly]
            self.assertEqual(name, "1")
            for a, b in zip(back, own):
                self.assertAlmostEqual(a[0], b[0], places=9)
                self.assertAlmostEqual(a[1], b[1], places=9)


class TestRuleM(unittest.TestCase):
    def test_the_first_in_rank_serves_a_member_within_t_of_two(self):
        r1, m, r2 = (
            moved(0, 0.0, weight=100),
            moved(1, 0.0185, weight=1),
            moved(2, 0.037, weight=50),
        )
        pre, res = plan_of([r1, m, r2])
        k1 = [r for r in res["reps"] if r["owner"] == 0][0]["key"]
        self.assertEqual(reading_of(res, 1), [k1, 0, 0])
        self.assertEqual([r["owner"] for r in res["reps"]], [0, 2])  # m's own model: EMPTY
        self.assertEqual(
            (res["counts"]["empty_dropped"], res["counts"]["greedy_differs_from_M"]), (1, 1)
        )
        self.assertEqual(res["counts"]["cover_new"], {"corner": 3, "window": 0})
        self.assertEqual([r["rank"] for r in res["reps"]], [0, 1])

    def test_a_k160_member_never_by_a_k80_representative(self):
        hi, lo = moved(0, 0.0, K=160, weight=1), moved(1, 0.005, weight=1000)
        lo2 = moved(3, 0.02, weight=1000)  # lo's ball outweighs hi's: lo ranks first
        pre, res = plan_of([hi, lo, lo2])
        owners = {r["key"]: r["owner"] for r in res["reps"]}
        self.assertEqual([r["owner"] for r in res["reps"]], [1, 0])
        self.assertTrue(PR.within3d_any(hi, lo, 0.02)[0])
        self.assertEqual([owners[reading_of(res, o)[0]] for o in (0, 1, 3)], [0, 1, 1])
        both = moved(2, 0.005, K=160, weight=5000)
        pre, res = plan_of([hi, lo, lo2, both])  # a K-160 model serves the K-80 members
        self.assertEqual([r["owner"] for r in res["reps"]], [2])
        self.assertEqual(res["counts"]["new_by_K"], {"80": 0, "160": 1})

    def test_a_built_seed_serves_a_not_built_one_does_not(self):
        near, far = moved(0, 0.002), moved(1, 0.4)
        s_built, s_not = moved(7, 0.0), moved(
            8, 0.405
        )  # far is within t of the NOT-BUILT one
        with tempfile.TemporaryDirectory() as d:
            idx = SY.write_store(
                d, [(s_built, 0, "BUILT", True), (s_not, 1, "NOT-BUILT", True)]
            )
            pre, res = plan_of([near, far], store=idx)
        seed = [r for r in res["reps"] if r["seed"]]
        self.assertEqual([(r["rank"], r["members"]) for r in seed], [(0, [0])])
        self.assertEqual(reading_of(res, 0), [P3.key_digest(s_built), 0, 0])
        new = [r for r in res["reps"] if not r["seed"]]
        self.assertEqual(
            [(r["owner"], r["rank"]) for r in new], [(1, 2)]
        )  # after both stored ranks
        self.assertEqual(
            (res["counts"]["served_by_seeds"], res["counts"]["reading_no_box"]), (1, 1)
        )

    def test_the_k_record_is_an_input_whatever_its_source(self):  # P6-R49 (1)
        pop = population(seed=3, n=12)
        _, a = plan_of(pop, meta=SY.meta(k_source="PRODUCT"))
        _, b = plan_of(pop, meta=SY.meta(k_source="BUILDER-BOX"))
        self.assertEqual((a["reps"], a["rows"]), (b["reps"], b["rows"]))

    def test_a_member_its_ball_does_not_hold_at_t_is_re_covered(self):
        a, b = moved(0, 0.0, K=160, weight=100), moved(1, 0.01, weight=1)
        real = PR.within3d

        def refuse(
            A, ia, B, ib, t, role=PR.MERGED
        ):  # a pair inside the ball, beyond t at t
            if t == PL.MATCHING_TOLERANCE_R and {A["owner"], B["owner"]} == {0, 1}:
                return False, 6
            return real(A, ia, B, ib, t, role)

        with mock.patch.object(PR, "within3d", refuse):
            pre, res = plan_of([a, b])
        self.assertEqual([r["owner"] for r in res["reps"]], [0, 1])
        self.assertEqual([x["round"] for x in res["recover"]], [0, 1])
        self.assertEqual(reading_of(res, 1)[0], res["reps"][1]["key"])


def population(seed=13, n=40):
    rnd = random.Random(seed)
    out = []
    for o in range(n):
        P = moved(3 * o + 1, rnd.uniform(0.0, 5.0 * 0.0175), K=rnd.choice((80, 160)))
        P["weight"] = rnd.randint(1, 10**6)
        if rnd.random() < 0.3:
            P = four_readings(
                P["owner"], (rnd.uniform(-50, 50), 7.0), rnd.choice((0, 90, 180, 270)), None
            )
        out.append(P)
    return out


class TestFiles(unittest.TestCase):
    def run_cli(self, problems, nproc, extra=()):
        d = tempfile.mkdtemp(dir=self.tmp.name)
        P3.write_preflight(d, SY.meta(), problems, SY.tiers(problems))
        out = os.path.join(d, "plan")
        self.assertEqual(
            PL.main(["--preflight", d, "--out", out, "--nproc", str(nproc)] + list(extra)),
            0,
        )
        return out

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmp.cleanup()

    def files(self, out):
        got = {}
        for root, _, names in os.walk(out):
            for n in names:
                if n != "plan-run.json":
                    with open(os.path.join(root, n), "rb") as f:
                        got[os.path.relpath(os.path.join(root, n), out)] = f.read()
        return got

    def test_byte_equal_under_a_shuffle_and_four_processes(self):
        pop = population()
        base = self.files(self.run_cli(pop, 1))
        shuffled = random.Random(2).sample(pop, len(pop))
        self.assertEqual(self.files(self.run_cli(shuffled, 4)), base)
        self.assertEqual(self.files(self.run_cli(pop, 4)), base)
        self.assertGreater(len(base), 3)

    def test_every_file_read_by_the_builder(self):
        out = self.run_cli(population(seed=5, n=24), 2)
        with open(os.path.join(out, "build-list.tsv")) as f:
            rows = [dict(zip(PL.COLUMNS, x.rstrip("\n").split("\t"))) for x in f][1:]
        with open(os.path.join(out, "plan-record.json")) as f:
            rec = json.load(f)
        self.assertEqual(len(rows), sum(rec["counts"]["representatives_new"].values()))
        served = sum(int(r["members"]) for r in rows)
        self.assertEqual(served, len(rec["rows"]))
        for r in rows:
            P = DE.read_problem(os.path.join(out, r["problem"]))
            with open(os.path.join(out, r["plan_row"])) as f:
                rank, prec = DE.plan_record(json.load(f), P)
            self.assertEqual(
                (P["key"], P["kind"], str(P["K"]), str(rank)),
                (r["key"], r["kind"], r["K"], r["rank"]),
            )
            with open(os.path.join(out, r["problem"])) as f:
                self.assertEqual(len(json.load(f)["members"]), int(r["members"]))
        self.assertEqual(PL.main(["--preflight", out, "--out", out]), 2)  # written once

    def test_refusals(self):
        pop = [moved(0, 0.0), moved(1, 0.0, K=160)]
        with tempfile.TemporaryDirectory() as d:
            P3.write_preflight(d, SY.meta(t_R=0.01), pop, SY.tiers(pop))
            with self.assertRaises(PL.PlanRefused) as c:
                PL.plan(P3.read_preflight(d))
        self.assertEqual(c.exception.code, "TOLERANCE")
        seed, hi = moved(9, 0.0), moved(1, 0.0, K=160)  # one description, K 80 stored
        with tempfile.TemporaryDirectory() as d:
            idx = SY.write_store(d, [(seed, 0, "BUILT", True)])
            with self.assertRaises(PL.PlanRefused) as c:
                plan_of([hi], store=idx)
        self.assertEqual(c.exception.code, "STORED-KEY")


if __name__ == "__main__":
    unittest.main()
