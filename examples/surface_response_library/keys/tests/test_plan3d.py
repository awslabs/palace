# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""keys/plan3d.py: THE READING of a symmetric corner with an asymmetric box and its exact
tie (L10's plan side), the rule M (the first in rank; never a K-short representative), the
seeds (BUILT serves, NOT-BUILT not), the re-cover, the problem files read back by the tool
of record, and the plan record byte-equal under a shuffle and 1 / 4 processes (L8's plan
side). Synthetic owners only."""

import copy
import json
import math
import os
import random
import tempfile
import unittest
from unittest import mock

from devcut import entry as DE
from keys import cover3d as C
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


def plan_of(problems, store=None, nproc=1, meta=None, recipe=SY.RECIPE):
    with tempfile.TemporaryDirectory() as d:
        P3.write_preflight(d, meta or SY.meta(), problems, SY.tiers(problems))
        pre = P3.read_preflight(d)
    S = P3.read_store(store) if store else None
    return pre, PL.plan(pre, S, nproc, recipe=recipe if store else None)


def reading_of(res, owner):
    return [r["reading"] for r in res["rows"] if r["member"] == owner][0]


class TestReading(unittest.TestCase):
    def test_one_ulp_does_not_move_the_reading_beyond_the_bound_does(self):  # P6-R63 (2)
        rsq = four_readings(3, (0.0, 0.0), 0, (-10.0, 10.0, -10.0, 10.0))
        matched = [(i, j) for i in range(4) for j in range(4)]
        for dx, want in ((None, (0, 0)), ("ulp", (0, 0)), (1e-6, (0, 1))):
            sq = four_readings(2, (100.0, 0.0), 180, (-10.0, 10.0, -10.0, 10.0))
            O = sq["readings"][0]["O"]
            if dx is not None:  # reading 0's frame moved: by one ulp, or by 1e-6 um
                x = math.nextafter(O[0], math.inf) if dx == "ulp" else O[0] + dx
                sq["readings"][0]["O"] = (x, O[1])
            D = []
            for j in (0, 1):
                Mp, Op = PL.placement(rsq["readings"][0], sq["readings"][j])
                placed = [PL.place(c, Mp, Op) for c in PL.box_corners(rsq["box"])]
                D.append(PL.bottleneck(placed, PL.box_corners(sq["box"])))
            self.assertEqual(D[0] > D[1], dx is not None)  # (0, 0) no longer the nearest
            self.assertEqual(PL.reading(rsq, sq, matched[::-1]), (want, False))
        self.assertLess(2 * PL.tie_bound(rsq, sq, matched), 1e-9)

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

    def test_the_ball_holds_a_pair_at_its_edge_not_one_2_40_beyond(self):  # review R1
        edge = 0.02 - 0.02 / 8 - 2.0 * C.EXACT_R  # t - t / 8 - 2e-6 R: the leaders' pairs
        for y, n in ((edge, 1), (edge + 2.0**-40, 2)):
            pre, res = plan_of([moved(0, 0.0, weight=100), moved(1, y, weight=1)])
            self.assertEqual(res["counts"]["cover_new"], {"corner": n, "window": 0})
            self.assertEqual(len(res["reps"]), 1)  # M at t: one model serves both

    def test_a_built_seed_within_t_serves_before_a_new_model_within_the_ball(self):  # R6
        s, m = moved(7, 0.0), moved(1, 0.019, weight=1)  # m: within t of s, not t - t / 8
        n, q = moved(2, 0.029, weight=1000), moved(3, 0.04, weight=1000)  # n's ball: m, q
        with tempfile.TemporaryDirectory() as d:
            idx = SY.write_store(d, [(s, 0, "BUILT", True)])
            pre, res = plan_of([m, n, q], store=idx)
        self.assertEqual(reading_of(res, 1)[0], P3.key_digest(s))
        new = [r for r in res["reps"] if not r["seed"]]
        self.assertEqual([(r["owner"], r["members"]) for r in new], [(2, [2, 3])])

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
        for version in (1, 2):  # a store of version-1 entries and one of version-2 entries (P10BC-R142)
            with self.subTest(entry_version=version):
                near, far = moved(0, 0.002), moved(1, 0.4)
                s_built, s_not = moved(7, 0.0), moved(8, 0.405)  # far is within t of the NOT-BUILT one
                with tempfile.TemporaryDirectory() as d:
                    idx = SY.write_store(
                        d, [(s_built, 0, "BUILT", True), (s_not, 1, "NOT-BUILT", True)], entry_version=version
                    )
                    pre, res = plan_of([near, far], store=idx)
                seed = [r for r in res["reps"] if r["seed"]]
                self.assertEqual([(r["rank"], r["members"]) for r in seed], [(0, [0])])
                self.assertEqual(reading_of(res, 0), [P3.key_digest(s_built), 0, 0])
                new = [r for r in res["reps"] if not r["seed"]]
                self.assertEqual([(r["owner"], r["rank"]) for r in new], [(1, 2)])  # after both stored ranks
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


class TestStoreRuleVersion(unittest.TestCase):  # RV-R4: the review's MAJOR-1
    """A store index whose RuleVersion is not the builders' constant, or has none, seeds
    nothing: read_store refuses it RULE-VERSION before any seed is read."""

    def test_an_index_of_the_old_rule_version_or_of_none_is_refused_before_any_seed(self):
        s, m = moved(7, 0.0), moved(1, 0.019, weight=1)  # m: within t of the built s
        for version in ("10a", None):  # the rules before round 19i; no field
            with self.subTest(version), tempfile.TemporaryDirectory() as d:
                idx = SY.write_store(d, [(s, 0, "BUILT", True)], rule_version=version)
                with mock.patch.object(P3, "_entry", side_effect=AssertionError("a seed read")):
                    with self.assertRaises(P3.PreflightRefused) as c:
                        plan_of([m], store=idx)
                self.assertEqual(c.exception.code, "RULE-VERSION")
                self.assertIn("RuleVersion %r" % (version,), str(c.exception))

    def test_an_index_of_the_builders_rule_version_seeds(self):
        s, m = moved(7, 0.0), moved(1, 0.019, weight=1)
        with tempfile.TemporaryDirectory() as d:
            idx = SY.write_store(d, [(s, 0, "BUILT", True)])
            with open(idx) as f:
                self.assertEqual(json.load(f)["RuleVersion"], DE.RULE_VERSION)
            pre, res = plan_of([m], store=idx)
        self.assertEqual(reading_of(res, 1)[0], P3.key_digest(s))  # served by the seed
        self.assertEqual([r for r in res["reps"] if not r["seed"]], [])


class TestStoredKeyMetAgain(unittest.TestCase):  # P6-R63 (1), MINOR-3
    def plan_with_not_built(self, recipe):
        s_not = moved(8, 0.0)  # a stored NOT-BUILT model of recipe SY.RECIPE, rank 0
        a, c = moved(1, 0.0, weight=10**6), moved(3, -0.01, weight=2)  # a: s_not's key
        d, e = moved(4, 0.012, weight=1), moved(5, 0.024, weight=1)  # d within t of e
        b = moved(2, 0.4)
        with tempfile.TemporaryDirectory() as tmp:
            idx = SY.write_store(tmp, [(s_not, 0, "NOT-BUILT", True)])
            pre, res = plan_of([a, b, c, d, e], store=idx, recipe=recipe)
            store = P3.read_store(idx)
            out = os.path.join(tmp, "plan")
            PL.write(res, pre, out, rule={})
            with open(os.path.join(out, "build-list.tsv")) as f:
                rows = [dict(zip(PL.COLUMNS, x.rstrip("\n").split("\t"))) for x in f][1:]
            plan_rows = []
            for r in rows:
                with open(os.path.join(out, r["plan_row"])) as f:
                    plan_rows.append(json.load(f))
        self.assertEqual(P3.key_digest(a), P3.key_digest(s_not))
        return store["other"][0], res, rows, plan_rows

    def test_the_same_recipe_lists_it_not_again_its_members_read_not_built(self):
        s, res, rows, plan_rows = self.plan_with_not_built(SY.RECIPE)
        self.assertEqual([x["member"] for x in res["not_built"]], [1, 3])
        self.assertEqual({x["key"] for x in res["not_built"]}, {s["key"]})
        self.assertEqual(res["counts"]["not_built"], {"MESH-GATE": 2})
        self.assertNotIn(s["key"], [r["key"] for r in rows])  # not listed again
        by = {r["owner"]: r for r in res["reps"]}
        self.assertEqual(sorted(by), [2, 5])
        self.assertEqual(by[5]["members"], [4, 5])  # NOT-BUILT does not block (P6-R4)
        self.assertEqual([r["rank"] for r in res["reps"]], [1, 2])
        self.assertEqual(res["counts"]["stored_not_built_met"], 1)
        self.assertEqual(res["counts"]["cover_new"], {"corner": 3, "window": 0})
        self.assertEqual(len(res["rows"]), 3)  # b, d, e served

    def test_another_recipe_lists_it_again_superseding_at_its_rank(self):
        s, res, rows, plan_rows = self.plan_with_not_built("p10b-recipe-next")
        self.assertEqual(res["not_built"], [])
        again = [r for r in res["reps"] if r["key"] == s["key"]]
        self.assertEqual([(r["rank"], r["supersedes"]) for r in again], [(0, s["name"])])
        self.assertEqual(again[0]["members"], [1, 3, 4])  # first in rank, read BUILT
        self.assertEqual(res["counts"]["remade"], 1)
        row = [r for r in rows if r["key"] == s["key"]][0]
        self.assertEqual((row["rank"], row["supersedes"]), ("0", s["name"]))
        prow = [p for p in plan_rows if p["key"] == s["key"]][0]
        self.assertEqual(prow["supersedes"], s["name"])
        self.assertEqual(DE.plan_record(prow, {"v1": True})[0], 0)
        self.assertEqual(res["recipe_version"], "p10b-recipe-next")

    def test_a_not_built_answer_a_later_round_serves_is_served(self):  # P6-R4
        real = PR.within3d

        def refuse(A, ia, B, ib, t, role=PR.MERGED):  # e beyond t of f's model at t
            if t == PL.MATCHING_TOLERANCE_R and {A["owner"], B["owner"]} == {5, 6}:
                return False, 6
            return real(A, ia, B, ib, t, role)

        a, c = moved(1, 0.0, weight=10**6), moved(3, -0.01, weight=1)  # a: the stored key
        m, e = moved(4, 0.012, weight=1), moved(5, 0.031, weight=1)  # m within t of e
        f, g = moved(6, 0.041, weight=1000), moved(7, 0.055, weight=1)
        with tempfile.TemporaryDirectory() as tmp:
            idx = SY.write_store(tmp, [(moved(8, 0.0), 0, "NOT-BUILT", True)])
            with mock.patch.object(PR, "within3d", refuse):
                pre, res = plan_of([a, c, m, e, f, g], store=idx)
        self.assertEqual([x["round"] for x in res["recover"]], [0, 1])
        self.assertEqual([x["member"] for x in res["not_built"]], [1, 3])  # m: e's model
        self.assertEqual(
            {r["owner"]: r["members"] for r in res["reps"]}, {6: [6, 7], 5: [4, 5]}
        )

    def test_a_store_name_without_a_recipe_version_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            idx = SY.write_store(tmp, [(moved(8, 0.0), 0, "NOT-BUILT", True, "P10B_X")])
            with self.assertRaises(P3.PreflightRefused) as c:
                P3.read_store(idx)
        self.assertEqual(c.exception.code, "RECIPE-VERSION")

    def test_a_member_not_within_t_of_itself_is_unservable(self):
        real = PR.within3d

        def not_itself(A, ia, B, ib, t, role=PR.MERGED):
            if t == PL.MATCHING_TOLERANCE_R and A["owner"] == B["owner"] == 0:
                return False, 6
            return real(A, ia, B, ib, t, role)

        with mock.patch.object(PR, "within3d", not_itself):
            with self.assertRaises(PL.PlanRefused) as c:
                plan_of([moved(0, 0.0, weight=100), moved(1, 0.3)])
        self.assertEqual(c.exception.code, "UNSERVABLE")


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

    def test_entry_version_2_rows_add_the_k_record_box_only(self):  # P10BC-R96 Q1
        pop = population(seed=7, n=16)
        o1 = self.run_cli(pop, 1, ["--entry-version", "1"])  # version 1 by the option (P10BC-R142)
        base, v2 = self.files(o1), self.files(self.run_cli(pop, 1, ["--entry-version", "2"]))
        self.assertEqual(self.files(self.run_cli(pop, 1)), v2)  # the default: devcut.recipe.ENTRY_VERSION, 2
        self.assertEqual(sorted(v2), sorted(base))
        pre = P3.read_preflight(os.path.dirname(o1))
        box = {P3.key_digest(P): P["box"] for P in pre["problems"]}
        rows = [n for n in base if n.startswith("rows" + os.sep)]
        self.assertGreater(len(rows), 1)
        for n in base:
            if n == "plan-record.json":
                b = json.loads(v2[n])
                self.assertEqual(b["rule"].pop("entry_version"), 2)
                self.assertEqual(b, json.loads(base[n]))
            elif n in rows:
                b = json.loads(v2[n])
                p, B = b["problem"], box[b["key"]]
                M = [p.pop("frame_M"), p.pop("frame_O"), p.pop("K_box")]
                K_box = [B[x] for x in ("x0", "x1", "y0", "y1")]
                self.assertEqual(M, [[B["M"][0:2], B["M"][2:4]], B["O"], K_box])
                self.assertEqual(b, json.loads(base[n]))
            else:  # the problem files and the build list: byte for byte
                self.assertEqual(v2[n], base[n], n)
        with self.assertRaises(ValueError):
            P3.problem_record(pre["problems"][0], 3)

    def test_every_file_read_by_the_builder(self):
        for version, extra in ((1, ["--entry-version", "1"]), (2, [])):  # version 1 by the option; the default: 2
            out = self.run_cli(population(seed=5, n=24), 2, extra)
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
                    rank, prec = DE.plan_record(json.load(f), P, box=version == 2)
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
            for recipe, code in ((SY.RECIPE, "STORED-K-SHORT"), (None, "RECIPE-VERSION")):
                with self.assertRaises(PL.PlanRefused) as c:
                    plan_of([hi], store=idx, recipe=recipe)
                self.assertEqual(c.exception.code, code)


if __name__ == "__main__":
    unittest.main()
