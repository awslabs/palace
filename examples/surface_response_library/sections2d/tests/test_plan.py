# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The bounded plan (A9): it equals the cover of record on small populations; seeds
(T-K3), a failed representative re-covered (T-K4), the rank (T-K5), the curvature clause,
a weight of zero refused, the same stations under each schema planned alike (P10AE-R28)."""

import tempfile
import unittest

import numpy as np

from sections2d import cover_ref as CR
from sections2d import plan as PL
from sections2d import smp as SM
from sections2d import stations as ST
from sections2d.tests import test_stations as TS
from sections2d.tests.test_cover_ref import T, T_R, section

R = SM.R_UM


def population(n=24, seed=5):
    """section problems whose neighbour's two ends and the facing gap move in steps of 0.3 t
    (many balls overlap), with random weights."""
    rng = np.random.default_rng(seed)
    ms, seen = [], set()
    while len(ms) < n:
        a, b, c = rng.integers(0, 6, 3)
        m = section(nb=(-3.0 + 0.3 * T * a, -1.0 - 0.3 * T * b), g=4.8 + 0.3 * T * c)
        if SM.sha(m) not in seen:
            seen.add(SM.sha(m)), ms.append(m)
    return ms, [SM.sha(m) for m in ms], rng.integers(1, 40, n).astype(np.int64)


def eager(ms, sh, w, r_R):
    """the cover of record: exact duplicates folded, every ball held, round 13's greedy."""
    P = [CR.prep(m) for m in ms]
    lead = CR.fold_exact(P, sh)
    L = np.flatnonzero(lead == np.arange(len(ms)))
    pos = {int(x): k for k, x in enumerate(L)}
    wl = np.zeros(len(L), np.int64)
    np.add.at(wl, [pos[int(x)] for x in lead], w)
    nb = CR.balls([P[i] for i in L], r_R)
    reps, _ = CR.greedy_cover(
        wl, [sh[i] for i in L], lambda i: [j for j in nb[i] if j != i]
    )
    return [sh[L[r]] for r in reps]  # in the order of choice: the rank


def curved(kappa):
    raw = {"own": [[0, 9, "g"]], "facing": None, "own_label": "g", "ground": ["g"]}
    proc = dict(R=R, profile=SM.PROFILE, layers=SM.LAYERS, eps_sub=SM.EPS_SUB, kappa=kappa)
    return SM.canonical(dict(raw, **proc))


class TestPlan(unittest.TestCase):
    def test_equals_the_cover_of_record(self):
        for seed in (5, 6, 7):
            ms, sh, w = population(seed=seed)
            got = PL.plan(ms, sh, w, T_R)
            self.assertEqual([r["sha"] for r in got["reps"]], eager(ms, sh, w, T_R))
            self.assertEqual(got["record"]["members_beyond"], 0)
            self.assertEqual(got["record"]["unserved"], 0)
        forked = PL.plan(ms, sh, w, T_R, nproc=2)
        self.assertEqual(
            [r["sha"] for r in forked["reps"]], [r["sha"] for r in got["reps"]]
        )

    def test_lazy_greedy_is_round_13s_greedy(self):
        """the same choices in the same order as cover_ref.greedy_cover (300 points, unequal
        weights, t = 1; a stale key is never taken)."""
        rng = np.random.default_rng(20261202)
        x, w = rng.uniform(0, 12, 300), rng.integers(1, 50, 300).astype(np.int64)
        ball = [
            np.flatnonzero((np.abs(x - v) <= 1.0) & (np.arange(300) != i))
            for i, v in enumerate(x)
        ]
        sha = ["%024.12f" % v for v in x]
        want, _ = CR.greedy_cover(w, sha, lambda i: ball[i])
        keys = np.array([w[i] + w[ball[i]].sum() for i in range(300)], np.int64)
        served, rep_of = np.zeros(300, bool), np.full(300, -1, np.int64)
        got, _ = PL.lazy_greedy(
            w, sha, lambda i: ball[i], keys, served, rep_of, np.ones(300, bool)
        )
        self.assertEqual(got, want)
        self.assertTrue(served.all() and np.all(np.abs(x - x[rep_of]) <= 1.0))

    def test_weight_zero_is_no_member(self):
        ms, sh, w = population()
        w[3] = 0
        with self.assertRaises(ValueError):
            PL.plan(ms, sh, w, T_R)

    def test_seeds_incremental(self):
        """T-K3: plan(A); plan(A + B) with A's representatives as seeds re-chooses none of
        them, serves every member of A by A's representatives and keeps their ranks."""
        ms, sh, w = population(n=30)
        a = PL.plan(ms[:15], sh[:15], w[:15], T_R)
        seeds = [(r["sha"], a["rep_smp"][r["sha"]]) for r in a["reps"]]
        ab = PL.plan(ms, sh, w, T_R, seeds=seeds)
        ra = [r["sha"] for r in a["reps"]]
        self.assertEqual([r["sha"] for r in ab["reps"][: len(ra)]], ra)
        self.assertTrue(all(r["seed"] for r in ab["reps"][: len(ra)]))
        self.assertFalse(any(r["seed"] or r["sha"] in ra for r in ab["reps"][len(ra) :]))
        self.assertTrue(all(ab["rep_of"][i] in ra for i in range(15)))

    def test_failed_representative_recovered(self):
        """T-K4: a planted failure of one representative gives a new one inside its ball and
        no member to the fallback; three failures of a member's representatives: fallback.
        """
        ms, sh, w = population()
        p = PL.plan(ms, sh, w, T_R)
        bad = p["reps"][0]["sha"]
        members = [i for i, r in enumerate(p["rep_of"]) if r == bad]
        q = PL.recover(p, ms, sh, w, T_R, [bad])
        self.assertNotIn(bad, [r["sha"] for r in q["reps"]])
        self.assertEqual((q["fallback"], q["record"]["unserved"]), ([], 0))
        new = {q["rep_of"][i] for i in members} - {r["sha"] for r in p["reps"]}
        self.assertTrue(new and all(h in [sh[i] for i in members] for h in new))
        for _ in range(PL.ATTEMPTS - 1):
            fails = sorted({q["rep_of"][i] for i in members})
            q = PL.recover(q, ms, sh, w, T_R, fails, q["tries"])
        self.assertEqual(sorted(q["fallback"]), sorted(sh[i] for i in members))
        self.assertEqual(q["record"]["fallback_not_built"], len(members))
        self.assertEqual(PL.ATTEMPTS, 3)  # the note's W11

    def test_rank_first_within_t(self):
        """T-K5: a station within t of two representatives takes the lower rank."""
        m = section()
        r1, r2 = section(nb=(-3 + 0.4 * T, -1)), section(nb=(-3 - 0.4 * T, -1))
        self.assertEqual((PL.serve([r1, r2], m, T_R), PL.serve([r2, r1], m, T_R)), (0, 0))
        self.assertEqual(
            PL.serve([section(nb=(-3 + 0.4 * T, -1))], section(nb=(-3 - 0.7 * T, -1)), T_R),
            None,
        )

    def test_curvature_clause(self):
        """|d kappa| a^2 / 2 <= t (note 5.4 (A)): within it one model, beyond it two."""
        a = 3 * R
        dk = 2 * T / a**2  # the clause's bound
        near = [curved(0.05), curved(0.05 + 0.9 * dk)]
        far = [curved(0.05), curved(0.05 + 1.1 * dk)]
        w = np.ones(2, np.int64)
        self.assertEqual(len(PL.plan(near, [SM.sha(m) for m in near], w, T_R)["reps"]), 1)
        self.assertEqual(len(PL.plan(far, [SM.sha(m) for m in far], w, T_R)["reps"]), 2)
        self.assertIsNone(PL.serve([far[0]], far[1], T_R))

    def test_same_stations_under_each_schema_plan_alike(self):
        """ruling P10AE-R28's test: the same stations under 'p3b-stations-1' and
        'base13-sr1' plan to the same cover, member for member."""
        with tempfile.TemporaryDirectory() as tmp:
            full = ST.fold(ST.read(TS.write(tmp, TS.synth()), R, 0.02), TS.PROCESS)
            js, nz, keep = TS.b13(tmp)
            b13 = ST.fold(ST.from_base13(js, nz))
        p = [PL.plan(f["smps"], f["shas"], f["weight"], T_R) for f in (full, b13)]
        self.assertEqual([r["sha"] for r in p[0]["reps"]], [r["sha"] for r in p[1]["reps"]])
        for j, k in enumerate(keep):
            a, b = full["problem_of"][k], b13["problem_of"][j]
            if a >= 0:
                self.assertEqual(p[0]["rep_of"][a], p[1]["rep_of"][b])


if __name__ == "__main__":
    unittest.main()
