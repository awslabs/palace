# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The bounded plan (A9): it equals the cover of record on small populations; seeds
(T-K3), a failed representative re-covered (T-K4), the rank (T-K5), the curvature clause,
a weight of zero refused, the same stations under each schema planned alike (P10AE-R28)."""

import tempfile
import unittest
from unittest import mock

import numpy as np

from sections2d import cover_ref as CR
from sections2d import plan as PL
from sections2d import smp as SM
from sections2d import stations as ST
from sections2d.tests import test_stations as TS
from sections2d.tests.test_cover_ref import T, T_R, section

R = SM.R_UM


def population(n=24, seed=5, gap_um=1.0, step=0.3):
    """section problems whose neighbour's two ends and the facing gap move in steps of STEP t
    (0.3: many balls overlap; 0.5: pairs at t itself), with random weights; the neighbour's near
    end gap_um from the own edge (the narrow gap of the clause: 1 um binds it at every step, 5 um
    at three)."""
    rng = np.random.default_rng(seed)
    ms, seen = [], set()
    while len(ms) < n:
        a, b, c = rng.integers(0, 6, 3)
        m = section(nb=(-5.6 + step * T * a, -gap_um - step * T * b), g=4.8 + step * T * c)
        if SM.sha(m) not in seen:
            seen.add(SM.sha(m)), ms.append(m)
    return ms, [SM.sha(m) for m in ms], rng.integers(1, 40, n).astype(np.int64)


def eager(ms, sh, w, r_R):
    """the cover of record under the plan's distance (keys/pairs.within2d): exact
    duplicates folded, every ball held, round 13's greedy."""
    P, S = [CR.prep(m) for m in ms], [PL.section(m) for m in ms]
    lead = CR.fold_exact(P, sh, within=lambda x, i: PL.within(S[x], S[i], CR.EXACT_R))
    L = np.flatnonzero(lead == np.arange(len(ms)))
    pos = {int(x): k for k, x in enumerate(L)}
    wl = np.zeros(len(L), np.int64)
    np.add.at(wl, [pos[int(x)] for x in lead], w)
    nb = [
        [j for j in range(len(L)) if j != i and PL.within(S[L[i]], S[L[j]], r_R)]
        for i in range(len(L))
    ]
    reps, _ = CR.greedy_cover(wl, [sh[i] for i in L], lambda i: nb[i])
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
        ms, sh, w = population(gap_um=5.0)  # neighbours along the gap too (the clause)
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
            full = ST.fold(TS.stations(tmp), TS.PROCESS)
            js, nz, keep = TS.b13(tmp + "/b")
            b13 = ST.fold(ST.from_base13(js, nz))
        p = [PL.plan(f["smps"], f["shas"], f["weight"], T_R) for f in (full, b13)]
        self.assertEqual([r["sha"] for r in p[0]["reps"]], [r["sha"] for r in p[1]["reps"]])
        for j, k in enumerate(keep):
            a, b = full["problem_of"][k], b13["problem_of"][j]
            if a >= 0:
                self.assertEqual(p[0]["rep_of"][a], p[1]["rep_of"][b])

    def test_the_narrow_clause_decides(self):
        """decision 2513 through keys/pairs.within2d (P10BC-R82 (1)): a 1-um gap moved 0.9 / 1.1
        of its relative bound (eps / c_gap of the gap, far inside t): one model / two; a gap
        end just inside the box wall against one just beyond it (a width on one side only,
        P6-R44 (2)): two. cover_ref's K4 alone (the distance before) holds each pair within t.
        """
        a, bound = 3 * R, 0.01 / 1.76 * 1.0
        cases = [
            ((-3.0, -1.0), (-3.0, -1.0 - 0.9 * bound), 1),
            ((-3.0, -1.0), (-3.0, -1.0 - 1.1 * bound), 2),
            ((-a - 1.0, -a + 0.3 * T), (-a - 1.0, -a - 0.3 * T), 2),
        ]
        for nb0, nb1, want in cases:
            ms = [section(nb=nb0), section(nb=nb1)]
            self.assertTrue(CR.within2d(CR.prep(ms[0]), CR.prep(ms[1]), T_R)[0])
            got = PL.plan(ms, [SM.sha(m) for m in ms], np.ones(2, np.int64), T_R)
            self.assertEqual(len(got["reps"]), want, (nb0, nb1))
            self.assertEqual(PL.serve([ms[0]], ms[1], T_R), 0 if want == 1 else None)

    def test_pairs_at_t_itself_are_planned_as_the_eager_cover(self):
        """MINOR-4 (P10BC-R86): problems in steps of t / 2 (pairs at t itself) planned at t: the
        plan = the eager cover (the prefilter's radius holds every pair the predicate decides)."""
        for seed in (5, 6, 7, 8):
            ms, sh, w = population(seed=seed, gap_um=5.0, step=0.5)
            self.assertEqual([r["sha"] for r in PL.plan(ms, sh, w, T_R)["reps"]], eager(ms, sh, w, T_R))

    def test_two_problems_two_exact_r_apart_stay_two_leaders(self):
        """MINOR-4: the fold is the exact duplicates' (EXACT_R): 2 EXACT_R apart, two leaders."""
        d = 2.0 * CR.EXACT_R * R + 2 * SM.QUANTUM_UM   # a hair above 2 EXACT_R, a whole number of quanta
        ms = [section(nb=(-5.6, -1.0)), section(nb=(-5.6 + d, -1.0))]
        got = PL.plan(ms, [SM.sha(m) for m in ms], np.ones(2, np.int64), T_R)
        self.assertEqual((got["record"]["leaders"], len(got["reps"])), (2, 1))

    def test_a_member_beyond_its_representative_is_counted(self):
        """MINOR-4: a fold patched to fold a non-duplicate (4 t apart) into its leader: the plan's
        member check finds the member beyond its representative."""
        ms = [section(nb=(-5.6, -1.0)), section(nb=(-5.6 + 4 * T, -1.0))]
        with mock.patch.object(CR, "fold_exact", return_value=np.array([0, 0])):
            got = PL.plan(ms, [SM.sha(m) for m in ms], np.ones(2, np.int64), T_R)
        self.assertGreater(got["record"]["members_beyond"], 0)

    def test_the_fold_and_the_role_are_the_plans_distance(self):
        """the exact duplicates' fold decides by the plan's distance: a gap end one quantum inside the box wall against none
        (cover_ref's K4 folds them at EXACT_R; the clause's content does not): two models; the role is cover_ref.ROLE
        ('k4' = the predicate's REFERENCE): a GROUND neighbour against an OTHER one, the rest equal: two models.
        """
        a, w = 3 * R, np.ones(2, np.int64)
        ms = [
            section(nb=(-a - 1.0, -a + SM.QUANTUM_UM)),
            section(nb=(-a - 1.0, -a - SM.QUANTUM_UM)),
        ]
        sh = [SM.sha(m) for m in ms]
        self.assertEqual(CR.fold_exact([CR.prep(m) for m in ms], sh).tolist(), [0, 0])
        got = PL.plan(ms, sh, w, T_R)
        self.assertEqual((len(got["reps"]), got["record"]["members_beyond"]), (2, 0))
        ms = [section(own="g"), section(own="s")]  # the neighbour OTHER ('s'), GROUND ('g')
        self.assertEqual(len(PL.plan(ms, [SM.sha(m) for m in ms], w, T_R)["reps"]), 2)
        self.assertTrue(PL.within(*[PL.section(m) for m in ms], T_R, role="k4") is False)


if __name__ == "__main__":
    unittest.main()
