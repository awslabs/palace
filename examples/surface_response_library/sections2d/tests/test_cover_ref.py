# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The ported tests of the cover of record (A8): base 13's tests/test_cover13.py (its nine
cases; the real problems are SECTION problems here) and bld-section's within2d / cover
tests. Rows of problems 0.6 t apart: three = one model (the middle), four = two, five = two
or three (the greedy is not minimal: round 13's corrected expectation)."""

import unittest

import numpy as np

from sections2d import cover_ref as CR
from sections2d import smp as SM

T_R = 0.02
T = T_R * SM.R_UM


def single_linkage(n, pairs):
    """the connected components of the within-t graph: the smallest member a member."""
    par = np.arange(n)

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    for a, b in pairs:
        ra, rb = find(a), find(b)
        par[max(ra, rb)] = min(ra, rb)
    return np.array([find(i) for i in range(n)], np.int64)


def ball_lists(n, pairs):
    out = [[] for _ in range(n)]
    for a, b in pairs:
        out[a].append(b), out[b].append(a)
    return out


def exact_min_cover(nodes, ball):
    """the exact minimum number of representatives of one component (branch and bound)."""
    nodes = sorted(nodes)
    ix = {v: k for k, v in enumerate(nodes)}
    M = [(1 << ix[v]) | sum(1 << ix[u] for u in ball(v) if u in ix) for v in nodes]
    full, best = (1 << len(nodes)) - 1, [len(nodes)]

    def rec(cov, k):
        if cov == full:
            best[0] = min(best[0], k)
            return
        if k + 1 >= best[0]:
            return
        free = full & ~cov
        u = (free & -free).bit_length() - 1
        for v in sorted(
            (v for v in range(len(nodes)) if M[v] >> u & 1),
            key=lambda v: -bin(M[v] & free).count("1"),
        ):
            rec(cov | M[v], k + 1)

    rec(0, 0)
    return best[0]


def packing_lower_bound(nodes, ball, sha):
    """members whose closed balls are pairwise disjoint need distinct representatives."""
    taken, n = set(), 0
    for v in sorted(nodes, key=lambda v: (len(ball(v)), sha[v])):
        cb = {v} | set(ball(v))
        if not cb & taken:
            taken |= cb
            n += 1
    return n


def abstract(x, w, t):
    x = np.asarray(x, float)
    pairs = [
        (i, j) for i in range(len(x)) for j in range(i + 1, len(x)) if abs(x[i] - x[j]) <= t
    ]
    ball = ball_lists(len(x), pairs)
    sha = ["%024.12f" % v for v in x]
    reps, rep_of = CR.greedy_cover(np.asarray(w, np.int64), sha, lambda i: ball[i])
    return reps, rep_of, single_linkage(len(x), pairs)


def section(nb=(-3.0, -1.0), own="g", fac=((-9.0, 9.0, "g2"),), g=4.8):
    """a section problem: own metal [0, 9] of conductor own, a neighbour nb of the other one
    (bld-section's _sec)."""
    o2 = "s" if own == "g" else "g"
    raw = {
        "own": [[0, 9, own], [nb[0], nb[1], o2]],
        "facing": None if fac is None else {"g": g, "intervals": [list(f) for f in fac]},
        "own_label": own,
        "ground": ["g", "g2"],
    }
    return SM.canonical(
        dict(raw, R=SM.R_UM, profile=SM.PROFILE, layers=SM.LAYERS, eps_sub=SM.EPS_SUB)
    )


def row(n, step=0.6):
    """n section problems whose neighbour's end lies step t apart in a row."""
    return [section(nb=(-3.0 + step * T * k, -1.0)) for k in range(n)]


def cover_of(ms, w=None, role=CR.ROLE):
    P = [CR.prep(m, role) for m in ms]
    nb = CR.balls(P, T_R)
    sha = [SM.sha(m) for m in ms]
    w = np.ones(len(ms), np.int64) if w is None else np.asarray(w, np.int64)
    reps, rep_of = CR.greedy_cover(w, sha, lambda i: [j for j in nb[i] if j != i])
    return P, nb, sha, reps, rep_of


class TestCoverRef(unittest.TestCase):
    def test_rows_abstract(self):
        """test_cover13 (3 cases): rows 0.6 t apart: 3 -> 1 (the middle), 4 -> 2, 5 -> 2."""
        for n, want in ((3, 1), (4, 2), (5, 2)):
            x = 0.6 * np.arange(n)
            reps, rep_of, sl = abstract(x, [1] * n, 1.0)
            self.assertEqual((len(reps), len(set(sl.tolist()))), (want, 1))
            self.assertTrue(np.all(np.abs(x - x[rep_of]) <= 1.0))
            if n == 3:
                self.assertEqual(reps, [1])
        self.assertEqual(
            abstract([0.6, 0.0], [1, 1], 1.0)[0], [1]
        )  # a tie: the smaller sha

    def test_unequal_weights_and_shuffle_abstract(self):
        x = np.r_[0.0, 0.6, 1.2, 5.0, 5.5, 9.0]
        reps, _, _ = abstract(x, [10, 1, 1, 3, 3, 1], 1.0)
        self.assertEqual(
            [x[i] for i in reps], [0.6, 5.0, 9.0]
        )  # the heavy end does not win
        rng = np.random.default_rng(20261201)
        P, W = rng.uniform(0, 12, 300), rng.integers(1, 50, 300)
        r0, a0, _ = abstract(P, W, 1.0)
        for seed in (1, 2, 3):
            o = np.random.default_rng(seed).permutation(len(P))
            r1, a1, _ = abstract(P[o], W[o], 1.0)
            self.assertEqual(sorted(P[o][r1].tolist()), sorted(P[r0].tolist()))
            self.assertTrue(np.array_equal(P[o][a1], P[a0][o]))

    def test_rows_real_problems(self):
        """test_cover13 (3 cases) on section problems: 3 -> 1, 4 -> 2, 5 -> 2 or 3 (the
        greedy is not minimal: 2 is); one single-linkage class; every member within t of
        its representative; an end representative would not serve the other end."""
        for n, most, minimum in ((3, 1, 1), (4, 2, 2), (5, 3, 2)):
            P, nb, sha, reps, rep_of = cover_of(row(n))
            pairs = [(i, j) for i in nb for j in nb[i] if i < j]
            ball = ball_lists(n, pairs)
            self.assertTrue(minimum <= len(reps) <= most)
            self.assertEqual(exact_min_cover(range(n), lambda i: ball[i]), minimum)
            self.assertEqual(len(set(single_linkage(n, pairs).tolist())), 1)
            for i in range(n):
                self.assertTrue(CR.within2d(P[int(rep_of[i])], P[i], T_R)[0])
            if n == 3:
                self.assertEqual(reps, [1])
                self.assertFalse(CR.within2d(P[0], P[2], T_R)[0])

    def test_shuffle_real_problems(self):
        ms = row(5) + row(2, step=25.0)
        w = [1 + k for k in range(len(ms))]
        _, _, sha, r0, a0 = cover_of(ms, w)
        for seed in (1, 2, 3):
            o = np.random.default_rng(seed).permutation(len(ms))
            _, _, _, r1, a1 = cover_of([ms[k] for k in o], [w[k] for k in o])
            self.assertEqual(sorted(sha[o[k]] for k in r1), sorted(sha[k] for k in r0))
            self.assertEqual(
                [sha[o[a1[k]]] for k in range(len(o))],
                [sha[a0[o[k]]] for k in range(len(o))],
            )

    def test_bounds_packing_exact_greedy_abstract(self):
        """packing lower bound <= exact minimum <= greedy on random components (t = 1)."""
        rng = np.random.default_rng(7)
        for _ in range(20):
            P = rng.uniform(0, 4, (18, 2))
            pairs = [
                (i, j)
                for i in range(18)
                for j in range(i + 1, 18)
                if np.linalg.norm(P[i] - P[j]) <= 1.0
            ]
            ball = ball_lists(18, pairs)
            sh = ["%04d" % k for k in range(18)]
            reps, rep_of = CR.greedy_cover(np.ones(18, np.int64), sh, lambda i: ball[i])
            comp = single_linkage(18, pairs)
            ex = lb = 0
            for c in set(comp.tolist()):
                nodes = np.flatnonzero(comp == c).tolist()
                ex += exact_min_cover(nodes, lambda i: ball[i])
                lb += packing_lower_bound(nodes, lambda i: ball[i], sh)
            self.assertTrue(lb <= ex <= len(reps))
            self.assertTrue(
                all(np.linalg.norm(P[i] - P[rep_of[i]]) <= 1.0 for i in range(18))
            )

    def test_within2d_planted(self):
        """bld-section's: K4 in 2D joins within t and splits each planted difference with
        its cause (the role True: the own role a clause)."""
        P = lambda m, role=True: CR.prep(m, role)  # noqa: E731
        a, b = section(), section(nb=(-3 + 0.5 * T, -1 - 0.5 * T))
        self.assertEqual(CR.within2d(P(a), P(b), T_R), (True, None))
        planted = (
            (section(nb=(-3 + 2 * T, -1)), "own-sheet ends"),
            (section(own="s"), "own role"),
            (section(fac=()), "occupancy"),
            # P10AE-R39: the facing metal differs only at x = +R, then only at x = -R (no
            # end within t of the probe): refused by the occupancy clause at +-R
            (section(fac=((-9, 0.3, "g2"), (3.0, 9, "g2"))), "occupancy"),
            (section(fac=((-9, -3.0, "g2"), (-0.3, 9, "g2"))), "occupancy"),
            (section(fac=None), "profile/facing presence"),
            (section(g=4.8 + 2 * T), "gap"),
            (section(fac=((-9, 9, "o"),)), "groups"),
            (section(fac=((-9, 0.3, "g2"), (1.2, 9, "g2"))), "facing-sheet ends"),
        )
        for m, cause in planted:
            self.assertEqual(CR.within2d(P(a), P(m), T_R), (False, cause))
        a0, b0 = section(fac=None), section(own="s", fac=None)
        self.assertEqual(CR.within2d(P(a0), P(b0), T_R)[1], "own role")
        self.assertEqual(CR.within2d(P(a0, False), P(b0, False), T_R), (True, None))

    def test_within2d_k4_and_role(self):
        """bld-section's: K4 ('k4') joins a one-group section whose conductor is ground with
        one where it is not, and splits a two-group section whose roles are swapped."""

        def one(lab):
            raw = {
                "own": [[0, 9, lab]],
                "facing": {"g": 4.8, "intervals": []},
                "own_label": lab,
                "ground": ["g"],
            }
            return SM.canonical(
                dict(
                    raw, R=SM.R_UM, profile=SM.PROFILE, layers=SM.LAYERS, eps_sub=SM.EPS_SUB
                )
            )

        a, b = one("g"), one("s")
        self.assertEqual(CR.within2d(CR.prep(a, "k4"), CR.prep(b, "k4"), T_R), (True, None))
        self.assertEqual(
            CR.within2d(CR.prep(a, True), CR.prep(b, True), T_R), (False, "own role")
        )
        g, s = section(fac=()), section(own="s", fac=())
        self.assertEqual(
            CR.within2d(CR.prep(g, False), CR.prep(s, False), T_R), (True, None)
        )
        self.assertFalse(CR.within2d(CR.prep(g, "k4"), CR.prep(s, "k4"), T_R)[0])
        self.assertEqual(CR.ROLE, "k4")

    def test_cover_no_chains(self):
        """bld-section's five-row test with round 13's corrected expectation: one
        single-linkage class, two or three models (two is the minimum), every problem within
        t of its representative, the same representatives in another order."""
        ms, out = row(5), []
        for order in (range(5), [3, 0, 4, 2, 1]):
            P, _, sha, reps, rep_of = cover_of([ms[i] for i in order])
            self.assertTrue(2 <= len(reps) <= 3)
            self.assertTrue(
                all(CR.within2d(P[int(rep_of[j])], P[j], T_R)[0] for j in range(5))
            )
            out.append(sorted(sha[r] for r in reps))
        self.assertEqual(out[0], out[1])

    def test_fold_exact_and_weights(self):
        """round 13's exact duplicates: problems within 1e-6 R share a leader (the smaller
        sha); 1-pm weights."""
        ms = [
            section(),
            section(nb=(-3.0 + 0.5e-6 * SM.R_UM, -1.0)),
            section(nb=(-2.9, -1.0)),
        ]
        P, sha = [CR.prep(m) for m in ms], [SM.sha(m) for m in ms]
        lead = CR.fold_exact(P, sha)
        self.assertEqual(lead[0] == lead[1], True)
        self.assertEqual(int(lead[2]), 2)
        self.assertEqual(sha[int(lead[0])], min(sha[0], sha[1]))
        self.assertEqual(CR.int_weights([0.2, 1e-7, 6e-7]).tolist(), [200000, 0, 1])


if __name__ == "__main__":
    unittest.main()
