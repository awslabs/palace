# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""keys/cover3d.py: a known cover on planted rows (L4), the finder's necessity by brute
force, the mode-count relation (P6-R5, P6-R49 (iii)), the seeds, and the independence of
the members' order and of the number of processes. Synthetic owners only."""

import itertools
import random
import unittest

from keys import cover3d as C
from keys import pairs as PR
from keys import pairset as PS
from keys.tests import synthetic3d as SY

TB = 0.0175  # the planning tolerance at t = 0.02 R


def moved(owner, y, K=80, weight=1000, dz=float("nan")):
    """A planted corner whose OWN piece lies y (R) off its place (pairset's moved row)."""
    P = PS.plain3d(dz)
    P["readings"][0]["a"][1], P["readings"][0]["b"][1] = (-2.0, y), (2.0, y)
    cause = "NONE" if K == 80 else "OTHER-PLANE-METAL"
    return SY.place(P, owner, K=K, cause=cause, weight=weight)


def ties(problems):
    return ["%08d" % P["owner"] for P in problems]


def served_pairs(res):
    return sorted((m, r) for m, r in res["served_by"].items())


class TestCover(unittest.TestCase):
    def test_the_middle_serves_the_row_of_three(
        self,
    ):  # L4: test_cover13's row, 0.6 t apart
        row = [moved(o, y) for o, y in ((0, 0.0), (1, 0.6 * TB), (2, 1.2 * TB))]
        res = C.cover(row, TB, ties(row))
        self.assertEqual(res["reps"], [1])
        self.assertEqual(
            served_pairs(res), [(0, ("member", 1)), (1, ("member", 1)), (2, ("member", 1))]
        )
        two = C.cover(row[::2], TB, ties(row[::2]))  # the ends alone: 1.2 t apart
        self.assertEqual(sorted(two["reps"]), [0, 2])

    def test_exact_duplicates_fold_with_their_mode_count(self):
        a, b, c = moved(0, 0.0), moved(1, 0.0), moved(2, 0.0, K=160)
        res = C.cover([a, b, c], TB, ties([a, b, c]))
        self.assertEqual(res["lead_of"], {0: 0, 1: 0, 2: 2})
        self.assertEqual(res["reps"], [2])  # 160 serves 80: its ball weighs three
        self.assertEqual(res["record"]["leaders"], 2)

    def test_a_k160_member_never_in_a_k80_ball(self):
        rnd = random.Random(7)
        row = [
            moved(
                o,
                rnd.uniform(0.0, 3.0 * TB),
                K=rnd.choice((80, 160)),
                weight=rnd.randint(1, 9),
            )
            for o in range(24)
        ]
        res = C.cover(row, TB, ties(row))
        K = {P["owner"]: P["K"] for P in row}
        for m, (kind, r) in res["served_by"].items():
            self.assertLessEqual(K[m], K[r])
        one = [dict(P, K=80, K_cause="NONE") for P in row]
        top = [dict(P, K=160, K_cause="BOTH") for P in row]
        r80, r160 = C.cover(one, TB, ties(one)), C.cover(top, TB, ties(top))
        self.assertEqual((r80["reps"], r80["served_by"]), (r160["reps"], r160["served_by"]))
        self.assertNotEqual(
            r80["reps"], res["reps"]
        )  # the relation matters on mixed counts

    def test_seeds_serve_first(self):
        row = [moved(o, y) for o, y in ((0, 0.0), (1, 0.6 * TB), (2, 1.2 * TB))]
        seed = moved(9, 0.0)
        res = C.cover(row, TB, ties(row), seeds=[seed])
        self.assertEqual(res["served_by"][0], ("seed", 0))
        self.assertEqual(res["served_by"][1], ("seed", 0))
        self.assertEqual(res["reps"], [2])
        k80 = moved(9, 0.0)
        hi = [moved(0, 0.0, K=160)]
        self.assertEqual(
            C.cover(hi, TB, ties(hi), seeds=[k80])["reps"], [0]
        )  # K-SHORT seed

    def test_order_and_processes_change_nothing(self):
        rnd = random.Random(11)
        row = [
            moved(o, rnd.uniform(0.0, 4.0 * TB), K=rnd.choice((80, 160))) for o in range(30)
        ]
        base = C.cover(row, TB, ties(row))
        perm = rnd.sample(row, len(row))
        for P, n in ((perm, 1), (row, 4), (perm, 4)):
            got = C.cover(P, TB, ties(P), nproc=n)
            self.assertEqual(
                (got["reps"], got["served_by"], got["lead_of"]),
                (base["reps"], base["served_by"], base["lead_of"]),
            )


class TestFinder(unittest.TestCase):
    def test_every_pair_within_t_is_a_candidate(self):
        rnd = random.Random(3)
        pop = []
        for o in range(36):
            P = moved(o, rnd.uniform(0.0, 3.0 * TB), dz=rnd.choice((float("nan"), 2.5)))
            if rnd.random() < 0.5:
                y = rnd.choice((1.0, 1.0 + 0.5 * TB, 1.0 + 2.0 * TB))
                PS.add_piece(P, (-3.0, y), (3.0, y), PR.OTHER, 9, 2.0)
                P["A"].append((0.0, 0.0)), P["B"].append((1.0, 0.0))
            pop.append(P)
        for t in (TB, 0.02):
            numbers = C.Numbers(pop)
            cand = C.candidates_within(C.Index(numbers, range(len(pop)), t), t)
            within = [
                (a, b)
                for a, b in itertools.combinations(range(len(pop)), 2)
                if PR.within3d_any(pop[a], pop[b], t)[0]
            ]
            self.assertTrue(within)
            self.assertEqual([p for p in within if p not in cand], [])
            self.assertLess(len(cand), len(pop) * (len(pop) - 1) // 2)


if __name__ == "__main__":
    unittest.main()
