# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""keys/pairs.py and the shared pair set (design note 4b, 5.4; L1 - L3; errata E1, E2;
rulings P6-R41, R42): the stored decisions re-made, the fifteen clause vectors, the
planted pairs' intended answers, the one-quantum case both ways.
"""

import math
import os
import re
import unittest
from unittest import mock

import numpy as np

from keys import pairs as PR
from keys import pairset as PS

DATA = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    *[os.pardir] * 4,
    "test",
    "data",
    "identificationv2",
    "keys"
)


def _load(name, data=DATA):
    z = dict(np.load(os.path.join(data, name)))
    n = z["name_off"]
    names = [bytes(z["name"][n[i] : n[i + 1]]).decode() for i in range(len(n) - 1)]
    return z, names


class TestStoredDecisions(unittest.TestCase):
    """L1, the Python side: pairs.py re-makes the stored first failing clauses (both
    roles, five t) of every pair; the C++ unit case (test-identificationv2problems.cpp)
    re-makes them from the same arrays. The files hold no chip-drawn pair.
    """

    def _remake(self, name, unpack, dim, data=DATA):
        z, names = _load(name, data)
        P = unpack(z)
        self.assertEqual(tuple(z["tolerances_R"].tolist()), PR.TOLERANCES_R)
        A, B, C = z["pair_a"], z["pair_b"], z["pair_cause"]
        differ = [
            names[i]
            for i in range(len(names))
            if PS.decide(P[A[i]], P[B[i]], dim) != C[i].tolist()
        ]
        self.assertEqual(differ, [])
        return z

    def _no_chip(self, z, sources):
        chip = [sources.index(s) for s in PS.CHIP_SOURCES if s in sources]
        self.assertFalse(np.isin(z["pair_source"], chip).any())

    def test_3d(self):
        z = self._remake("pairs3d.npz", PR.unpack3d, 3)
        self.assertGreater(len(z["pair_a"]), 900)
        self._no_chip(z, PS.SOURCES3D)

    def test_2d(self):
        z = self._remake("pairs2d.npz", PR.unpack2d, 2)
        self.assertGreater(len(z["pair_a"]), 140)
        self._no_chip(z, PS.SOURCES2D)


CHIP_PAIRS = os.environ.get("PALACE_IDV2_KEYS_CHIP_PAIRS")


class TestExactnessGuarded(unittest.TestCase):
    """The review's MAJOR-1 (ruling P6-R45 (1)): the stored 53-bit near-ties are decided
    through the exact path, and with the filter's bound at zero (the binary64 sign trusted
    unless 0) pairs.py decides some of them otherwise than the file.
    """

    def _check(self, name, unpack, dim):
        z, names = _load(name)
        P, A, B, C = unpack(z), z["pair_a"], z["pair_b"], z["pair_cause"]
        rows = [i for i, n in enumerate(names) if "(53-bit)" in n]
        self.assertGreaterEqual(len(rows), 40)
        before = PR.exact_path_count
        self.assertTrue(
            all(PS.decide(P[A[i]], P[B[i]], dim) == C[i].tolist() for i in rows)
        )
        self.assertGreater(PR.exact_path_count - before, len(rows))
        with mock.patch.object(PR, "EPS", 0.0):
            differ = [i for i in rows if PS.decide(P[A[i]], P[B[i]], dim) != C[i].tolist()]
        self.assertGreater(len(differ), 0)

    def test_3d(self):
        self._check("pairs3d.npz", PR.unpack3d, 3)

    def test_2d(self):
        self._check("pairs2d.npz", PR.unpack2d, 2)


@unittest.skipUnless(CHIP_PAIRS, "PALACE_IDV2_KEYS_CHIP_PAIRS names no chip-drawn set")
class TestChipDrawnSet(TestStoredDecisions):
    """L1 on the chip-drawn set (rulings P6-R43, P6-R44; kept outside the tree): every
    stored clause re-made, when the variable names the directory of its two files.
    """

    def test_3d(self):
        self._remake("pairs3d.npz", PR.unpack3d, 3, CHIP_PAIRS)

    def test_2d(self):
        self._remake("pairs2d.npz", PR.unpack2d, 2, CHIP_PAIRS)


INTENDED3D = {
    "exactly t": (0, 0),
    "just beyond t": (6, 6),
    "t + t/256": (6, 6),
    "t - t/256": (0, 0),
    "exactly 90 deg": (6, 6),
    "just under 90 deg": (0, 0),
    "probe undecided at t": (0, 0),
    "probe decided just beyond t": (5, 5),
    "dz exactly t apart": (0, 0),
    "dz just beyond t": (3, 3),
    "largest depth exactly t": (4, 4),
    "largest depth just under t": (0, 0),
    "K5's prune tie": (0, 0),
    "Pythagorean tie": (0, 0),
    "Pythagorean tie, its approach read": (11, 11),
    "just beyond the Pythagorean tie": (6, 6),
    "GROUND piece against OTHER of another conductor": (0, 4),
    "GROUND piece against OTHER of the same conductor": (0, 6),
    "GROUND probe against OTHER": (0, 5),
    "n_own 1 against 2": (2, 2),
    "n_own 2 against 2": (0, 0),
    "metal beyond the reach": (0, 0),
    "domain's small end inside": (0, 0),
    "domain's small end outside": (1, 1),
    "S0's domain end, beyond the 3D clause's": (1, 1),
    "domain's large end outside": (1, 1),
    "the 3D clause's domain end inside": (0, 0),
    "the 3D clause's domain end outside": (1, 1),
    "halving at the rounding's end": (1, 1),
    "interior tie one float beyond (53-bit)": (6, 6),
    "interior tie one float inside (53-bit)": (7, 7),
    "vertical tie exactly t (53-bit)": (7, 7),
    "vertical tie one float beyond (53-bit)": (6, 6),
    "vertical tie one float inside (53-bit)": (7, 7),
    "probe depth at one float below MODEL_CUT_R - t (53-bit)": (5, 5),
    "probe depth at the float below MODEL_CUT_R - t (53-bit)": (5, 5),
    "probe depth at the float above MODEL_CUT_R - t (53-bit)": (0, 0),
    "probe depth at one float above MODEL_CUT_R - t (53-bit)": (0, 0),
    "interior tie exactly t (53-bit)": (7, 7),
}
# THE NARROW-FEATURE CLAUSE ON A 3D KEY (CLAUSE-3D version 3): its planted pairs; a name's
# plane symmetry [gK] has its base's answer.
for _n, _c in (
    ("gap 176:177", 0),
    ("gap just beyond 176:177", 9),
    ("taper moved within the bound", 0),
    ("taper opened at its narrow end", 9),
    ("taper beyond the gap's angle", 11),
    ("taper beyond the gap's angle, own metal", 0),
    ("strip 53:54", 0),
    ("strip just beyond 53:54", 10),
    ("slot behind a strip", 0),
    ("a facing sheet is not read", 0),
    ("gap against an overlap", 8),
    ("gap against none", 6),
    ("a convex corner's other arm, tilted either way", 0),
    ("a concave corner's other arm, tilted either way", 0),
    ("a convex corner's other arm, tilted by one and two units", 0),
    ("a concave corner's other arm, tilted by one and two units", 0),
    ("a rounded end beyond the served piece", 0),
    ("edge at the gap's angle (binary64, faces)", 9),
    ("edge at the gap's angle (binary64, the pair reversed, faces)", 9),
    ("edge at the gap's angle (10 digits, does not face)", 11),
    ("gap just under D (53-bit)", 9),
    ("gap at or just over D (53-bit)", 0),
    ("strip just under D (53-bit)", 10),
    ("strip at or just over D (53-bit)", 0),
    ("gap just under D, the pair reversed (53-bit)", 9),
    ("gap at or just over D, the pair reversed (53-bit)", 0),
    ("strip just under D, the pair reversed (53-bit)", 10),
    ("strip at or just over D, the pair reversed (53-bit)", 0),
    ("gap at 176:177, at (53-bit)", 0),
    ("gap at 176:177, one float inside (53-bit)", 0),
    ("gap at 176:177, one float beyond (53-bit)", 9),
    ("strip at 53:54, at (53-bit)", 0),
    ("strip at 53:54, one float inside (53-bit)", 0),
    ("strip at 53:54, one float beyond (53-bit)", 10),
    ("far point beyond the reach, D below it", 0),
    ("far point beyond the reach, read", 9),
    # the closest approach to another conductor (CLAUSE-3D v3 6, ruling P6-R59)
    ("an approach end-on, 176:177", 0),
    ("an approach end-on, just beyond 176:177", 11),
    ("an approach to the served piece's end, 176:177", 0),
    ("an approach to the served piece's end, just beyond 176:177", 11),
    ("an approach that touches, in both keys", 0),
    ("an approach that touches, against a gap", 11),
    ("a second approach is not read", 0),
    ("an unserved own piece's gap is not read", 0),
    ("an approach in one key only, at its cut (none)", 0),
    ("an approach at 177:176, not exact (binary64, holds)", 0),
    ("an approach at 177:176, not exact (binary64, the pair reversed, holds)", 0),
    ("an approach at 177:176, not exact (10 digits, holds)", 0),
    ("approach just under D (53-bit)", 11),
    ("approach just under D, the pair reversed (53-bit)", 11),
    ("approach at or just over D (53-bit)", 0),
    ("approach at or just over D, the pair reversed (53-bit)", 0),
    ("approach at 176:177, at (53-bit)", 0),
    ("approach at 176:177, at, the pair reversed (53-bit)", 0),
    ("approach at 176:177, one float inside (53-bit)", 0),
    ("approach at 176:177, one float inside, the pair reversed (53-bit)", 0),
    ("approach at 176:177, one float beyond (53-bit)", 11),
    ("approach at 176:177, one float beyond, the pair reversed (53-bit)", 11),
    ("an approach at the cut against one beyond it, read", 11),
    ("an approach at the cut against one beyond it, beyond D", 0),
):
    INTENDED3D[_n] = (_c, _c)
# the fresh review's planted pairs (ruling P6-R69; keys/pairset.py _exactly_d at each t,
# review3d_fixed at its t), each also reversed
for _n, _c in (
    ("gap exactly D, B's foot exactly t away", (0, 0)),
    ("gap one float under D, B's foot exactly t away", (9, 9)),
    ("approach exactly D, B's foot exactly t away", (0, 0)),
    ("approach one float under D, B's foot exactly t away", (11, 11)),
):
    INTENDED3D[_n + " (53-bit)"] = INTENDED3D[_n + ", the pair reversed (53-bit)"] = _c
for _n, _c in (
    ("a zero-length own piece, a test point only", (0, 0)),
    ("a far piece parallel to the normal", (0, 0)),
    ("a normal grazing a far piece's end", (0, 0)),
    ("two far pieces at one distance, B 0.3 % wider", (0, 0)),
    ("two far pieces at one distance, B 0.6 % wider", (9, 9)),
    ("a partner for one far point only", (0, 0)),
    ("B's partner on its foot, against a closing wedge", (9, 9)),  # item 5'': width 0
    ("B's partner on its foot, against a width of 0.004 R", (9, 9)),
    ("a served piece whose ends lie at depth below t", (0, 0)),
    ("GROUND against another conductor's far edge, 1 %, a closer approach held", (9, 4)),
    ("tied far pieces, the own one's partner 1 % apart", (9, 9)),
    (
        "a generated corner, its strip facing within the strip's angle only (seed 1050)",
        (10, 10),
    ),
    ("a generated taper, refused at a test point from B's ends (seed 20402)", (8, 8)),
    ("a generated taper, its closest approach to GROUND (seed 1191)", (11, 11)),
):
    INTENDED3D[_n] = INTENDED3D[_n + ", the pair reversed"] = _c
INTENDED2D = {
    "facing end exactly t": (0, 0),
    "facing end just beyond t": (7, 7),
    "facing ends fl(t_R R) apart": (7, 7),
    "gap exactly t": (0, 0),
    "gap just beyond t": (3, 3),
    "wall offset exactly t": (0, 0),
    "wall offset just beyond t": (9, 9),
    "image exactly t": (0, 0),
    "image just beyond t": (10, 10),
    "curvature at its tie": (0, 0),
    "curvature just beyond": (8, 8),
    "image odd against even": (2, 2),
    "image against none": (2, 2),
    "strip end 1 pm inside the box wall": (11, 11),
    "gap end 1 pm inside the box wall": (11, 11),
    "GROUND facing metal against OTHER": (0, 4),
    "curvature at one float inside the tie (53-bit)": (0, 0),
    "curvature at the float inside the tie (53-bit)": (0, 0),
    "curvature at the float beyond the tie (53-bit)": (8, 8),
    "curvature at one float beyond the tie (53-bit)": (8, 8),
    "facing ends at one float inside the tie (53-bit)": (0, 0),
    "facing ends at the float inside the tie (53-bit)": (0, 0),
    "facing ends at the float beyond the tie (53-bit)": (7, 7),
    "facing ends at one float beyond the tie (53-bit)": (7, 7),
    "domain's small end inside": (0, 0),
    "domain's small end outside": (1, 1),
    "domain's large end inside": (0, 0),
    "domain's large end outside": (1, 1),
}


def _base_name(name):
    """A planted pair's name without its plane symmetry's tag [gK]."""
    return re.sub(r" \[g\d\]", "", name)


class TestPlanted(unittest.TestCase):
    """L3: the planted pairs give their INTENDED first failing clause (merged, reference)
    at their t (every t for the fixed ones but the fresh review's, named at their t),
    independently of the stored file.
    """

    def _check(self, rows, decide, intended):
        for name, A, B in rows:
            base, _, at = _base_name(name).partition(" (t")
            for k, t in enumerate(PR.TOLERANCES_R):
                if at and float(at.split("=")[1].split()[0].rstrip(")")) != t:
                    continue
                got = tuple(decide(A, B, t, role)[1] for role in (PR.MERGED, PR.REFERENCE))
                self.assertEqual(got, intended[base], (name, t))

    def test_3d(self):
        rows = [
            r for t in PR.TOLERANCES_R for r in PS.planted3d_at(t)
        ] + PS.planted3d_fixed()
        names = {_base_name(n).partition(" (t")[0] for n, _, _ in rows}
        self.assertEqual(names, set(INTENDED3D))
        self.assertEqual(sum("[g" in n for n, _, _ in rows), 7 * len(PS.narrow3d_fixed()))
        self._check(rows, PR.within3d_any, INTENDED3D)

    def test_2d(self):
        rows = [
            r for t in PR.TOLERANCES_R for r in PS.planted2d_at(t)
        ] + PS.planted2d_fixed()
        self.assertEqual({n.partition(" (t")[0] for n, _, _ in rows}, set(INTENDED2D))
        self._check(rows, PR.within2d, INTENDED2D)


class TestNarrow3D(unittest.TestCase):
    """THE NARROW-FEATURE CLAUSE ON A 3D KEY (CLAUSE-3D version 3) on its own: the facing
    rule's exact sign on hand vectors, the clause both ways, its domain, and the planted
    pairs that only the facing rule decides (the reading of version 2 refuses them).
    """

    def test_facing_rule(self):
        piece = lambda dxi, deta: (0, 0, PR.F(0), PR.F(0), PR.F(dxi), PR.F(deta))  # noqa
        # tan(theta_g) = sqrt(353) / 176: 18^2 < 353 < 19^2; tan(theta_w) = sqrt(107) / 53
        self.assertTrue(PR._faces(piece(-176, 18), PR.GAP_C, -1))
        self.assertFalse(PR._faces(piece(-176, 19), PR.GAP_C, -1))
        self.assertTrue(PR._faces(piece(176, -18), PR.GAP_C, 1))
        self.assertFalse(PR._faces(piece(176, 18), PR.GAP_C, -1))
        self.assertTrue(PR._faces(piece(-53, 10), PR.STRIP_C, -1))
        self.assertFalse(PR._faces(piece(-53, 11), PR.STRIP_C, -1))
        self.assertFalse(PR._faces(piece(0, 1), PR.STRIP_C, -1))

    def test_both_ways_and_domain(self):
        for name, A, B in PS.narrow3d_fixed():
            ra, rb = A["readings"][0], B["readings"][0]
            self.assertEqual(
                PR.narrow3d(A, ra, B, rb, 0.02), PR.narrow3d(B, rb, A, ra, 0.02), name
            )
        A = PS.narrow_base()
        r = A["readings"][0]
        self.assertEqual(PR.narrow3d(A, r, A, r, 2.0**90), 0)
        self.assertEqual(PR.narrow3d(A, r, A, r, math.nextafter(2.0**90, math.inf)), 1)

    def test_only_the_facing_rule_decides(self):
        rows = {n: (A, B) for n, A, B in PS.narrow3d_fixed()}
        names = [n for n in rows if "two units" in n or "angle" in n]
        self.assertEqual(len(names), 7)
        v2 = lambda p, c, sense: sense * (p[4] - p[2]) > 0  # noqa: E731  (version 2)
        with mock.patch.object(PR, "_faces", v2):
            got = {n: PR.within3d_any(*rows[n], 0.02)[1] for n in names}
        self.assertEqual(sorted(set(got.values())), [9, 10], got)


class TestClause(unittest.TestCase):
    """E1: CLAUSE.md (f)'s fifteen vectors as the 2D file holds them; THE ONE-QUANTUM
    CASE both ways (E2 (d)).
    """

    def test_fifteen_vectors(self):
        z, _ = _load("pairs2d.npz")
        none = lambda x: None if math.isnan(x) else float(x)  # noqa: E731
        got = [
            PR.narrow_clause((none(g), none(w)), (none(g2), none(w2)), bool(o), 0.02, 1.9)
            for (g, w, g2, w2), o in zip(z["cv"], z["cv_others"])
        ]
        self.assertEqual(got, z["cv_cause"].tolist())
        self.assertEqual(len(got), 15)

    def test_one_quantum_case_both_ways(self):
        # An own-sheet end 1 pm inside the box wall: read exactly it IS an end (a strip w =
        # a - 1 pm, a gap g = a - 1 pm); CLAUSE.md (b)'s tool with its quantum Q = 1e-6 um
        # reads the box (m_x_hi < a - Q fails): no width.
        a, q = 4.0, 1e-6
        strip = PS.plain2d(own=((0.0, a - q),))
        gap = PS.plain2d(own=((-a, -a + q), (0.0, None)))
        self.assertEqual(PR.narrow_widths(strip), (None, a - q))
        self.assertEqual(PR.narrow_widths(gap), (a - q, None))
        self.assertFalse((a - q) < a - q)  # the tool's reading of the same end: the box
        self.assertEqual(PR.within2d(strip, PS.plain2d(), 0.02), (False, 11))
        self.assertEqual(PR.within2d(gap, PS.plain2d(), 0.02), (False, 11))


class TestArrays(unittest.TestCase):
    """The SMP read into the 2D arrays; the files' packing read back; the input domain
    (P6-R42).
    """

    SMP = {
        "version": "smp-1",
        "R": 1.9,
        "a": 5.7,
        "eps_sub": 11.45,
        "layers": {"SA": [0.002, 4.0]},
        "profile": {"t": 0.1, "oe": 0.05, "angle_deg": 90.0, "r_top": 0.0, "r_bot": 0.0},
        "own": [[-5.7, -4.0, "OWN", 0], [0.0, 5.0, "OWN", 0]],
        "facing": {"g": 4.8, "intervals": []},
        "groups": [{"id": 0, "kind": "GROUND"}],
    }

    def test_section_from_smp(self):
        S = PR.section_from_smp(self.SMP)
        self.assertEqual(
            (S["x0"], S["x1"], S["kind"], S["own_group"]),
            ([[-5.7, 0.0], []], [[-4.0, 5.0], []], [[PR.OWN, PR.OWN], []], 0),
        )
        self.assertEqual(
            (S["facing"], S["g"], S["kappa"], S["walls"], S["images"]),
            (True, 4.8, 0.0, [], []),
        )
        self.assertEqual(PR.check_section(S), "")
        bad = dict(self.SMP, own=[[-5.7, -4.0, "OTHER", 0], [0.0, 5.0, "OWN", 0]])
        self.assertRaises(ValueError, PR.section_from_smp, bad)

    def test_packing_reads_back(self):
        P3 = [P for t in PR.TOLERANCES_R for _, A, B in PS.planted3d_at(t) for P in (A, B)]
        P2 = [P for _, A, B in PS.planted2d_fixed() for P in (A, B)]
        U3, U2 = PR.unpack3d(PR.pack3d(P3)), PR.unpack2d(PR.pack2d(P2))
        for k in range(0, len(P3), 2):
            self.assertEqual(PS.decide(P3[k], P3[k + 1], 3), PS.decide(U3[k], U3[k + 1], 3))
        for k in range(0, len(P2), 2):
            self.assertEqual(PS.decide(P2[k], P2[k + 1], 2), PS.decide(U2[k], U2[k + 1], 2))

    def test_domain(self):
        self.assertEqual(
            [
                PR.in_domain(x)
                for x in (0.0, 2.0**-100, -(2.0**100), 2.0**-101, 2.0**101, math.inf)
            ],
            [True, True, True, False, False, False],
        )
