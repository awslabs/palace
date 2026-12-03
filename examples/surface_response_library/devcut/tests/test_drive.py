# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE DRIVE SET (devcut.drive; design note 7.1-7.3, the schema page G2, L1, F2, F4, N2, SCH-R26): the basis on a synthetic
wall, its repeat to the bit, the groups from the metal (a renumbering changes nothing: P10BC-R33), the severed ground (M8),
the island (L1), the wall components, the K sentence and its refusal (M4), the eigen-gap (M16)."""
import unittest
from unittest import mock

import numpy as np

from devcut import drive
from devcut.tests import synth_wall as sw


def two_conductor_wall():
    """the box wall with the ground crossing faces x0 and x1 (one conductor severed by the cut: two patches) and conductor 7
    crossing face y0: cut ids 0 and 7."""
    X, T = sw.box_wall()
    cond = np.full(len(X), -1)
    sw.crossing(X, cond, 0, "x0", 2.0, 8.0)
    sw.crossing(X, cond, 0, "x1", 2.0, 8.0)
    sw.crossing(X, cond, 7, "y0", 4.0, 6.0)
    return X, T, cond


METAL = [(0, 0.0, (0.0, 2.0, 1.0, 8.0)), (0, 0.0, (9.0, 2.0, 10.0, 8.0)), (7, 0.0, (4.0, 0.0, 6.0, 1.0))]


def basis(X, T, cond, metal=METAL, K=20):
    dev = sw.device(metal)
    gmap = drive.canonical_groups(dev, set(cond[cond >= 0].tolist()), 0, [0])
    group = np.array([gmap[c] if c >= 0 else -1 for c in cond.tolist()], np.int32)
    V, lam = drive.wall_basis(X, T, group, len(gmap), K)
    return gmap, group, V, lam


class TestBasis(unittest.TestCase):
    def test_lifts_one_on_their_contacts_modes_zero_and_m_orthonormal(self):
        X, T, cond = two_conductor_wall()
        gmap, group, V, lam = basis(X, T, cond)
        self.assertEqual(gmap, {0: 0, 7: 1})                      # the severed ground is ONE group (M8), the reference
        self.assertEqual(V.shape, (1 + 20, len(X)))
        self.assertTrue(np.all(V[0, group == 1] == 1.0) and np.all(V[0, group == 0] == 0.0))
        self.assertTrue(np.all(V[1:, group >= 0] == 0.0))
        S, M = drive.surface_fem(X, T)
        Z = V[1:].T
        self.assertLess(np.abs(Z.T @ (M @ Z) - np.eye(20)).max(), 1e-10)   # R8 ORTHONORMAL on the wall's own P1 mass
        self.assertTrue(np.all(np.diff(lam) >= 0))

    def test_a_rebuild_repeats_the_basis_to_the_bit(self):
        X, T, cond = two_conductor_wall()
        V1, V2 = basis(X, T, cond)[2], basis(X, T, cond)[2]
        self.assertTrue(np.array_equal(V1, V2))

    def test_the_modes_sign_is_fixed_whatever_the_eigensolvers_start(self):
        """P10BC-R54 (MINOR-4; the review's MU1): another start vector gives the same modes, sign for sign: equal within
        1e-9 of the largest entry (the eigensolver's iterations differ in round-off, so not to the bit)."""
        X, T, cond = two_conductor_wall()
        V1 = basis(X, T, cond)[2]
        with mock.patch.object(drive, "START_SEED", 7):
            V2 = basis(X, T, cond)[2]
        self.assertLess(np.abs(V1 - V2).max(), 1e-9 * np.abs(V1).max())

    def test_a_renumbering_of_the_conductors_changes_no_array(self):
        X, T, cond = two_conductor_wall()           # P10BC-R33: the number is a name; G2 reads the metal's coordinates
        ref = basis(X, T, cond)
        perm = {0: 0, 7: 3}
        metal = [(perm[c], z, r) for c, z, r in METAL]
        cond2 = np.array([perm.get(c, -1) for c in cond.tolist()])
        X3, T3 = sw.box_wall()
        cond3 = np.full(len(X3), -1)               # a third conductor, whose smallest vertex comes before 7's
        for c, face, lo, hi in ((0, "x0", 2.0, 8.0), (0, "x1", 2.0, 8.0), (7, "y0", 4.0, 6.0), (9, "y1", 1.0, 2.0)):
            sw.crossing(X3, cond3, c, face, lo, hi)
        g3 = basis(X3, T3, cond3, METAL + [(9, 0.0, (1.0, 9.0, 2.0, 10.0))])[0]
        new = basis(X, T, cond2, metal)
        self.assertEqual(list(new[0].values()), list(ref[0].values()))
        self.assertTrue(np.array_equal(new[1], ref[1]) and np.array_equal(new[2], ref[2]))
        self.assertEqual(g3, {0: 0, 9: 1, 7: 2})  # conductor 9 (smallest vertex at x 1) before 7 (x 4): x, then y, then z


class TestRefusals(unittest.TestCase):
    def test_the_grounds_attributes_and_patches_are_one_group(self):
        man = {"ground_air": {"attribute": 4, "dimension": 2}, "ground_substrate": {"attribute": 5, "dimension": 2},
               "c7_l1_x_air": {"attribute": 8, "dimension": 2}, "substrate_air": {"attribute": 6, "dimension": 2},
               "substrate": {"attribute": 1, "dimension": 3}}
        self.assertEqual(drive.metal_attributes(man, 0), {4: 0, 5: 0, 8: 7})       # M8: one conductor, several surfaces
        self.assertEqual(drive.metal_attributes(man, 0, "c7_l1_x"), {4: 7, 5: 7, 8: 7})  # GROUND-ALIAS: 'ground_*' is c7

    def test_an_island_is_refused_no_contact(self):
        X, T, cond = two_conductor_wall()
        cond[cond == 7] = -1                       # conductor 7 meshed but touching no wall (page L1)
        group = np.array([0 if c == 0 else -1 for c in cond.tolist()], np.int32)
        sheet = drive.sheet_flags(X, group, [0.0])
        with self.assertRaises(drive.Refused) as e:
            drive.wall_refusal(X, T, group, sheet, 2)
        self.assertEqual(e.exception.sub, "NO-CONTACT")

    def test_a_refused_drive_set_keeps_the_k_and_box_it_computed(self):
        """P10BC-R54 (MINOR-3): the wall's refusal carries K, K_cause, the K sentence's inputs and the box (refused.json)."""
        X, T, cond = two_conductor_wall()
        cond[cond == 7] = -1
        c = {"gmap": {0: 0, 7: 1}, "K": 160, "K_cause": "BOTH", "k_inputs": {"planted": 1}, "X": X, "T": T,
             "group": np.array([0 if v == 0 else -1 for v in cond.tolist()], np.int32), "sheets_z": [0.0],
             "box": (X.min(axis=0), X.max(axis=0))}
        with mock.patch.object(drive, "cut_wall", return_value=c), self.assertRaises(drive.Refused) as e:
            drive.make("/nonexistent", "base", {"z0": 0.0, "R": 1.9})
        self.assertEqual((e.exception.sub, e.exception.computed), ("NO-CONTACT", {
            "K": 160, "K_cause": "BOTH", "k_inputs": {"planted": 1}, "box": {"lo": X.min(axis=0).tolist(), "hi": X.max(axis=0).tolist()}}))

    def two_boxes(self, second):
        """two wall components (the box and its copy 20 um along x): ground (group 0) on the first's face x0, SECOND's
        contacts [(group, face, lo, hi)] on the copy."""
        X, T = sw.box_wall()
        g1 = sw.crossing(X, np.full(len(X), -1), 0, "x0", 2.0, 8.0)
        g2 = np.full(len(X), -1)
        for g, face, lo, hi in second:
            sw.crossing(X, g2, g, face, lo, hi)
        X2 = np.vstack([X, X + [20.0, 0.0, 0.0]])
        group = np.concatenate([g1, g2]).astype(np.int32)
        return X2, np.vstack([T, T + len(X)]), group

    def refusal(self, X, T, group, G):
        with self.assertRaises(drive.Refused) as e:
            drive.wall_refusal(X, T, group, drive.sheet_flags(X, group, [0.0]), G)
        return e.exception.sub

    def test_wall_components(self):
        self.assertEqual(self.refusal(*self.two_boxes([]), 1), "NO-SHEET-CONTACT")
        X, T, group = self.two_boxes([(1, "y0", 4.0, 6.0)])     # P10BC-R34: sharing no group is recorded, BUILT
        c = drive.wall_refusal(X, T, group, drive.sheet_flags(X, group, [0.0]), 2)
        self.assertEqual([(x["groups"], x["sheet_groups"], x["anchored"]) for x in c], [([0], [0], True), ([1], [1], False)])
        X, T, group = self.two_boxes([(0, "y0", 4.0, 6.0)])
        self.assertEqual(len(drive.wall_refusal(X, T, group, drive.sheet_flags(X, group, [0.0]), 1)), 2)
        far = group.copy()
        far[(far >= 0) & (X[:, 0] < 15.0)] = -1
        far[(X[:, 0] < 15.0) & (np.abs(X[:, 2] - 5.0) < 1e-9) & (X[:, 1] < 1.0)] = 0   # group 0 on far faces only
        self.assertEqual(self.refusal(X, T, far, 1), "NO-SHEET-CONTACT")

    def test_the_anchor_rule_is_order_free_and_one_step(self):
        """SCH-R29: components A {1}, B {0, 1}, C {1, 2}, D {2}: A and C anchored by group 1 (a SHEET contact on B, which
        holds group 0), whatever the order; D not (2 is not on a group-0 component: one step, not transitive)."""
        X0, T0 = sw.box_wall()
        parts = [[(1, "x0", 2.0, 8.0)], [(0, "x0", 2.0, 4.0), (1, "x0", 6.0, 8.0)],
                 [(1, "x0", 2.0, 4.0), (2, "x0", 6.0, 8.0)], [(2, "x0", 2.0, 8.0)]]
        Xs, gs = [], []
        for i, contacts in enumerate(parts):
            g = np.full(len(X0), -1)
            for grp, face, lo, hi in contacts:
                sw.crossing(X0, g, grp, face, lo, hi)
            Xs.append(X0 + [20.0 * i, 0.0, 0.0]), gs.append(g)
        X, group = np.vstack(Xs), np.concatenate(gs).astype(np.int32)
        T = np.vstack([T0 + i * len(X0) for i in range(len(parts))])
        c = drive.wall_refusal(X, T, group, drive.sheet_flags(X, group, [0.0]), 3)
        self.assertEqual([(x["sheet_groups"], x["anchored"]) for x in c],
                         [([1], True), ([0, 1], True), ([1, 2], True), ([2], False)])

    def test_a_flip_chip_wall_cut_in_two_by_a_continuous_facing_film(self):
        lo, Tl = sw.box_wall(z=(-5.0, 4.7))            # below the facing film (4.7 to 4.8): its lower face 4.7 is FAR-FACE
        up, Tu = sw.box_wall(z=(4.8, 10.0))            # above it: the facing chip's sheet plane 4.8 is SHEET (P10BC-R34)
        gl, gu = sw.crossing(lo, np.full(len(lo), -1), 0, "x0", 2.0, 8.0), np.full(len(up), -1)
        for face in ("x0", "x1", "y0", "y1"):
            sw.crossing(lo, gl, 0, face, 0.0, 10.0, z=4.7)
            sw.crossing(up, gu, 0, face, 0.0, 10.0, z=4.8)
        X, T, group = np.vstack([lo, up]), np.vstack([Tl, Tu + len(lo)]), np.concatenate([gl, gu]).astype(np.int32)
        sheet = drive.sheet_flags(X, group, [0.0, 4.8])
        self.assertEqual(sorted(set(sheet[np.abs(X[:, 2] - 4.7) < 1e-9].tolist())), [0, 2])
        self.assertEqual(sorted(set(sheet[np.abs(X[:, 2] - 4.8) < 1e-9].tolist())), [0, 1])
        self.assertEqual(len(drive.wall_refusal(X, T, group, sheet, 1)), 2)
        self.assertEqual(self.refusal(X, T, group, 1), "NO-SHEET-CONTACT")    # the own plane alone: the upper part refused


KINDS = {"0": {"kind": "GROUND", "device_conductor": 0}, "7": {"kind": "OTHER", "device_conductor": 36},
         "9": {"kind": "OWN", "device_conductor": 12}}
BOX, NOJG, JG = [0.0, 0.0, 10.0, 10.0], {"class": False}, {"class": True}


class TestKSentence(unittest.TestCase):
    def k(self, metal, kinds=KINDS, jg=NOJG, zf=4.8, box=BOX):
        return drive.k_sentence(sw.device(metal), kinds, box, 0.0, zf, jg)[:2]

    def test_the_sentence(self):
        own = [(9, 0.0, (4.0, 4.0, 6.0, 6.0))]
        self.assertEqual(self.k(own), (80, "NONE"))
        self.assertEqual(self.k(own + [(0, 4.8, (0.0, 0.0, 10.0, 10.0))]), (160, "OTHER-PLANE-METAL"))  # the ground included
        self.assertEqual(self.k(own + [(7, 4.8, (11.0, 0.0, 12.0, 10.0))]), (80, "NONE"))  # outside the box: no area in it
        self.assertEqual(self.k(own, jg=JG), (160, "JUNCTION-GAP"))
        self.assertEqual(self.k(own + [(7, 4.8, (9.0, 0.0, 12.0, 10.0))], jg=JG), (160, "BOTH"))
        gown = dict(KINDS, **{"0": {"kind": "OWN", "device_conductor": 0}})  # an own ground: the other chip's ground is own
        self.assertEqual(self.k(own + [(0, 4.8, (0.0, 0.0, 10.0, 10.0))], kinds=gown), (80, "NONE"))
        two = dict(gown, **{"7": {"kind": "OWN", "device_conductor": 36}})   # OWN of two (P10BC-R33)
        self.assertEqual(self.k(own + [(7, 4.8, (0.0, 0.0, 10.0, 10.0))], kinds=two), (80, "NONE"))

    def test_unreadable_inputs_are_refused_never_defaulted(self):
        own = [(9, 0.0, (4.0, 4.0, 6.0, 6.0))]
        one_plane = sw.device(own)
        one_plane["planes_json"] = np.array('[{"z": 0.0}]')             # M4: the facing plane dropped from the device
        for args in ((one_plane, KINDS, BOX, 0.0, 4.8, NOJG), (sw.device(own), KINDS, BOX, 0.0, 4.8, None),
                     (sw.device(own), {"0": KINDS["0"]}, BOX, 0.0, 4.8, NOJG), (sw.device(own), KINDS, BOX, 0.0, None, NOJG)):
            with self.assertRaises(drive.Refused) as e:
                drive.k_sentence(*args)
            self.assertEqual(e.exception.sub, "K-INPUTS")

    def test_the_stored_k_is_the_larger_of_the_record_and_the_sentence(self):
        """the page's B, K row (P10BC-R42, R53): the larger K, the cause of the side that gave it (the product's on a tie),
        the check's word; no record: the builder's, no check."""
        chk = lambda p, b, w: {"product": dict(zip(("K", "K_cause"), p)), "builder": dict(zip(("K", "K_cause"), b)), "word": w}  # noqa: E731
        got = [drive.k_stored(80, "NONE", {"K": 160, "K_cause": "UNDECIDED"}), drive.k_stored(160, "BOTH", {"K": 80, "K_cause": "NONE"}),
               drive.k_stored(160, "BOTH", {"K": 160, "K_cause": "JUNCTION-GAP"}), drive.k_stored(80, "NONE", {"K": 80, "K_cause": "NONE"}),
               drive.k_stored(160, "BOTH", {})]
        self.assertEqual(got, [(160, "UNDECIDED", chk((160, "UNDECIDED"), (80, "NONE"), "DISAGREE")),
                               (160, "BOTH", chk((80, "NONE"), (160, "BOTH"), "DISAGREE")),
                               (160, "JUNCTION-GAP", chk((160, "JUNCTION-GAP"), (160, "BOTH"), "DISAGREE")),
                               (80, "NONE", chk((80, "NONE"), (80, "NONE"), "AGREE")), (160, "BOTH", None)])


class TestChecksGapWinding(unittest.TestCase):
    def test_check_rows_are_f4_on_the_modes_and_0_or_1_on_the_lifts(self):
        """F4 as SCH-R49 amends it: the page's known answers x 1024 at their row index (no lift: rows 0..7); two lifts:
        (1, 1), (1, 0) and the modes at j = 2..; every mode |c| in [256, 1021] / 1024, its magnitudes distinct up to 256 rows,
        the two never equal in magnitude; exact in binary64; the mode rows a function of the row index alone."""
        C = drive.check_rows(1, 80)
        self.assertEqual(C.shape, (2, 80))
        self.assertEqual((C[0, :8] * 1024).tolist(), [265, -496, 727, -958, 421, -652, 883, -346])
        self.assertEqual((C[1, :8] * 1024).tolist(), [559, 982, -637, -292, 715, 370, -793, -448])
        C3 = drive.check_rows(3, 78)
        self.assertEqual(C3[:, :2].tolist(), [[1.0, 1.0], [1.0, 0.0]])
        self.assertTrue(np.array_equal(C3[:, 2:], C[:, 2:]))
        C = drive.check_rows(97, 160)                                  # 256 rows: the precondition's largest
        m = C[:, 96:]
        self.assertTrue(np.array_equal(C * 1024, np.round(C * 1024)))
        self.assertTrue(np.all(np.abs(m) >= 256 / 1024) and np.all(np.abs(m) <= 1021 / 1024))
        self.assertEqual([len(set(np.abs(c).tolist())) for c in m], [160, 160])
        self.assertFalse(np.any(np.abs(m[0]) == np.abs(m[1])))
        self.assertEqual(C[:, :6].T.tolist(), [[1, 1], [1, 0], [0, 1], [1, 1], [1, 0], [0, 1]])

    def test_up_to_three_lifts_no_two_rows_are_proportional(self):
        """SCH-R49: the page's property (no two rows with proportional weight pairs) holds for 1, 2, 3 lifts at K 80 and
        160; every row weighs in one check at least; at four lifts two lifts three apart share their pair (a named limit)."""
        for G in (2, 3, 4):
            for K in (80, 160):
                C = drive.check_rows(G, K)
                cross = np.outer(C[0], C[1]) - np.outer(C[1], C[0])
                np.fill_diagonal(cross, 1.0)
                self.assertTrue(np.all(cross != 0.0), (G, K))
                self.assertTrue(np.all(np.abs(C).sum(axis=0) > 0))
        C = drive.check_rows(5, 80)
        self.assertEqual(C[:, 0].tolist(), C[:, 3].tolist())

    def test_more_rows_than_256_are_refused_check_rows_before_the_basis(self):  # SCH-R47
        X, T, cond = two_conductor_wall()
        g = np.array([0 if v == 0 else 1 if v == 7 else -1 for v in cond.tolist()], np.int32)
        for K, want in ((256, "CHECK-ROWS"), (255, "BASIS-REACHED")):
            c = {"gmap": {0: 0, 7: 1}, "K": K, "K_cause": "BOTH", "k_inputs": {"planted": 1}, "X": X, "T": T, "group": g,
                 "sheets_z": [0.0], "box": (X.min(axis=0), X.max(axis=0))}
            with mock.patch.object(drive, "cut_wall", return_value=c), \
                    mock.patch.object(drive, "wall_basis", side_effect=drive.Refused("BASIS-REACHED", "")), \
                    self.assertRaises(drive.Refused) as e:
                drive.make("/nonexistent", "base", {"z0": 0.0, "R": 1.9})
            self.assertEqual(e.exception.sub, want)
        self.assertEqual(e.exception.computed, {})
        with mock.patch.object(drive, "cut_wall", return_value=dict(c, K=256)), self.assertRaises(drive.Refused) as e:
            drive.make("/nonexistent", "base", {"z0": 0.0, "R": 1.9})
        self.assertEqual(e.exception.computed["K"], 256)               # the refusal keeps what it computed (P10BC-R54)

    def made_with(self, P, group=None, builder=(80, "NONE")):
        """drive.make on the two-conductor wall (GROUP: the cut's contacts, default its own) with the builder's K BUILDER and
        the problem P; wall_basis stopped at its call: (the sub-cause, the K it was called with or the refusal's computed)."""
        X, T, cond = two_conductor_wall()
        g = np.array([0 if v == 0 else 1 if v == 7 else -1 for v in cond.tolist()], np.int32) if group is None else group
        c = {"gmap": {0: 0, 7: 1}, "K": builder[0], "K_cause": builder[1], "k_inputs": {"planted": 1}, "X": X, "T": T,
             "group": g, "sheets_z": [0.0], "box": (X.min(axis=0), X.max(axis=0))}
        with mock.patch.object(drive, "cut_wall", return_value=c), mock.patch.object(drive, "wall_refusal"), \
                mock.patch.object(drive, "wall_basis", side_effect=drive.Refused("BASIS-REACHED", "")) as wb, \
                self.assertRaises(drive.Refused) as e:
            drive.make("/nonexistent", "base", dict(P, z0=0.0, R=1.9))
        return e.exception.sub, wb.call_args[0][4] if wb.called else e.exception.computed

    def test_p10bc_r42_the_records_k_is_the_one_the_basis_is_made_with(self):
        """K decided once by the product: the record's 160 (UNDECIDED) over the builder's 80; the builder's 160 over a
        record of 80 (never fewer modes than asked); no record (TEST): the builder's."""
        self.assertEqual(self.made_with({"K": 160, "K_cause": "UNDECIDED"}), ("BASIS-REACHED", 160))
        self.assertEqual(self.made_with({"K": 80, "K_cause": "NONE"}, builder=(160, "BOTH")), ("BASIS-REACHED", 160))
        self.assertEqual(self.made_with({}), ("BASIS-REACHED", 80))

    def test_p10bc_r42_a_k_the_wall_cannot_carry_is_refused_k_record(self):
        """a wall of 100 free vertices: the record's 160 is refused K-RECORD before the basis (keeping what it computed),
        never cut down to what the wall holds; the record's 80 reaches the basis."""
        X, _, _ = two_conductor_wall()
        g = np.zeros(len(X), np.int32)
        g[:100] = -1
        sub, computed = self.made_with({"K": 160, "K_cause": "JUNCTION-GAP"}, group=g)
        self.assertEqual(sub, "K-RECORD")                  # first: a basis reached is a failure of this test, not an error
        self.assertEqual((computed["K"], computed["K_cause"]), (80, "NONE"))
        self.assertEqual(self.made_with({"K": 80, "K_cause": "NONE"}, group=g), ("BASIS-REACHED", 80))

    def test_truncation_reads_the_eigen_gap_at_80(self):
        lam = np.linspace(1.0, 2.0, 160)
        lam[80] = lam[79] * 1.001                                   # M16: a gap of 0.1 % at mode 80
        self.assertAlmostEqual(drive.eigen_gap(lam, 80), 1e-3, places=12)
        self.assertFalse(drive.truncation_allowed(lam, 80, 0.01))
        self.assertTrue(drive.truncation_allowed(lam, 80, 1e-4))
        self.assertFalse(drive.truncation_allowed(lam[:80], 80, 0.0))   # an 80-mode basis holds no gap at 80
        self.assertIsNone(drive.eigen_gap(lam[:80], 80))

    def test_every_triangle_wound_out_of_the_box(self):
        X, T = sw.box_wall()
        try:
            T2, (lo, hi), turned = drive.wind(X, T, 1.9)
        except ValueError as e:
            self.fail("the wall was not wound: %s" % e)
        self.assertTrue(drive.outward(X, T2, lo, hi, 1.9).all())
        self.assertGreater(turned, 0)
        with self.assertRaises(ValueError):
            drive.wind(np.vstack([X, [[5.0, 5.0, 0.0]]]), T, 1.9)     # a vertex inside the box


if __name__ == "__main__":
    unittest.main()
