# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FRAME'S CANONICAL FORM WITH H4 (MINORS-OWED 178; lane builders-fix, BF-R1; devcut.entrycheck.canon_frame, the one
form of every frame the entry writer checks: the plan row's problem.frames (keys.problem3d.frames_record) and the
entry's frame (devcut.entry.canon_m)). C3 sets an entry within 2^-40 of 0 or +-1 to exactly that; a turn within about
1.35e-6 rad of a quarter turn then had its cosine (or sine) set to +-1 while the partner stayed, and M M^T left the
identity by more than H4's 1e-12: the entry writer refused it (the rebuild: 17 prepared frames at 1.0e-6 rad, one plan
row at 1.0977e-6). Now there the partners of each +-1 are set to 0 too (the signed permutation, orthogonal exactly); every
frame the per-entry form leaves within H4 is unchanged to the bit (the rebuild stores 54 BUILT entries with a +-1 and a
partner of 1.06e-12 to 9.74e-7 that pass). Hand-made turns only."""
import itertools
import math
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import entry, entrycheck as EC  # noqa: E402


def per_entry(M):
    """C3 alone, as the writer's frames were made before (entry.canon_m, problem3d._canon)."""
    M = np.array(M, float)
    M[np.abs(M) <= EC.EPS_M] = 0.0
    one = np.abs(np.abs(M) - 1.0) <= EC.EPS_M
    M[one] = np.sign(M[one])
    return M + 0.0


def frames(theta):
    """every turn by THETA off each quarter turn, as a rotation and as a mirror (rows e1, e2), both signs of THETA."""
    out = []
    for q, t, mirror in itertools.product(range(4), (theta, -theta), (False, True)):
        a = q * math.pi / 2 + t
        c, s = math.cos(a), math.sin(a)
        out.append([[c, -s], [s, c]] if not mirror else [[c, s], [s, -c]])
    return out


def h4(M):
    M = np.array(M, float)
    return np.abs(M @ M.T - np.eye(2)).max()


class TestCanonFrame(unittest.TestCase):
    def test_the_rebuilds_turns_were_refused_and_are_now_exact_signed_permutations(self):
        for theta in (1.0e-6, 1.0976909385550612e-6, 1.3e-6):
            for M in frames(theta):
                old, new = per_entry(M), EC.canon_frame(M)
                self.assertGreater(h4(old), EC.H4_BAR, (theta, M))            # the defect as the rebuild met it
                self.assertEqual(sorted(np.abs(new).ravel().tolist()), [0.0, 0.0, 1.0, 1.0])
                self.assertEqual(h4(new), 0.0)
                self.assertEqual(np.linalg.det(new) < 0, np.linalg.det(np.array(M)) < 0)   # the mirror kept
                self.assertLessEqual(np.abs(new - np.array(M)).max(), 1.4e-6)            # at most the turn moved
                self.assertTrue(EC.frame_form_ok([0.0, 0.0], new.tolist()))
                self.assertTrue(np.array_equal(entry.canon_m(M), new))

    def test_the_rebuilds_printed_frames_are_accepted(self):
        a = math.pi / 2 - 1e-6   # a quarter turn less 1e-6 rad
        c, s = math.cos(a), math.sin(a)
        for M in ([[c, s], [-s, c]],                                                                  # the turn by -a
                  [[-c, -s], [-s, c]],                                                                # its mirror
                  [[-math.cos(1.0976909385550612e-06), -1.0976909385550612e-06],
                   [1.0976909385550612e-06, -math.cos(1.0976909385550612e-06)]]):
            self.assertFalse(EC.frame_form_ok([0.0, 0.0], per_entry(M).tolist()))
            self.assertTrue(EC.frame_form_ok([0.0, 0.0], EC.canon_frame(M).tolist()))

    def test_every_frame_within_h4_is_unchanged_to_the_bit(self):
        for theta in (0.0, 1e-13, 9e-13, 1.06e-12, 1.21e-11, 3.5e-7, 5e-7, 9.74e-7, 9.99e-7, 0.0222, 0.3, 1.2):
            for M in frames(theta):
                old = per_entry(M)
                if h4(old) <= EC.H4_BAR:
                    self.assertEqual(EC.canon_frame(M).view(np.uint64).tolist(), old.view(np.uint64).tolist(),
                                     (theta, M))

    def test_a_frame_whose_diagonals_straddle_eps_m_is_a_signed_permutation(self):
        # (review of package 1, MINOR-2) C3 sets one diagonal to +-1 (0.99 EPS_M off) and leaves the other (1.01 EPS_M
        # off): the row's largest entries form a permutation, the frame is its signed permutation, exact
        d1, d2 = 1.0 - 0.99 * EC.EPS_M, 1.0 - 1.01 * EC.EPS_M
        x = math.sqrt(1.0 - d1 * d1)
        for M in ([[d1, x], [-x, d2]], [[d1, x], [x, -d2]]):
            self.assertLessEqual(h4(M), EC.H4_BAR)
            self.assertGreater(h4(per_entry(M)), EC.H4_BAR)
            new = EC.canon_frame(M)
            self.assertEqual(new.tolist(), [[1.0, 0.0], [0.0, float(np.sign(M[1][1]))]])
            self.assertEqual(h4(new), 0.0)
            self.assertTrue(EC.frame_form_ok([0.0, 0.0], new.tolist()))

    def test_no_negative_zero_and_a_frame_that_was_never_orthogonal_stays_refused(self):
        self.assertEqual(EC.canon_frame([[-0.0, -1.0], [1.0, -0.0]]).view(np.uint64)[0, 0], 0)
        bad = [[1.0, 0.5], [0.0, 1.0]]   # no turn: returned as the per-entry form makes it; the writer's H4 refuses it
        self.assertEqual(EC.canon_frame(bad).tolist(), bad)
        self.assertFalse(EC.frame_form_ok([0.0, 0.0], EC.canon_frame(bad).tolist()))
