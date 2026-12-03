# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R69: THE PROBE OF A PIECE IS TAKEN WHERE THE MODEL IS (devcut.cut.probe_mid): at the midpoint of the piece's part
inside the cut's local device (and inside the owned span where the problem gives spans), never at the midpoint of a whole
kept segment that leaves the cut. The census's form: a claim ending on a 224-um straight segment."""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import cut, localdev  # noqa: E402
from devcut.tests import synth  # noqa: E402

LONG_UM = 224.0   # the census's located pieces: 224, 224, 268 um


def long_island():
    """synth's device and problem with the island stretched to (2, 2 + LONG_UM) x (2, 24): the claim's second arm ends on
    its 224-um bottom edge, whose midpoint (114, 2) lies far beyond the cut's reach (rc about 41 um). The device's island is
    meshed in 4-um strips (a chip's metal is meshed finely: the local device keeps only the triangles within rc)."""
    keep = synth.RECTS
    try:
        synth.RECTS = [(k, c, (2, 2 + LONG_UM, 2, 24) if (k, c) == (0, 1) else r) for k, c, r in keep]
        P = synth.problem()
        synth.RECTS = [r for r in keep if r[:2] != (0, 1)] + [(0, 1, (x, x + 4, 2, 24)) for x in range(2, int(2 + LONG_UM), 4)]
        dev = synth.device()
    finally:
        synth.RECTS = keep
    dev["lo"], dev["hi"] = np.array([-40.0, -40.0, -20.0]), np.array([240.0, 40.0, 25.0])
    return dev, P


def kinds(dev, P):
    with tempfile.TemporaryDirectory() as d:
        rec = cut.cut_problem(localdev.Device(dev), P, d, "p")
        with open(os.path.join(d, "kinds.json")) as f:
            return json.load(f), rec


class ProbeWhereTheModelIs(unittest.TestCase):
    def test_a_claim_ending_on_a_224_um_straight_segment_passes(self):
        dev, P = long_island()
        k, rec = kinds(dev, P)
        self.assertLess(rec["rc_um"], 0.5 * LONG_UM)          # the whole segment's midpoint is outside the local device
        self.assertNotIn("refused", k)
        self.assertEqual({v["device_conductor"]: v["kind"] for v in k["conductors"].values()}, {0: "GROUND", 1: "OWN"})
        self.assertEqual(k["edges_outside_cut"], 1)            # the island's far end (x = 226) lies wholly beyond rc

    def test_the_midpoint_of_a_whole_segment_is_refused_as_before(self):  # the defect, kept visible: today's arithmetic
        dev, P = long_island()
        with mock.patch.object(cut, "probe_mid", lambda a, b, O, rc, spans=None: 0.5 * (a + b)):
            k, _ = kinds(dev, P)
        self.assertTrue(k["refused"].startswith("CONDUCTORS: PIECE-NO-METAL"))

    def test_a_piece_within_the_cut_is_probed_at_its_own_midpoint_bit_for_bit(self):
        a, b, O = np.array([0.3, -1.7]), np.array([5.1, 2.9]), np.array([1.0, 1.0])
        self.assertTrue(np.array_equal(cut.probe_mid(a, b, O, 40.0), 0.5 * (a + b)))

    def test_the_part_within_rc_and_within_the_owned_span(self):
        a, b, O = np.array([0.0, 0.0]), np.array([LONG_UM, 0.0]), np.array([0.0, 0.0])
        self.assertTrue(np.allclose(cut.probe_mid(a, b, O, 40.0), [20.0, 0.0]))
        spans = [(np.array([4.0, 0.0]), np.array([10.0, 0.0])), (np.array([12.0, 3e-4]), np.array([13.0, 3e-4]))]
        self.assertTrue(np.allclose(cut.probe_mid(a, b, O, 40.0, spans), [7.0, 0.0]))          # the longest part in a span
        off = [(np.array([4.0, 0.5]), np.array([10.0, 0.5]))]                                   # not on the piece's line
        self.assertTrue(np.allclose(cut.probe_mid(a, b, O, 40.0, off), [20.0, 0.0]))
        self.assertIsNone(cut.probe_mid(a + [60.0, 0.0], b, O, 40.0))                          # no part in the cut

    def test_the_served_spans_are_the_owned_slot_0_rows(self):
        rows = [[1, 1, 0, "Signature", 1.9, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0], [1, 1, 1, "Signature", 1.9, 9.0, 9.0, 0.0, 9.0, 8.0, 0.0]]
        s = cut.served_spans({"owned": rows})
        self.assertEqual([(p.tolist(), q.tolist()) for p, q in s], [([0.0, 0.0], [5.0, 0.0])])
        self.assertIsNone(cut.served_spans({}))


if __name__ == "__main__":
    unittest.main()
