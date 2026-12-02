# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""MUTATION M11 (choice C2 as ruled, P10BC-R13): R scaled by 1.1 -> the R parts of every cut length scale with it, the
micron constants (PAD_UM, the wall moves, the claim step) stay; R is a constant of no module of the builder.
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import importlib
import json
import os
import pkgutil
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
import devcut  # noqa: E402
from devcut import cut, localdev, window  # noqa: E402
from devcut.tests import synth  # noqa: E402


def build(root, R):
    P = dict(synth.problem(), R=R)
    d = os.path.join(root, "R%.4f" % R)
    rec = cut.cut_problem(localdev.Device(synth.device()), P, d, "m11")
    window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, os.path.join(d, "w"), cut.PAD_UM, R)
    with open(os.path.join(d, "w", "facts.json")) as f:
        facts = json.load(f)
    with open(os.path.join(d, "w", "pset-thick.json")) as f:
        pset = json.load(f)
    return P, rec, facts, pset


class CutLengthsInR(unittest.TestCase):
    def test_no_module_holds_R(self):
        for m in pkgutil.iter_modules(devcut.__path__):
            mod = importlib.import_module("devcut." + m.name)
            for name in ("R", "R_UM", "R_um"):
                self.assertFalse(hasattr(mod, name), "devcut.%s.%s" % (m.name, name))

    def test_R_scaled_by_1_1(self):
        R = synth.R
        with tempfile.TemporaryDirectory() as tmp:
            (P0, r0, f0, s0), (P1, r1, f1, s1) = build(tmp, R), build(tmp, 1.1 * R)
        for rec, P in ((r0, P0), (r1, P1)):
            far = max(np.linalg.norm(np.asarray(s) - P["O"], axis=1).max() for s in P["S"])
            self.assertAlmostEqual(rec["rc_um"], np.sqrt(2.0) * (far + 3.0 * P["R"] + cut.PAD_UM + cut.WALL_MOVES_UM) + 2.0 * P["R"], 9)
            self.assertEqual(rec["R_um"], P["R"])
            self.assertEqual(rec["pad_um"], 2.68)
        self.assertEqual((s0["MatchingRadius"], s1["MatchingRadius"]), (R, 1.1 * R))
        self.assertEqual(f0["wall_shifts"], {"x0": 0, "x1": 0, "y0": 0, "y1": 0})
        self.assertEqual(f1["wall_shifts"], {"x0": 0, "x1": 0, "y0": 0, "y1": 0})
        # the box: the claim's box + 2 x (3 R + 2.68 um) per side: only the 3 R part moves
        self.assertAlmostEqual(f1["side_x"] - f0["side_x"], 2 * 3.0 * 0.1 * R, 6)
        self.assertAlmostEqual(f1["side_y"] - f0["side_y"], 2 * 3.0 * 0.1 * R, 6)
        self.assertAlmostEqual(cut.model_cut_um(1.1 * R) - cut.model_cut_um(R), 0.3 * R, 12)
        self.assertEqual((cut.PAD_UM, cut.WALL_MOVES_UM, cut.CLAIM_STEP_UM, window.B2_STEP, window.B2_STEPS), (2.68, 1.9, 0.1, 0.1, 19))

    def test_content_cap(self):
        """X6: E_in in R against the cap given; the island corner's E_in is its edges inside the box (the walls not)."""
        self.assertEqual(window.content_check({"edge_in_um": 114.0}, 1.9, 60.0), (None, 60.0))
        self.assertEqual(window.content_check({"edge_in_um": 114.1}, 1.9, 60.0)[0], "CONTENT")
        with tempfile.TemporaryDirectory() as tmp:
            _, _, f, _ = build(tmp, synth.R)
        self.assertAlmostEqual(f["edge_in_um"], 185.97, 6)   # 4 x 22 (island) + 2 x 32.53 (L-ground, plane 0) + 32.91 (plane 1)
        self.assertEqual(window.content_check(f, synth.R, 90.0)[0], "CONTENT")
        self.assertIsNone(window.content_check(f, synth.R, 100.0)[0])
