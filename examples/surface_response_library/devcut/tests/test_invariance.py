# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""RULE F1 (note 3.1, M7 at the mesher's input): THE CUT DOES NOT DEPEND ON THE INPUT'S NUMBERING, POSITION, TURN OR
MIRROR: the frame, the cut box, the conductor kinds and the thick and thin polygon sets of the synthetic corner equal the
unmoved one's exactly (the device-cut lane's tests/test_invariance.py, ported).
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import cut, frame, localdev, window  # noqa: E402
from devcut.tests import synth  # noqa: E402

MOTIONS = {"translated": dict(shift=(1234.567, -987.25)), "turned 17.3": dict(deg=17.3), "turned 123.456": dict(deg=123.456),
           "turned 233.7 + shift": dict(deg=233.7, shift=(5000.0, 4000.0)), "mirrored": dict(mirror=True),
           "mirrored + turned 41.7": dict(mirror=True, deg=41.7, shift=(-300.0, 77.7)), "turned 90": dict(deg=90.0)}


def build(dev, P, root, name):
    """prep + the window builder (no meshing) -> (frame record, thick pset, thin pset, facts without the claim points)."""
    d = os.path.join(root, name)
    rec = cut.cut_problem(localdev.Device(dev), P, d, name)
    out = os.path.join(d, "w")
    window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, out, cut.PAD_UM, P["R"])
    with open(os.path.join(d, "kinds.json")) as fh:
        rec["kinds"] = sorted((v["kind"], v["sheets"]) for v in json.load(fh)["conductors"].values())
    def rd(f):
        with open(os.path.join(out, f)) as fh:
            return json.load(fh)
    facts = {k: v for k, v in rd("facts.json").items() if k not in ("claim_pts",)}
    names = sorted(f for f in os.listdir(out) if f.startswith("pset-")) + ["chip.json"]
    raw = {}
    for f in names:  # the mesher's inputs, in bytes (F1-ZERO: P10BC-R17)
        with open(os.path.join(out, f), "rb") as fh:
            raw[f] = fh.read()
    return rec, rd("pset-thick.json"), rd("pset-thin.json"), facts, raw


class Invariance(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dev, cls.P = synth.device(), synth.problem()
        cls.ref = build(cls.dev, cls.P, cls.tmp.name, "ref")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def check(self, name, dev, P):
        rec, thick, thin, facts, raw = build(dev, P, self.tmp.name, name.replace(" ", "_").replace("+", "p"))
        r0, t0, n0, f0, raw0 = self.ref
        self.assertEqual(thick, t0, name + ": thick polygon set")
        self.assertEqual(thin, n0, name + ": thin polygon set")
        self.assertEqual(raw, raw0, name + ": the mesher's inputs in bytes (F1-ZERO)")
        self.assertEqual(rec["kinds"], r0["kinds"], name + ": conductor kinds")
        for k in ("box", "z", "conductors", "pieces_expected", "planes", "notes"):
            self.assertEqual(facts[k], f0[k], name + ": facts " + k)

    def test_motions(self):
        for name, m in MOTIONS.items():
            with self.subTest(name):
                self.check(name, *synth.moved(self.dev, self.P, **m))

    def test_renumbered(self):
        self.check("renumbered", *synth.renumbered(self.dev, self.P))

    def test_renumbered_and_turned(self):
        d, p = synth.moved(self.dev, self.P, deg=301.1, shift=(17.0, 29.0), mirror=True)
        self.check("renumbered + mirrored + turned", *synth.renumbered(d, p, seed=11))
        X = np.load(os.path.join(self.tmp.name, "renumbered_p_mirrored_p_turned", "device.npz"))["X"]
        self.assertFalse(np.any((X == 0.0) & np.signbit(X)), "F1-ZERO: the cut's device carries no -0.0")

    def test_control_without_rule_f1(self):
        """the test can fail: with the frame fixed to the device's axes (no rule F1) a turned or mirrored input differs."""
        keep = frame.choose_frame
        frame.choose_frame = lambda A, B, lab, O, chord, R: (frame.candidate_frames((1.0, 0.0), None)[0], {"axis": "control"})
        try:
            for name, m in (("turned 17.3", dict(deg=17.3)), ("mirrored", dict(mirror=True))):
                d, p = synth.moved(self.dev, self.P, **m)
                _, thick, _, _, _ = build(d, p, self.tmp.name, "control_" + name.replace(" ", "_"))
                self.assertNotEqual(thick, self.ref[1], name)
        finally:
            frame.choose_frame = keep

    def test_frame_is_layout(self):
        self.assertEqual(self.ref[0]["frame"]["axis"], "layout")


if __name__ == "__main__":
    unittest.main()
