# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE OWN CONDUCTOR (note 3.3, C4; ruling P10BC-R25): OWN is read from the device's metal under the problem's own pieces;
the ground is OWN when the claim is on it; the problem's ground NUMBER is a name (ruling P10BC-R36: the metal decides, a
number that differs is recorded); a problem whose own conductor is not the
device's metal under its own pieces, or whose own pieces lie on no metal of the cut is refused 'CONDUCTORS', and the
build makes it a NUMBER (NOT-BUILT, cause CONDUCTORS, nothing meshed), never an exception."""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import shapely
from shapely.geometry import box
from shapely.geometry.polygon import orient

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build, cut, localdev  # noqa: E402
from devcut.tests import synth  # noqa: E402

PROFILE = [0.1, 0.05, 90.0, 0.0, 0.0]


def ground_corner_problem():
    """the ground's concave corner at (-6, -6) on plane 0 with 8.5-R arms: the claim is on the ground (own 0); the
    island's pieces are OTHER (3), the facing ground's GROUND + 4."""
    S = np.array([(-6.0 + synth.ARM, -6.0), (-6.0, -6.0), (-6.0, -6.0 + synth.ARM)])
    A, B, lab = [], [], []
    for k, c in ((0, 0), (0, 1), (1, 0)):
        u = orient(shapely.union_all([box(x0, y0, x1, y1) for kk, cc, (x0, x1, y0, y1) in synth.RECTS
                                      if (kk, cc) == (k, c)]), 1.0)
        P = np.asarray(u.exterior.coords)
        A += P[:-1].tolist()
        B += P[1:].tolist()
        lab += [4 * k + (3 if c == 1 else 1 if k == 0 else 2)] * (len(P) - 1)
    A += S[:-1].tolist()
    B += S[1:].tolist()
    lab += [0, 0]
    return dict(synth.problem(), O=np.array([-6.0, -6.0]), chord=synth.chord(S), S=[S], A=np.array(A), B=np.array(B),
                lab=np.array(lab), cond=(np.array(lab) == 3).astype(np.int64), own=0)  # the island 1, the rest 0


def kinds_of(P):
    """the kinds.json the cut writes for P: {device conductor: kind} and the refusal."""
    with tempfile.TemporaryDirectory() as d:
        cut.cut_problem(localdev.Device(synth.device()), P, d, "p")
        with open(os.path.join(d, "kinds.json")) as f:
            k = json.load(f)
    return {v["device_conductor"]: v["kind"] for v in k["conductors"].values()}, k.get("refused")


def built(P):
    """the build record of the cut of P and the files of its directory (a refused cut stops before any mesh)."""
    with tempfile.TemporaryDirectory() as d:
        cut.cut_problem(localdev.Device(synth.device()), P, d, "p")
        rec = build.build_model(d, synth.R, "PLAIN", PROFILE)
        return rec, sorted(os.listdir(d))


class OwnConductor(unittest.TestCase):
    def test_the_own_conductor_is_the_metal_under_the_own_pieces(self):
        self.assertEqual(kinds_of(synth.problem()), ({0: "GROUND", 1: "OWN"}, None))

    def test_an_own_ground_is_kinded_own(self):  # the review's commit-2 survivor: an own ground kinded GROUND
        self.assertEqual(kinds_of(ground_corner_problem()), ({0: "OWN", 1: "OTHER"}, None))

    def test_another_ground_number_is_recorded_and_the_metal_decides(self):  # P10BC-R36 (was the number's refusal)
        P = dict(synth.problem(), ground=[1])  # the problem names its ground 1; the device's rule piece is 0
        self.assertEqual(kinds_of(P), ({0: "GROUND", 1: "OWN"}, None))
        got = {}
        for name, Q in (("named 1", P), ("named 0", synth.problem())):
            with tempfile.TemporaryDirectory() as d:
                cut.cut_problem(localdev.Device(synth.device()), Q, d, "p")
                with open(os.path.join(d, "kinds.json")) as f:
                    got[name] = json.load(f)
        self.assertEqual(got["named 1"]["ground_mismatch"], {"problem": [1], "device": 0})
        self.assertNotIn("ground_mismatch", got["named 0"])  # the same number: nothing written
        self.assertEqual(got["named 1"]["conductors"], got["named 0"]["conductors"])

    def test_a_renumbered_own_conductor_builds_with_its_label_map(self):  # P10BC-R32 (the review's four cuts)
        P = synth.problem()
        P = dict(P, cond=np.where(P["cond"] == 1, 7, 0), own=7)  # the own pieces named 7: the same partition
        self.assertEqual(kinds_of(P), ({0: "GROUND", 1: "OWN"}, None))
        with tempfile.TemporaryDirectory() as d:
            cut.cut_problem(localdev.Device(synth.device()), P, d, "p")
            with open(os.path.join(d, "kinds.json")) as f:
                k = json.load(f)
        self.assertEqual((k["label_map"], "label_split" in k), ({"7": 1}, False))

    def test_own_pieces_on_no_metal_of_the_cut_are_a_conductors_number(self):
        P = synth.problem()
        bare = [r for r in synth.RECTS if r[:2] != (0, 1)]  # the device without the island: its pieces lie in the cut on no metal
        with mock.patch.object(synth, "RECTS", bare):
            k, refused = kinds_of(P)
            self.assertNotIn("OWN", k.values())
            self.assertRegex(refused or "", r"^CONDUCTORS: PIECE-NO-METAL: 6 of 17 edges")
            self.assert_number(P)

    def test_own_pieces_beyond_the_cut_are_not_probed_and_a_conductors_number(self):  # P10BC-R69: none of them in the cut
        P = synth.problem()
        off = np.isin(P["lab"], (0, 1))[:, None] * np.array([100.0, 0.0])  # beyond the cut's reach
        k, refused = kinds_of(dict(P, A=P["A"] + off, B=P["B"] + off))
        self.assertNotIn("OWN", k.values())
        self.assertRegex(refused or "", r"^CONDUCTORS: OWN-COUNT: \[\]")
        self.assert_number(dict(P, A=P["A"] + off, B=P["B"] + off))

    def assert_number(self, P):
        meshed = AssertionError("a refused cut went on to the mesh")
        with mock.patch.object(build.gates, "DeviceIndex", side_effect=meshed), \
                mock.patch.object(build.mesh, "Worker", side_effect=meshed):
            rec, files = built(P)
        self.assertFalse(rec["built"])
        self.assertEqual((rec["cause"], rec["number"]["reason"], rec["number"]["word"]),
                         ("CONDUCTORS", "NOT-BUILT", "CONDUCTORS"))
        self.assertEqual(files, ["build.json", "device.npz", "frame.json", "kinds.json", "row.json"])  # nothing meshed


if __name__ == "__main__":
    unittest.main()
