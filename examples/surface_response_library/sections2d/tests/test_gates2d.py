# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

import json
import os
import tempfile
import unittest

import numpy as np

from sections2d import drive as DV
from sections2d import gates2d as GT
from sections2d import mesh2d as MH
from sections2d import smp as S
from sections2d.tests.test_mesh2d import needs_gmsh

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures")
RAW = {
    "own": [[0, 9, "gnd"], [-3, -1, "q1"]],
    "facing": {"g": 4.8, "intervals": [[-9, 0.59, "gnd2"], [2, 9, "gnd2"]]},
    "own_label": "gnd",
    "ground": ["gnd", "gnd2"],
}
FAULTS = ("P1", "P2", "P3", "P4", "P5", "F1b")


def _raise_left(p, yo, y0):
    """The path with its etched floor on x <= 0 raised to the plane (P3: no overetch)."""
    f = lambda v: (v[0], y0) if v[0] <= 0 and v[1] == yo else v
    q = MH.Path(f(p.v[0]))
    for v, c in zip(p.v[1:], p.c):
        q.to(f(v), c)
    return q


def planted_mesh(smp, fault, path):
    """A real thick 4-nm mesh with ONE planted fault: P1 / P2 the facing film 0.6 t / 1.5 t;
    P3 the own overetch missing on x <= 0; P4 / P5 the own overetch 0.6 oe / 1.5 oe; F1b the
    facing film plane moved t/4 into its substrate, its bare floor kept at g + oe."""
    orig = MH.sheet_paths

    def faulty(ivs, a, y0, t, oe, sheet, kind):
        if sheet == "facing" and fault == "F1b":
            return orig(ivs, a, y0 + t / 4, t, oe - t / 4, sheet, kind)
        if sheet == "facing" and fault in ("P1", "P2"):
            return orig(ivs, a, y0, t * (0.6 if fault == "P1" else 1.5), oe, sheet, kind)
        if sheet == "own" and fault in ("P4", "P5"):
            return orig(ivs, a, y0, t, oe * (0.6 if fault == "P4" else 1.5), sheet, kind)
        sub, air = orig(ivs, a, y0, t, oe, sheet, kind)
        if sheet == "own" and fault == "P3":
            sub, air = _raise_left(sub, y0 - oe, y0), _raise_left(air, y0 - oe, y0)
        return sub, air

    MH.sheet_paths = faulty
    try:
        return MH.make_mesh(smp, "thick", 0.004, DV.knots(smp), path)[1]
    finally:
        MH.sheet_paths = orig


@needs_gmsh
class PlantedFaultTest(unittest.TestCase):
    """T-B: G6 fails each of the six plants at both gaps with the stored mismatch counts;
    the true meshes pass every gate; at g 5.0 the 21 x 21 grid alone passes every plant."""

    def test_the_twelve_plants_fail_g6_and_the_true_meshes_pass(self):
        with open(os.path.join(FIXTURES, "planted.json")) as f:
            stored = {(r["g_um"], r["fault"]): r for r in json.load(f)}
        self.assertEqual(len(stored), 12)
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "m.msh")
            for g_um in (4.8, 5.0):
                smp = S.canonical(dict(RAW, facing=dict(RAW["facing"], g=g_um)))
                kn = DV.knots(smp)
                ok = GT.gates(smp, MH.make_mesh(smp, "thick", 0.004, kn, path)[1], "thick")[
                    2
                ]
                self.assertTrue(ok, g_um)
                for fault in FAULTS:
                    with self.subTest(g_um=g_um, fault=fault):
                        data = planted_mesh(smp, fault, path)
                        g6 = GT.probe_gate(smp, data, "thick")
                        self.assertFalse(g6["pass"])
                        row = stored[(g_um, fault)]
                        self.assertEqual(
                            (g6["probes"], g6["mismatch"]), (row["probes"], row["mismatch"])
                        )
                        P = GT.probes(smp, depths=False)
                        want = [GT.expected_region(smp, "thick", x, y) for x, y in P]
                        grid_ok = bool(np.all(GT.locate(data, P) == want))
                        self.assertTrue(grid_ok or g_um != 5.0)


@needs_gmsh
class MetalPieceTest(unittest.TestCase):
    def test_a_film_cut_by_the_wall_on_both_sides_is_one_piece(self):
        raw = dict(RAW, facing={"g": 4.8, "intervals": [[-9, 9, "gnd2"]]})
        smp = S.canonical(raw)
        with tempfile.TemporaryDirectory() as tmp:
            data = MH.make_mesh(
                smp, "thick", 0.004, DV.knots(smp), os.path.join(tmp, "m.msh")
            )[1]
        g = GT.gates(smp, data, "thick")[0]
        self.assertEqual((g["G5"]["pieces"], g["G5"]["intervals"]), (3, 3))


class CauseTest(unittest.TestCase):
    def test_failed_gates_are_named_gate_gn_in_order(self):
        g = {k: {"pass": True} for k in GT.GATES}
        g["G6"]["pass"] = g["G2"]["pass"] = False
        self.assertEqual(GT.causes(g), ["GATE-G2", "GATE-G6"])
        self.assertEqual(GT.causes({k: {"pass": True} for k in ("G1", "G4")}), [])


if __name__ == "__main__":
    unittest.main()
