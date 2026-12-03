# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""T-G's unit part (design note P10a+P10e 5.3, T-G; commit A6): the curved section's frame,
the box clipped at the axis, the mesh moved to the (r, z) half-plane, and its build."""

import glob
import json
import math
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
from sections2d import axisym as AX
from sections2d import build as B
from sections2d import drive as DV
from sections2d import gates2d as GT
from sections2d import mesh2d as MH
from sections2d import smp as S
from sections2d.tests.test_build import FAKE, LEVELS, fake_build
from sections2d.tests.test_mesh2d import needs_gmsh
from sections2d.tests.test_smp import of_record

R = S.R_UM
KR_HALF = 0.263158  # kappa (1/um) of kappa R = 0.5: the axis at 3.8 um, inside a = 5.7 um


def edge(kappa=0.0, facing=False, **kw):
    """The isolated own edge (own [[0, a]]), with a facing ground plane at g = 3 um."""
    raw = {"own": [[0.0, 5.7, "s"]], "own_label": "s", **kw}
    if kappa:
        raw["kappa"] = kappa
    if facing:
        raw.update(facing={"g": 3.0, "intervals": [[-5.7, 5.7, "f"]]}, ground=["f"])
    return S.canonical(of_record(raw))


def read_msh(path):
    """(nodes {tag: (x, y)}, triangles [(n0, n1, n2)], {physical line: element count})."""
    with open(path) as f:
        text = f.read()
    rows = text.split("$Nodes\n")[1].split("$EndNodes")[0].splitlines()[1:]
    X = {int(r.split()[0]): tuple(map(float, r.split()[1:3])) for r in rows}
    T, lines = [], {}
    for r in text.split("$Elements\n")[1].split("$EndElements")[0].splitlines()[1:]:
        v = list(map(int, r.split()))
        if v[1] == 2:
            T.append(tuple(v[-3:]))
        elif v[1] == 1:
            lines[v[3]] = lines.get(v[3], 0) + 1
    return X, T, lines


def signed_areas(X, T):
    return np.array(
        [
            (X[b][0] - X[a][0]) * (X[c][1] - X[a][1])
            - (X[b][1] - X[a][1]) * (X[c][0] - X[a][0])
            for a, b, c in T
        ]
    )


class FrameTest(unittest.TestCase):
    """The axis, the box's x range and the map to (r, z)."""

    def test_the_own_edge_turns_about_the_axis_at_one_over_kappa(self):
        for k, r_of_x in ((0.2, lambda x: 5.0 - x), (-0.2, lambda x: 5.0 + x)):
            smp = edge(k)
            self.assertEqual(AX.edge_radius(smp), 5.0)
            xy = np.array([[0.0, 0.0], [-5.7, 1.0], [5.7, -2.0], [1.0 / k, 0.5]])
            got = AX.place_xy(smp, xy)
            np.testing.assert_array_equal(got[:, 0], [r_of_x(x) for x in xy[:, 0]])
            np.testing.assert_array_equal(got[:, 1], xy[:, 1])  # z = y: both sheets planes
            self.assertEqual(got[3, 0], 0.0)  # the axis at r = 0 exactly
        with self.assertRaises(S.SMPError):
            AX.edge_radius(edge())

    def test_the_box_is_clipped_at_the_axis_exactly_where_the_state_says(self):
        a = 5.7
        for k, want in (
            (0.0, (-a, a)),
            (0.175438, (-a, a)),  # |kappa| a = 0.999997: the axis beyond the wall
            (0.175439, (-a, 1.0 / 0.175439)),  # 1.000002: just inside
            (KR_HALF, (-a, 1.0 / KR_HALF)),
            (-KR_HALF, (1.0 / -KR_HALF, a)),
        ):
            smp = edge(k)
            self.assertEqual(S.box_x(smp), want)
            self.assertEqual(S.CLIPPED_BOX in S.states(smp), want != (-a, a))
            if k:
                self.assertEqual(AX.clip(smp) is None, want == (-a, a))


def square(x0, x1, y0, y1, cls=("WALL", -1, 0)):
    V = [(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]
    return V, [cls] * 4, [None] * 4


class ClipLoopTest(unittest.TestCase):
    """A region loop cut to the own edge's side of the axis and closed along it."""

    def test_a_loop_is_cut_and_closed_along_the_axis(self):
        V, C, K = square(-2.0, 2.0, -1.0, 1.0)
        W, D, E = AX.clip_loop(V, C, K, 0.5, 1.0)  # keep x <= 0.5
        self.assertEqual(
            W, [(-2.0, -1.0), (0.5, -1.0), (0.5, 1.0), (-2.0, 1.0), (-2.0, -1.0)]
        )
        self.assertEqual(D, [C[0], AX.AXIS, C[0], C[0]])
        self.assertEqual(E, [None] * 4)
        W, D, _ = AX.clip_loop(V, C, K, -0.5, -1.0)  # keep x >= -0.5
        self.assertEqual(
            W, [(2.0, -1.0), (2.0, 1.0), (-0.5, 1.0), (-0.5, -1.0), (2.0, -1.0)]
        )
        self.assertEqual(D, [C[0], C[0], AX.AXIS, C[0]])

    def test_two_regions_sharing_a_segment_share_its_crossing_point(self):
        p, q = (-2.0, 0.1234567), (2.0, -0.7654321)
        self.assertEqual(AX._crossing(p, q, 0.3), AX._crossing(q, p, 0.3))
        self.assertEqual(AX._crossing(p, (0.3, 9.0), 0.3), (0.3, 9.0))  # an end on the axis

    def test_a_vertex_on_the_axis_adds_no_zero_length_line(self):
        V = [(-1.0, 0.0), (0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (-1.0, 1.0), (-1.0, 0.0)]
        W, D, _ = AX.clip_loop(V, [("SA", -1, 0)] * 5, [None] * 5, 0.0, 1.0)
        self.assertEqual(W, [(-1.0, 0.0), (0.0, 0.0), (0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0)])
        self.assertEqual(D[1], AX.AXIS)

    def test_what_the_clip_does_not_build_is_refused_by_name(self):
        V, C, K = square(1.0, 2.0, -1.0, 1.0)
        with self.assertRaisesRegex(S.SMPError, "beyond the axis"):
            AX.clip_loop(V, C, K, 0.5, 1.0)
        # a C-shaped region (open to +x) the axis x = 2 cuts into two pieces
        U = [(0, 0), (3, 0), (3, 1), (1, 1), (1, 2), (3, 2), (3, 3), (0, 3), (0, 0)]
        U = [(float(x), float(y)) for x, y in U]
        with self.assertRaisesRegex(S.SMPError, "more than once"):
            AX.clip_loop(U, [C[0]] * 8, [None] * 8, 2.0, -1.0)
        # an arc whose circle reaches the axis
        V = [(0.0, 0.0), (1.0, 1.0), (-1.0, 1.0), (0.0, 0.0)]
        with self.assertRaisesRegex(S.SMPError, "an arc"):
            AX.clip_loop(V, [C[0]] * 3, [(0.0, 1.0), None, None], 0.8, 1.0)


def mesh(smp, kind="thick", h=0.008):
    """(the mesher's record, the gates, all passed, the written mesh) of one curved leg."""
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "leg.msh")
        rec, data = AX.make_mesh(smp, kind, h, DV.knots(smp), path)
        g, _, ok = GT.gates(smp, data, kind)
        return rec, g, ok, read_msh(path)


@needs_gmsh
class CurvedMeshTest(unittest.TestCase):
    """The mesh of a curved section: the SMP's mesh cut at the axis, in the (r, z) plane."""

    def test_a_clipped_box_meshes_passes_its_gates_and_ends_at_the_axis(self):
        for k in (KR_HALF, -KR_HALF):
            for facing in (False, True):
                for kind in ("thick", "thin"):
                    with self.subTest(kappa=k, facing=facing, kind=kind):
                        smp = edge(k, facing)
                        rec, g, ok, (X, T, lines) = mesh(smp, kind)
                        self.assertTrue(ok, g)
                        self.assertGreater(g["G6"]["beyond_axis"], 0)
                        axis = rec["attributes"]["AXIS:-1:0"]
                        self.assertGreater(lines[axis], 0)
                        x = np.array([p[0] for p in X.values()])
                        self.assertEqual(x.min(), 0.0)  # r >= 0, the axis at r = 0
                        self.assertAlmostEqual(x.max(), 1.0 / abs(k) + 5.7, places=9)
                        self.assertTrue((signed_areas(X, T) > 0.0).all())

    def test_metal_and_gaps_beyond_the_axis_are_not_gated(self):
        # concave kappa R = -0.5: the axis at x = -3.8; two grounds and their gap beyond it
        own = [[-5.7, -5.2, "g"], [-4.8, -4.2, "g"], [0.0, 5.7, "s"]]
        for kind in ("thick", "thin"):
            with self.subTest(kind=kind):
                smp = edge(-KR_HALF, own=own, ground=["g"])
                _, g, ok, _ = mesh(smp, kind)
                self.assertTrue(ok, g)
                self.assertEqual((g["G5"]["pieces"], g["G5"]["intervals"]), (1, 1))
                self.assertIsNone(g["G4"]["across_narrowest"])

    def test_convex_and_concave_are_mirror_images_of_the_straight_mesh(self):
        k = 5.3e-5  # kappa R = 1.007e-4: the axis far beyond the box
        with tempfile.TemporaryDirectory() as d:
            MH.make_mesh(edge(), "thick", 0.008, DV.knots(edge()), os.path.join(d, "s.msh"))
            X0, T0, L0 = read_msh(os.path.join(d, "s.msh"))
        r_e = 1.0 / k
        for sgn in (1.0, -1.0):
            _, _, ok, (X, T, L) = mesh(edge(sgn * k), "thick")
            self.assertTrue(ok)
            self.assertEqual((sorted(X), L), (sorted(X0), L0))
            back = {n: (sgn * (r_e - p[0]), p[1]) for n, p in X.items()}
            err = max(math.dist(back[n], X0[n]) for n in X0)
            self.assertLess(err, 1e-10)
            self.assertEqual(sorted(map(sorted, T)), sorted(map(sorted, T0)))
            self.assertTrue((signed_areas(X, T) > 0.0).all())  # turned back if mirrored


def planted(smp):
    """(the record, its arrays, the legs' Palace configurations, the DataFiles' points) of a
    build on the planted Palace (fake_palace.py)."""
    palace = B.Palace("planted", (sys.executable, "-B", FAKE), None, 1, 60.0)
    with tempfile.TemporaryDirectory() as out:
        rec = B.build(smp, out, B.Recipe(levels_um=LEVELS, K=4), palace)
        arr = dict(np.load(os.path.join(out, "build.npz")))
        cfgs = []
        for p in sorted(glob.glob(os.path.join(out, "thick-*.json"))):
            with open(p) as f:
                cfgs.append(json.load(f))
        pts = [
            np.loadtxt(p, delimiter=",", skiprows=1)[:, :2]
            for p in sorted(glob.glob(os.path.join(out, "traces", "*.csv")))
        ]
    return rec, arr, cfgs, pts


@needs_gmsh
class CurvedBuildTest(unittest.TestCase):
    """A curved section built on the planted Palace: solved axisymmetric, the response of
    the whole revolution divided by 2 pi r_e, the drive basis kept in the SMP's frame."""

    def test_a_curved_build_is_solved_axisymmetric_and_stored_per_unit_length(self):
        _, straight = fake_build(edge())
        for k in (5.3e-5, -5.3e-5, KR_HALF, -KR_HALF):
            with self.subTest(kappa=k):
                rec, arr, cfgs, pts = planted(edge(k))
                self.assertEqual(rec["status"], "BUILT", rec["causes"])
                self.assertEqual(rec["states"], [S.CLIPPED_BOX] if abs(k) > 0.1 else [])
                self.assertTrue(cfgs and all(c["Model"]["Axisymmetric"] for c in cfgs))
                r_e = 1.0 / abs(k)
                x = np.concatenate([p[:, 0] for p in pts])  # the DataFiles in (r, z)
                self.assertAlmostEqual(x.min(), r_e - 5.7, delta=1e-9 * r_e)
                self.assertAlmostEqual(x.max(), r_e + 5.7, delta=1e-9 * r_e)
                np.testing.assert_array_equal(arr["xy"], straight["xy"])  # the basis
                f = 2.0 * math.pi * r_e
                for key in sorted(k_ for k_ in straight if "@" in k_):
                    np.testing.assert_allclose(arr[key] * f, straight[key], rtol=1e-12)

    def test_the_straight_build_has_no_axisymmetric_key(self):
        _, _, cfgs, _ = planted(edge())
        self.assertTrue(cfgs and not any("Axisymmetric" in c["Model"] for c in cfgs))


if __name__ == "__main__":
    unittest.main()
