# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE JOIN'S WALL STRIPS UNDER THE WALL BOUND (rulings P10BC-R92, R93): with the bound on, each cavity wall strip's
polyline on z_m carries the z_m nodes of ONE side (the one with more there; a tie: the lower), whose half is kept, the
other half re-triangulated between its row and the polyline, so no wall edge of the joined mesh is longer along z than
the larger of the two intervals meeting at z_m (no edge joins the two sides' near-coincident columns); the join stays conforming (the strip's edges with the kept
plane meshes are theirs node for node); with the bound off the strip is re-triangulated as before. A synthetic two-plane
pair: a vacuum box 9 x 6 um, z levels 1.4 um apart about z_m = 2.4 (each within a 1.9-um bound, the cavity 2.8 um tall),
the walls' x nodes 0 / 4.5 / 9 below and 0 / 3 / 6 / 9 above (the upper finer), y nodes 0 / 3 / 6 below and 0 / 2 / 6
above (equal counts: the lower). The real join and
its pinned Gmsh (on the interpreter's path, as the builders' check gives it)."""
import itertools
import os
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import join, mesh, msh2  # noqa: E402

ZS, ZM, BOUND = (-0.4, 1.0, 2.4, 3.8, 5.2), 2.4, 1.9
XS_LOWER, XS_UPPER, YS_LOWER, YS_UPPER = (0.0, 4.5, 9.0), (0.0, 3.0, 6.0, 9.0), (0.0, 3.0, 6.0), (0.0, 2.0, 6.0)
NAMES = {(3, 2): "vacuum", (2, 3): "exterior_boundary"}
PSET = {"Planes": [{"Name": "L1", "SurfaceZ": 0.0, "Polygons": []}, {"Name": "L2", "SurfaceZ": 4.8, "Polygons": []}],
        "Box": {"X": [0.0, 9.0], "Y": [0.0, 6.0]}}


def box_mesh(xs, ys, zs):
    """a vacuum box on the grid xs x ys x zs: each cell in the six tetrahedra about its diagonal (conforming); the
    boundary triangles (the faces of one tetrahedron only)."""
    n = (len(xs), len(ys), len(zs))
    X = np.array([(x, y, z) for x in xs for y in ys for z in zs])
    idx = lambda i, j, k: (i * n[1] + j) * n[2] + k  # noqa: E731
    T = []
    for i, j, k in itertools.product(range(n[0] - 1), range(n[1] - 1), range(n[2] - 1)):
        for perm in itertools.permutations(range(3)):
            p, path = [0, 0, 0], [idx(i, j, k)]
            for a in perm:
                p[a] += 1
                path.append(idx(i + p[0], j + p[1], k + p[2]))
            T.append(path)
    T = np.array(T, np.int64)
    v = np.einsum("ij,ij->i", np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]), X[T[:, 3]] - X[T[:, 0]])
    T[v < 0] = T[v < 0][:, [1, 0, 2, 3]]   # every tetrahedron positive, as the mesher writes them
    faces = Counter(tuple(sorted(t[list(f)])) for t in T for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)))
    return X, np.array([f for f, c in faces.items() if c == 1], np.int64), T


def joined(top, bound):
    """the pair written as the two plane meshes and joined (bound in um or None) -> (the joined mesh, the record)."""
    for name, xs, ys in (("L1", XS_LOWER, YS_LOWER), ("L2", XS_UPPER, YS_UPPER)):
        X, tri, tet = box_mesh(xs, ys, ZS)
        join.write_msh2(os.path.join(top, name + ".msh2"), X, tri, np.full(len(tri), 3), tet, np.full(len(tet), 2),
                        NAMES)
    out = os.path.join(top, "thick.msh2")
    rec, _ = join.join(*(os.path.join(top, n + ".msh2") for n in ("L1", "L2")), PSET, out,
                       wall_z_interval_max_um=bound)
    return msh2.read(out), rec


def walls(m):
    """the joined mesh's box wall triangles (all their nodes on one box face) as node coordinates."""
    P = m.xyz[m.tri]
    on = np.zeros(len(P), bool)
    for ax, v in ((0, 0.0), (0, 9.0), (1, 0.0), (1, 6.0)):
        on |= np.all(np.abs(P[:, :, ax] - v) < 1e-12, axis=1)
    return P[on]


def z_extent(P):
    return P[:, :, 2].max(axis=1) - P[:, :, 2].min(axis=1)


def have_gmsh():
    try:
        import gmsh  # noqa: F401
        return True
    except ImportError:
        return False


@unittest.skipUnless(have_gmsh(), "the pinned Gmsh's Python module is not on the path (the builders' check puts it there)")
class TestJoinWall(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        for s, bound in (("on", BOUND), ("off", None)):
            os.makedirs(os.path.join(cls.tmp.name, s))
            setattr(cls, s, joined(os.path.join(cls.tmp.name, s), bound))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_every_wall_edge_within_the_bound(self):
        m, rec = self.on
        self.assertLessEqual(z_extent(walls(m)).max(), 1.4 + 1e-12)   # the larger interval at z_m: below the bound
        self.assertAlmostEqual(rec["strip_longest_z_um"], 1.4, places=12)
        self.assertEqual(rec["wall_z_interval_max_um"], BOUND)

    def test_off_keeps_the_old_strip(self):   # the case is the one that failed: the old strip spans the cavity's 2.8 um
        m, rec = self.off
        self.assertAlmostEqual(z_extent(walls(m)).max(), 2.8, places=12)
        self.assertNotIn("wall_z_interval_max_um", rec)
        self.assertNotIn("strip_longest_z_um", rec)

    def test_one_side_on_z_m(self):
        m, rec = self.on
        P = walls(m).reshape(-1, 3)
        at = lambda ax, v, z, other: sorted({round(float(p[other]), 12) for p in P  # noqa: E731
                                             if abs(p[ax] - v) < 1e-12 and abs(p[2] - z) < 1e-12})
        for y in (0.0, 6.0):   # the upper finer (4 against 3): its nodes on z_m, the lower's 4.5 absent
            self.assertEqual(at(1, y, ZM, 0), list(XS_UPPER))
        for x in (0.0, 9.0):   # equal counts (3 and 3): the lower's, the upper's 2.0 absent
            self.assertEqual(at(0, x, ZM, 1), list(YS_LOWER))
        self.assertEqual(rec["strip_sides"], {"box-0": "lower", "box-1": "lower", "box-2": "upper", "box-3": "upper"})
        for z, xs, ys in ((1.0, XS_LOWER, YS_LOWER), (3.8, XS_UPPER, YS_UPPER)):   # the rows: the plane meshes' own
            self.assertEqual(at(1, 0.0, z, 0), list(xs))
            self.assertEqual(at(0, 0.0, z, 1), list(ys))

    def test_conforming(self):
        for m, _ in (self.on, self.off):
            F = Counter(tuple(sorted(t[list(f)])) for t in m.tet for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)))
            self.assertLessEqual(max(F.values()), 2)
            self.assertEqual({f for f, c in F.items() if c == 1}, {tuple(sorted(t)) for t in m.tri})
            self.assertEqual(len(m.tri), len({tuple(sorted(t)) for t in m.tri}))
    def test_the_strips_face_out_of_the_domain(self):   # as strip() orients them (the drive set reads the walls)
        for m, _ in (self.on, self.off):
            P = walls(m)
            P = P[np.any(np.abs(P[:, :, 2] - ZM) < 1e-12, axis=1)]   # the strips: the wall triangles touching z_m
            n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
            c = P.mean(axis=1)
            self.assertGreater(len(P), 0)
            self.assertTrue((np.einsum("ij,ij->i", n[:, :2], c[:, :2] - (4.5, 3.0)) > 0).all())


class TestJoinArgument(unittest.TestCase):
    def test_the_bound_reaches_the_join_process(self):
        seen = []

        def run(args, cwd=None, **kw):
            seen.append(args[7:])
            return subprocess.CompletedProcess(args, 1, "", "a stand-in")
        with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh.subprocess, "run", side_effect=run):
            for bound in (None, 1.9):
                self.assertFalse(mesh.join(d, "base", {"GMSH_LIBPATH": "", "GMSH_LIB": ""}, bound)["ok"])
        self.assertEqual(seen, [[], ["1.9"]])


if __name__ == "__main__":
    unittest.main()
