# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE CLOSED CONDUCTOR SHELL OF THE MATERIAL GATE G6 (ruling P10BC-R22; P10b-3 FIX-NOTE s.12a): the cut's components
(closed, one conductor, inside the widest region) and the gate's decision on the FINAL box, on block meshes of cubes
cut in six tetrahedra; the component form against the ruled flood (a reference copy below) on random shells; and G6
itself at every probe offset with analytic stand-ins for the point locators."""
import itertools
import json
import os
import sys
import unittest
from collections import deque
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import gates, localdev, shells  # noqa: E402


def grid(n):
    idx = lambda i, j, k: (i * (n + 1) + j) * (n + 1) + k  # noqa: E731
    X = np.array([(i, j, k) for i in range(n + 1) for j in range(n + 1) for k in range(n + 1)], float)
    T = []
    for i, j, k in itertools.product(range(n), repeat=3):
        for perm in itertools.permutations(range(3)):
            p, path = [i, j, k], [idx(i, j, k)]
            for a in perm:
                p[a] += 1
                path.append(idx(*p))
            T.append(path)
    return X, np.array(T, np.int64)


def block_faces(X, T, lo, hi, skip=lambda c: False):
    """the tetrahedron faces on the surface of the block [lo, hi] (3-vectors or scalars); SKIP(centroid) drops some."""
    lo, hi = np.broadcast_to(np.asarray(lo, float), 3), np.broadcast_to(np.asarray(hi, float), 3)
    P = X[T[:, shells.FACES]]  # (n, 4, 3 vertices, 3)
    out = set()
    for a in range(3):
        b = [c for c in range(3) if c != a]
        inb = np.all((P[..., b] >= lo[b] - 1e-9) & (P[..., b] <= hi[b] + 1e-9), axis=(2, 3))
        for v in (lo[a], hi[a]):
            on = np.all(np.abs(P[..., a] - v) < 1e-9, axis=2) & inb
            for e, f in zip(*np.nonzero(on)):
                if not skip(P[e, f].mean(0)):
                    out.add(tuple(sorted(T[e, shells.FACES[f]].tolist())))
    return np.array(sorted(out), np.int64).reshape(-1, 3)


def ruled_flood(X, T, face_tets, pec, start, lo, hi):
    """THE RULED FLOOD (P10BC-R22 in the words of the lane's patch): from element START across faces with no PEC
    triangle; exempt iff it stays inside [lo, hi] (every vertex of every element), meets no face without a neighbour
    (PEC faces apart), and its PEC faces are one connected set. Returns (exempt, the elements it visited)."""
    seen, q, closing = {start}, deque([start]), set()
    while q:
        i = q.popleft()
        if not np.all((X[T[i]] >= lo - 1e-9) & (X[T[i]] <= hi + 1e-9)):
            return False, seen
        for f in shells.FACES:
            key = tuple(sorted(T[i][f].tolist()))
            if key in pec:
                closing.add(key)
                continue
            nb = [j for j in face_tets[key] if j != i]
            if not nb:
                return False, seen
            for j in nb:
                if j not in seen:
                    seen.add(j)
                    q.append(j)
    return bool(closing) and shells.one_connected(closing), seen


def device(X, T, metal, bump=None):
    """a device in localdev.Device's form: tetrahedra (X, T), PEC metal and bump triangles."""
    bump = np.zeros((0, 3), np.int64) if bump is None else bump
    z = lambda n: np.zeros(n, np.int64)  # noqa: E731
    return localdev.Device({"X": X, "tet": T, "tett": z(len(T)) + 2, "metal_tri": metal, "metal_attr": z(len(metal)),
                            "metal_comp": z(len(metal)), "bump_tri": bump, "bump_attr": z(len(bump)),
                            "ports_tri": np.zeros((0, 3), np.int64), "ports_attr": z(0)})


def product(X, T, metal, box, z, widest=None, bump=None):
    """the cut's file (closed_shells about the origin, frame I, device.npz = every element) and the gate's mask."""
    lo, hi = widest if widest is not None else shells.search_region((-50.0, -50.0, 50.0, 50.0), (-50.0, 50.0))
    sh = shells.closed_shells(device(X, T, metal, bump), np.zeros(2), np.eye(2), 1e3, lo, hi)
    if sh is None:
        return None, np.zeros(len(T), bool)
    return sh, shells.exempt(sh, np.arange(len(T)), box, z)[0]


def on(mask):
    """the elements of a mask (short lists: a failing comparison prints a short difference)."""
    return np.flatnonzero(mask).tolist()


def inside(X, T, lo, hi):
    C = X[T].mean(1)
    return np.all((C > lo) & (C < hi), axis=1)


class TestShells(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.X, cls.T = grid(8)

    def run_(self, metal, box, z, **kw):
        return product(self.X, self.T, metal, box, z, **kw)

    def test_a_closed_shell_is_exempt_and_nothing_else(self):
        sh, ex = self.run_(block_faces(self.X, self.T, 2, 5), (2.0, 2.0, 5.0, 5.0), (2.0, 5.0))
        self.assertEqual(on(ex), on(inside(self.X, self.T, 2, 5)))
        self.assertEqual((ex.sum(), sh["elements"].tolist(), sh["kinds"].tolist()), (27 * 6, [27 * 6], [1]))

    def test_an_open_cup_a_gap_and_open_space_write_no_file(self):
        cup = block_faces(self.X, self.T, 2, 5, skip=lambda c: abs(c[2] - 5.0) < 1e-9)
        gap = block_faces(self.X, self.T, 2, 5, skip=lambda c: 3.0 < c[2] < 4.0 and min(abs(c[0] - 2), abs(c[0] - 5)) < 1e-9)
        for pec in (cup, gap, np.zeros((0, 3), np.int64)):
            self.assertIsNone(self.run_(pec, (2.0, 2.0, 5.0, 5.0), (2.0, 5.0))[0])

    def test_a_space_closed_by_two_conductors_is_not_exempt(self):
        pec = np.vstack([block_faces(self.X, self.T, 1, 7), block_faces(self.X, self.T, 3, 5)])
        sh, ex = self.run_(pec, (1.0, 1.0, 7.0, 7.0), (1.0, 7.0))
        self.assertEqual(on(ex), on(inside(self.X, self.T, 3, 5)))  # the inner body's own inside only

    def test_faces_meeting_at_a_vertex_only_are_two_conductors(self):  # P10BC-R118: the one rule (shared edges)
        self.assertTrue(shells.one_connected([(0, 1, 2), (1, 2, 3)]))
        self.assertFalse(shells.one_connected([(0, 1, 2), (2, 3, 4)]))
        self.assertFalse(shells.one_connected([(0, 1, 2), (1, 2, 3), (3, 4, 5), (4, 5, 6)]))

    def test_bump_faces_close_a_shell(self):
        sh, ex = self.run_(np.zeros((0, 3), np.int64), (2.0, 2.0, 5.0, 5.0), (2.0, 5.0),
                           bump=block_faces(self.X, self.T, 2, 5))
        self.assertEqual((int(ex.sum()), sh["kinds"].tolist()), (27 * 6, [2]))

    def test_the_final_box_decides_a_shell_across_its_wall(self):
        pec = block_faces(self.X, self.T, 2, 6)  # the box ends at 4: the shell (to 6) crosses its wall
        sh, ex = self.run_(pec, (0.0, 0.0, 4.0, 4.0), (0.0, 4.0))  # H = 2: the region reaches 6
        self.assertEqual(on(ex), on(inside(self.X, self.T, 2, 6)))
        sh, ex = self.run_(pec, (0.0, 0.0, 3.0, 3.0), (0.0, 3.0))  # H = 1.5: 4.5 < 6, inside the widest region
        self.assertEqual((len(sh["tet"]), int(ex.sum())), (64 * 6, 0))

    def test_a_final_region_beyond_the_widest_is_a_fault_of_the_builder(self):
        widest = shells.search_region((0.0, 0.0, 4.0, 4.0), (0.0, 4.0))
        self.run_(block_faces(self.X, self.T, 2, 5), (0.0, 0.0, 4.0, 4.0), (0.0, 4.0), widest=widest)
        with self.assertRaises(shells.ShellsError):
            self.run_(block_faces(self.X, self.T, 2, 5), (0.0, 0.0, 4.5, 4.0), (0.0, 4.0), widest=widest)

    def test_the_component_form_is_the_ruled_flood(self):  # random shells, holes and final boxes; every element
        rng, face_tets, n_exempt = np.random.default_rng(20261202), {}, 0
        for i, t in enumerate(self.T):
            for f in shells.FACES:
                face_tets.setdefault(tuple(sorted(t[f].tolist())), []).append(i)
        for trial in range(24):
            blocks = []
            for _ in range(int(rng.integers(1, 4))):
                a = rng.integers(0, 6, 3)
                blocks.append(block_faces(self.X, self.T, a, np.minimum(a + rng.integers(1, 4, 3), 8)))
            pec = np.unique(np.vstack(blocks), axis=0)
            if rng.random() < 0.5:  # a hole in one face
                pec = np.delete(pec, int(rng.integers(len(pec))), axis=0)
            c, w = rng.uniform(0, 5, 3), rng.uniform(1, 4, 3)
            box, z = (c[0], c[1], c[0] + w[0], c[1] + w[1]), (c[2], c[2] + w[2])
            lo, hi = shells.search_region(box, z)
            P, ref, memo = {tuple(p.tolist()) for p in pec}, np.zeros(len(self.T), bool), {}
            for s in range(len(self.T)):
                if s not in memo:
                    v, seen = ruled_flood(self.X, self.T, face_tets, P, s, lo, hi)
                    memo.update({j: v for j in seen})
                ref[s] = memo[s]
            ex = self.run_(pec, box, z)[1]
            self.assertEqual(on(ex), on(ref), trial)
            n_exempt += int(ex.any())
        self.assertGreaterEqual(n_exempt, 4)  # the draw holds exempt shells, not only refusals


def in_shell(p):
    return bool(np.all(np.abs(np.asarray(p, float)) < 1.5))  # a closed bump shell about the plane L1 (z = 0)


class DevWorld:
    """the device's locator stand-in on the near elements (0 substrate below z = 0, 1 vacuum, 2 the shell's vacuum)."""

    def __init__(self, m):
        self.tag = np.asarray(m.tett)

    def find(self, pts):
        return np.array([2 if in_shell(p) else (0 if p[2] < 0 else 1) for p in pts])


class ModelWorld:
    """a model's stand-in: INNER in the shell (-1: no element, the conductor's solid), else the device (thick: the trench)."""

    def __init__(self, inner=-1, trench=True):
        self.tag, self.inner, self.zs = np.array([1, 2]), inner, -gates.OE if trench else 0.0

    def find(self, pts):
        return np.array([self.inner if in_shell(p) else (0 if p[2] < self.zs else 1) for p in pts])


class Dev(dict):
    pass


def g6(sh, inner=-1, bumps=None):
    """G6 of a model against a device whose shell element is device.npz's element 3 (element 0 is not near the box);
    BUMPS: the polygon set's bumps (BF-R4 (2))."""
    dev = Dev(spec_json=json.dumps({"substrate": [1]}), X=np.zeros((4, 3)), tet=np.zeros((4, 4), int),
              tett=np.array([2, 1, 2, 2]))
    dev.vmin, dev.vmax, dev.shells = np.array([[90.0] * 3] + [[-9.0] * 3] * 3), np.array([[99.0] * 3] + [[9.0] * 3] * 3), sh
    pset = {"Planes": [{"Name": "L1", "Facing": "up", "SurfaceZ": 0.0, "Polygons": []}], **({"Bumps": bumps} if bumps else {})}
    facts = {"box": [-5.0, -5.0, 5.0, 5.0], "z": [-3.0, 3.0]}
    with mock.patch.object(gates, "Locator", DevWorld):
        return gates.probes(None, facts, pset, dev, None, None, {"thick": ModelWorld(inner), "thin": ModelWorld(inner, False)})


SHELL = {"tet": np.array([3]), "comp": np.array([0]), "lo": np.full((1, 3), -1.5), "hi": np.full((1, 3), 1.5),
         "region_lo": np.full(3, -50.0), "region_hi": np.full(3, 50.0)}
N_IN = 9 * sum(abs(o) < 1.5 for o in (-2.0, -0.5, -0.025, 0.05, 0.5, 2.0) + gates.PROFILE_PROBES)  # 3 x 3 points a depth


class TestG6Shell(unittest.TestCase):
    def test_every_probe_in_the_shell_is_exempt_and_none_without_the_file(self):
        r = g6(SHELL)
        self.assertEqual((r["pass"], r["mismatch"], r["shell_exempt"]["probes"]), (True, {"thin": 0, "thick": 0}, N_IN))
        r = g6(None)
        self.assertEqual((r["pass"], r["mismatch"], "shell_exempt" in r), (False, {"thin": N_IN, "thick": N_IN}, False))

    def test_a_wrong_material_in_the_shell_still_fails(self):
        r = g6(SHELL, inner=0)  # substrate where the device has vacuum in the shell
        self.assertEqual((r["pass"], r["mismatch"]), (False, {"thin": N_IN, "thick": N_IN}))

    def test_the_final_box_decides_at_the_gate(self):
        sh = dict(SHELL, lo=np.full((1, 3), -12.0))  # the shell reaches beyond the final region (-10 .. 10)
        r = g6(sh)
        self.assertEqual((r["mismatch"], "shell_exempt" in r), ({"thin": N_IN, "thick": N_IN}, False))  # no key: unused


if __name__ == "__main__":
    unittest.main()
