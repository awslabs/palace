# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE JOIN'S FRONT (ruling P10BC-R51 as BF-R5 rules it; P10b-3 FIX-NOTE s.14): the cavity by Gmsh's Delaunay; where
Delaunay refuses its boundary recovery, join.DelaunayRefused (the model's every join by the front: devcut.mesh.join's
FrontDecided; test_join_pieces); any other error is the JOIN error; the cavity's boundary checked whatever the method;
the build record and a build set's count. Gmsh is a
stand-in that meshes a unit cube's cavity (12 boundary triangles) in six tetrahedra, or refuses as told."""
import itertools
import os
import sys
import tempfile
import unittest
from collections import Counter
from unittest import mock

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, join, recipe  # noqa: E402

X = np.array(list(itertools.product((0.0, 1.0), repeat=3)))  # vertex 4 a + 2 b + c at (a, b, c)


def cube():
    """the unit cube's six tetrahedra about its diagonal 0 - 7, and its 12 boundary triangles (sorted triples)."""
    T = []
    for perm in itertools.permutations(range(3)):
        p, path = [0, 0, 0], [0]
        for a in perm:
            p[a] += 1
            path.append(4 * p[0] + 2 * p[1] + p[2])
        T.append(path)
    faces = Counter(tuple(sorted(t[k] for k in f)) for t in T for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)))
    return np.array(T, np.int64), np.array(sorted(f for f, n in faces.items() if n == 1), np.int64)


T, S = cube()
REFUSAL = "Could not recover boundary mesh: error 2"


class Gmsh:
    """the Gmsh calls of join.mesh_cavity; generate(3) refuses under the algorithms in REFUSE with MESSAGE; as the pinned
    Gmsh does, a session in which generate(3) refused returns no 3D element until finalize() and initialize()."""

    def __init__(self, refuse=(), message=REFUSAL, tets=T):
        self.algos, self.inits, self.spoiled, g = [], 0, False, self
        mesh = mock.Mock()
        mesh.generate.side_effect = lambda dim: g.generate()
        mesh.getNodes.return_value = (np.arange(1, 9), X.ravel(), None)
        mesh.getElements.side_effect = lambda dim, tag: (([], [], []) if g.spoiled else
                                                         ([4], [np.arange(len(tets))], [(tets + 1).ravel()]))
        self.model = mock.Mock(mesh=mesh)
        self.option = mock.Mock()
        self.option.setNumber.side_effect = lambda k, v: g.algos.append(v) if k == "Mesh.Algorithm3D" else None
        self.refuse, self.message = refuse, message

    def initialize(self):
        self.inits, self.spoiled = self.inits + 1, False

    def finalize(self):
        pass

    def generate(self):
        if self.algos[-1] in self.refuse:
            self.spoiled = True
            raise Exception(self.message)


def cavity(refuse=(), message=REFUSAL):
    g, rec = Gmsh(refuse, message), {}
    nt, nc, en = join.cavity_by_rule(g, X, S, np.unique(S), rec)
    return g, rec, join.checked_cavity(nt, nc, en, X, S, np.unique(S))


class TestFront(unittest.TestCase):
    def test_delaunay_alone_where_it_meshes(self):
        g, rec, (X3, CT) = cavity()
        self.assertEqual((g.algos, g.inits, rec, len(CT)), ([join.DELAUNAY], 0, {}, 6))

    def test_delaunays_refusal_of_its_boundary_recovery_is_delaunay_refused(self):
        # BF-R5 (the review of package 1, MINOR-3): no front in that level: the model's front decides (devcut.mesh.join)
        g, rec = Gmsh(refuse=(join.DELAUNAY,)), {}
        with self.assertRaisesRegex(join.DelaunayRefused, REFUSAL):
            join.cavity_by_rule(g, X, S, np.unique(S), rec)
        self.assertEqual((g.algos, g.inits, rec), ([join.DELAUNAY], 0, {}))

    def test_another_error_is_the_join_error(self):
        g = Gmsh((1,), "Out of memory")
        with self.assertRaises(Exception) as e:
            join.cavity_by_rule(g, X, S, np.unique(S), {})
        self.assertEqual((g.algos, isinstance(e.exception, join.DelaunayRefused)), ([1], False))

    def test_the_boundary_is_checked_whatever_the_method(self):
        g, rec = Gmsh(), {}
        nt, nc, en = join.cavity_by_rule(g, X, S, np.unique(S), rec)
        with self.assertRaises(join.JoinError):  # a tetrahedron missing: the boundary is not the one handed in
            join.checked_cavity(nt, nc, [en[0][:-4]], X, S, np.unique(S))
        with self.assertRaises(join.JoinError):  # a boundary node moved
            join.checked_cavity(nt, nc + np.r_[1e-9, np.zeros(23)], en, X, S, np.unique(S))
        with self.assertRaises(join.JoinError):  # no tetrahedron at all
            join.checked_cavity(nt, nc, [], X, S, np.unique(S))


class TestSecondWayCavity(unittest.TestCase):
    def test_the_second_way_meshes_by_the_front_from_the_start_never_by_delaunay(self):
        """P10BC-R181: front_first (the token devcut.join.FRONT_FLAG): the front once, in the session as it is; a refusal
        of the front propagates (the join's error, read by devcut.mesh.join as JOIN-FAULT after a SIGSEGV)."""
        g, rec = Gmsh(refuse=(join.DELAUNAY,)), {}
        nt, nc, en = join.cavity_by_rule(g, X, S, np.unique(S), rec, front_first=True)
        self.assertEqual((g.algos, g.inits, rec, len(join.checked_cavity(nt, nc, en, X, S, np.unique(S))[1])),
                         ([join.FRONT], 0, {"join_method": "front"}, 6))
        with self.assertRaises(Exception):
            join.cavity_by_rule(Gmsh(refuse=(join.FRONT,)), X, S, np.unique(S), {}, front_first=True)


class TestCavityMark(unittest.TestCase):
    def test_the_mark_exists_only_while_the_cavitys_volume_mesh_is_generated(self):
        """P10BC-R185 (2): join.mesh_cavity writes the cavity mark just before generate(3) and removes it right after, also
        when generate(3) raises (Delaunay's refusal: one generation, the mark in it, none after)."""
        for refuse, front_first in (((), False), ((join.DELAUNAY,), False), ((), True)):
            with self.subTest(refuse=refuse, front_first=front_first), tempfile.TemporaryDirectory() as d:
                mark, seen, g = os.path.join(d, join.CAVITY_MARK % "base"), [], Gmsh(refuse)
                real = g.generate
                g.generate = lambda: seen.append(os.path.exists(mark)) or real()
                try:
                    join.cavity_by_rule(g, X, S, np.unique(S), {}, front_first, mark)
                except join.DelaunayRefused:
                    self.assertEqual(refuse, (join.DELAUNAY,))
                self.assertEqual((seen, os.listdir(d)), ([True], []))


class TestRecord(unittest.TestCase):
    def level(self, method, first_way_rc=None):
        def level(w, dev, d, tag, numbers, from_tag, R, gap_stations=False, vertex_zones=False, capped_cell_width=False):
            j = {"ok": True, "record": dict({"z_m": 2.4}, **({"join_method": method} if method else {}))}
            if first_way_rc is not None:   # P10BC-R181: devcut.mesh.join's stamp
                j.update(join_way="front-after-signal" if first_way_rc == [-11, -11] else "first", first_way_rc=first_way_rc)
            return {"tag": tag, "gates": {"pass": True, "failed": []}, "join": j}
        a0 = {"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5], "gap_stations": False, "gates": {"pass": True, "failed": []}}
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
                mock.patch.object(build.mesh, "Worker") as worker, mock.patch.object(build.window, "main"), \
                mock.patch.object(build.mesh, "base_and_retry", return_value={"final": "PASS", "final_tag": "base",
                                                                              "attempts": [a0]}), \
                mock.patch.object(build, "level", side_effect=level), \
                mock.patch.object(build.records, "lock_check", return_value={}):
            worker.return_value.gmsh = {}
            return build.build_model(d, 1.9, "PORT", list(recipe.PROFILE_OF_RECORD))

    def test_the_build_record_names_the_front_and_a_set_counts_it(self):
        front, plain = self.level("front"), self.level(None)
        self.assertEqual((front["joined_by_front"], "joined_by_front" in plain), (["cr2"], False))
        self.assertEqual(build.front_join_count([front, plain, {"joined_by_front": []}]), 1)

    def test_the_build_record_names_the_levels_joined_after_a_signal(self):
        """P10BC-R181: build.json joined_after_signal {tag: 1 | 2} (kept in the entry's build record); the second way's
        level also in joined_by_front (its join_method is the front); a first way that never died: neither key."""
        second, once, plain = self.level("front", [-11, -11]), self.level(None, [-11, 0]), self.level(None, [0])
        self.assertEqual((second["joined_by_front"], second["joined_after_signal"]), (["cr2"], {"cr2": 2}))
        self.assertEqual(("joined_by_front" in once, once["joined_after_signal"]), (False, {"cr2": 1}))
        self.assertEqual(("joined_by_front" in plain, "joined_after_signal" in plain), (False, False))


if __name__ == "__main__":
    unittest.main()
