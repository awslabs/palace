# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE JOIN MADE RIGHT FOR TWO GEOMETRIES (lane builders-fix, ruling BF-R1). (1) A WALL STRIP IN PIECES: a bump crossing
a box wall leaves the wall's vacuum strip in two pieces, each one simple loop: every piece is meshed; a loop inside
another is refused by name; one loop is walked as before, node for node. (2) A CAVITY MESH THAT IS NOT A MESH OF THE
CAVITY: where the first way's (Delaunay's) mesh fails the join's own checks (none made; the boundary not kept; overlapping
tetrahedra: the volume not the cavity's), the join refuses it as CavityInvalid and devcut.mesh.join decides the model's
every join by the front (P10BC-R185 (1), ONE WAY A MODEL); a first way that passes is taken as before; under the front, or
after a SIGSEGV, the same record is the fault JOIN-FAULT as ruled. Hand-made geometry only: a vacuum box of unit cells,
and a box 9 x 6 um with a 3 x 2 um bump column on its wall y = 6 (the real join and its pinned Gmsh where that is on the
path; the join's child a scripted stand-in process)."""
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
from devcut import build, join, mesh, msh2, recipe  # noqa: E402


def grid_mesh(xs, ys, zs, hole=None):
    """a vacuum grid xs x ys x zs, each cell in the six tetrahedra about its diagonal (conforming, positive); the cells
    whose centre lies in HOLE = ((x0, x1), (y0, y1)) left out (a bump column); the boundary triangles."""
    n = (len(xs), len(ys), len(zs))
    X = np.array([(x, y, z) for x in xs for y in ys for z in zs], float)
    idx = lambda i, j, k: (i * n[1] + j) * n[2] + k  # noqa: E731
    T = []
    for i, j, k in itertools.product(range(n[0] - 1), range(n[1] - 1), range(n[2] - 1)):
        cx, cy = 0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1])
        if hole and hole[0][0] < cx < hole[0][1] and hole[1][0] < cy < hole[1][1]:
            continue
        for perm in itertools.permutations(range(3)):
            p, path = [0, 0, 0], [idx(i, j, k)]
            for a in perm:
                p[a] += 1
                path.append(idx(i + p[0], j + p[1], k + p[2]))
            T.append(path)
    T = np.array(T, np.int64)
    v = np.einsum("ij,ij->i", np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]), X[T[:, 3]] - X[T[:, 0]])
    T[v < 0] = T[v < 0][:, [1, 0, 2, 3]]
    faces = Counter(tuple(sorted(t[list(f)])) for t in T for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)))
    return X, np.array([f for f, c in faces.items() if c == 1], np.int64), T


def face_counts(T):
    return Counter(Counter(tuple(sorted(t[list(f)])) for t in T
                           for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))).values())


def old_walk(E):
    """the single-loop walk the join had before (walk_loop), for the node-for-node comparison."""
    nbr = {}
    for a, b in E:
        nbr.setdefault(int(a), []).append(int(b)); nbr.setdefault(int(b), []).append(int(a))
    loop, prev = [int(E[0, 0])], None
    while True:
        nx = [v for v in nbr[loop[-1]] if v != prev]
        prev = loop[-1]
        if nx[0] == loop[0]:
            break
        loop.append(nx[0])
    return loop


def ring(ids):
    return np.array([(ids[i], ids[(i + 1) % len(ids)]) for i in range(len(ids))], np.int64)


class TestWalkLoops(unittest.TestCase):
    def test_one_loop_is_walked_as_before_node_for_node(self):
        rs = np.random.RandomState(7)
        for _ in range(20):
            ids = rs.permutation(50)[: rs.randint(3, 30)]
            E = ring(ids)[rs.permutation(len(ids))]
            f = rs.rand(len(E)) < 0.5
            E[f] = E[f][:, ::-1]   # edges in any order and either direction, as the strips' boundary edges come
            self.assertEqual(join.walk_loops(E), [old_walk(E)])

    def test_two_pieces_are_two_loops_each_walked(self):
        E = np.concatenate([ring([0, 1, 2, 3]), ring([10, 11, 12, 13, 14])])
        loops = join.walk_loops(E[np.random.RandomState(1).permutation(len(E))])
        self.assertEqual(sorted(sorted(lp) for lp in loops), [[0, 1, 2, 3], [10, 11, 12, 13, 14]])

    def test_a_node_on_three_edges_is_refused(self):
        with self.assertRaisesRegex(join.JoinError, "not one simple loop"):
            join.walk_loops(np.concatenate([ring([0, 1, 2, 3]), [[0, 2]]]))

    def test_a_loop_inside_another_is_refused_by_name_before_any_mesh(self):
        # a wall y = 0 (normal (0, -1, 0)): an outer square u in 0..4, z 0..4 and an inner one 1..2 (a hole in a piece)
        X = np.array([(x, 0.0, z) for x, z in ((0, 0), (4, 0), (4, 4), (0, 4), (1, 1), (2, 1), (2, 2), (1, 2))], float)
        E = np.concatenate([ring([0, 1, 2, 3]), ring([4, 5, 6, 7])])
        with mock.patch.object(join, "mesh_loop", side_effect=AssertionError("meshed")):
            with self.assertRaisesRegex(join.JoinError, "a loop inside another"):
                join.strip_pieces(X, E, np.array([0.0, -1.0, 0.0]), [], len(X))


ZS, BOUND = (-0.4, 1.0, 2.4, 3.8, 5.2), 1.9
HOLE = ((3.0, 6.0), (4.0, 6.0))   # the bump column on the wall y = 6: the wall's strip in two pieces, x 0..3 and 6..9
LOWER, UPPER = ((0, 3, 6, 9), (0, 2, 4, 6)), ((0, 1.5, 3, 4.5, 6, 7.5, 9), (0, 2, 4, 6))   # the upper finer in x
PSET = {"Planes": [{"Name": "L1", "SurfaceZ": 0.0, "Polygons": []}, {"Name": "L2", "SurfaceZ": 4.8, "Polygons": []}],
        "Box": {"X": [0.0, 9.0], "Y": [0.0, 6.0]}, "Bumps": [{"Footprint": [[3, 4], [6, 4], [6, 6], [3, 6]]}]}


def have_gmsh():
    try:
        import gmsh  # noqa: F401
        return True
    except ImportError:
        return False


@unittest.skipUnless(have_gmsh(), "the pinned Gmsh's Python module is not on the path (the builders' check puts it there)")
class TestStripInPieces(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp, cls.out = tempfile.TemporaryDirectory(), {}
        for s, bound in (("on", BOUND), ("off", None)):
            top = os.path.join(cls.tmp.name, s)
            os.makedirs(top)
            for name, (xs, ys) in (("L1", LOWER), ("L2", UPPER)):
                X, tri, tet = grid_mesh(xs, ys, ZS, HOLE)
                join.write_msh2(os.path.join(top, name + ".msh2"), X, tri, np.full(len(tri), 3), tet,
                                np.full(len(tet), 2), {(3, 2): "vacuum", (2, 3): "exterior_boundary"})
            rec, _ = join.join(os.path.join(top, "L1.msh2"), os.path.join(top, "L2.msh2"), PSET,
                               os.path.join(top, "thick.msh2"), wall_z_interval_max_um=bound)
            cls.out[s] = (msh2.read(os.path.join(top, "thick.msh2")), rec)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_the_join_is_conforming_and_keeps_the_volume(self):
        for s, (m, rec) in self.out.items():
            c = face_counts(m.tet)
            self.assertEqual(set(c), {1, 2}, s)
            v = np.abs(join.tet_volume(m.xyz, m.tet)).sum()
            self.assertAlmostEqual(v, (9 * 6 - 3 * 2) * 5.6, places=9, msg=s)
            self.assertEqual(c[1], len(m.tri), s)   # every one-sided face is a boundary triangle of the mesh

    def test_the_wall_strip_is_two_pieces_beside_the_bump(self):
        for s, (m, rec) in self.out.items():
            P = m.xyz[m.tri]
            wall = P[np.all(np.abs(P[:, :, 1] - 6.0) < 1e-12, axis=1)]
            cx = wall[:, :, 0].mean(1)
            self.assertFalse(((cx > 3.0) & (cx < 6.0)).any(), s)
            area = 0.5 * np.abs(np.cross(wall[:, 1] - wall[:, 0], wall[:, 2] - wall[:, 0])[:, 1]).sum()
            self.assertAlmostEqual(area, 6 * 5.6, places=9, msg=s)
            self.assertNotIn("join_method", rec, s)   # Delaunay's mesh, checked and kept


GX, GS, GT = grid_mesh((0, 1, 2, 3), (0, 1, 2, 3), (0, 1, 2, 3))   # 27 unit cells: the centre cell's tetrahedra interior
CENTRE = int(np.argmin(np.linalg.norm(GX[GT].mean(1) - 1.5, axis=1)))
NT, NC = np.arange(1, len(GX) + 1), GX.ravel()


def check(T):
    join.cavity_check(NT, NC, [(T + 1).ravel()] if len(T) else [], GX, GS, np.unique(GS), 1.0, 27.0)


class TestCavityCheck(unittest.TestCase):
    def test_a_mesh_of_the_cavity_passes(self):
        check(GT)

    def test_an_overlap_that_keeps_every_boundary_face_is_told_by_the_volume(self):
        T = np.concatenate([GT, GT[[CENTRE]]])   # a centre tetrahedron twice: its four faces in three tetrahedra
        self.assertEqual(face_counts(T)[3], 4)
        join.checked_cavity(NT, NC, [(T + 1).ravel()], GX, GS, np.unique(GS))   # the boundary alone does not tell
        with self.assertRaisesRegex(join.JoinError, r"cavity tetrahedra: .*cavity 27.1666666667 vs 27 um"):
            check(T)

    def test_a_boundary_face_held_twice_or_no_tetrahedron_is_refused(self):
        with self.assertRaisesRegex(join.JoinError, "changed the cavity's boundary"):
            check(np.concatenate([GT, GT[[0]]]))   # a corner tetrahedron twice: its boundary faces held by two
        with self.assertRaisesRegex(join.JoinError, "no tetrahedron"):
            check(GT[:0])

    def test_a_small_overlap_is_refused_by_the_one_volume_bar(self):
        # the centre tetrahedron (a, b, c, d) fanned from a node p 1e-6 of its height above the face abc, the flat one
        # (a, b, c, p) held twice: every face kept, the volume 27 + 1.67e-7 um^3 (6.2e-9 relative: above the bar, below 1e-5)
        a, b, c, d = GT[CENTRE]
        p = GX[[a, b, c]].mean(0) + 1e-6 * (GX[d] - GX[[a, b, c]].mean(0))
        q = len(GX)
        fan = np.array([[q, b, c, d], [a, q, c, d], [a, b, q, d], [a, b, c, q], [a, b, c, q]])
        T = np.concatenate([np.delete(GT, CENTRE, axis=0), fan])
        over = abs(join.tet_volume(np.vstack([GX, p]), fan[-1:])).sum() / 27.0
        self.assertTrue(join.VOLUME_REL_BAR < over < 1e-5, over)
        nt, nc = np.arange(1, q + 2), np.vstack([GX, p]).ravel()
        with self.assertRaisesRegex(join.JoinError, r"cavity tetrahedra: .*cavity 27.0000001667 vs 27 um"):
            join.cavity_check(nt, nc, [(T + 1).ravel()], GX, GS, np.unique(GS), 1.0, 27.0)


CHILD = r'''
import json, os, signal, sys
d, tag, act = sys.argv[1:4]
if act == "segv":
    open(os.path.join(d, MARK % tag), "w").close(); os.kill(os.getpid(), signal.SIGSEGV)
err = {"invalid": "CavityInvalid(\"gmsh changed the cavity's boundary (5 faces against 6; 0 new, 1 lost)\")",
       "refused": "DelaunayRefused('Could not recover boundary mesh: error 2')",
       "join": "JoinError('tetrahedra cross z_m = 1')"}.get(act)
json.dump({"ok": err is None, "error": err, "record": {"z_m": 2.4}}, open(os.path.join(d, "join-%s.json" % tag), "w"))
if err is None:
    open(os.path.join(d, "thick-%s.msh2" % tag), "w").close()
'''.replace("MARK", repr(join.CAVITY_MARK))


def run_join(acts, front=False):
    """devcut.mesh.join at the tag base, its children a stand-in doing ACTS[i] at call i: the record or FrontDecided."""
    calls, real = [], subprocess.run

    def run(args, **kw):
        calls.append(list(args))
        return real([sys.executable, "-c", CHILD, args[5], args[6], acts[len(calls) - 1]], **kw)
    with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh.subprocess, "run", side_effect=run):
        try:
            return mesh.join(d, "base", {"GMSH_LIB": "/pinned/gmsh/lib", "GMSH_LIBPATH": ""}, 1.9, front=front), calls
        except mesh.FrontDecided as e:
            return e, calls


class TestOneWayAModel(unittest.TestCase):
    def test_a_first_way_whose_cavity_mesh_is_invalid_decides_the_models_front(self):
        e, calls = run_join(["invalid"])
        self.assertIsInstance(e, mesh.FrontDecided)
        self.assertEqual((len(calls), e.decision["tag"], e.decision["first_way_rc"]), (1, "base", [0]))
        self.assertIn("changed the cavity's boundary", e.decision["first_way_invalid"])
        self.assertIn("made a cavity mesh the join's checks refuse", str(e))

    def test_two_sigsegv_decide_as_before_with_no_new_field(self):
        e, _ = run_join(["segv", "segv"])
        self.assertEqual(sorted(e.decision), ["first_way_cavity_mark", "first_way_rc", "tag"])

    def test_delaunays_refusal_of_the_boundary_recovery_decides_the_models_front(self):
        # BF-R5 (the review's MINOR-3): P10BC-R51's refusal no longer fronts that level alone
        e, calls = run_join(["refused"])
        self.assertIsInstance(e, mesh.FrontDecided)
        self.assertEqual((len(calls), e.decision["first_way_rc"], "first_way_invalid" in e.decision), (1, [0], False))
        self.assertIn("Could not recover boundary mesh", e.decision["first_way_delaunay_refusal"])
        self.assertIn("Delaunay's refusal of its boundary recovery", str(e))

    def test_under_the_front_or_after_a_sigsegv_the_same_record_is_join_fault(self):
        for acts, front in ((["invalid"], True), (["segv", "invalid"], False), (["refused"], True),
                            (["segv", "refused"], False)):
            rec, _ = run_join(acts, front)
            self.assertEqual((rec["ok"], rec["word"]), (False, "JOIN-FAULT"), acts)

    def test_another_refusal_of_the_first_way_stays_the_join_refusal(self):
        rec, _ = run_join(["join"])
        self.assertEqual((rec["ok"], rec.get("word")), (False, None))


@unittest.skipUnless(have_gmsh(), "the pinned Gmsh's Python module is not on the path (the builders' check puts it there)")
class TestFirstWayInvalid(unittest.TestCase):
    """the real join on the bump box with Gmsh's Delaunay output spoiled as the rebuild's cavities were (one tetrahedron
    twice): refused as CavityInvalid by the join itself; the front's mesh (unspoiled) is checked and kept."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        for name, (xs, ys) in (("L1", LOWER), ("L2", UPPER)):
            X, tri, tet = grid_mesh(xs, ys, ZS, HOLE)
            join.write_msh2(os.path.join(self.tmp.name, name + ".msh2"), X, tri, np.full(len(tri), 3), tet,
                            np.full(len(tet), 2), {(3, 2): "vacuum", (2, 3): "exterior_boundary"})
        real = join.mesh_cavity

        def spoiled(gmsh, X2, S, ids, algorithm, mark=None, seed=None):
            nt, nc, en = real(gmsh, X2, S, ids, algorithm, mark, seed)
            if algorithm == join.DELAUNAY:
                e = np.asarray(en[0]).reshape(-1, 4)
                en = [np.concatenate([e, e[:1]]).ravel()]
            return nt, nc, en
        self.patch = mock.patch.object(join, "mesh_cavity", side_effect=spoiled)

    def tearDown(self):
        self.tmp.cleanup()

    def joined(self, **kw):
        p = lambda n: os.path.join(self.tmp.name, n)  # noqa: E731
        with self.patch:
            return join.join(p("L1.msh2"), p("L2.msh2"), PSET, p("thick.msh2"), wall_z_interval_max_um=BOUND, **kw)

    def test_the_spoiled_first_way_is_refused_as_cavity_invalid(self):
        with self.assertRaisesRegex(join.CavityInvalid, r"cavity tetrahedra: .* vs 134.4 um"):   # the overlap's volume
            self.joined()

    def test_the_front_is_checked_and_kept(self):
        rec, _ = self.joined(front_first=True)
        m = msh2.read(os.path.join(self.tmp.name, "thick.msh2"))
        self.assertEqual((rec["join_method"], set(face_counts(m.tet))), ("front", {1, 2}))
        self.assertAlmostEqual(np.abs(join.tet_volume(m.xyz, m.tet)).sum(), (9 * 6 - 3 * 2) * 5.6, places=9)

    def test_the_seed_way_is_delaunay_at_its_seed_set_for_the_cavity_alone_and_checked_as_the_fronts_mesh(self):
        """the seed way: the cavity by Delaunay with Gmsh's RandomSeed given (the first way's own is Gmsh's default 1),
        kept with its way and seed; the spoiled Delaunay output at a seed is refused by the joined mesh's own check, never
        as CavityInvalid (a seed build takes no decision of a way)."""
        seen, real, p = [], join.mesh_cavity, lambda n: os.path.join(self.tmp.name, n)  # noqa: E731

        def spy(gmsh, X2, S, ids, algorithm, mark=None, seed=None):
            out = real(gmsh, X2, S, ids, algorithm, mark, seed)
            seen.append((algorithm, gmsh.option.getNumber("Mesh.RandomSeed")))
            return out
        for seed, want in ((None, 1.0), (2, 2.0), (3, 3.0)):
            with self.subTest(seed=seed), mock.patch.object(join, "mesh_cavity", side_effect=spy):
                rec, _ = join.join(p("L1.msh2"), p("L2.msh2"), PSET, p("thick.msh2"), wall_z_interval_max_um=BOUND, seed=seed)
                m = msh2.read(p("thick.msh2"))
                self.assertEqual((rec.get("join_method"), rec.get("join_seed"), seen[-1], set(face_counts(m.tet))),
                                 (None if seed is None else "first-seed", seed, (join.DELAUNAY, want), {1, 2}))
                self.assertAlmostEqual(np.abs(join.tet_volume(m.xyz, m.tet)).sum(), (9 * 6 - 3 * 2) * 5.6, places=9)
        with self.assertRaises(join.JoinError) as cm:
            self.joined(seed=2)
        self.assertNotIsInstance(cm.exception, join.CavityInvalid)


class TestBuildRecordOfTheModelsFront(unittest.TestCase):
    """devcut.build: a level's FrontDecided clears the window and builds the model again with every join by the front;
    decided by an invalid mesh, build.json front_decided_by carries first_way_invalid and NO joined_after_signal (no
    signal was met); decided by two SIGSEGV, as before: joined_after_signal {tag: 2}. The levels are stand-ins."""

    def build(self, decision):
        calls = []

        def level(*a, **kw):   # build.level's arguments: (w, dev, d, tag, ...)
            tag = a[3]
            calls.append(tag)
            if len(calls) == 1:
                raise decision
            j = {"ok": True, "record": {"z_m": 2.4, "join_method": "front"}, "join_way": "front"}
            return {"tag": tag, "gates": {"pass": True, "failed": []}, "join": j}
        a0 = {"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5], "gap_stations": False, "gates": {"pass": True, "failed": []},
              "join": {"ok": True, "record": {"z_m": 2.4}}}
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
                mock.patch.object(build.mesh, "Worker") as worker, mock.patch.object(build.window, "main"), \
                mock.patch.object(build.mesh, "base_and_retry", return_value={"final": "PASS", "final_tag": "base",
                                                                              "attempts": [a0]}), \
                mock.patch.object(build, "level", side_effect=level), \
                mock.patch.object(build.records, "lock_check", return_value={}):
            os.makedirs(os.path.join(d, "mesh", "w0000"))
            worker.return_value.gmsh = {}
            return build.build_model(d, 1.9, "PORT", list(recipe.PROFILE_OF_RECORD)), calls

    def test_a_mesh_decided_front_is_recorded_with_its_words_and_no_signal(self):
        rec, calls = self.build(mesh.FrontDecided("cr2", [0], [False], invalid="CavityInvalid('cavity tetrahedra')"))
        self.assertEqual((calls, rec["front_decided_by"]["first_way_invalid"]),
                         (["cr2", "cr2"], "CavityInvalid('cavity tetrahedra')"))
        self.assertNotIn("joined_after_signal", rec)

    def test_a_front_decided_by_delaunays_refusal_is_recorded_by_name_and_no_signal(self):
        words = "DelaunayRefused('Could not recover boundary mesh: error 2')"
        rec, calls = self.build(mesh.FrontDecided("cr2", [0], [False], refused=words))
        self.assertEqual((calls, rec["front_decided_by"]["first_way_delaunay_refusal"]), (["cr2", "cr2"], words))
        self.assertNotIn("joined_after_signal", rec)
        self.assertEqual(rec["joined_by_front"], ["cr2"])

    def test_a_signal_decided_front_is_recorded_as_before(self):
        rec, _ = self.build(mesh.FrontDecided("cr2", [-11, -11], [True, True]))
        self.assertEqual((rec["joined_after_signal"], "first_way_invalid" in rec["front_decided_by"]), ({"cr2": 2}, False))


class TestRecheckOfAFrontDecidedHere(unittest.TestCase):
    """devcut.records.recheck (BF-R5, the review's MINOR-4): a first way valid at the build that the recheck's join decides
    against (FrontDecided: Netgen varies run to run) is no traceback: the level's joined mesh is listed as differ, the
    words kept (front_decided), the plane meshes compared as before."""

    def test_the_joined_mesh_differs_with_its_words(self):
        import json

        class Worker:
            gmsh = {}

            def job(self, d, tag, r, timeout, gap_stations=False, **kw):
                with open(os.path.join(d, "mesh-%s.json" % tag), "w") as f:
                    json.dump({"thick": {"per_plane": True, "ok": True}}, f)
                with open(os.path.join(d, "thick-%s-plane-L1.msh2" % tag), "w") as f:
                    f.write("plane L1\n")
                return "DONE"

            def stop(self):
                pass
        words = "CavityInvalid('cavity tetrahedra: min volume 1e-07')"
        with tempfile.TemporaryDirectory() as d:
            w0 = os.path.join(d, "mesh", "w0000")
            os.makedirs(w0)
            for name, text in (("thick-base-plane-L1.msh2", "plane L1\n"), ("thick-base.msh2", "joined at the build\n")):
                with open(os.path.join(w0, name), "w") as f:
                    f.write(text)
            recorded = build.records.keep_as_sha256(w0, keep=True)   # the build's two meshes, the joined one left in place
            with open(os.path.join(d, "build.json"), "w") as f:
                json.dump({"base": {"attempts": [{"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5], "mesh_status": "DONE"}]},
                           "levels": [], "meshes": recorded}, f)
            with mock.patch.object(mesh, "Worker", return_value=Worker()), \
                    mock.patch.object(mesh, "join", side_effect=mesh.FrontDecided("base", [0], [False], invalid=words)):
                rec = build.records.recheck(d)
        self.assertEqual((rec["equal"], rec["differ"], rec["missing"], rec["byte_equal"]),
                         (["thick-base-plane-L1.msh2"], ["thick-base.msh2"], [], False))
        self.assertIn(words, rec["front_decided"]["base"])

    def test_a_seed_built_models_joins_are_made_again_at_its_seed_and_a_front_built_ones_by_the_front(self):
        import json
        for extra, want in (({}, (False, None)), ({"front_decided_by": {"tag": "base"}}, (True, None)),
                            ({"front_decided_by": {"tag": "base"}, "seed_decided_by": {"seed": 3, "crashed": []}}, (True, 3))):
            with self.subTest(extra=sorted(extra)), tempfile.TemporaryDirectory() as d:
                os.makedirs(os.path.join(d, "mesh", "w0000"))
                with open(os.path.join(d, "build.json"), "w") as f:
                    json.dump(dict({"base": {"attempts": [{"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5],
                                                          "mesh_status": "DONE"}]}, "levels": [], "meshes": {}}, **extra), f)
                w = mock.Mock(gmsh={})
                w.job.side_effect = lambda d_, tag, *a, **kw: (open(os.path.join(d_, "mesh-%s.json" % tag), "w").write(
                    json.dumps({"thick": {"per_plane": True, "ok": True}})), "DONE")[1]
                with mock.patch.object(mesh, "Worker", return_value=w), mock.patch.object(mesh, "join") as j:
                    build.records.recheck(d)
                self.assertEqual((j.call_args.kwargs["front"], j.call_args.kwargs["seed"]), want)
