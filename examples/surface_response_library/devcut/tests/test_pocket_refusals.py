# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""D1 (BF-R19 (3)): B6's pocket refusals by name (window.pocket_refusals, pocket_down): POCKET-DEPTHS (two pocket depths in
one box: B6 models every piece at the deepest), POCKET-FILLED (a material neither substrate nor vacuum at a plane's
slice), POCKET-DOWN (a pocket in the die above a down-facing plane: B6 reads none). Hand-made devices: a structured grid
of hexahedra, each split into the six Kuhn tetrahedra (a conforming mesh), tagged by the centroid; no chip data."""
import itertools
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
from shapely.geometry import Polygon, box

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, cut, gates, localdev, recipe, window  # noqa: E402
from devcut.tests import synth  # noqa: E402

SUB, VAC, FILL = 1, 2, 3
SPEC = dict(vacuum=[VAC], substrate=[SUB])
B = box(0.5, 0.5, 4.5, 2.5)
XS, YS = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 2.0, 3.0]


def grid(zs, tag, side=0.0):
    """the grid XS x YS x ZS, the line x = 3 moved to 3 + SIDE (z - 5) above z = 5 (a sloped die side); TAG(centroid)."""
    P = np.array([(x, y, z) for x in XS for y in YS for z in zs])
    P[:, 0] = np.where((P[:, 0] == 3.0) & (P[:, 2] >= 5.0), 3.0 + side * (P[:, 2] - 5.0), P[:, 0])
    n, T = (len(YS), len(zs)), []
    for i, j, k in itertools.product(range(len(XS) - 1), range(len(YS) - 1), range(len(zs) - 1)):
        c = [((i + a) * n[0] + j + b) * n[1] + k + d for a, b, d in itertools.product((0, 1), repeat=3)]
        for perm in itertools.permutations(range(3)):
            v, path = [0, 0, 0], [0]
            for ax in perm:
                v[ax] = 1
                path.append(4 * v[0] + 2 * v[1] + v[2])
            T.append([c[q] for q in path])
    T = np.array(T)
    return dict(tet=T, tett=np.array([tag(*P[t].mean(0)) for t in T])), P


def two_pockets(d1, d2, fill1=False):
    """the up-facing plane z = 0 over the substrate; pockets [1, 2] x [1, 2] (D1 deep) and [3, 4] x [1, 2] (D2)."""
    def tag(x, y, z):
        if z > 0.0:
            return VAC
        for x0, d in ((1.0, d1), (3.0, d2)):
            if d and x0 < x < x0 + 1.0 and 1.0 < y < 2.0 and z > -d:
                return FILL if fill1 and x0 == 1.0 else VAC
        return SUB
    return grid([-30.0, -25.0, -20.0, 0.0, 5.0], tag)


UP = [dict(facing="up", z=0.0)]


def refusals(dev, X, planes, box_=B):
    """window.main's two calls on its final box: the pure reading, then the refusals (BF-R24 (1))."""
    return window.pocket_refusals(dev, X, box_, planes, SPEC, window.pockets(dev, X, box_, planes, SPEC))


def tilted(s, x1):
    """the reviewer's case (review 3, r3_partF_cases.py): ONE pocket [xw(z), 4] x [1, 2] of 20 um whose wall x = 2.5 - s z
    tilts inward, the box's wall at x1 (a strip of x1 - 2.5 um of it in the box)."""
    xw = lambda z: 2.5 - s * min(z, 0.0)  # noqa: E731
    tag = lambda x, y, z: VAC if z > 0 or (1 < y < 2 and -20 < z < 0 and xw(z) < x < 4) else SUB  # noqa: E731
    xs, ys, zs = [0, 1, 2, 2.5, 4, 5], [0, 1, 2, 3], [-30, -25, -20, -10, 0, 5]
    P = np.array([(x, y, z) for x in xs for y in ys for z in zs], float)
    P[:, 0] = [xw(z) if x == 2.5 else x for x, y, z in P]
    n, T = (len(ys), len(zs)), []   # the Kuhn split of grid() on these lines
    for i, j, k in itertools.product(range(len(xs) - 1), range(len(ys) - 1), range(len(zs) - 1)):
        c = [((i + a) * n[0] + j + b) * n[1] + k + d for a, b, d in itertools.product((0, 1), repeat=3)]
        for perm in itertools.permutations(range(3)):
            v, path = [0, 0, 0], [0]
            for ax in perm:
                v[ax] = 1
                path.append(4 * v[0] + 2 * v[1] + v[2])
            T.append([c[q] for q in path])
    T = np.array(T)
    return dict(tet=T, tett=np.array([tag(*P[t].mean(0)) for t in T])), P, box(0.5, 0.5, x1, 2.5)


class PocketDepths(unittest.TestCase):
    def test_two_depths_in_one_box_are_refused(self):
        for d2 in (25.0, 19.9):   # 5 um and the reviewer's 0.1-um etch variation, both beyond POCKET_SLICE_UM
            dev, X = two_pockets(20.0, d2) if d2 == 25.0 else self.levels(20.0, d2)
            with self.subTest(d2=d2), self.assertRaisesRegex(window.PocketError, "^POCKET-DEPTHS: plane z 0: 2 pieces whose "
                                                                                    "pockets' floors differ by %.6g um" % abs(20.0 - d2)):
                refusals(dev, X, UP)

    def levels(self, d1, d2):
        tag = lambda x, y, z: VAC if z > 0 or (1 < y < 2 and ((1 < x < 2 and z > -d1) or (3 < x < 4 and z > -d2))) else SUB  # noqa
        return grid(sorted({-30.0, -d1, -d2, -10.0, 0.0, 5.0}), tag)

    def test_the_refusals_slices_are_the_die_slice_rule(self):
        """the slices of pocket_refusals (POCKET-FILLED's on every plane, the floors' on a plane of >= 2 pieces) are read by
        the one helper of every slice (window.off_node_levels; pockets() and B13's: test_pocket_slice)."""
        dev, X = two_pockets(20.0, 20.0)
        pk = window.pockets(dev, X, B, UP, SPEC)
        with mock.patch.object(window, "off_node_levels", wraps=window.off_node_levels) as spy:
            self.assertIsNone(window.pocket_refusals(dev, X, B, UP, SPEC, pk))
        self.assertEqual(spy.call_count, 2)

    def test_two_floors_within_the_slice_are_one_depth(self):
        dev, X = self.levels(20.0, 19.95)
        self.assertIsNone(refusals(dev, X, UP))

    def test_one_tilted_pocket_clipped_to_a_strip_is_one_depth_not_refused(self):
        for s, x1 in ((0.05, 2.8), (0.05, 2.7), (0.02, 2.8), (0.05, 3.7), (0.0, 2.8)):
            with self.subTest(s=s, x1=x1):
                dev, X, bx = tilted(s, x1)
                self.assertEqual(len(window.pockets(dev, X, bx, UP, SPEC)[0.0][1]), 1)
                self.assertIsNone(refusals(dev, X, UP, bx))

    def test_pockets_is_a_pure_reading_on_a_two_depth_and_a_filled_device(self):
        for dev, X in (two_pockets(20.0, 25.0), two_pockets(25.0, 25.0, fill1=True)):
            depth, polys = window.pockets(dev, X, B, UP, SPEC)[0.0]   # never raises (substrate lanes read the whole device)
            self.assertEqual((depth, len(polys)), (25.0, 2 if dev["tett"].max() == VAC else 1))

    def test_one_pocket_is_read_as_today(self):
        dev, X = two_pockets(0.0, 25.0)
        depth, polys = window.pockets(dev, X, B, UP, SPEC)[0.0]
        self.assertEqual((depth, len(polys)), (25.0, 1))
        self.assertIsNone(refusals(dev, X, UP))

    def test_two_pockets_of_one_depth_are_read_as_today(self):
        dev, X = two_pockets(25.0, 25.0)
        depth, polys = window.pockets(dev, X, B, UP, SPEC)[0.0]
        self.assertEqual((depth, len(polys)), (25.0, 2))
        self.assertIsNone(refusals(dev, X, UP))

    def test_a_pocket_of_another_dielectric_is_refused(self):
        dev, X = two_pockets(25.0, 25.0, fill1=True)
        with self.assertRaisesRegex(window.PocketError, r"^POCKET-FILLED: plane z 0: another material at the slice \(a filled "
                                                        r"pocket or a layer\): materials \[3\] at z -0.06"):
            refusals(dev, X, UP)

    def test_a_filled_trench_above_a_down_facing_plane_is_refused(self):
        dev, X = flip(lambda x, y, z: FILL if 2.0 < x < 3.0 and z < 8.0 else None)
        with self.assertRaisesRegex(window.PocketError, r"^POCKET-FILLED: plane z 5: another material at the slice \(a filled "
                                                        r"pocket or a layer\): materials \[3\] at z 5.06"):
            refusals(dev, X, [dict(facing="down", z=5.0)])
        self.assertEqual(window.pockets(dev, X, B, [dict(facing="down", z=5.0)], SPEC), {})   # the reading: no raise


def flip(top, side=0.0):
    """two dies: the bottom one z in [-10, 0] (its plane z = 0 faces up), the gap [0, 5], the top one [5, 15] (its plane
    z = 5 faces down, its substrate kept 10 um: B13's far slice z 14.5); TOP(centroid) a tag in the top die, or None."""
    def tag(x, y, z):
        return SUB if z < 0.0 else VAC if z < 5.0 else (top(x, y, z) or SUB)
    return grid([-10.0, 0.0, 5.0, 8.0, 15.0], tag, side)


DOWN = [dict(Name="L2", SurfaceZ=5.0, Facing="down", SubstrateThickness=10.0)]
EDGE = lambda x, y, z: VAC if x > 3.0 + SLOPE[0] * (z - 5.0) else None  # noqa: E731  (the die ends at x = 3 + side)
SLOPE = [0.0]


class PocketDown(unittest.TestCase):
    def tearDown(self):
        SLOPE[0] = 0.0

    def test_a_trench_in_the_top_die_is_refused(self):
        dev, X = flip(lambda x, y, z: VAC if 2.0 < x < 3.0 and z < 8.0 else None)
        with self.assertRaisesRegex(window.PocketError, r"^POCKET-DOWN: plane L2: 1 pieces of vacuum above it, 2 um2"):
            window.pocket_down(dev, X, B, DOWN, SPEC)

    def test_a_die_edge_is_not(self):
        dev, X = flip(EDGE)
        self.assertIsNone(window.pocket_down(dev, X, B, DOWN, SPEC))

    def test_a_trench_through_the_far_slice_is_the_die_end_of_b13(self):
        dev, X = flip(lambda x, y, z: VAC if 2.0 < x < 3.0 else None)
        self.assertIsNone(window.pocket_down(dev, X, B, DOWN, SPEC))
        die = window.die_footprints(dev, X, B, DOWN, SPEC, [Polygon()])
        self.assertEqual([(d["Plane"], len(d["Polygons"])) for d in die], [("L2", 2)])

    def test_a_side_sloped_within_the_allowance_is_not_and_beyond_it_is_refused(self):
        """MINOR-2 (review 3): an UNDERCUT top-die side (the die narrower at its down-facing plane than above it) beyond
        DIE_SLOPE_UM per um is refused POCKET-DOWN with no pocket present (B13's DIE-SLOPE reads the other lean only); a
        vertical side or one within the allowance is not."""
        for s, refused in ((0.0, False), (5e-5, False), (1.5e-4, False), (2.2e-4, True), (5e-4, True), (1e-3, True)):
            SLOPE[0] = s   # the strip at the far slice about 9.44 s wide (5e-5: 4.7e-4 um, under DIE_SLOPE_UM)
            dev, X = flip(EDGE, side=s)
            with self.subTest(s=s):
                if refused:
                    with self.assertRaisesRegex(window.PocketError, "^POCKET-DOWN: plane L2: 1 pieces"):
                        window.pocket_down(dev, X, B, DOWN, SPEC)
                else:
                    self.assertIsNone(window.pocket_down(dev, X, B, DOWN, SPEC))

    def test_the_bottom_plane_of_the_flip_pair_reads_no_pocket(self):
        dev, X = flip(lambda x, y, z: VAC if 2.0 < x < 3.0 and z < 8.0 else None)
        self.assertEqual(window.pockets(dev, X, B, UP, SPEC), {})


class Wiring(unittest.TestCase):
    def test_window_main_reads_pocket_down_on_its_output_planes_before_b13(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.object(window, "pocket_down", wraps=window.pocket_down) as spy:
            cut.cut_problem(localdev.Device(synth.device()), synth.problem(), d, "pockets")
            window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, os.path.join(d, "w"), cut.PAD_UM,
                        synth.R)
            with open(os.path.join(d, "w", "pset-thick.json")) as f:
                names = [q["Name"] for q in json.load(f)["Planes"]]
        self.assertEqual(spy.call_count, 1)
        self.assertEqual([q["Name"] for q in spy.call_args[0][3]], names)

    def test_a_pocket_refusal_ends_the_model_not_built_with_its_word(self):
        word = "POCKET-DOWN: plane L2: 1 pieces of vacuum above it, 2 um2, where its die is at the far slice"
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
                mock.patch.object(build.mesh, "Worker") as worker, \
                mock.patch.object(build.window, "main", side_effect=window.PocketError(word)), \
                mock.patch.object(build.records, "lock_check", return_value={}):
            worker.return_value.gmsh = {}
            rec = build.build_model(d, synth.R, "PLAIN", list(recipe.PROFILE_OF_RECORD), ())
        self.assertEqual((rec["built"], rec["cause"], rec["number"]["word"]), (False, "POCKET-DOWN", "POCKET-DOWN"))
        self.assertEqual(rec["number"]["cause_chain"], word)


def kuhn(xs, ys, zs, tag, move=None):
    """the grid XS x YS x ZS split as grid() splits it, the nodes' x moved to MOVE(x, y, z) where given; TAG(centroid)."""
    P = np.array([(x, y, z) for x in xs for y in ys for z in zs], float)
    if move is not None:
        P[:, 0] = [move(*p) for p in P]
    n, T = (len(ys), len(zs)), []
    for i, j, k in itertools.product(range(len(xs) - 1), range(len(ys) - 1), range(len(zs) - 1)):
        c = [((i + a) * n[0] + j + b) * n[1] + k + d for a, b, d in itertools.product((0, 1), repeat=3)]
        for perm in itertools.permutations(range(3)):
            v, path = [0, 0, 0], [0]
            for ax in perm:
                v[ax] = 1
                path.append(4 * v[0] + 2 * v[1] + v[2])
            T.append([c[q] for q in path])
    T = np.array(T)
    return dict(tet=T, tett=np.array([tag(*P[t].mean(0)) for t in T])), P


def arms(a1, a2, far2=0.0, join=0.0, s=0.0, x1=4.5):
    """the re-check's case (recheck 3, rc3_cases.py): arm 1 [1, 2] x [1, 3] of depth A1 and arm 2 [x2(z), 4] x [1, 3] of
    depth A2 (its wall x2 = 3 - s z tilts inward) cross the box's wall y = 2.5; beyond it (3 < y < 3.5, OUTSIDE the box)
    arm 2 reaches FAR2 deep and a band [1, 4] of depth JOIN makes the two arms one U pocket (0: none). The box's x1: X1."""
    x2 = lambda z: 3.0 - s * min(z, 0.0)  # noqa: E731

    def tag(x, y, z):
        if z > 0 or (1 < x < 2 and 1 < y < 3 and z > -a1) or (x2(z) < x < 4 and 1 < y < 3 and z > -a2):
            return VAC
        if 3 < y < 3.5 and ((join and 1 < x < 4 and z > -join) or (far2 and x2(z) < x < 4 and z > -far2)):
            return VAC
        return SUB
    zs = sorted({-30.0, -a1, -a2, -(far2 or 10.0), -(join or 10.0), -10.0, 0.0, 5.0})
    dev, X = kuhn([0, 1, 2, 3, 4, 5], [0, 1, 2, 3, 3.5, 4], zs, tag, move=lambda x, y, z: x2(z) if x == 3.0 else x)
    return dev, X, box(0.5, 0.5, x1, 2.5)


class InBoxFloors(unittest.TestCase):
    """BF-R27 (2): POCKET-DEPTHS compares the pieces' floors AS SEEN INSIDE THE BOX (a refusal is safe, a silent wrong model
    is not); the re-check's cases and its in-box probe (rc3_cases_alt_inbox_floor) with the ruled outcomes."""

    def read(self, case):
        dev, X, bx = case
        self.assertEqual(len(window.pockets(dev, X, bx, UP, SPEC)[0.0][1]), 2)   # two pieces in the box, every case
        try:
            refusals(dev, X, UP, bx)
        except window.PocketError as e:
            return str(e)
        return None

    def test_one_u_pocket_as_two_pieces_in_the_box(self):   # MAJOR-1 (a): the prism cannot hold a step in the box
        self.assertIsNone(self.read(arms(20, 20, join=20)))
        self.assertIsNone(self.read(arms(20, 19.95, join=19.95)))   # within POCKET_SLICE_UM
        self.assertRegex(self.read(arms(20, 15, join=15)), "^POCKET-DEPTHS: plane z 0: 2 pieces .* differ by 5 um")
        self.assertRegex(self.read(arms(20, 20, join=20, s=0.05, x1=3.3)), "differ by 10 um")   # the named limit

    def test_a_deeper_part_outside_the_box_is_not_read(self):   # MINOR-1: 20 / 20 in the box builds, 20 / 15 is refused
        self.assertIsNone(self.read(arms(20, 20, far2=25)))
        for far2 in (20.0, 0.0):
            with self.subTest(far2=far2):
                self.assertRegex(self.read(arms(20, 15, far2=far2)), r"differ by 5 um \(deepest -20, shallowest -15\)")

    def test_a_tilted_wall_clipped_to_a_strip_is_read_beyond_the_g6_tolerance_only(self):
        self.assertGreater(0.30, gates.POCKET_WALL_TOL)
        self.assertRegex(self.read(arms(20, 20, s=0.05, x1=3.3)), "differ by 10 um")   # a 0.30-um strip: refused by name
        self.assertLess(0.20, gates.POCKET_WALL_TOL)
        self.assertIsNone(self.read(arms(20, 20, s=0.05, x1=3.2)))   # a 0.20-um strip: skipped (G6's prism deviation)

    def test_a_piece_with_no_floor_in_the_search_is_skipped(self):   # MINOR-3: never given the slice depth
        X = np.array([(1, 1, 0), (2, 1, 0), (1, 2, 0), (1, 1, -20), (3, 1, 0), (4, 1, 0), (3, 2, 0), (3, 1, -130)], float)
        T, polys = np.array([[0, 1, 2, 3], [4, 5, 6, 7]]), [box(0.9, 0.9, 2.1, 2.1), box(2.9, 0.9, 4.1, 2.1)]
        self.assertEqual(window.pocket_floors(T, X[T], np.array([VAC, VAC]), np.ones(2, bool), UP[0], [VAC], polys), [-20.0])


class RetryReadsOnly(unittest.TestCase):
    def test_the_retry_reads_a_filled_pocket_in_a_tried_box_and_refuses_nothing(self):   # MAJOR-1 (b)
        tag = lambda x, y, z: (VAC if z > 0 or (1 < x < 2 and 1 < y < 2 and z > -2) else  # noqa: E731
                               FILL if (3 < x < 3.5 and 1 < y < 2 and z > -2) else SUB)
        dev, X = kuhn([0, 1, 2, 2.5, 3, 3.5, 5], [0, 1, 2, 3], [-5, -2, 0, 1], tag)
        rings, tried = window.retry_pocket_rings(dev, X, UP, 0.0, 1.9, 0.5, 3.0, SPEC, 0.05), []

        def severity(b):   # wall x1 conflicts at every try: B2r walks its moves over the filled pocket, then back to 0
            tried.append(b.bounds[2])
            window.wall_severity(X, np.zeros((0, 3), int), np.zeros(0, int), [], b, 0.05, rings)
            return {"x1": 0.0}
        (x0, x1, y0, y1), _, _ = window.place_walls(severity, 0.5, 2.2, 0.5, 2.5, (-1, -1), (5, 3))
        self.assertGreater(max(tried), 3.5)   # a tried box held the filled pocket
        self.assertAlmostEqual(x1, 2.2, places=12)
        self.assertIsNone(refusals(dev, X, UP, box(x0, y0, x1, y1)))   # the final box: one pocket, no refusal

    def test_window_main_calls_the_refusals_once_on_its_final_box(self):   # MAJOR-1 (c), with and without the retry
        real = window.place_walls
        for first_row in (None, 0.05):
            walls = []
            placed = lambda *a, **k: walls.append(real(*a, **k)) or walls[-1]  # noqa: E731
            with self.subTest(first_row=first_row), tempfile.TemporaryDirectory() as d, \
                    mock.patch.object(window, "place_walls", side_effect=placed), \
                    mock.patch.object(window, "pocket_refusals", wraps=window.pocket_refusals) as spy:
                cut.cut_problem(localdev.Device(synth.device()), synth.problem(), d, "pockets")
                window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, os.path.join(d, "w"), cut.PAD_UM,
                            synth.R, first_row=first_row)
                (x0, x1, y0, y1) = walls[-1][0]
                self.assertEqual((len(walls), spy.call_count), (1, 1))
                self.assertEqual(spy.call_args[0][2].bounds, (x0, y0, x1, y1))


if __name__ == "__main__":
    unittest.main()
