# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""BF-R19 (1), THE WALL-ROW RETRY: B2r's walls also move off a metal edge that crosses a wall with its vertex off the wall
closer to it than the attempt's first row r (window.wall_conflicts' first_row), read ONLY after the mesher refused the
base attempt's thick leg twice with one of the band's two sentences (build.band_refusal, build.wall_row_retry); every other
build is the cap ladder's as before. Hand-made polygons and build records (no coordinate of a chip or a model)."""
import os
import re
import sys
import tempfile
import unittest
from unittest import mock

from shapely.geometry import Polygon, box
import numpy as np  # noqa: E402
from scipy.spatial import Delaunay  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, window  # noqa: E402
from devcut.tests import test_depth  # noqa: E402

R0 = 0.01   # the base attempt's first row (devcut.recipe.RECIPES['base'][0])
BAND = "L1: Band quad at (2.0, 1.0) is not strictly convex (partition 3); the fronts collide (quad (2.0, 1.0), (1.997, 1.003))"
RUN = "L1: Band end columns overlap along the wall run (2.0, 1.0) - (2.0, 1.005) (remaining -0.004 um)"


def crossing(off):
    """a metal piece whose 45-deg edge crosses the wall x = 2 of the box [0, 2] x [0, 2] at (2, 1), its first vertex off
    the wall OFF um inside (a node on that edge), the vertex AFTER the wall's in the clipped ring (as in the refused cuts:
    today's near-touch test reads the vertex before it only)."""
    return Polygon([(1.0, 1.5), (2.3, 1.5), (2.3, 1.3), (2.0 - off, 1.0 - off), (1.0, 0.5)]).intersection(box(0.0, 0.0, 2.0, 2.0))


class RowConflict(unittest.TestCase):
    def test_a_crossing_vertex_within_one_row_is_a_conflict_only_with_the_first_row(self):
        B = box(0.0, 0.0, 2.0, 2.0)
        for off, want in ((0.003, {"x1": 0.0}), (0.0099, {"x1": 0.0}), (0.02, {}), (0.2, {})):
            got = window.wall_conflicts([crossing(off)], B, angles=True, first_row=R0)
            self.assertEqual({k: v for k, v in got.items() if k == "x1"}, want, off)
            self.assertNotIn("x1", window.wall_conflicts([crossing(off)], B, angles=True), off)   # today's: never

    def test_b2r_moves_the_wall_one_step_off_the_row_conflict(self):
        piece = Polygon([(1.0, 1.5), (2.3, 1.5), (2.3, 1.3), (1.997, 0.997), (1.0, 0.5)])   # crossing(0.003), unclipped
        sev = lambda first_row: lambda b: window.wall_conflicts([piece.intersection(b)], b, angles=True,  # noqa: E731
                                                                 first_row=first_row)
        lo, hi = (-10.0, -10.0), (10.0, 10.0)
        self.assertEqual(window.place_walls(sev(None), 0.0, 2.0, 0.0, 2.0, lo, hi)[1]["x1"], 0)
        (x0, x1, y0, y1), shifts, left = window.place_walls(sev(R0), 0.0, 2.0, 0.0, 2.0, lo, hi)
        self.assertEqual((shifts["x1"], round(x1, 9), left), (1, 2.1, None))


def record(failed=("NO-MESH",), first=None, second=None, tag="base", r=R0):
    first = {"thick": BAND} if first is None else first
    rep = {"first": first, "second": first if second is None else second}
    return {"base": {"final": "FAIL", "attempts": [{"tag": tag, "recipe": [r, 0.25, 0.25, 0.5], "gates": {
        "pass": False, "failed": list(failed)}, "mesh_repeat": rep}]}, "built": False}


class BandRefusal(unittest.TestCase):
    def test_the_band_sentences_twice_on_the_base_attempt_only(self):
        self.assertEqual(build.band_refusal(record())["first_row_um"], R0)
        self.assertEqual(build.band_refusal(record(first={"thick": RUN}))["sentence"], RUN)
        for rec in (record(failed=("G6",)), record(first={"thick": "L1: another refusal of the mesher"}),
                    record(second={"thick": BAND + " "}), record(tag="half"), {"base": {"attempts": []}}, {}):
            self.assertIsNone(build.band_refusal(rec))

    def test_the_retry_walks_the_cap_ladder_again_with_the_row_and_names_it(self):
        built = {"built": True, "base": {"final": "PASS"}}
        with tempfile.TemporaryDirectory() as m, mock.patch.object(build, "build_at_caps", return_value=built) as caps:
            os.makedirs(os.path.join(m, "mesh", "w0000"))
            open(os.path.join(m, "mesh", "w0000", "pset-thick.json"), "w").close()
            got = build.wall_row_retry(record(), m, 1.9, "window-plain", [], ("cr2",), False, 3.0, [], None)
            self.assertEqual(os.listdir(os.path.join(m, "mesh", "w0000")), [])   # the window cleared first
        self.assertEqual(caps.call_args.args[-1], R0)
        self.assertEqual((got["built"], got["wall_row_retry"]["first_row_um"], got["wall_row_retry"]["sentence"]),
                         (True, R0, BAND))

    def test_any_other_build_is_returned_as_it_is(self):
        for rec in (record(failed=("G4",)), {"built": True, "base": {"final": "PASS", "attempts": [{"tag": "base"}]}}):
            with mock.patch.object(build, "build_at_caps") as caps:
                self.assertIs(build.wall_row_retry(rec, "/nonexistent", 1.9, "k", [], (), False, 3.0, [], None), rec)
            caps.assert_not_called()

    def test_the_window_takes_the_row_only_in_the_retry(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.window, "main") as main:
            build.window_at(None, d, d, 1.9, 3.0)
            build.window_at(None, d, d, 1.9, 3.0, R0)
        self.assertEqual([c.kwargs for c in main.call_args_list], [{}, {"first_row": R0}])

    def test_build_model_walks_the_retry_after_its_cap_ladder(self):
        built = {"built": True, "base": {"final": "PASS"}, "depth": {}}
        for first, calls in ((dict(record(), depth={}), 2), (dict(built), 1)):
            with tempfile.TemporaryDirectory() as m, mock.patch.object(build, "build_at_caps", side_effect=[first, built]) as c:
                os.makedirs(os.path.join(m, "mesh", "w0000"))
                got = build.build_model(m, 1.9, "window-plain", [])
            self.assertEqual((c.call_count, got["built"], "wall_row_retry" in got), (calls, True, calls == 2))

    def test_a_depth_refusal_met_in_the_retry_names_it_on_its_depth_row(self):   # MINORS 216 (BF-R20)
        built = {"built": True, "base": {"final": "PASS"}, "depth": {}}
        deep = {"built": False, "base": {"attempts": [test_depth.refusal("base")]}, "depth": {}}
        with tempfile.TemporaryDirectory() as m, \
                mock.patch.object(build, "build_at_caps", side_effect=[dict(record(), depth={}), deep, built]) as c:
            os.makedirs(os.path.join(m, "mesh", "w0000"))
            got = build.build_model(m, 1.9, "window-plain", [])
        row = c.call_args_list[-1][0][7][0]   # the depth ladder's refused rows, as the next depth was given them
        self.assertEqual((got["built"], c.call_count, row["retry"], row["wall_row_um"]), (True, 3, ["wall_row_retry"], R0))
        self.assertNotIn("wall_end_extent_um", row)


VACUUM = 7
POCKET = [(1.0, 0.5), (1.997, 0.997), (2.3, 1.3), (2.3, 1.5), (1.0, 1.5)]   # convex: crossing(0.003)'s piece as a pocket


def pocket_device():
    """a hand-made device whose only volume is a 2-um deep vacuum prism under the up-facing plane z = 0 over POCKET (B6's
    footprint at its slice is POCKET); no metal."""
    X = np.array([(x, y, z) for x, y in POCKET for z in (-2.0, 0.0)])
    T = Delaunay(X).simplices
    return dict(tet=T, tett=np.full(len(T), VACUUM)), X


class PocketRowConflict(unittest.TestCase):   # BF-R22 (1)
    def test_the_retry_reads_the_row_conflict_on_a_pocket_ring_and_today_never(self):
        dev, X = pocket_device()
        planes, spec = [dict(facing="up", z=0.0)], dict(vacuum=[VACUUM])
        rings = lambda b: [q for _, ps in window.pockets(dev, X, b, planes, spec).values() for q in ps]  # noqa: E731
        none3, none1 = np.zeros((0, 3), int), np.zeros(0, int)
        B = box(0.0, 0.0, 2.0, 2.0)
        sev = lambda *a: window.wall_severity(X, none3, none1, [], B, *a)  # noqa: E731
        self.assertEqual((sev(), sev(R0), sev(R0, rings)), ({}, {}, {"x1": 0.0}))
        lo, hi = (-10.0, -10.0), (10.0, 10.0)
        moved = window.place_walls(lambda b: window.wall_severity(X, none3, none1, [], b, R0, rings), 0.0, 2.0, 0.0, 2.0, lo, hi)
        self.assertEqual((moved[1]["x1"], round(moved[0][1], 9), moved[2]), (1, 2.1, None))

    def test_window_main_builds_the_pocket_rings_only_in_the_retry(self):
        dev, X = pocket_device()
        planes_dev, spec, B = [dict(facing="up", z=0.0)], dict(vacuum=[VACUUM]), box(0.0, 0.0, 2.0, 2.0)
        self.assertIsNone(window.retry_pocket_rings(dev, X, planes_dev, 0.0, 1.9, 0.5, 3.0, spec, None))   # today's walls
        rings = window.retry_pocket_rings(dev, X, planes_dev, 0.0, 1.9, 0.5, 3.0, spec, R0)
        self.assertEqual([round(q.area, 9) for q in rings(B)], [round(Polygon(POCKET).intersection(B).area, 9)])
        far = window.retry_pocket_rings(dev, X, planes_dev, 9.0, 1.9, 0.5, 3.0, spec, R0)   # the plane beyond 3 R + pad
        self.assertEqual(far(B), [])

    def test_a_pocket_ring_is_read_for_the_row_conflict_alone(self):
        B = box(0.0, 0.0, 2.0, 2.0)
        run = Polygon([(1.0, 1.0), (2.0, 1.0), (2.0, 1.05), (1.0, 1.05)])   # a 0.05-um wall run: B2's, not the row's
        self.assertEqual(window.wall_conflicts([run], B, angles=True, first_row=R0), {"x1": 0.0})
        self.assertEqual(window.wall_conflicts([run], B, angles=True, first_row=R0, row_only=True), {})
        got = window.wall_conflicts([Polygon(POCKET).intersection(B)], B, angles=True, first_row=R0, row_only=True)
        self.assertEqual(got, {"x1": 0.0})



def notch(depth, half=None):
    """a metal piece under the wall y = 2 of the box [0, 2] x [0, 2] with a V-notch at the wall: its apex DEPTH um below
    the wall at x = 1, its sides at 45 deg (HALF: the notch's half-width at the wall; default DEPTH: a 90-deg notch)."""
    h = depth if half is None else half
    return Polygon([(0.5, 1.0), (1.5, 1.0), (1.5, 2.0), (1.0 + h, 2.0), (1.0, 2.0 - depth), (1.0 - h, 2.0), (0.5, 2.0)])


class MesherColumnRowConflict(unittest.TestCase):   # BF-R22 (2)
    def test_a_notch_apex_is_a_conflict_while_its_mitre_column_leaves_the_box(self):
        B = box(0.0, 0.0, 2.0, 2.0)
        for depth, want in ((0.0132, {"y1": 0.0}), (0.0141, {"y1": 0.0}), (0.0142, {}), (0.02, {})):   # r / sin 45 = 14.142 nm
            got = window.wall_conflicts([notch(depth)], B, angles=True, first_row=R0, row_only=True)
            self.assertEqual(got, want, depth)

    def test_an_outward_turn_beyond_the_fan_threshold_reaches_one_row_only(self):
        B = box(0.0, 0.0, 2.0, 2.0)
        spike = lambda d: Polygon([(0.9, 1.0), (1.1, 1.0), (1.0, 2.0 - d)])  # noqa: E731   a metal tip below y = 2
        c = np.asarray(spike(0.012).exterior.coords)[:-1]
        reach = max(q[1] for q in window.first_row_nodes(c[1], c[2], c[0], R0)) - c[2][1]
        self.assertAlmostEqual(reach, R0, delta=1e-12)   # the gap side's fan: r along the tip's own axis, never more
        tip = Polygon([(0.9, 1.0), (1.1, 1.0), (1.1, 2.0), (1.0, 2.0 - 0.012), (0.9, 2.0)])   # the same tip, clipped
        self.assertEqual(window.wall_conflicts([tip], B, angles=True, first_row=R0, row_only=True), {})

    def test_the_mesher_column_law_is_read_from_the_mesher_s_source(self):
        with open(os.path.join(build.mesh.WINDOW_MESHER, "structured_band.jl")) as f:
            jl = f.read()
        for name, value in (("FAN_COLUMNS", build.mesh.MESHER_FAN_COLUMNS), ("DEFAULT_FAN_TURN_ANGLE_DEG", build.mesh.MESHER_FAN_TURN_DEG),
                            ("FAN_TURN_TOLERANCE_DEG", build.mesh.MESHER_FAN_TURN_TOLERANCE_DEG)):
            self.assertEqual(float(re.search(r"\nconst %s = (\S+)\n" % name, jl).group(1)), value, name)
        for line in ("left_normal(t::Point2) = (-t[2], t[1])",
                     "turns[i] = atan(t1[1] * t2[2] - t1[2] * t2[1], t1[1] * t2[1] + t1[2] * t2[2])",
                     "if turn < -(fan_turn + deg2rad(FAN_TURN_TOLERANCE_DEG))",
                     "push_column!(i, rotate(n1, turn * j / (FAN_COLUMNS - 1)), 1.0)",
                     "scale = 1.0 / cos(turn / 2)",
                     "push_column!(i, unit((n1[1] + n2[1], n1[2] + n2[2])), scale)"):
            self.assertIn(line, jl)
        with open(os.path.join(os.path.dirname(build.__file__), "mesher.jl")) as f:
            self.assertNotIn("fan_turn", f.read())   # the builders' mesher call keeps the default threshold



class AfterSliverCutReading(unittest.TestCase):   # BF-R22 (3)
    def test_the_retry_reads_the_metal_after_b7_and_today_before_it(self):
        """one conductor, a 1-um square of two triangles inside the box [0, 2] x [0, 2] (no conflict); B7 planted to leave
        crossing(0.003) (a vertex 3 nm off the wall x1, as a sliver cut leaves one): the retry's reading takes B7's metal
        (the row conflict on x1) and passes it the writer's own (metal, box); today's reading never calls B7."""
        X = np.array([(0.5, 0.5, 0.0), (1.5, 0.5, 0.0), (1.5, 1.5, 0.0), (0.5, 1.5, 0.0)])
        T, comp, B, calls = np.array([(0, 1, 2), (0, 2, 3)]), np.zeros(2, int), box(0.0, 0.0, 2.0, 2.0), []

        def b7(u, b):
            calls.append((round(u.area, 12), b.bounds))
            return crossing(0.003), {"slits": 0, "slivers": 1}

        with mock.patch.object(window, "clean_slivers", side_effect=b7):
            today = window.wall_severity(X, T, comp, [{"z": 0.0}], B)
            self.assertEqual((today, calls), ({}, []))
            self.assertEqual(window.wall_severity(X, T, comp, [{"z": 0.0}], B, R0), {"x1": 0.0})
        self.assertEqual(calls, [(1.0, (0.0, 0.0, 2.0, 2.0))])
        self.assertEqual(window.wall_severity(X, T, comp, [{"z": 0.0}], B, R0), {})   # the real B7: nothing to cut


if __name__ == "__main__":
    unittest.main()
