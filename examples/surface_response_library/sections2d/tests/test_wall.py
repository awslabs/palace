# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""T-H: the dielectric wall (design note 6.3; rulings P10AE-R4, R30; W-P10a-26..28)."""

import hashlib
import os
import tempfile
import unittest
from unittest import mock

import numpy as np
from sections2d import build as B
from sections2d import drive as DV
from sections2d import gates2d as GT
from sections2d import mesh2d as MH
from sections2d import plan as PL
from sections2d import smp as S
from sections2d import store as SR
from sections2d.tests.test_mesh2d import needs_gmsh
from sections2d.tests.test_smp import of_record

H = 0.004  # a coarse corner level: the drawing and the gates, not a value
A = S.qz(S.A_R * S.R_UM)  # the box half-width a (um)
OPEN = [[-5.7, -2.0, "gnd"], [0.0, 2.6, "sig"]]  # the gap (2.6, 5.7) reaches the box wall


def wall_smp(walls, own=None, facing=None):
    """A canonical SMP with its steps [[sheet, x_w, side, depth]]."""
    raw = {"own": own or OPEN, "own_label": "sig", "ground": ["gnd"], "facing": facing}
    return S.canonical(of_record(dict(raw, walls=walls)))


FAC = {"g": 3.0, "intervals": [[-5.7, 3.0, "gnd"]]}
CASES = {  # name: (SMP, the thin leg's pocket area in um2)
    "through the floor, pocket at x > x_w": (wall_smp([["own", 5.0, 1, 20.0]]), 0.7 * 5.7),
    "a floor inside the box": (wall_smp([["own", 5.0, 1, 2.0]]), 0.7 * 2.0),
    "pocket at x < x_w": (
        wall_smp([["own", -5.0, -1, 20.0]], own=[[0.0, 2.6, "sig"], [4.0, 5.7, "gnd"]]),
        0.7 * 5.7,
    ),
    "both sides": (
        wall_smp([["own", -5.0, -1, 20.0], ["own", 5.0, 1, 3.0]], own=[[0.0, 2.6, "sig"]]),
        0.7 * 5.7 + 0.7 * 3.0,
    ),
    "the facing sheet": (wall_smp([["facing", 5.0, 1, 20.0]], facing=FAC), 0.7 * 2.7),
}


def leg(smp, kind, tmp, h=H):
    """(the mesh's sha256, the arrays, the region areas) of one leg."""
    path = os.path.join(tmp, "%s.msh" % kind)
    _, data = MH.make_mesh(smp, kind, h, DV.knots(smp), path)
    with open(path, "rb") as f:
        digest = hashlib.sha256(f.read()).hexdigest()
    X, T = data["X"], data["tri"]
    U, V = X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]
    A = 0.5 * np.abs(U[:, 0] * V[:, 1] - U[:, 1] * V[:, 0])
    return digest, data, {int(r): float(A[data["reg"] == r].sum()) for r in (1, 2, 3)}


@needs_gmsh
class WallDrawnTest(unittest.TestCase):
    def test_every_step_drawn_and_gated(self):
        """T-H: G1-G8 against the SMP with its steps, thick and thin; the pockets' vacuum is
        the air region: the thin leg's substrate = the box's half less the pockets."""
        with tempfile.TemporaryDirectory() as tmp:
            for name, (m, pocket) in CASES.items():
                for kind in ("thick", "thin"):
                    _, data, area = leg(m, kind, tmp)
                    g, _, ok = GT.gates(m, data, kind)
                    self.assertTrue(ok, (name, kind, {k: v["pass"] for k, v in g.items()}))
                    self.assertGreater(g["G6"]["wall_probes"], 0)
                    X, a = data["X"], m["a"]
                    for lt, c in data["lcls"].items():  # the box's boundary is all wall
                        P = X[data["seg"][lt]]
                        on = [
                            np.all(np.abs(P[:, :, i] - s * a) < 1e-9)
                            for i in (0, 1)
                            for s in (-1, 1)
                        ]
                        self.assertTrue(c[0] == "WALL" or not any(on), (name, kind, c))
                sheet = m["walls"][0][0]
                sub = area[1 if sheet == "own" else 3]
                full = (5.7 if sheet == "own" else 5.7 - FAC["g"]) * 11.4
                self.assertAlmostEqual(sub, full - pocket, places=9, msg=name)

    def test_a_step_is_no_pedestal_wall(self):
        """G3 counts the elements through oe on the pedestals only: a step beside each end
        leaves every pedestal's count as it is without the steps (1D meshes of one line)."""
        own = [[0.0, 2.6, "sig"]]
        m, bare = CASES["both sides"][0], wall_smp([], own=own)
        with tempfile.TemporaryDirectory() as tmp:
            data = [leg(x, "thick", tmp)[1] for x in (m, bare)]
        got = [GT._walls(d, ("SA",), d["X"], x) for d, x in zip(data, (m, bare))]
        self.assertEqual(got[0], got[1])

    def test_a_step_beyond_the_box_is_the_model_without_it(self):
        """T-H: a step at or beyond the box wall leaves the problem: the same sha, the same
        mesh bytes as the section without it (a model equal to 1e-10 and closer)."""
        bare = wall_smp([])
        with tempfile.TemporaryDirectory() as tmp:
            want = [leg(bare, k, tmp)[0] for k in ("thick", "thin")]
            for xw in (5.7, 6.5):
                m = wall_smp([["own", xw, 1, 20.0]])
                self.assertEqual(S.sha(m), S.sha(bare))
                self.assertEqual(m["info"]["walls_beyond"], [["own", xw, 1, 20.0]])
                self.assertEqual([leg(m, k, tmp)[0] for k in ("thick", "thin")], want)

    def test_a_step_or_floor_displaced_by_a_quarter_t_fails_G6(self):
        """T-H: the mesh of a step at x_w (floor at 2 um) gated against the same SMP with
        the step, or its floor, moved by t / 4: G6 fails on the step's probes."""
        t = S.PROFILE["t"]
        m = wall_smp([["own", 5.0, 1, 2.0]])
        with tempfile.TemporaryDirectory() as tmp:
            for kind in ("thick", "thin"):
                _, data, _ = leg(m, kind, tmp)
                self.assertTrue(GT.probe_gate(m, data, kind)["pass"])
                for w in (
                    [5.0 + t / 4, 2.0],
                    [5.0 - t / 4, 2.0],
                    [5.0, 2.0 + t / 4],
                    [5.0, 2.0 - t / 4],
                ):
                    moved = wall_smp([["own", w[0], 1, w[1]]])
                    g6 = GT.probe_gate(moved, data, kind)
                    self.assertFalse(g6["pass"], (kind, w))


class WallRefusedTest(unittest.TestCase):
    def test_a_step_the_mesher_cannot_draw_is_refused_WALL(self):
        """W-P10a-27: metal of its sheet on the pocket side, two steps on one side, a pocket
        not below the etched floor: refused WALL by name (a measurement build alike)."""
        gnd = OPEN + [[4.0, 5.7, "gnd"]]
        for walls, own, why in (
            ([["own", 5.0, 1, 20.0]], gnd, "pocket side"),
            ([["own", 4.9, 1, 20.0], ["own", 5.2, 1, 3.0]], OPEN, "one side"),
            ([["own", 5.0, 1, 0.04]], OPEN, "etched floor"),
            ([["own", -5.0, 1, 20.0]], OPEN, "pocket side"),
        ):
            m = wall_smp(walls, own=own)
            cause, reason = B.refusal(m, wall_served=True)
            self.assertEqual((cause, why in reason), (S.WALL, True), reason)
        self.assertIsNone(B.refusal(wall_smp([["own", 5.0, 1, 20.0]]), wall_served=True))

    def test_the_near_ring_is_served_and_the_far_ring_held(self):
        """P10AE-R34 (N1' passed): a step at |x_w| < 2.7 R is built and BUILT; a step at
        |x_w| >= 2.7 R (or any step with the switch off) is refused WALL at build and a
        built one is the state WALL."""
        built, edge = {"status": "BUILT"}, S.NEAR_RING_R * S.R_UM
        self.assertTrue(S.WALL_SECTIONS_SERVED)
        for xw, served in ((5.0, True), (edge - 2e-6, True), (edge, False), (5.3, False)):
            m = wall_smp([["own", xw, 1, 20.0]])
            self.assertEqual(B.refusal(m) is None, served, xw)
            self.assertEqual(
                SR.state_of(built, m), ("BUILT" if served else "WALL", None), xw
            )
        D = S.D_R * S.R_UM  # a rim within D is held (the rule lane has it), not refused
        self.assertEqual(
            [S.wall_cause([["own", x, 1, 20.0]], S.R_UM, A) for x in (4.5, D, 5.0)],
            [S.WALL, None, None],
        )
        near = wall_smp([["own", 5.0, 1, 20.0]])
        with mock.patch.object(S, "WALL_SECTIONS_SERVED", False):
            self.assertEqual(B.refusal(near)[0], S.WALL)
            self.assertEqual(SR.state_of(built, near), ("WALL", None))
        self.assertEqual(SR.state_of(built, wall_smp([])), ("BUILT", None))

    def test_walls_served_reads_every_end(self):
        """P10AE-R36: walls_served = the geometry (wall_cause) and every end's |dx_w / ds|
        <= GAMMA_MAX: one end NaN, None or above the bound holds the step; one pair a step.
        """
        w, g = [["own", 5.0, 1, 20.0]], S.GAMMA_MAX
        for rates, served in (
            ([[0.0, g]], True),
            ([[0.0, -g * (1 + 1e-9)]], False),
            ([[np.nan, 0.0]], False),
            ([None], False),
        ):
            self.assertEqual(S.walls_served(w, S.R_UM, A, rates), served, rates)
        self.assertEqual(S.rate_cause([[0.0, 1.0]]), S.WALL_RATE)
        self.assertEqual(S.rate_cause([[1.0, np.nan]]), S.WALL_NO_RATE)
        self.assertTrue(S.walls_served([], S.R_UM, A, []))
        self.assertFalse(S.walls_served([["own", 5.3, 1, 20.0]], S.R_UM, A, [[0.0, 0.0]]))
        with self.assertRaises(S.SMPError):
            S.walls_served(w, S.R_UM, A, [])

    def test_facing_steps_and_floors_in_the_box_are_held(self):
        """P10AE-R37: a step on the facing sheet (WALL-FACING) and an own step whose floor
        lies inside the box (WALL-FLOOR) are refused WALL at build and a built one is the
        state WALL; a rim anywhere in D..2.7 R with its floor at or beyond the box serves.
        """
        built = {"status": "BUILT"}
        for name, cause in (
            ("the facing sheet", S.WALL_FACING),
            ("a floor inside the box", S.WALL_FLOOR),
            ("both sides", S.WALL_FLOOR),
        ):
            m = CASES[name][0]
            self.assertEqual(S.wall_cause(m["walls"], m["R"], m["a"]), cause, name)
            cause_, reason = B.refusal(m)
            self.assertEqual((cause_, cause in reason), (S.WALL, True), reason)
            self.assertEqual(SR.state_of(built, m), ("WALL", None), name)
        for xw in (S.D_R * S.R_UM + 1e-6, 4.6, 5.1, S.NEAR_RING_R * S.R_UM - 2e-6):
            for depth in (A, 20.0):
                self.assertIsNone(B.refusal(wall_smp([["own", xw, 1, depth]])), (xw, depth))
        q = S.QUANTUM_UM
        self.assertEqual(
            S.wall_cause([["own", 5.0, 1, A - 2 * q]], S.R_UM, A), S.WALL_FLOOR
        )
        self.assertIsNone(S.wall_cause([["own", 5.0, 1, A - q / 2]], S.R_UM, A))

    def test_the_forms_the_n1_sites_judged(self):
        """N1'' (P10AE-R37; the device's own cut at one drawn site a form, both planted
        faults missing): a rim whose rate lies in (tan 1 deg, GAMMA_MAX] (CTX-002 station
        2,940,295) and a rim near D (station 1,843,395, 2.508 R) passed: served. The facing
        step's site (SCT-002-D2 station 3,143,017) could not judge (both faults within the
        bar): held."""
        band = [["own", -5.004573619515458, -1, A]], [[-0.060488856060593885, 0.0] * 2]
        near = [["own", -4.765198368052873, -1, A]], [[0.0036832805031923287, 0.0] * 2]
        for walls, rates in (band, near):
            self.assertTrue(S.walls_served(walls, S.R_UM, A, rates), walls)
        facing = [["facing", -5.0, -1, 0.9]]
        self.assertEqual(S.wall_cause(facing, S.R_UM, A), S.WALL_FACING)
        self.assertFalse(S.walls_served(facing, S.R_UM, A, [[0.0] * 4]))


class WallKeyTest(unittest.TestCase):
    def test_K4_wall_clause(self):
        """note 6.3: the same steps per sheet and side with the same depth, |d x_w| <= t."""
        t_R = 0.02
        t = t_R * S.R_UM
        rep = wall_smp([["own", 5.0, 1, 20.0]])
        for walls, served in (
            ([["own", 5.0 + t / 2, 1, 20.0]], 0),
            ([["own", 5.0 - t / 2, 1, 9.0]], 0),  # beyond the box both: one depth
            ([["own", 5.0 + 2 * t, 1, 20.0]], None),
            ([["own", 5.0, 1, 2.0]], None),
            ([["own", 5.0, -1, 20.0]], None),
            ([["facing", 5.0, 1, 20.0]], None),
            ([], None),
        ):
            fac = FAC if walls and walls[0][0] == "facing" else None
            m = wall_smp(walls, facing=fac)
            self.assertEqual(PL.serve([rep], m, t_R), served, walls)
            self.assertEqual(PL.serve([m], rep, t_R), served, walls)

    def test_plan_never_joins_a_wall_and_its_bare_section(self):
        """the exact fold and the cover: a step's x_w is a number of the finder."""
        t = 0.02 * S.R_UM
        smps = [wall_smp([]), wall_smp([["own", 5.0, 1, 20.0]])]
        smps.append(wall_smp([["own", 5.0 + t / 2, 1, 20.0]]))
        out = PL.plan(smps, [S.sha(m) for m in smps], np.ones(3, np.int64), 0.02)
        self.assertEqual(len(out["reps"]), 2)
        self.assertNotEqual(out["rep_of"][0], out["rep_of"][1])
        self.assertEqual(out["rep_of"][1], out["rep_of"][2])


class WallStationTest(unittest.TestCase):
    def fold(self, side=1, xw=5.0, rate=0.0, segs=None, fac_h=np.nan):
        """three wall stations after three plain ones (one sub-stretch, cells of 5 nm): a
        step (x_w 5, its vacuum side the field w_side, the rate at every end of its trace;
        segs: other traces; fac_h a number: a facing sheet of OTHER metal), a sloped trace,
        a trace off the sheet's plane."""
        from sections2d import stations as ST
        from sections2d.tests import test_stations as TS

        own, A = [(0.0, 2.6, 0, TS.SAME)], TS.A
        fac = [] if np.isnan(fac_h) else [(-A, A, 1, TS.OTHER)]
        rows = TS.ROWS[:3] + [
            (1, 1, s, s + 0.005, ST.FLAG_WALL_INSIDE, own, fac_h, fac)
            for s in (0.0, 0.005, 0.01)
        ]
        walls = {3: segs or [(xw, 0.0, xw, -A)], 4: [(5.0, 0.0, 5.3, -A)]}
        walls[5] = [(5.0, -1.0, 5.0, -A)]
        lists = TS.synth(rows, walls)
        S, B = lists["StationList"], lists["SubStretches"]
        S["w_side"][0] = side
        lo = B["r_off"][1] + 2 * (S["m_off"][4] - S["m_off"][3])
        B["rate"][lo : lo + 4 * len(walls[3])] = rate
        B["v"][1] = abs(rate) if np.isfinite(rate) else 0.0
        with tempfile.TemporaryDirectory() as tmp:
            return ST.fold(TS.stations(tmp, lists), TS.PROCESS)

    def test_the_side_is_the_field_and_the_step_is_held(self):
        """W-P10a-28, P3B-R20, P10AE-R34: switch off: the step WALL, the others
        WALL-NOT-STEP, none a member; switch on (N1' passed; x_w 5 in the near ring): the
        step a member with the field's side, depth to the floor."""
        with mock.patch.object(S, "WALL_SECTIONS_SERVED", False):
            out = self.fold()
        self.assertEqual([out["skipped"][k][0] for k in ("WALL", "WALL-NOT-STEP")], [1, 2])
        self.assertFalse(any(m.get("walls") for m in out["smps"]))
        for side in (1, -1):
            out = self.fold(side)
            self.assertEqual(out["skipped"]["WALL-NOT-STEP"][0], 2)
            self.assertEqual(
                out["smps"][out["problem_of"][3]]["walls"], [["own", 5.0, side, 5.7]]
            )
        self.assertEqual(self.fold(0)["skipped"]["WALL-SIDE"][0], 1)  # E2: undecided

    def test_a_far_ring_step_stays_WALL(self):
        """P10AE-R34: a step at |x_w| >= 2.7 R (5.3 um) is no member with the switch on."""
        out = self.fold(1, 5.3)
        self.assertEqual([out["skipped"][k][0] for k in ("WALL", "WALL-NOT-STEP")], [1, 2])
        self.assertFalse(any(m.get("walls") for m in out["smps"]))

    def test_a_step_is_served_only_within_the_rate_bound(self):
        """P10AE-R36: a rim whose |dx_w / ds| is above GAMMA_MAX is held WALL-RATE, no plan
        member; one at half the bound (either sign) is served; a rate not finite refused by
        name at the stations of its sub-stretch (the producer's lists always hold a rate an
        end: WALL-NO-RATE is the base-13 adapter's alone)."""
        g = S.GAMMA_MAX
        for rate, cause in ((2 * g, "WALL-RATE"), (-1.0, "WALL-RATE")):
            out = self.fold(rate=rate)
            self.assertEqual(out["skipped"][cause][0], 1, rate)
            self.assertFalse(any(m.get("walls") for m in out["smps"]), rate)
        for rate in (np.nan, -np.inf):
            got = self.fold(rate=rate)["refused"]["SubStretches.rate"]
            self.assertEqual((got["stations"], got["first"]), (3, 3), rate)
        for rate in (0.5 * g, -0.5 * g, g):
            out = self.fold(rate=rate)
            self.assertEqual(out["smps"][out["problem_of"][3]]["walls"][0][1], 5.0, rate)
            self.assertNotIn("WALL-RATE", out["skipped"])

    def test_facing_steps_and_floors_in_the_box_are_no_members(self):
        """P10AE-R37: in the station list a step on the facing sheet is held WALL-FACING,
        an own step whose floor lies inside the box WALL-FLOOR: counted, no plan member."""
        for kw, cause in (
            (dict(segs=[(5.0, 0.0, 5.0, -2.0), (5.0, -2.0, A, -2.0)]), "WALL-FLOOR"),
            (dict(segs=[(5.0, 3.0, 5.0, A)], fac_h=3.0), "WALL-FACING"),
        ):
            out = self.fold(**kw)
            self.assertEqual(out["skipped"][cause][0], 1, cause)
            self.assertFalse(any(m.get("walls") for m in out["smps"]), cause)
