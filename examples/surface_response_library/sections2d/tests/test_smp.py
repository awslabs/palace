# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

import json
import math
import os
import unittest

from limit.profile import Drawn, ProfileRefused
from sections2d import smp as S

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures")


def stored():
    with open(os.path.join(FIXTURES, "smp_stored.jsonl")) as f:
        return [json.loads(line) for line in f]


def of_record(raw):
    """A raw reading given the process of record explicitly (R, profile, layers, eps_sub
    have no default in canonical(): review MINOR-6); a partial profile completed from it."""
    prof = dict(S.PROFILE, **raw.get("profile", {}))
    out = {"R": S.R_UM, "layers": S.LAYERS, "eps_sub": S.EPS_SUB}
    return dict(out, **dict(raw, profile=prof))


def flip_chip(**kw):
    """A raw reading: the own strip [0, 2.6] beside ground; a grounded facing plane."""
    raw = {
        "own": [[-5.7, -2.0, "gnd"], [0.0, 2.6, "sig"], [4.0, 5.7, "gnd"]],
        "own_label": "sig",
        "ground": ["gnd"],
        "facing": {"g": 4.8, "intervals": [[-5.7, 5.7, "gnd"]]},
    }
    raw.update(kw)
    return of_record(raw)


def mirrored_chip(**kw):
    """The same problem read with the own metal on x < 0."""
    own = [[2.0, 5.7, "gnd"], [-2.6, 0.0, "sig"], [-5.7, -4.0, "gnd"]]
    return flip_chip(**dict({"own": own, "mirrored": True}, **kw))


def as_raw(smp):
    """A stored SMP read back as a raw reading (labels = (kind, group))."""
    own = [[v[0], v[1], (v[2], v[3])] for v in smp["own"]]
    fac = smp["facing"]
    far = [] if not fac else [[v[0], v[1], (v[2], v[3])] for v in fac["intervals"]]
    kinds = {g["id"]: g["kind"] for g in smp["groups"]}
    raw = {k: smp[k] for k in ("a", "R", "profile", "layers", "eps_sub", "cell")}
    raw["own"], raw["own_label"] = (
        own,
        [v[2] for v in own if v[0] == 0.0 and v[2][0] == "OWN"][0],
    )
    raw["ground"] = [v[2] for v in own + far if kinds[v[2][1]] == "GROUND"]
    raw["facing"] = None if not fac else {"g": fac["g"], "intervals": far}
    return raw


class StoredProblemTest(unittest.TestCase):
    """T-J on the fixture: the stored names are remade by this module (ruling P10AE-R2)."""

    def test_every_stored_sha_is_remade(self):
        rows = stored()
        self.assertEqual(len(rows), 15)
        for row in rows:
            with self.subTest(sha=row["sha"][:12]):
                self.assertEqual(S.sha(S.read(row["smp"])), row["sha"])

    def test_the_canonical_form_read_back_keeps_its_sha(self):
        for row in stored():
            with self.subTest(sha=row["sha"][:12]):
                again = S.canonical(as_raw(row["smp"]))
                self.assertEqual(S.sha(again), row["sha"])
                self.assertEqual(again["version"], S.VERSION_1)

    def test_the_owned_cell_is_remade_from_the_stored_ends(self):
        # known answer (review MINOR-1): each stored cell, from a raw reading given none
        for row in stored():
            with self.subTest(sha=row["sha"][:12]):
                raw = dict(as_raw(row["smp"]), cell=None)
                self.assertEqual(S.canonical(raw)["cell"], row["smp"]["cell"])

    def test_a_one_pm_move_of_one_end_changes_the_sha(self):
        smp = stored()[0]["smp"]
        raw = as_raw(smp)
        edge = [v for v in raw["own"] if v[0] == 0.0][0]
        edge[1] = edge[1] - 1e-6
        self.assertNotEqual(S.sha(S.canonical(raw)), S.sha(smp))

    def test_the_provenance_is_not_in_the_sha(self):
        smp = dict(stored()[0]["smp"], info={"anything": 1})
        self.assertEqual(S.sha(smp), stored()[0]["sha"])


class CanonicalTest(unittest.TestCase):
    def test_mirror_order_and_labels_are_removed(self):
        base = S.sha(S.canonical(flip_chip()))
        mirrored = flip_chip(
            own=[[2.0, 5.7, "g2"], [-2.6, 0.0, "s2"], [-5.7, -4.0, "g2"]],
            own_label="s2",
            ground=["g2"],
            mirrored=True,
            facing={"g": 4.8, "intervals": [[-5.7, 5.7, "g2"]]},
        )
        self.assertEqual(S.sha(S.canonical(mirrored)), base)

    def test_touching_conductors_and_a_missing_edge_are_refused(self):
        with self.assertRaises(S.SMPError):
            S.canonical(flip_chip(own=[[-5.7, 0.0, "gnd"], [0.0, 2.6, "sig"]]))
        with self.assertRaises(S.SMPError):
            S.canonical(flip_chip(own=[[0.5, 2.6, "sig"]]))

    def test_a_facing_sheet_beyond_the_wall_is_dropped(self):
        smp = S.canonical(flip_chip(facing={"g": 5.66, "intervals": [[-5.7, 5.7, "gnd"]]}))
        self.assertIsNone(smp["facing"])
        self.assertTrue(smp["info"]["facing_beyond_wall"])
        self.assertEqual(S.sha(smp), S.sha(S.canonical(flip_chip(facing=None))))

    def test_without_facing_equals_the_problem_read_without_it(self):
        smp = S.canonical(flip_chip())
        self.assertEqual(
            S.sha(S.without_facing(smp)), S.sha(S.canonical(flip_chip(facing=None)))
        )


class Smp2FieldTest(unittest.TestCase):
    """smp-2's fields are written only when not default (W1): smp-1 keeps its bytes."""

    def test_defaults_keep_smp_1(self):
        plain = S.canonical(flip_chip())
        same = S.canonical(flip_chip(kappa=0.0, walls=[]))
        self.assertEqual(S.dumps(same), S.dumps(plain))
        self.assertEqual(plain["version"], S.VERSION_1)

    def test_kappa_makes_smp_2_and_is_rounded_to_the_quantum(self):
        smp = S.canonical(flip_chip(kappa=0.1234564999))
        self.assertEqual(smp["version"], S.VERSION_2)
        self.assertEqual(smp["kappa"], 0.123456)
        self.assertNotEqual(S.sha(smp), S.sha(S.canonical(flip_chip())))
        self.assertEqual(S.canonical(mirrored_chip(kappa=-0.2))["kappa"], -0.2)

    def test_a_wall_in_the_ring_is_kept_and_mirrored(self):
        wall = S.canonical(flip_chip(walls=[["own", -5.0, -1, 20.0]]))
        self.assertEqual(wall["version"], S.VERSION_2)
        self.assertEqual(
            wall["walls"], [["own", -5.0, -1, 5.7]]
        )  # 20 um clamped to the floor
        mirrored = mirrored_chip(walls=[["own", 5.0, 1, 9.0]])
        self.assertEqual(S.sha(S.canonical(mirrored)), S.sha(wall))

    def test_a_wall_within_d_is_no_section_and_one_beyond_the_box_is_dropped(self):
        with self.assertRaises(S.SMPError):
            S.canonical(
                flip_chip(walls=[["own", -4.5, -1, 20.0]])
            )  # D = 2.414 R = 4.587 um
        far = S.canonical(flip_chip(walls=[["own", -5.7, -1, 20.0]]))
        self.assertEqual(far["version"], S.VERSION_1)
        self.assertEqual(far["info"]["walls_beyond"], [["own", -5.7, -1, 20.0]])
        self.assertEqual(S.sha(far), S.sha(S.canonical(flip_chip())))

    def test_two_depths_beyond_the_box_floor_are_one_problem(self):
        a = S.canonical(flip_chip(walls=[["own", 5.0, 1, 20.0]]))
        b = S.canonical(flip_chip(walls=[["own", 5.0, 1, 6.0]]))
        c = S.canonical(flip_chip(walls=[["own", 5.0, 1, 3.0]]))
        self.assertEqual(S.sha(a), S.sha(b))
        self.assertNotEqual(S.sha(a), S.sha(c))

    def test_a_malformed_wall_is_refused(self):
        for w in (["top", 5.0, 1, 1.0], ["own", 5.0, 0, 1.0], ["own", 5.0, 1, 0.0]):
            with self.subTest(wall=w), self.assertRaises(S.SMPError):
                S.canonical(flip_chip(walls=[w]))


STRAIGHT = Drawn(
    "sections2d-test", sloped_wall=False, top_rounding=False, bottom_rounding=False
)


class RefusalTest(unittest.TestCase):
    """PROFILE and WALL by name, never a silent build (note 2.3, 2.4; P10AE-R4, R9, R13)."""

    def test_the_process_of_record_is_buildable(self):
        proc = S.buildable(S.canonical(flip_chip()), STRAIGHT)
        self.assertEqual(proc.profile.sidewall_angle_deg, 90.0)
        self.assertEqual(proc.substrate_permittivity, 11.45)

    def test_an_undrawn_profile_is_refused_profile(self):
        for prof in ({"angle_deg": 80.0}, {"r_top": 0.01}, {"r_bot": 0.01}):
            with self.subTest(profile=prof), self.assertRaises(ProfileRefused) as cm:
                S.buildable(S.canonical(flip_chip(profile=prof)), STRAIGHT)
            self.assertEqual(cm.exception.cause, "PROFILE")

    def test_an_invalid_profile_is_refused_profile(self):
        with self.assertRaises(ProfileRefused):
            S.process(S.canonical(flip_chip(profile={"r_top": 0.2})))  # r_top >= t

    def test_a_reading_without_its_process_is_refused_by_name(self):
        # review MINOR-6: no silent default of R, the profile, the layers or eps_sub
        full = flip_chip()
        for drop in ("R", "profile", "layers", "eps_sub"):
            with self.subTest(drop=drop), self.assertRaises(S.SMPError) as cm:
                S.canonical({k: v for k, v in full.items() if k != drop})
            self.assertIn("no " + drop, str(cm.exception))
        for field in ("profile", "layers"):
            part = dict(full[field])
            first = sorted(part)[0]
            del part[first]
            with self.subTest(drop=first), self.assertRaises(S.SMPError) as cm:
                S.canonical(dict(full, **{field: part}))
            self.assertIn("%s.%s" % (field, first), str(cm.exception))

    def test_an_r_that_is_not_the_profiles_literal_is_refused_not_snapped(self):
        # P10BC-R134, R139 F3: qz would have snapped these to 1.9; nothing is silently altered
        self.assertEqual(S.canonical(flip_chip(R=1.9))["R"], 1.9)
        near = (
            math.nextafter(1.9, 2.0),  # 1.9000000000000001: the 3D lists' own double
            math.nextafter(1.9, 1.0),
            1.9000004,
            19 * 0.1,
            2.0,
        )
        for R in near:
            with self.subTest(R=R), self.assertRaises(S.SMPError) as cm:
                S.canonical(flip_chip(R=R))
            self.assertTrue(str(cm.exception).startswith("MATCHING-RADIUS: "), str(cm.exception))
            self.assertIn(repr(R), str(cm.exception))

    def test_a_flip_chip_whose_chips_differ_is_refused_profile(self):
        for other in (
            {"eps_sub": 9.8},
            {"profile": {"t": 0.2}},
            {"layers": {"SA": [0.003, 4.0]}},
        ):
            fac = dict({"g": 4.8, "intervals": [[-5.7, 5.7, "gnd"]]}, **other)
            with self.subTest(facing=other), self.assertRaises(ProfileRefused):
                S.canonical(flip_chip(facing=fac))
        same = dict({"g": 4.8, "intervals": [[-5.7, 5.7, "gnd"]]}, eps_sub=11.45)
        self.assertEqual(
            S.sha(S.canonical(flip_chip(facing=same))), S.sha(S.canonical(flip_chip()))
        )

    def test_a_far_ring_wall_is_refused_wall_and_a_near_one_served(self):
        """P10AE-R34: N1' passed for the near ring |x_w| < 2.7 R only."""
        near = S.canonical(flip_chip(walls=[["own", 5.0, 1, 20.0]]))
        self.assertEqual(S.buildable(near, STRAIGHT).profile.metal_thickness_um, 0.1)
        smp = S.canonical(flip_chip(walls=[["own", 5.3, 1, 20.0]]))
        with self.assertRaises(S.WallRefused) as cm:
            S.buildable(smp, STRAIGHT)
        self.assertEqual(cm.exception.cause, "WALL")
        self.assertEqual(
            S.buildable(smp, STRAIGHT, wall_served=True).profile.metal_thickness_um, 0.1
        )


class StateTest(unittest.TestCase):
    def test_clipped_box_above_one_third(self):
        R = 1.9
        for kr, want in (
            (0.5, [S.CLIPPED_BOX]),
            (-0.5, [S.CLIPPED_BOX]),
            (0.3, []),
            (1e-4, []),
        ):
            with self.subTest(kappa_R=kr):
                self.assertEqual(S.states(S.canonical(flip_chip(kappa=kr / R))), want)

    def test_a_wall_is_a_named_state(self):
        smp = S.canonical(flip_chip(walls=[["own", 5.0, 1, 20.0]], kappa=0.5 / 1.9))
        self.assertEqual(S.states(smp), [S.CLIPPED_BOX, S.WALL])


class ReadTest(unittest.TestCase):
    def test_unknown_versions_missing_fields_and_misplaced_fields_are_refused(self):
        smp = S.canonical(flip_chip())
        for bad in (
            dict(smp, version="smp-3"),
            dict(smp, kappa=0.1),
            dict(smp, version="smp-2"),
        ):
            with self.subTest(version=bad["version"]), self.assertRaises(S.SMPError):
                S.read(bad)
        with self.assertRaises(S.SMPError):
            S.read({k: v for k, v in smp.items() if k != "cell"})


class RateBoundTest(unittest.TestCase):
    def test_the_rate_bound_is_the_statements_taper_cut(self):
        """P10AE-R36, a known answer: GAMMA_MAX is the statement's 0.071 (SPEC 0.98 S1.48):
        a rim whose ends move at |dx_w / ds| 0.070 is within it, one at 0.072 held."""
        got = [S.rate_cause([[r, -r]]) for r in (0.070, 0.072)]
        self.assertEqual(got, [None, S.WALL_RATE])


if __name__ == "__main__":
    unittest.main()
