# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit/profile.py: the profile's ranges, the process of record, the refusals PROFILE."""

import dataclasses
import unittest

from limit.profile import (
    PROCESS_OF_RECORD,
    Drawn,
    Layer,
    Process,
    Profile,
    ProfileRefused,
    one_process,
    refuse_undrawn,
)

LAYERS = {"SA": Layer(0.002, 4.0), "MS": Layer(0.002, 11.45), "MA": Layer(0.002, 10.0)}
SHARP_ONLY = Drawn(
    "vertical-sharp", sloped_wall=False, top_rounding=False, bottom_rounding=False
)


def profile(**kw):
    args = dict(
        metal_thickness_um=0.1,
        overetch_depth_um=0.05,
        sidewall_angle_deg=90.0,
        top_rounding_radius_um=0.0,
        bottom_rounding_radius_um=0.0,
    )
    args.update(kw)
    return Profile(**args)


class ProfileRangeTest(unittest.TestCase):
    def test_process_of_record(self):
        p = PROCESS_OF_RECORD
        self.assertEqual(p.profile, Profile(0.1, 0.05, 90.0, 0.0, 0.0))
        self.assertEqual(p.substrate_permittivity, 11.45)
        self.assertEqual(p.layer("SA"), Layer(0.002, 4.0))
        self.assertEqual(p.layer("MS"), Layer(0.002, 11.45))
        self.assertEqual(p.layer("MA"), Layer(0.002, 10.0))
        self.assertTrue(p.profile.vertical and p.profile.sharp)

    def test_rows_inside_the_corner_coupon_ranges_are_taken(self):
        for kw in (
            dict(sidewall_angle_deg=90.0),
            dict(sidewall_angle_deg=1e-3),
            dict(sidewall_angle_deg=80.0, top_rounding_radius_um=0.01),
            dict(top_rounding_radius_um=0.0999),
            dict(bottom_rounding_radius_um=0.05),
            dict(overetch_depth_um=0.0),
            dict(metal_thickness_um=1e-3, top_rounding_radius_um=0.0),
        ):
            with self.subTest(kw=kw):
                self.assertIsInstance(profile(**kw), Profile)

    def test_rows_outside_the_ranges_are_refused_by_name(self):
        for kw, word in (
            (dict(sidewall_angle_deg=90.0001), "sidewall_angle_deg"),
            (dict(sidewall_angle_deg=0.0), "sidewall_angle_deg"),
            (dict(sidewall_angle_deg=-80.0), "sidewall_angle_deg"),
            (dict(metal_thickness_um=0.0), "metal_thickness_um"),
            (dict(overetch_depth_um=-1e-9), "overetch_depth_um"),
            (dict(top_rounding_radius_um=0.1), "top_rounding_radius_um"),
            (dict(top_rounding_radius_um=-1e-9), "top_rounding_radius_um"),
            (dict(bottom_rounding_radius_um=0.0501), "bottom_rounding_radius_um"),
            (
                dict(overetch_depth_um=0.0, bottom_rounding_radius_um=1e-6),
                "bottom_rounding",
            ),
            (dict(sidewall_angle_deg=float("nan")), "finite"),
            (dict(metal_thickness_um=float("inf")), "finite"),
            (dict(metal_thickness_um=True), "number"),
            (dict(overetch_depth_um="0.05"), "number"),
        ):
            with self.subTest(kw=kw):
                with self.assertRaises(ProfileRefused) as ctx:
                    profile(**kw)
                self.assertEqual(ctx.exception.cause, "PROFILE")
                self.assertIn(word, str(ctx.exception))
                self.assertTrue(str(ctx.exception).startswith("PROFILE: "))

    def test_a_profile_is_frozen(self):
        p = profile()
        with self.assertRaises(dataclasses.FrozenInstanceError):
            p.sidewall_angle_deg = 80.0

    def test_integers_are_stored_as_floats(self):
        p = profile(sidewall_angle_deg=90, top_rounding_radius_um=0)
        self.assertIs(type(p.sidewall_angle_deg), float)
        self.assertEqual(p, profile())


class ProcessTest(unittest.TestCase):
    def test_layers_are_named_exactly(self):
        with self.assertRaises(ProfileRefused) as ctx:
            Process(profile(), 11.45, {"SA": LAYERS["SA"], "MS": LAYERS["MS"]})
        self.assertIn("layers must name exactly", str(ctx.exception))
        with self.assertRaises(ProfileRefused):
            Process(profile(), 11.45, dict(LAYERS, XX=Layer(0.002, 1.0)))
        with self.assertRaises(ProfileRefused):
            Process(profile(), 11.45, dict(LAYERS, MA=(0.002, 10.0)))

    def test_layer_and_substrate_values(self):
        for bad in ((0.0, 4.0), (0.002, 0.0), (0.002, float("nan"))):
            with self.subTest(bad=bad):
                with self.assertRaises(ProfileRefused):
                    Layer(*bad)
        with self.assertRaises(ProfileRefused) as ctx:
            Process(profile(), 0.5, LAYERS)
        self.assertIn("substrate_permittivity", str(ctx.exception))
        with self.assertRaises(ProfileRefused):
            Process(None, 11.45, LAYERS)

    def test_a_substrate_of_permittivity_1_or_less_is_refused_by_name(self):
        # At 1 the etch foot has no singular root: refused here, not a bare ValueError later.
        for eps in (1, 1.0, 0.999, 0.0, -11.45):
            with self.subTest(eps=eps):
                with self.assertRaises(ProfileRefused) as ctx:
                    Process(profile(), eps, LAYERS)
                self.assertEqual(ctx.exception.cause, "PROFILE")
                self.assertIn("substrate_permittivity must exceed 1", str(ctx.exception))
        self.assertEqual(Process(profile(), 1.0001, LAYERS).substrate_permittivity, 1.0001)

    def test_layers_are_ordered_and_comparable(self):
        a = Process(profile(), 11.45, LAYERS)
        b = Process(profile(), 11.45, dict(reversed(list(LAYERS.items()))))
        self.assertEqual(a, b)
        self.assertEqual(a, PROCESS_OF_RECORD)
        self.assertEqual([k for k, _ in a.layers], ["SA", "MS", "MA"])


class RefusalTest(unittest.TestCase):
    def process(self, **kw):
        return Process(profile(**kw), 11.45, LAYERS)

    def test_a_drawn_profile_is_returned(self):
        p = self.process()
        self.assertIs(refuse_undrawn(p, SHARP_ONLY), p)
        every = Drawn("every", sloped_wall=True, top_rounding=True, bottom_rounding=True)
        q = self.process(sidewall_angle_deg=80.0, top_rounding_radius_um=0.01)
        self.assertIs(refuse_undrawn(q, every), q)

    def test_an_undrawn_profile_is_refused_by_name(self):
        for kw, word in (
            (dict(sidewall_angle_deg=80.0), "SidewallAngle 80.0 deg"),
            (dict(top_rounding_radius_um=0.01), "TopRoundingRadius 0.01 um"),
            (dict(bottom_rounding_radius_um=0.01), "BottomRoundingRadius 0.01 um"),
        ):
            with self.subTest(kw=kw):
                with self.assertRaises(ProfileRefused) as ctx:
                    refuse_undrawn(self.process(**kw), SHARP_ONLY)
                self.assertEqual(ctx.exception.cause, "PROFILE")
                self.assertIn(
                    "the builder vertical-sharp does not draw " + word, str(ctx.exception)
                )

    def test_every_undrawn_parameter_is_named(self):
        q = self.process(sidewall_angle_deg=85.0, bottom_rounding_radius_um=0.02)
        slope = Drawn(
            "slope-only", sloped_wall=True, top_rounding=False, bottom_rounding=False
        )
        with self.assertRaises(ProfileRefused) as ctx:
            refuse_undrawn(q, SHARP_ONLY)
        self.assertIn("SidewallAngle", str(ctx.exception))
        self.assertIn("BottomRoundingRadius", str(ctx.exception))
        with self.assertRaises(ProfileRefused) as ctx:
            refuse_undrawn(q, slope)
        self.assertNotIn("SidewallAngle", str(ctx.exception))

    def test_a_flip_chip_whose_chips_differ_is_refused_by_name(self):
        own = self.process()
        self.assertIs(one_process(own, self.process()), own)
        cases = (
            (Process(profile(), 11.7, LAYERS), "substrate_permittivity"),
            (self.process(metal_thickness_um=0.2), "profile"),
            (Process(profile(), 11.45, dict(LAYERS, MA=Layer(0.003, 10.0))), "layers"),
        )
        for facing, word in cases:
            with self.subTest(word=word):
                with self.assertRaises(ProfileRefused) as ctx:
                    one_process(own, facing)
                self.assertEqual(ctx.exception.cause, "PROFILE")
                self.assertIn(
                    "the two chips of the flip chip differ in " + word, str(ctx.exception)
                )


if __name__ == "__main__":
    unittest.main()
