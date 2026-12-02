# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit/stamps.py: the stamps' field names, their reading back and the refusal STAMP."""

import json
import re
import unittest
from pathlib import Path

import numpy as np

from limit import convergence, exponents, stamps
from limit.profile import PROCESS_OF_RECORD, Layer, Process, Profile, ProfileRefused

REPO = Path(__file__).resolve().parents[4]
READER = REPO / "palace" / "models" / "surfaceresponseoperator.cpp"


def planted_record(eps_conv=0.01):
    """A convergence record of a geometric ladder r = 0.5 (every type converged)."""
    e = [np.array([1.0 - 0.01 * 0.5**k]) for k in range(3)] + [np.array([0.99])]
    return convergence.model_record(
        {t: e for t in ("SA", "MS", "MA")}, 4, 0.001, 0.002, eps_conv
    )


class FieldsTest(unittest.TestCase):
    def test_the_fabrication_keys_are_the_ones_palace_reads(self):
        source = READER.read_text()
        read = set(re.findall(r'\{"(\w+)", FabricationValue\("\w+"\)\}', source))
        self.assertEqual(read, set(stamps.fabrication_field(PROCESS_OF_RECORD)))
        self.assertIn('"%s"' % stamps.SIDEWALL_ALIAS, source)

    def test_the_process_of_record_in_fields(self):
        self.assertEqual(
            stamps.fabrication_field(PROCESS_OF_RECORD),
            {
                "MetalThickness": 0.1,
                "OveretchDepth": 0.05,
                "SidewallAngle": 90.0,
                "TopRoundingRadius": 0.0,
                "BottomRoundingRadius": 0.0,
                "SubstratePermittivity": 11.45,
            },
        )
        self.assertEqual(
            stamps.layers_field(PROCESS_OF_RECORD),
            {"SA": [0.002, 4.0], "MS": [0.002, 11.45], "MA": [0.002, 10.0]},
        )

    def test_fields_read_back_to_the_same_process_through_json(self):
        p = Process(
            Profile(0.2, 0.03, 80.0, 0.01, 0.02),
            11.7,
            {"SA": Layer(0.003, 4.5), "MS": Layer(0.001, 11.7), "MA": Layer(0.002, 9.0)},
        )
        fab = json.loads(json.dumps(stamps.fabrication_field(p)))
        layers = json.loads(json.dumps(stamps.layers_field(p)))
        self.assertEqual(stamps.process_from_fields(fab, layers), p)

    def test_the_sidewall_alias_is_read(self):
        # At 80 deg, so that a reader ignoring the alias' value (taking 90) fails.
        p = Process(
            Profile(0.1, 0.05, 80.0, 0.0, 0.0),
            PROCESS_OF_RECORD.substrate_permittivity,
            dict(PROCESS_OF_RECORD.layers),
        )
        fab = stamps.fabrication_field(p)
        fab[stamps.SIDEWALL_ALIAS] = fab.pop("SidewallAngle")
        got = stamps.process_from_fields(fab, stamps.layers_field(p))
        self.assertEqual(got.profile.sidewall_angle_deg, 80.0)
        self.assertEqual(got, p)

    def test_a_missing_or_unknown_field_is_refused(self):
        layers = stamps.layers_field(PROCESS_OF_RECORD)
        for change, word in (
            (lambda f: f.pop("OveretchDepth"), "missing ['OveretchDepth']"),
            (lambda f: f.pop("SubstratePermittivity"), "missing ['SubstratePermittivity']"),
            (lambda f: f.update(LengthUnit="um"), "unknown ['LengthUnit']"),
        ):
            fab = stamps.fabrication_field(PROCESS_OF_RECORD)
            change(fab)
            with self.subTest(word=word):
                with self.assertRaises(stamps.StampRefused) as ctx:
                    stamps.process_from_fields(fab, layers)
                self.assertEqual(ctx.exception.cause, "STAMP")
                self.assertIn(word, str(ctx.exception))
        fab = stamps.fabrication_field(PROCESS_OF_RECORD)
        with self.assertRaises(stamps.StampRefused):
            stamps.process_from_fields(fab, {"SA": [0.002, 4.0]})

    def test_a_stored_value_outside_the_ranges_is_refused_as_profile(self):
        fab = dict(stamps.fabrication_field(PROCESS_OF_RECORD), SidewallAngle=95.0)
        with self.assertRaises(ProfileRefused):
            stamps.process_from_fields(fab, stamps.layers_field(PROCESS_OF_RECORD))


class EntryTest(unittest.TestCase):
    def entry(self, process=PROCESS_OF_RECORD, thin_leg="meshed", form="THEORY"):
        return stamps.entry_stamps(
            process,
            limit_form=form,
            levels_um={"THEORY": [0.002, 0.001], "NONE": [0.001]}[form],
            rates=exponents.type_rates(process),
            convergence=planted_record(),
            check=None,
            thin_leg=thin_leg,
            builder={"gmsh": "4.15.2"},
        )

    def test_an_entry_carries_the_process_the_thin_leg_and_the_builder(self):
        e = self.entry(thin_leg="solved")
        self.assertEqual(e["Fabrication"], stamps.fabrication_field(PROCESS_OF_RECORD))
        self.assertEqual(e["Layers"], stamps.layers_field(PROCESS_OF_RECORD))
        self.assertEqual(e["ThinLeg"], "solved")
        self.assertEqual(e["Builder"], {"gmsh": "4.15.2"})
        self.assertEqual(json.loads(json.dumps(e)), e)

    def test_the_thin_leg_option_is_one_of_two(self):
        for bad in ("", "none", None, True):
            with self.subTest(bad=bad):
                with self.assertRaises(stamps.StampRefused):
                    self.entry(thin_leg=bad)

    def test_the_library_wide_stamps(self):
        self.assertEqual(
            stamps.LIBRARY_WIDE,
            ("Fabrication", "Layers", "LimitForm", "Exponents", "ConvergenceBar"),
        )
        lib = stamps.library_stamps(self.entry())
        self.assertEqual(
            sorted(lib),
            ["ConvergenceBar", "Exponents", "Fabrication", "Layers", "LimitForm"],
        )
        with self.assertRaises(stamps.StampRefused):
            stamps.library_stamps({"Fabrication": {}})

    def test_an_entry_stamped_otherwise_than_its_library_is_refused(self):
        library = stamps.library_stamps(self.entry())
        same = self.entry(thin_leg="solved")
        self.assertIs(stamps.refuse_other_library(same, library), same)
        other = self.entry(
            Process(
                Profile(0.1, 0.05, 80.0, 0.0, 0.0),
                PROCESS_OF_RECORD.substrate_permittivity,
                dict(PROCESS_OF_RECORD.layers),
            )
        )
        with self.assertRaises(stamps.StampRefused) as ctx:
            stamps.refuse_other_library(other, library)
        self.assertEqual(ctx.exception.cause, "STAMP")
        self.assertIn("differs from its library in Fabrication", str(ctx.exception))
        layered = self.entry(
            Process(
                PROCESS_OF_RECORD.profile,
                11.45,
                dict(PROCESS_OF_RECORD.layers, SA=Layer(0.002, 5.0)),
            )
        )
        with self.assertRaises(stamps.StampRefused) as ctx:
            stamps.refuse_other_library(layered, library)
        self.assertIn("in Layers", str(ctx.exception))


class FormStampTest(unittest.TestCase):
    entry = EntryTest.entry

    def test_the_form_the_levels_and_the_exponents_are_stamped(self):
        e = self.entry()
        self.assertEqual(e["LimitForm"], "THEORY")
        self.assertEqual(e["Levels"], [0.002, 0.001])
        rates = exponents.type_rates(PROCESS_OF_RECORD)
        self.assertEqual(e["Exponents"]["SA"], {"Rate": rates["SA"][0], "Point": "foot"})
        self.assertEqual(e["Exponents"]["MA"]["Point"], "top")
        self.assertEqual(json.loads(json.dumps(e)), e)

    def test_an_entry_of_another_form_is_refused_at_publish(self):
        library = stamps.library_stamps(self.entry())
        with self.assertRaises(stamps.StampRefused) as ctx:
            stamps.refuse_other_library(self.entry(form="NONE"), library)
        self.assertIn("differs from its library in LimitForm", str(ctx.exception))

    def test_an_unknown_form_or_a_wrong_ladder_is_refused(self):
        with self.assertRaises(stamps.StampRefused):
            stamps.entry_stamps(
                PROCESS_OF_RECORD,
                limit_form="THEORY-ONE",
                levels_um=[0.002, 0.001],
                rates=exponents.type_rates(PROCESS_OF_RECORD),
                convergence=planted_record(),
                check=None,
                thin_leg="meshed",
                builder={},
            )
        with self.assertRaises(ValueError):
            stamps.entry_stamps(
                PROCESS_OF_RECORD,
                limit_form="THEORY",
                levels_um=[0.002, 0.0005],
                rates=exponents.type_rates(PROCESS_OF_RECORD),
                convergence=planted_record(),
                check=None,
                thin_leg="meshed",
                builder={},
            )


class ExponentStampTest(unittest.TestCase):
    """A wrong exponent handed to the stamps is refused (code review MAJOR-1)."""

    def stamp(self, rates):
        return stamps.entry_stamps(
            PROCESS_OF_RECORD,
            limit_form="THEORY",
            levels_um=[0.002, 0.001],
            rates=rates,
            convergence=planted_record(),
            check=None,
            thin_leg="meshed",
            builder={},
        )

    def assert_refused(self, rates, types):
        with self.assertRaises(stamps.StampRefused) as ctx:
            self.stamp(rates)
        self.assertEqual(ctx.exception.cause, "STAMP")
        self.assertIn(
            "Exponents differ from the profile's in %s:" % types, str(ctx.exception)
        )

    def test_the_offline_lanes_constants_are_refused(self):
        # The offline section builder's 0.449 / 0.743 / 1/3 against the profile's own at
        # 90 deg (0.448571 / 0.743102 / 1/3).
        own = exponents.type_rates(PROCESS_OF_RECORD)
        self.assert_refused(dict(own, SA=(0.449, "foot")), "SA")
        offline = {"SA": (0.449, "foot"), "MS": (0.743, "triple"), "MA": (1 / 3, "top")}
        self.assert_refused(offline, "SA, MS")

    def test_sa_and_ma_swapped_are_refused(self):
        own = exponents.type_rates(PROCESS_OF_RECORD)
        self.assert_refused(dict(own, SA=own["MA"], MA=own["SA"]), "SA, MA")

    def test_the_tolerance_the_point_and_the_form_of_a_rate(self):
        own = exponents.type_rates(PROCESS_OF_RECORD)
        sa, point = own["SA"]
        self.assertEqual(
            self.stamp(dict(own, SA=(sa + 5e-13, point)))["LimitForm"], "THEORY"
        )
        self.assert_refused(dict(own, SA=(sa + 2e-12, point)), "SA")
        self.assert_refused(dict(own, SA=(sa, "triple")), "SA")
        self.assert_refused(exponents.exponents(PROCESS_OF_RECORD), "SA, MS, MA")

    def test_an_entry_whose_exponents_differ_from_its_librarys_is_refused(self):
        entry = self.stamp(exponents.type_rates(PROCESS_OF_RECORD))
        near = json.loads(json.dumps(stamps.library_stamps(entry)))
        near["Exponents"]["SA"]["Rate"] += 5e-13
        self.assertIs(stamps.refuse_other_library(entry, near), entry)
        far = json.loads(json.dumps(near))
        far["Exponents"]["SA"]["Rate"] = 0.449
        with self.assertRaises(stamps.StampRefused) as ctx:
            stamps.refuse_other_library(entry, far)
        self.assertIn("differs from its library in Exponents", str(ctx.exception))
        del far["Exponents"]["MA"]
        with self.assertRaises(stamps.StampRefused):
            stamps.refuse_other_library(entry, far)


if __name__ == "__main__":
    unittest.main()
