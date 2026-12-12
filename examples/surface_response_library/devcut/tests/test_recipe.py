# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""The recipe as constants (C6), the one retry by rule (4.4; M5), another profile refused by name (C3; M10), rule B4's
arithmetic and the levels (4.5), a model that does not build as a NUMBER (4.4, S1.57)."""
import importlib
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build, gates, mesh, recipe  # noqa: E402


def facts(gap, metal=None):
    w = {"width": gap} if gap is not None else None
    return {"planes": [{"narrowest": {"gap": w, "metal": {"width": metal} if metal else None}}]}


class TestConstants(unittest.TestCase):
    def test_no_environment_variable_changes_the_recipe(self):
        with mock.patch.dict(os.environ, {"E6_G7_BAR": "1.0", "BLDCUT_VCZ_RATIO": "off"}):
            importlib.reload(recipe)
            importlib.reload(gates)
            self.assertEqual((gates.G7_BAR_R, recipe.VERTEX_COLUMN_Z_RATIO), (1.12, 16.0))
        self.assertEqual(recipe.RECIPES["base"], (0.01, 0.25, 0.25, 0.5))
        self.assertEqual(recipe.RECIPES["half"], (0.005, 0.125, 0.125, 0.25))
        self.assertNotIn("quarter", recipe.RECIPES)  # replaced by the junction-gap recipe's gapgrade retry (5.3)
        json.dumps(recipe.constants())


class TestRetry(unittest.TestCase):
    def test_the_half_retry_only_when_every_failed_gate_is_g4_or_g7(self):
        for failed in (["G4"], ["G7"], ["G4", "G7"]):
            self.assertEqual(recipe.retry_tag(failed), "half")

    def test_m5_no_retry_after_no_mesh_join_or_a_thin_only_g6(self):
        for failed in (["NO-MESH"], ["JOIN"], ["G6"], ["G4", "G6"], ["G7", "G8"], ["TIMEOUT"], ["GATE-ERROR"],
                       ["CUT-DOMAIN"], []):
            self.assertIsNone(recipe.retry_tag(failed), failed)


class TestProfile(unittest.TestCase):
    def test_the_profile_of_record_passes(self):
        recipe.check_profile([0.1, 0.05, 90.0, 0.0, 0.0])

    def test_m10_another_profile_is_refused_by_name_and_nothing_is_meshed(self):
        with self.assertRaisesRegex(recipe.ProfileRefused, "PROFILE"):
            recipe.check_profile([0.2, 0.05, 90.0, 0.0, 0.0])
        with tempfile.TemporaryDirectory() as d:
            rec = build.build_model(d, 1.9, "PLAIN", [0.1, 0.05, 85.0, 0.0, 0.0])
            self.assertFalse(rec["built"])
            self.assertEqual((rec["number"]["reason"], rec["number"]["word"]), ("STAMP", "PROFILE"))
            self.assertEqual(sorted(os.listdir(d)), ["build.json"])


class TestNumbers(unittest.TestCase):
    def test_rule_b4_and_the_levels(self):
        self.assertEqual(recipe.numbers(facts(None), "base"), (0.01, 0.25, 0.25, 0.5))
        self.assertEqual(recipe.numbers(facts(0.3), "base"), (0.01, 0.25, 0.25 / 0.25 * 0.3 / 3.0, 0.5))
        self.assertEqual(recipe.numbers(facts(0.9, 0.6), "half")[2], 0.125 / 0.25 * 0.6 / 3.0)
        # the junction gap 0.123 um: x / 3 and x * (1 / 3) differ in the last bit here (they do not at 0.3 and 0.6)
        self.assertEqual(recipe.numbers(facts(0.123), "base")[2], 0.25 / 0.25 * 0.123 / 3.0)
        self.assertEqual(recipe.level_numbers((0.01, 0.25, 0.1, 0.5), "cr2"), (0.005, 0.25, 0.1, 0.5))
        self.assertEqual(recipe.level_numbers((0.01, 0.25, 0.1, 0.5), "cr4"), (0.0025, 0.25, 0.1, 0.5))


def attempt(tag, failed):
    return {"tag": tag, "gates": {"pass": not failed, "failed": failed}}


class TestCauses(unittest.TestCase):
    def test_a_failed_retry_is_a_number_with_its_chain(self):
        rec = {"base": {"final": "FAIL", "attempts": [attempt("base", ["G7"]), attempt("half", ["G8"])]}, "levels": []}
        n = build.number(rec, "single vertex")
        self.assertEqual((n["reason"], n["word"], n["cause"]), ("MESH-GATE", "G8", "r:G8(after half)"))
        self.assertEqual(n["cause_chain"], "r:G7 -> half:G8")

    def test_the_reason_words(self):
        def reason(failed):
            return build.number({"base": {"final": "FAIL", "attempts": [attempt("base", failed)]}, "levels": []}, "k")
        self.assertEqual(reason(["G5"])["reason"], "CONDUCTORS")
        self.assertEqual(reason(["G6", "G7"])["reason"], "MESH-GATE")
        self.assertEqual(reason(["NO-MESH"])["reason"], "NOT-BUILT")
        self.assertEqual(build.number({"error": "x", "levels": []}, "k")["reason"], "NOT-BUILT")

    def test_a_failed_level_ends_the_model_and_a_built_one_is_no_number(self):
        ok = {"base": {"final": "PASS", "final_tag": "base", "attempts": [attempt("base", [])]}}
        n = build.number(dict(ok, levels=[attempt("cr2", ["G1"]), attempt("cr4", [])]), "compound")
        self.assertEqual((n["cause"], n["cause_chain"]), ("cr2:G1", "r:PASS -> cr2:G1"))
        self.assertIsNone(build.number(dict(ok, levels=[attempt("cr2", [])]), "compound"))

    def test_a_stopped_job_keeps_its_word(self):  # MINOR-1: a timeout or a dead worker is not NO-MESH
        for st in ("TIMEOUT", "WORKER-DIED"):
            w = mock.Mock(far=None)   # the far recipe: none (mesh.Worker's default)
            w.job.return_value = st
            with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh.gates, "main") as g:
                a = mesh.attempt(w, None, d, "base", (0.01, 0.25, 0.25, 0.5), 1.9)
            g.assert_not_called()
            self.assertEqual(a["gates"], {"pass": False, "failed": [st]})
            n = build.number({"base": {"final": "FAIL", "attempts": [a]}, "levels": []}, "k")
            self.assertEqual((n["reason"], n["word"], n["cause"]), ("NOT-BUILT", st, "r:" + st))


if __name__ == "__main__":
    unittest.main()
