# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

import hashlib
import json
import os
import platform
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

from devcut.entry import RULE_VERSION
from limit import exponents as LE
from sections2d import build as B
from sections2d import drive as DV
from sections2d import gates2d as GT
from sections2d import mesh2d as MH
from sections2d import smp as S
from sections2d import store as ST
from sections2d.tests.test_mesh2d import needs_gmsh
from sections2d.tests.test_smp import of_record

FAKE = os.path.join(os.path.dirname(__file__), "fake_palace.py")
LEVELS = (0.008, 0.004)  # coarse levels: the tests mesh in seconds


def chip(**kw):
    raw = {
        "own": [[-5.7, -2.0, "gnd"], [0.0, 2.6, "sig"], [4.0, 5.7, "gnd"]],
        "own_label": "sig",
        "ground": ["gnd"],
        "facing": {"g": 4.8, "intervals": [[-5.7, -1.0, "gnd"], [1.5, 5.7, "gnd"]]},
    }
    raw.update(kw)
    return S.canonical(of_record(raw))


def fake_build(smp, env=None, timeout_s=60.0, **recipe):
    """(the build record, its arrays) of a build on the planted Palace (fake_palace.py): a VERSION-1 build unless the
    recipe asks entry_version 2 (P10BC-R142: the default moved to 2; these planted builds mean 1)."""
    palace = B.Palace("planted", (sys.executable, "-B", FAKE), None, 1, timeout_s)
    recipe = B.Recipe(**dict({"levels_um": LEVELS, "K": 4, "entry_version": 1}, **recipe))
    with tempfile.TemporaryDirectory() as out, mock.patch.dict(os.environ, env or {}):
        rec = B.build(smp, out, recipe, palace)
        path = os.path.join(out, "build.npz")
        arr = dict(np.load(path)) if os.path.exists(path) else None
        with open(os.path.join(out, "build-record.json")) as f:
            assert json.load(f) == json.loads(json.dumps(rec))
    return rec, arr


@needs_gmsh
class PlantedBuildTest(unittest.TestCase):
    """The build's legs, record, served form and stamps on the planted Palace."""

    def test_the_palace_binary_is_recorded_by_its_sha256(self):
        with tempfile.TemporaryDirectory() as out:
            os.makedirs(os.path.join(out, "post-a"))
            with open(os.path.join(out, "post-a", "palace.json"), "w") as f:
                json.dump({"GitTag": "v0-g1"}, f)
            got = B.palace_identity(B.Palace(FAKE), out)
        with open(FAKE, "rb") as f:
            sha = hashlib.sha256(f.read()).hexdigest()
        want = {"binary": FAKE, "sha256": sha, "GitTag": "v0-g1", "image": None, "launcher": "mpirun -n"}
        self.assertEqual(got, dict(want, cpu_part=B.cpu_part()))

    def test_the_image_stamp_the_launch_form_and_the_cpu_part_are_recorded(self):
        # B5: --image NAME:SHA256 beside the binary (inside an image the binary's sha is null);
        # B7: the launch form the harness passes; B6: the CPU part of /proc/cpuinfo
        sha = "0123456789abcdef" * 4
        form = ("env", "-u", "LD_LIBRARY_PATH", "apptainer", "exec", "pin.sif", "/opt/view/bin/mpirun", "-n")
        palace = B.Palace("/opt/view/bin/palace-arm64.bin", form, None, 4, 60.0, "pin-19:" + sha)
        with tempfile.TemporaryDirectory() as out:
            got = B.palace_identity(palace, out)
            cpuinfo = os.path.join(out, "cpuinfo")
            with open(cpuinfo, "w") as f:
                f.write("processor\t: 0\nCPU implementer\t: 0x41\nCPU part\t: 0xd4f\n\nCPU part\t: 0xd40\n")
            self.assertEqual(B.cpu_part(cpuinfo), "0xd4f")
            self.assertIsNone(B.cpu_part(os.path.join(out, "none")))
        self.assertEqual((got["sha256"], got["image"]), (None, {"name": "pin-19", "sha256": sha}))
        self.assertEqual(got["launcher"], " ".join(form))
        for bad in ("pin-19", "pin-19:" + sha[:63], ":" + sha, "pin-19:" + sha.upper()):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                B.image_stamp(bad)

    def test_theory_check_records_the_third_level_check_ma_two_term(self):
        """NL-R8 (b): a THEORY+CHECK build at three levels: its convergence record (records/convergence.json) holds
        the third-level check, MA by the two-term form (REPORTED, failing nothing); the stamp's Check says so."""
        levels = (2 * LEVELS[0],) + tuple(LEVELS)
        rec, _ = fake_build(chip(), limit_form="THEORY+CHECK", levels_um=levels)
        chk = rec["attempts"][-1]["convergence"]["third_level_check"]
        self.assertEqual((rec["status"], chk["MA"]["form"], chk["MA"]["pass"]), ("BUILT", "TWO-TERM", None))
        self.assertEqual(rec["stamps"]["Check"]["MA"]["State"], "REPORTED")

    def test_a_converged_build_is_built_served_and_stamped(self):
        rec, arr = fake_build(chip())
        self.assertEqual(
            (rec["status"], rec["causes"], len(rec["attempts"])), ("BUILT", [], 1)
        )
        legs = rec["attempts"][0]["legs"]
        self.assertEqual([lg["tag"] for lg in legs], ["thick-8nm", "thick-4nm", "thin-8nm"])
        self.assertEqual([len(lg["solves"]) for lg in legs], [1, 3, 0])
        self.assertEqual(legs[2]["status"], "MESHED")
        kept = [
            "post-thick-4nm/domain-response-matrix.csv",
            "post-thick-4nm/palace.json",
            "post-thick-4nm/surface-response-matrix.csv",
        ]
        self.assertEqual(
            legs[1]["solves"][0]["records"], kept + ["thick-4nm.json", "thick-4nm.log"]
        )
        # review MINOR-2: the record names the Palace that ran and the platform
        palace = {"binary": "planted", "sha256": None, "GitTag": "planted-fake", "image": None}
        palace.update(launcher=" ".join((sys.executable, "-B", FAKE)), cpu_part=B.cpu_part())
        self.assertEqual((rec["palace"], rec["platform"]), (palace, platform.platform()))
        self.assertEqual(rec["stamps"]["LimitForm"], "THEORY")
        self.assertEqual(rec["stamps"]["Levels"], list(LEVELS))
        self.assertEqual(rec["stamps"]["ThinLeg"], "meshed")
        a = LE.exponents(S.process(chip()))["SA"]
        q8, q4 = arr["SA@8nm"][:5, :5], arr["SA@4nm"][:5, :5]
        np.testing.assert_allclose(
            arr["SA@served"], q4 + (q4 - q8) / (2.0**a - 1.0), rtol=1e-15
        )
        self.assertIn("MA@4nm-p5", arr)
        self.assertEqual(
            arr["SA@served"].shape, (5, 5)
        )  # one lift (the strip) + K = 4 modes
        q = arr["SA@4nm"]  # F4: Palace's rows 1, 2 (the checks) split off: the planted form
        m = len(q)  # of fake_palace.py over the m other sources: E (I + J / (4 m))
        np.testing.assert_allclose(q, q[0, 1] * (1 + 4 * m * np.eye(m)), rtol=1e-12)

    def test_each_check_drive_holds_at_1_V_the_lifts_it_weighs_1(self):
        """SCH-R49: CHECK and CHECK2 hold at 1 V the lift groups their row of C weighs 1
        (lift j's pair (1, 1), (1, 0), (0, 1) by j mod 3; a mode row never)."""
        two = chip(own=[[-5.7, -2.0, "gnd"], [0.0, 2.6, "sig"], [4.0, 5.7, "oth"]])
        n, K = 4, 3
        kn = {"xy": np.c_[np.arange(n, dtype=float), np.zeros(n)]}
        for smp, want in ((chip(), [[1], [1]]), (two, [[1, 2], [1]])):
            order = DV.group_order(smp)
            lift = {g: np.zeros(n) for g in order[1:]}
            with tempfile.TemporaryDirectory() as tmp:
                src = B.write_sources(smp, kn, lift, np.zeros((n, K)), tmp)
            held = [[order.index(g) for g in h] for _, h in src[:2]]
            self.assertEqual(held, want)

    def test_a_refused_record_takes_one_retry_then_convergence(self):
        rec, arr = fake_build(chip(), {"FAKE_PALACE_Q": "0.9"})
        self.assertEqual(
            (rec["status"], rec["causes"], len(rec["attempts"])),
            ("NOT BUILT", ["CONVERGENCE"], 2),
        )
        self.assertEqual(rec["attempts"][0]["convergence"]["refused_types"], ["SA", "MS"])
        self.assertNotIn("SA@served", arr)

    def test_the_retry_halves_the_levels_and_the_growth(self):
        rec, _ = fake_build(
            chip(),
            {
                "FAKE_PALACE_Q": "0.9",
                "FAKE_PALACE_Q_FINE": "0.1",
                "FAKE_PALACE_FINE_BELOW": "0.003",
            },
        )
        self.assertEqual((rec["status"], len(rec["attempts"])), ("BUILT", 2))
        retry = rec["attempts"][1]
        self.assertEqual(
            (retry["levels_um"], retry["growth"]), ([0.004, 0.002], MH.GROWTH / 2)
        )
        self.assertEqual(rec["stamps"]["Levels"], [0.004, 0.002])

    def test_a_run_ended_by_a_signal_is_run_again_once(self):
        rec, _ = fake_build(chip(), {"FAKE_PALACE_END": "signal-once"})
        self.assertEqual(rec["status"], "BUILT")
        first = rec["attempts"][0]["legs"][0]["solves"][0]
        self.assertEqual(first["signal_end"]["rc"], 139)

    def test_the_ends_of_a_run_are_named_causes(self):
        for end, cause in (
            ("signal", "SIGNAL-TWICE"),
            ("fail", "SOLVE"),
            ("sleep", "LIMIT"),
        ):
            with self.subTest(end=end):
                rec, _ = fake_build(chip(), {"FAKE_PALACE_END": end}, timeout_s=2.0)
                self.assertEqual((rec["status"], rec["causes"]), ("NOT BUILT", [cause]))
                self.assertEqual(len(rec["attempts"]), 1)  # no retry for a solve's end

    def test_a_run_that_never_started_palace_is_launch_and_the_build_not_run(self):
        # B3 (SS-R3): a launcher that does not exist; one that ends before Palace (255, no
        # palace.json: the image's mpirun not found) -> LAUNCH at once (no signal re-run, no
        # retry), status NOT-RUN, no build.npz; the entry writer refuses it, nothing stored
        ends = (
            ("missing", ("/nonexistent/mpirun", "-n"), {}, None),
            ("before-palace", (sys.executable, "-B", FAKE), {"FAKE_PALACE_END": "launch"}, 255),
        )
        library = ST.Library("THEORY", LEVELS, RULE_VERSION, entry_version=1)
        for name, launcher, env, rc in ends:
            with self.subTest(name), tempfile.TemporaryDirectory() as tmp, mock.patch.dict(
                os.environ, env
            ):
                out, store = os.path.join(tmp, "work"), os.path.join(tmp, "store")
                palace = B.Palace("planted", launcher, None, 1, 60.0)
                rec = B.build(chip(), out, B.Recipe(levels_um=LEVELS, K=4, entry_version=1), palace)
                self.assertEqual((rec["status"], rec["causes"]), ("NOT-RUN", ["LAUNCH"]))
                self.assertFalse(os.path.exists(os.path.join(out, "build.npz")))
                self.assertEqual(len(rec["attempts"]), 1)
                legs = rec["attempts"][0]["legs"]
                self.assertEqual([len(legs), len(legs[0]["solves"])], [1, 1])
                sv = legs[0]["solves"][0]
                self.assertNotIn("signal_end", sv)
                self.assertEqual((sv["palace_rc"], sv["status"]), (rc, "NOT-RUN"))
                line, row = ST.write_build(store, out, library, 0)
                self.assertEqual((line, row), ("ENTRY REFUSED-INPUT - - (NOT-RUN)", None))
                self.assertFalse(os.path.exists(store))
        self.assertNotIn("LAUNCH", B.CAUSES)  # not a NOT BUILT cause: the list unchanged
    def test_the_thin_leg_is_solved_under_its_option(self):
        rec, arr = fake_build(chip(), thin_leg="solved")
        self.assertEqual(rec["stamps"]["ThinLeg"], "solved")
        self.assertEqual(len(rec["attempts"][0]["legs"][2]["solves"]), 1)
        self.assertIn("SA@thin-8nm", arr)

    def test_a_failed_gate_takes_one_retry_then_gate_gn(self):
        real = GT.gates

        def failing(smp, data, kind):
            g, cls, ok = real(smp, data, kind)
            g["G6"]["pass"] = False
            return g, cls, False

        with mock.patch.object(GT, "gates", failing):
            rec, _ = fake_build(chip())
        self.assertEqual(
            (rec["status"], rec["causes"], len(rec["attempts"])),
            ("NOT BUILT", ["GATE-G6"], 2),
        )
        self.assertEqual(rec["attempts"][1]["legs"][0]["h_um"], LEVELS[0] / 2)

    def test_a_mesher_failure_is_mesher_with_no_retry(self):
        with mock.patch.object(MH, "make_mesh", side_effect=RuntimeError("planted")):
            rec, arr = fake_build(chip())
        self.assertEqual((rec["causes"], len(rec["attempts"])), (["MESHER"], 1))
        self.assertIn("planted", rec["attempts"][0]["legs"][0]["detail"])


class RuleTest(unittest.TestCase):
    def test_refusals_are_recorded_before_any_leg(self):
        for smp, cause in (
            (chip(profile={"angle_deg": 2.0}), "PROFILE"),  # its 2-um gap: 2 x 1.43 um
            (chip(walls=[["own", 5.3, 1, 20.0]]), "WALL"),  # the far ring (P10AE-R34)
        ):
            with self.subTest(cause=cause), tempfile.TemporaryDirectory() as out:
                rec = B.build(smp, out, B.Recipe(entry_version=1), None)
                self.assertEqual((rec["status"], rec["causes"]), ("NOT BUILT", [cause]))
                self.assertNotIn("attempts", rec)
                self.assertEqual(sorted(os.listdir(out)), ["build-record.json", "smp.json"])

    def test_a_sloped_and_rounded_profile_is_drawn_and_one_that_does_not_fit_refused(self):
        self.assertIsNone(B.refusal(chip(profile={"angle_deg": 80.0, "r_top": 0.01})))
        cause, why = B.refusal(chip(profile={"angle_deg": 2.0}))  # 2 x 0.05 cot 2 deg
        self.assertEqual((cause, why[:21]), ("PROFILE", "the gap [-2, 0] (2 um"))
        cause, why = B.refusal(chip(profile={"r_bot": 5e-5}))
        self.assertEqual((cause, why), ("PROFILE", "r_bot 5e-05 um is below 0.0001 um"))

    def test_a_curved_section_is_built_not_refused(self):
        # commit A6: a curved SMP is built through axisym.py (test_axisym.py)
        self.assertIsNone(B.refusal(chip(kappa=0.05)))

    def test_the_one_mode_count(self):
        """P10BC-R85 (3): every section takes the one count (the K sentence's tests, 80 or 160 by its two triggers, were
        removed with it: CHANGELOG); its cause the one count's, whatever the section holds."""
        self.assertFalse(hasattr(B, "mode_count") or hasattr(B, "mode_triggers"))
        self.assertEqual((B.MODE_COUNT, B.Recipe().K), (160, None))   # None: the one count
        other = {"g": 4.8, "intervals": [[-5.7, 5.7, "top"]]}
        gap = [[-5.7, -2.0, "gnd"], [0.0, 2.6, "sig"], [2.9, 5.7, "q2"]]   # 0.3 um < 0.25 R: the sentence's junction gap
        for smp in (chip(), chip(facing=other), chip(own=gap)):
            self.assertEqual((ST.k_cause(smp, 160), ST.k_cause(smp, 80)), ("UNDECIDED", "NONE"))

    def test_a_device_drive_is_written_in_the_reference_gauge(self):
        smp = chip()  # groups: 0 the ground (the reference), 1 the strip (OWN)
        with tempfile.TemporaryDirectory() as tmp:
            dev = {"V": {1: 1.3, 0: 0.3}, "fun": lambda xy: np.full(len(xy), 0.8)}
            path, held = B.device_source(smp, dev, os.path.join(tmp, "d.csv"))
            v = np.loadtxt(path, delimiter=",", skiprows=1)[:, 3]
        self.assertEqual((smp["reference"], held), (0, [1]))
        np.testing.assert_allclose(v, 0.5, rtol=1e-15)
        two = {"V": {0: 1.3, 1: 0.3, 2: 0.8}, "fun": dev["fun"]}  # offsets 1.0 and 0.5
        other = chip(own=[[-5.7, -2.0, "a"], [0.0, 2.6, "sig"]], ground=[])
        with tempfile.TemporaryDirectory() as tmp, self.assertRaises(S.SMPError):
            B.device_source(other, two, os.path.join(tmp, "d.csv"))

    def test_the_levels_built_and_the_closed_causes(self):
        self.assertEqual(B.built_levels(B.Recipe("NONE", (0.001,))), [0.002, 0.001])
        self.assertEqual(
            B.built_levels(B.Recipe("THEORY+CHECK", (0.002, 0.001, 0.0005))),
            [0.002, 0.001, 0.0005],
        )
        with self.assertRaises(ValueError):
            B.built_levels(B.Recipe("THEORY", (0.002, 0.0015)))
        self.assertEqual(
            [B.cause_of(c) for c in ("GATE-G7", "LIMIT")], ["GATE-Gn", "LIMIT"]
        )
        with self.assertRaises(ValueError):
            B.cause_of("REPAIRED")


class ThirdLevelCheckTwoTerm(unittest.TestCase):
    """NL-R8 (b), P10BC-R73 (4): the sections' third-level check takes MA's two-term form
    (its record REPORTED, the two-level value's bias against the two-term limit), SA and MS
    their one-term clauses; the whole record goes to records/convergence.json."""

    def test_ma_two_term_bias_and_sa_ms_clauses(self):
        from limit.profile import PROCESS_OF_RECORD as P

        (a1, a2), rates = LE.two_term_rates(P)["MA"], LE.exponents(P)
        levels, L = (0.004, 0.002, 0.001), np.array([3.0, 5.0])
        series = {
            "SA": lambda h: L + 0.4 * h ** rates["SA"],
            "MS": lambda h: L + 0.2 * h ** rates["MS"],
            "MA": lambda h: L + 0.5 * h**a1 - 0.3 * h**a2,
        }
        mats = {("thick", h, 4): {t: np.diag(f(h)) for t, f in series.items()} for h in levels}
        chk = B.third_level_check(P, mats, levels, 4, 2)
        ma = chk["MA"]
        self.assertEqual((ma["state"], ma["form"], ma["pass"]), ("REPORTED", "TWO-TERM", None))
        np.testing.assert_allclose(ma["summed"]["L_two_term"], 8.0, rtol=1e-9)
        h, h2 = (sum(series["MA"](x)) for x in levels[:2])
        two_level = h2 + (h2 - h) / (2.0**a1 - 1.0)
        self.assertAlmostEqual(ma["bias"], (two_level - 8.0) / 8.0, places=12)
        for t in ("SA", "MS"):
            self.assertNotEqual(chk[t].get("form"), "TWO-TERM")
            self.assertIn(chk[t]["pass"], (True, False))


if __name__ == "__main__":
    unittest.main()
