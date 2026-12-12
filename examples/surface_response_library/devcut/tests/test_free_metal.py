# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""FREE-STANDING METAL AND THE CUT: metal of a free plane (an air bridge's top with its legs) inside a window's box ends the
model NOT-BUILT FREE-METAL at the depth rung that brings it in (named); a box that holds none of it is cut as on the same
device without the bridge; a claim on a free plane ends NOT-BUILT FREE-PLANE at the cut, nothing else cut."""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))
from devcut import build, cut, device, entry, localdev, prepare, recipe, window  # noqa: E402
from devcut.tests import synth_bridge  # noqa: E402

R = 1.9


def window_at(t, name, dev, P, zkeep_r=recipe.DEPTH_LADDER_R[0]):
    """the cut of P on DEV in T/NAME and the window at the rung ZKEEP_R; returns the folder."""
    d = os.path.join(t, name)
    cut.cut_problem(localdev.Device(dev), P, d, name)
    window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, os.path.join(d, "w"), cut.PAD_UM, R, zkeep_r)
    return d


def psets(d):
    return [entry.load(os.path.join(d, "w", f)) for f in ("pset-thick.json", "pset-thin.json")]


class FreeMetal(unittest.TestCase):
    def test_a_box_below_the_bridge_top_is_cut_as_without_the_bridge(self):
        """a bridge 10 um above the strip's edge, its legs outside the box: at the rungs 3 R and 3.5 R the box's top (8.38,
        9.33 um above the plane) lies below the bridge; the polygon sets are those of the device without the bridge."""
        dev = device.read_device(*synth_bridge.make(H=10.0, L=20.0))
        bare = device.read_device(*synth_bridge.make(bridge=False))
        with tempfile.TemporaryDirectory() as t:
            for zr in (3.0, 3.5):
                with self.subTest(rung=zr):
                    P = synth_bridge.strip_problem(dev, 2.5, R)
                    self.assertEqual(psets(window_at(t, "b%g" % zr, dev, P, zr)), psets(window_at(t, "n%g" % zr, bare, P, zr)))

    def test_the_bridge_top_enters_the_box_at_the_rung_4R_and_the_refusal_names_it(self):
        """from the rung 4 R the box's top (10.28 um) holds the bridge's top: FREE-METAL, the rung in its words."""
        dev = device.read_device(*synth_bridge.make(H=10.0, L=20.0))
        with tempfile.TemporaryDirectory() as t:
            with self.assertRaisesRegex(window.FreeMetalError, r"^FREE-METAL: 2 triangles of free-standing metal \(free "
                                        r"planes z \[10\.0\].*inside the box \(z -10 \.\. 10\.28\) at the depth rung 4 R$"):
                window_at(t, "b4", dev, synth_bridge.strip_problem(dev, 2.5, R), 4.0)

    def test_a_leg_or_a_low_top_in_the_box_is_free_metal_at_the_first_rung(self):
        """a leg 5 um from the edge (L = 10: inside the box's plan, from the plane up) or a top 5 um above the plane: the
        first rung's box holds them."""
        for H, L in ((10.0, 10.0), (5.0, 20.0)):
            dev = device.read_device(*synth_bridge.make(H=H, L=L))
            with self.subTest(H=H, L=L), tempfile.TemporaryDirectory() as t, \
                    self.assertRaisesRegex(window.FreeMetalError, r"^FREE-METAL: .* at the depth rung 3 R$"):
                window_at(t, "w", dev, synth_bridge.strip_problem(dev, 2.5, R))

    def test_a_box_away_from_the_bridge_is_not_refused_at_the_top_rung(self):
        dev = device.read_device(*synth_bridge.make(H=10.0, L=10.0, Y0=20.0))
        with tempfile.TemporaryDirectory() as t:
            window_at(t, "w", dev, synth_bridge.strip_problem(dev, -10.0, R), recipe.DEPTH_LADDER_R[-1])

    def test_metal_off_the_planes_joined_to_no_free_plane_is_not_free_metal(self):
        """the refusal reads the pieces that hold a free-plane triangle: a non-horizontal triangle in the box joined to no
        bridge (the bridge far away) is not read by it."""
        dev = device.read_device(*synth_bridge.make(H=10.0, L=10.0, Y0=20.0, post=(7.0, -10.0)))
        with tempfile.TemporaryDirectory() as t:
            window_at(t, "w", dev, synth_bridge.strip_problem(dev, -10.0, R))

    def test_the_samples_step_reads_both_words(self):
        """the samples' cut facts (devcut.samples.cut_facts) end a FREE-METAL window and a FREE-PLANE claim by their word."""
        from devcut import samples
        dev = localdev.Device(device.read_device(*synth_bridge.make(H=10.0, L=10.0)))
        P = dict(synth_bridge.strip_problem(dev, 2.5, R), profile_list=list(recipe.PROFILE_OF_RECORD))
        with tempfile.TemporaryDirectory() as t:
            self.assertEqual(samples.cut_facts(dev, P, t, "a"), {"cut": "FREE-METAL", "class": False, "gap_um": None})
            self.assertEqual(samples.cut_facts(dev, dict(P, z0=10.0), t, "b"),
                             {"cut": "FREE-PLANE", "class": False, "gap_um": None})

    def test_a_free_metal_refusal_ends_the_model_not_built_with_its_word(self):
        word = "FREE-METAL: 2 triangles of free-standing metal (free planes z [10.0], with the metal joining them) inside"
        with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
                mock.patch.object(build.mesh, "Worker") as worker, \
                mock.patch.object(build.window, "main", side_effect=window.FreeMetalError(word)), \
                mock.patch.object(build.records, "lock_check", return_value={}):
            worker.return_value.gmsh = {}
            rec = build.build_model(d, R, "PLAIN", list(recipe.PROFILE_OF_RECORD), ())
        self.assertEqual((rec["built"], rec["cause"], rec["number"]["word"]), (False, "FREE-METAL", "FREE-METAL"))
        self.assertEqual(prepare.DETAILS["FREE-METAL"], "MESH-GATE")

    def test_a_far_form_model_that_meets_a_bridge_is_not_built_free_metal(self):
        """under the far recipe (its first try by the class switch, then its net by today's far mesh with the cure) the
        window's FREE-METAL ends the model NOT-BUILT by its word, the rung named: a leg in the box at 3 R, nothing meshed."""
        dev = device.read_device(*synth_bridge.make(H=10.0, L=10.0))
        with tempfile.TemporaryDirectory() as t, mock.patch.object(build.mesh, "Worker") as worker, \
                mock.patch.object(build.records, "lock_check", return_value={}):
            worker.return_value.gmsh = {}
            d = os.path.join(t, "m")
            cut.cut_problem(localdev.Device(dev), synth_bridge.strip_problem(dev, 2.5, R), d, "m")
            far = {"recipe": recipe.RECIPE_VERSION_FAR, "ends": os.path.join(d, "slot-ends.json")}
            rec = build.build_model(d, R, "PLAIN", list(recipe.PROFILE_OF_RECORD), (), far=far)
            meshes = [f for _, _, fs in os.walk(d) for f in fs if f.endswith(".msh2")]
        self.assertEqual((rec["built"], rec["cause"], rec["number"]["word"]), (False, "FREE-METAL", "FREE-METAL"))
        self.assertRegex(rec["number"]["cause_chain"], r"^FREE-METAL: .* at the depth rung 3 R$")
        self.assertEqual((rec["far"]["net"], rec["far"]["built"]), (True, None))
        self.assertEqual((rec["far"]["first_try"]["cause"], rec["far"]["first_try"]["number"]), ("FREE-METAL", "FREE-METAL"))
        self.assertEqual(meshes, [])

    def test_a_far_form_claim_on_a_free_plane_is_not_built_free_plane(self):
        """under the far recipe the cut's FREE-PLANE ends the model through the first try and the net: NOT-BUILT by its
        word, the first try's cause FREE-PLANE, no window made."""
        dev = device.read_device(*synth_bridge.make(H=10.0, L=20.0))
        with tempfile.TemporaryDirectory() as t:
            d = os.path.join(t, "m")
            cut.cut_problem(localdev.Device(dev), dict(synth_bridge.strip_problem(dev, 2.5, R), z0=10.0), d, "m")
            far = {"recipe": recipe.RECIPE_VERSION_FAR, "ends": os.path.join(d, "slot-ends.json")}
            rec = build.build_model(d, R, "PLAIN", list(recipe.PROFILE_OF_RECORD), (), far=far)
            made = sorted(os.listdir(d))
        self.assertEqual((rec["built"], rec["cause"], rec["number"]["word"]), (False, "FREE-PLANE", "FREE-PLANE"))
        self.assertEqual((rec["far"]["net"], rec["far"]["built"], rec["far"]["first_try"]["cause"]), (True, None, "FREE-PLANE"))
        self.assertEqual(made, ["build.json", "frame.json"])

    def test_a_claim_on_a_free_plane_is_not_built_free_plane_and_nothing_else_is_cut(self):
        dev = device.read_device(*synth_bridge.make(H=10.0, L=20.0))
        P = dict(synth_bridge.strip_problem(dev, 2.5, R), z0=10.0)
        with tempfile.TemporaryDirectory() as t:
            d = os.path.join(t, "m")
            rec = cut.cut_problem(localdev.Device(dev), P, d, "m")
            self.assertEqual(sorted(os.listdir(d)), ["frame.json"])
            self.assertRegex(rec["refused"], r"^FREE-PLANE: the claim's plane z0 = 10\.0 is a free-standing metal plane of "
                                             r"the device \(2 triangles, 200 um2; no substrate side\)$")
            b = build.build_model(d, R, "PLAIN", list(recipe.PROFILE_OF_RECORD))
            self.assertEqual((b["cause"], b["built"], b["meshes"], b["number"]["word"]), ("FREE-PLANE", False, {}, "FREE-PLANE"))
            self.assertFalse(os.path.exists(os.path.join(d, "mesh")))
            self.assertEqual(entry.build_cause(b), ("MESH-GATE", [rec["refused"]]))
            self.assertEqual(json.loads(json.dumps(prepare.DETAILS["FREE-PLANE"])), "MESH-GATE")


if __name__ == "__main__":
    unittest.main()
