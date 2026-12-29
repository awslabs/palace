# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FAR RECIPE'S NET (devcut.build.far_first_try): the far form of a cut is tried once (the first depth rung and cap
rung, no retry of the base, of a level or of the gap check leg); a model that try does not build is built by today's far
mesh with the cure through today's whole ladder; build.json far names the form asked and built, the net and its cause.
Synthetic records only (the meshing planted).
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build, mesh, recipe  # noqa: E402
from devcut.tests import synth, test_cap_ladder, test_depth  # noqa: E402
from devcut.tests.test_far_form_tables import TABLES  # noqa: E402

FAR = {"recipe": recipe.RECIPE_VERSION_FAR, "ends": "/m/slot-ends.json"}
NUMBERS = [0.1, 0.1, 0.5, 1.0]   # r, t, lcf, lcfar of the planted passing attempt


def cured(d, tag):
    """a planted mesh's manifest thick-TAG.json with its cure record (the mesher's band.cure: the model's two ends matched);
    its mesh status."""
    with open(os.path.join(d, "thick-%s.json" % tag), "w") as f:
        json.dump({"band": {"cure": {"ends": 2, "matched": 2, "unmatched": 0, "unmatched_ends": [],
                                     "shortest_interval_um": 0.25}}}, f)
    return "DONE"


def planted(plan, cls=False, far=FAR, levels=("cr2",), front=False, ladder=recipe.WALL_CAP_LADDER_K):
    """build_model with the meshing planted. PLAN[form] = {"base": the base's failed gates (or "DEPTH"), TAG: a level's
    failed gates on its first mesh (its retry by rule passes), "gapcheck": the gap check leg's}; CLS: a cut of the
    junction-gap class; FRONT: the first base raises the front's decision. Returns (the record, [(what, form, detail)])."""
    calls = []

    def worker(log, region_size_max_um=None, wall_end_extent_um=None, far=None, join_front=False, join_seed=None,
               join_next_seeds=()):   # the seed way's two keywords, recorded fourth
        calls.append(("worker", (far or {}).get("form"), (region_size_max_um, wall_end_extent_um, join_front),
                      tuple(join_next_seeds)))
        return mock.MagicMock(gmsh={}, far=far, region_size_max_um=region_size_max_um,
                              wall_end_extent_um=wall_end_extent_um, join_front=join_front, first_failure=None)

    def base(w, dev, d, R, **kw):
        if w.far is not None and w.far.get("form") is None:   # the class switch, as base_and_retry decides it, by the
            w.far["form"] = recipe.far_form(cls, False, TABLES["cautious"])   # measured table that has both forms (the
            # cases are of the net; the product's table: test_far_form_tables)
        form = None if w.far is None else w.far["form"]
        calls.append(("base", form, kw))
        if front and sum(1 for c in calls if c[0] == "base") == int(front):   # FRONT: the base call (1 = the first) raising
            raise mesh.FrontDecided("base", [-11, -11], [True, True])
        fails = plan[form]["base"]
        with open(os.path.join(d, "gates-base.json"), "w") as f:   # WALL-EXTENT: refused in plane (the cap ladder's reading)
            json.dump(test_cap_ladder.wall(["axis_xy"] if "WALL-EXTENT" in fails else []), f)
        a = test_depth.refusal("base") if fails == "DEPTH" else {
            "tag": "base", "recipe": NUMBERS, "gates": {"pass": not fails, "failed": list(fails)}, "mesh_status": cured(d, "base")}
        rec = {"final": "FAIL" if fails else "PASS", "final_tag": None if fails else "base", "attempts": [a],
               "junction_gap": {"class": cls, "by_sentence": cls}}
        if w.far is not None:
            rec["far"] = {"form": form, "holds_facing_sheet": False}
        return rec

    def level(w, dev, d, tag, numbers, from_tag, R, gap_stations=False, **kw):
        form = None if w.far is None else w.far["form"]
        calls.append(("level", form, (tag, bool(kw.get("vertex_zones"))), kw.get("far_form")))
        fails = [] if kw.get("vertex_zones") else plan[form].get(tag, [])
        return {"tag": tag, "gates": {"pass": not fails, "failed": list(fails)}, "mesh_status": cured(d, tag)}

    def gap_check(w, dev, d, a0, tag0, R, retry=True):
        calls.append(("gapcheck", w.far["form"], retry))
        fails = plan[w.far["form"]].get("gapcheck", [])
        return {"tag": recipe.GAP_CHECK_TAG, "gates": {"pass": not fails, "failed": list(fails)}}

    with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
            mock.patch.object(build.mesh, "Worker", side_effect=worker), \
            mock.patch.object(build.window, "main"), \
            mock.patch.object(build.mesh, "base_and_retry", side_effect=base), \
            mock.patch.object(build, "level", side_effect=level), \
            mock.patch.object(build, "gap_check_leg", side_effect=gap_check), \
            mock.patch.object(build.vzone, "retry_zones", return_value=1), \
            mock.patch.object(build.records, "lock_check", return_value={}), \
            mock.patch.object(recipe, "WALL_CAP_LADDER_K", ladder):
        if far and far.get("ends"):   # the cure's ends file of the model (the two ends of one owned segment)
            far = dict(far, ends=os.path.join(d, "slot-ends.json"))
            with open(far["ends"], "w") as f:
                json.dump({"ends": [[0.0, 0.0], [10.0, 0.0]], "owned_slots": 1}, f)
        return build.build_model(d, synth.R, "PLAIN", list(recipe.PROFILE_OF_RECORD), levels, far=far), calls


def forms(calls, what):
    return [c[1] for c in calls if c[0] == what]


PASS = {"base": []}


class TheNet(unittest.TestCase):
    def test_a_first_try_that_builds_is_kept_and_no_today_build_is_made(self):
        rec, calls = planted({"law": PASS})
        self.assertTrue(rec["built"])
        self.assertEqual({k: rec["far"][k] for k in ("asked", "built", "net", "cause")},
                         {"asked": "law", "built": "law", "net": False, "cause": None})
        self.assertEqual((forms(calls, "worker"), forms(calls, "base")), ([None], ["law"]))   # None: the switch decides
        self.assertEqual([c[2] for c in calls if c[0] == "base"], [{"retry": False}])
        self.assertEqual(calls[0][2][0], recipe.wall_cap_um(recipe.WALL_CAP_LADDER_K[0], synth.R))   # the first cap rung
        self.assertEqual(rec["depth"]["z_keep_R"], recipe.DEPTH_LADDER_R[0])
        self.assertEqual(build.far_words(rec), "FAR law asked law cure 4/4")

    def test_a_gate_failing_on_the_first_try_builds_by_today_with_the_cure(self):   # hand case R4a
        rec, calls = planted({"law": {"base": ["G4"]}, "today": PASS})
        self.assertTrue(rec["built"])
        self.assertEqual({k: rec["far"][k] for k in ("asked", "built", "net", "cause", "form")},
                         {"asked": "law", "built": "today", "net": True, "cause": "r:G4", "form": "today"})
        self.assertEqual(rec["far"]["first_try"]["failed"], {"base": ["G4"]})
        self.assertIn("meshes", rec["far"]["first_try"])   # its meshes' sha256, made before the window was cleared
        self.assertEqual((forms(calls, "worker"), forms(calls, "base")), ([None, "today"], ["law", "today"]))
        self.assertEqual([c[2] for c in calls if c[0] == "base"], [{"retry": False}, {}])   # today's call: its retry
        self.assertEqual(build.far_words(rec), "FAR NET today asked law cause r:G4 cure 4/4")

    def test_a_level_that_needs_its_retry_is_a_net_not_a_retry(self):   # hand case R4b (the literal reading)
        rec, calls = planted({"law": {"base": [], "cr2": ["G7"]}, "today": {"base": [], "cr2": ["G7"]}})
        self.assertEqual([c[2] for c in calls if c[0] == "level" and c[1] == "law"], [("cr2", False)])
        self.assertEqual([c[2] for c in calls if c[0] == "level" and c[1] == "today"], [("cr2", False), ("cr2", True)])
        self.assertEqual((rec["built"], rec["far"]["built"], rec["far"]["cause"]), (True, "today", "cr2:G7"))

    def test_the_class_asks_faced_sheet_and_its_gap_check_takes_no_retry(self):   # hand case R4d
        rec, calls = planted({"faced-sheet": {"base": [], "gapcheck": ["G4"]}, "today": PASS}, cls=True)
        self.assertEqual([c[1:] for c in calls if c[0] == "gapcheck"], [("faced-sheet", False), ("today", True)])
        self.assertEqual((rec["far"]["asked"], rec["far"]["built"], rec["far"]["cause"]),
                         ("faced-sheet", "today", "gapcheck:G4"))

    def test_today_failing_too_keeps_today_s_cause(self):   # hand case R4e
        rec, calls = planted({"law": {"base": ["G4"]}, "today": {"base": ["G8"]}})
        self.assertEqual((rec["built"], rec["cause"], rec["number"]["word"]), (False, "r:G8", "G8"))
        self.assertEqual((rec["far"]["built"], rec["far"]["net"], rec["far"]["cause"]), (None, True, "r:G4"))
        self.assertEqual(build.far_words(rec), "FAR NET NOT-BUILT asked law cause r:G4 cure 2/2")

    def test_today_s_recipe_has_no_net_and_no_far_record(self):   # hand case R4f
        rec, calls = planted({None: {"base": ["G4"]}}, far=None)
        self.assertNotIn("far", rec)
        self.assertEqual([c[0] for c in calls if c[0] in ("worker", "base")], ["worker", "base"])
        self.assertEqual([c[2] for c in calls if c[0] == "base"], [{}])

    def test_a_join_decided_by_the_front_stays_in_the_first_try(self):
        rec, calls = planted({"law": PASS}, front=True)
        self.assertEqual([(c[1], c[2][2]) for c in calls if c[0] == "worker"], [(None, False), (None, True)])
        self.assertEqual([c[2] for c in calls if c[0] == "base"], [{"retry": False}, {"retry": False}])
        self.assertEqual((rec["far"]["built"], rec["far"]["net"], rec["front_decided_by"]["tag"]), ("law", False, "base"))

    def test_the_seed_way_is_given_to_the_nets_front_build_never_to_the_first_trys(self):
        """inside the far form's first try the front's build gets no seed left (a marked crash there takes the net
        as before); the net's own front build (today's far mesh, its ladder) gets the seed way's two seeds."""
        rec, calls = planted({"law": PASS}, front=True)
        self.assertEqual([(c[2][2], c[3]) for c in calls if c[0] == "worker"], [(False, ()), (True, ())])
        rec, calls = planted({"law": {"base": ["WALL-EXTENT"]}, "today": PASS}, front=2)
        self.assertEqual([(c[1], c[2][2], c[3]) for c in calls if c[0] == "worker"][-2:],
                         [("today", False, ()), ("today", True, mesh.SEED_WAY_SEEDS)])
        self.assertEqual((rec["far"]["net"], rec["front_decided_by"]["tag"], "seed_decided_by" in rec), (True, "base", False))

    def test_a_depth_refusal_of_the_first_try_is_a_net_from_the_first_rung(self):
        rec, calls = planted({"law": {"base": "DEPTH"}, "today": PASS})
        self.assertEqual((rec["far"]["cause"], rec["far"]["built"]), ("DEPTH", "today"))
        self.assertEqual(rec["far"]["first_try"]["depth_refusal"]["tag"], "base")
        self.assertEqual(rec["depth"]["z_keep_R"], recipe.DEPTH_LADDER_R[0])

    def test_a_first_cap_rung_refused_in_plane_walks_no_rung_on_the_first_try(self):
        rec, calls = planted({"law": {"base": ["WALL-EXTENT"]}, "today": PASS})
        cap0 = recipe.wall_cap_um(recipe.WALL_CAP_LADDER_K[0], synth.R)
        self.assertEqual([(c[1], c[2][0], c[2][1]) for c in calls if c[0] == "worker"],
                         [(None, cap0, None), ("today", cap0, None)])
        self.assertEqual((rec["far"]["cause"], rec["far"]["built"]), ("r:WALL-EXTENT", "today"))


class TheFirstTrysBase(unittest.TestCase):
    def base(self, failed, **kw):
        """devcut.mesh.base_and_retry on a planted cut whose base attempt fails FAILED (its retry passes): (record, the
        attempts' tags, how often VERTEX-ZONE's trigger was read)."""
        tags = []

        def attempt(w, dev, d, tag, numbers, R, row_law="today", gap_field=None):
            tags.append(tag)
            fails = list(failed) if tag == "base" else []
            return {"tag": tag, "gates": {"pass": not fails, "failed": fails}}
        with tempfile.TemporaryDirectory() as d, mock.patch.object(mesh, "attempt", side_effect=attempt), \
                mock.patch.object(mesh.jgap, "junction_gap_class", return_value={"class": False}), \
                mock.patch.object(mesh.vzone, "retry_zones", return_value=1) as vz, \
                mock.patch.object(mesh.recipe, "numbers", return_value=tuple(NUMBERS)):
            for name, obj in (("facts.json", {"planes": []}), ("pset-thick.json", {"Planes": []})):
                with open(os.path.join(d, name), "w") as f:
                    json.dump(obj, f)
            rec = mesh.base_and_retry(mock.Mock(far=None), None, d, synth.R, **kw)
        return rec, tags, vz.call_count

    def test_a_failing_base_takes_no_retry_and_reads_no_trigger(self):
        rec, tags, vz = self.base(["G7"], retry=False)
        self.assertEqual((tags, vz, rec["final"], rec["final_tag"], rec["junction_gap_trigger"]),
                         (["base"], 0, "FAIL", None, False))
        rec, tags, vz = self.base(["G7"])   # today's: the trigger read, the one retry taken
        self.assertEqual((len(tags), vz, rec["final"]), (2, 1, "PASS"))

    def test_a_passing_base_is_today_s_record(self):
        first, _, _ = self.base([], retry=False)
        today, _, _ = self.base([])
        drop = ("start", "window_wall_s")
        self.assertEqual({k: v for k, v in first.items() if k not in drop}, {k: v for k, v in today.items() if k not in drop})


def manifest(d, name, cure=None):
    """a thick mesh manifest NAME.json in D (the mesher's), with CURE as its band.cure record (None: a mesh given no ends)"""
    with open(os.path.join(d, name + ".json"), "w") as f:
        json.dump({"band": {} if cure is None else {"cure": cure}}, f)


class TheCureCount(unittest.TestCase):
    """build.json far.cure: the cure's count over the build's meshes (the own plane's: the one mesh of a step given the
    ends), the unmatched ends by mesh and distance, the shortest interval; the FAR line's cure m/n."""

    def test_the_count_over_the_own_plane_s_meshes_of_the_meshed_steps(self):
        off = {"x": 3.0, "y": 1.0, "distance_um": 0.001}
        with tempfile.TemporaryDirectory() as d:
            ends = os.path.join(d, "slot-ends.json")
            with open(ends, "w") as f:
                json.dump({"ends": [[0, 0], [3, 1]], "owned_slots": 1}, f)
            manifest(d, "thick-base")                      # the joined mesh of a two-plane window: no band record
            manifest(d, "thick-base-plane-L1", {"ends": 2, "matched": 2, "unmatched": 0, "unmatched_ends": [],
                                                "shortest_interval_um": 0.25})
            manifest(d, "thick-base-plane-L2")             # the faced plane: no ends given
            manifest(d, "thick-cr2", {"ends": 2, "matched": 1, "unmatched": 1, "unmatched_ends": [off],
                                      "shortest_interval_um": 0.125})
            manifest(d, "thick-gapcheck")                  # a meshed step without its record
            steps = [{"tag": t, "mesh_status": "DONE"} for t in ("base", "cr2", "gapcheck")] + [
                {"tag": "cr4", "mesh_status": "TIMEOUT"}]
            c = build.cure_record(d, ends, steps)
        self.assertEqual(c, {"ends_per_mesh": 2, "meshes": ["thick-base-plane-L1.json", "thick-cr2.json"], "ends": 4,
                             "matched": 3, "unmatched": 1, "unmatched_ends": [dict(off, mesh="thick-cr2.json")],
                             "shortest_interval_um": 0.125, "without_record": ["gapcheck"]})
        self.assertEqual(build.far_words({"far": {"built": "law", "asked": "law", "cure": c}}), "FAR law asked law cure 3/4")

    def test_the_kept_build_and_the_net_s_first_try_carry_their_counts(self):
        rec, _ = planted({"law": PASS})
        self.assertEqual((rec["far"]["cure"]["meshes"], rec["far"]["cure"]["ends"]), (["thick-base.json", "thick-cr2.json"], 4))
        net, _ = planted({"law": {"base": ["G4"]}, "today": PASS})
        self.assertEqual((net["far"]["cure"]["matched"], net["far"]["first_try"]["far"]["cure"]["meshes"]),
                         (4, ["thick-base.json"]))   # the first try: its base alone was meshed
        self.assertNotIn("far", planted({None: PASS}, far=None)[0])   # today's recipe: no far record


if __name__ == "__main__":
    unittest.main()
