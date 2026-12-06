# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10b-3 RULE VERTEX-ZONE (devcut.vzone; lane idv2-p10b3 FIX-NOTE s.4): the zones of a cut's metal vertices, the thick
sets only, the one retry where G7 alone failed on the thick mesh alone, at the base and at a corner level."""
import json
import math
import os
import sys
import tempfile
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build, mesh, recipe, vzone  # noqa: E402

R = 1.9


def jdump(obj, path):
    with open(path, "w") as f:
        json.dump(obj, f)


def jread(path, text=False):
    with open(path) as f:
        return f.read() if text else json.load(f)


def pset(rings, planes=("L1",), box=(-20.0, 20.0)):
    """a polygon set with one polygon a ring on each named plane."""
    return {"Box": {"X": list(box), "Y": list(box)},
            "Planes": [{"Name": p, "Polygons": [{"Conductor": "ground", "Outer": r, "Holes": []} for r in rings]}
                       for p in planes]}


SQUARE = [[-5.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-5.0, 5.0], [-5.0, -5.0]]
KINKED = [[-10.0, -5.0], [0.0, -5.0], [10.0, -5.0 + 10.0 * 0.0875], [10.0, 5.0], [-10.0, 5.0]]  # 5 deg at (0, -5)
ON_WALL = [[-20.0, -5.0], [5.0, -5.0], [5.0, 5.0], [-20.0, 5.0]]  # two vertices on the box wall x = -20


class Zones(unittest.TestCase):
    def test_a_square_has_four_zones_of_the_rule_size(self):
        z = vzone.vertex_zones(pset([SQUARE]), R)
        self.assertEqual(len(z), 4)
        h = recipe.VZONE_HALF_R * R
        self.assertEqual(sorted(tuple(q["Box"]) for q in z)[0], (-5.0 - h, -5.0 - h, -5.0 + h, -5.0 + h))
        self.assertTrue(all(q["Size"] == recipe.VZONE_SIZE_R * R and q["Plane"] == "L1" for q in z))

    def test_no_zone_at_a_kink_under_the_turn(self):
        z = vzone.vertex_zones(pset([KINKED]), R)
        self.assertEqual(len(z), 4)  # the four corners; not the 5-deg kink at (0, -5)
        self.assertNotIn((0.0, -5.0), [((q["Box"][0] + q["Box"][2]) / 2, (q["Box"][1] + q["Box"][3]) / 2) for q in z])

    def test_no_zone_on_the_wall_and_a_zone_clipped_at_it(self):
        z = vzone.vertex_zones(pset([ON_WALL]), R)
        self.assertEqual(len(z), 2)  # (5, -5) and (5, 5) only
        zc = vzone.vertex_zones(pset([SQUARE], box=(-6.0, 20.0)), R)
        self.assertEqual(min(q["Box"][0] for q in zc), -6.0)  # clipped to the box

    def test_a_16_gon_has_16_zones_and_a_single_20_deg_vertex_has_one(self):  # the turn bar (10 deg) under 20 and 22.5
        gon = [[8.0 * math.cos(math.radians(22.5 * k)), 8.0 * math.sin(math.radians(22.5 * k))] for k in range(16)]
        self.assertEqual(len(vzone.vertex_zones(pset([gon]), R)), 16)  # each chord node turns by 22.5 deg
        y20 = -5.0 + 10.0 * math.tan(math.radians(20.0))
        z = vzone.vertex_zones(pset([[[-10.0, -5.0], [0.0, -5.0], [10.0, y20], [10.0, 5.0], [-10.0, 5.0]]]), R)
        self.assertEqual(len(z), 5)  # the 20-deg vertex at (0, -5) and the four others
        self.assertTrue(any(abs(q["Box"][0] + q["Box"][2]) < 1e-9 and abs(q["Box"][1] + q["Box"][3] + 10.0) < 1e-9
                            for q in z))  # a zone about (0, -5)


def gates_record(failed, thick=True, thin=True):
    return {"failed": failed, "G7": {"thick": {"pass": thick}, "thin": {"pass": thin}}}


class ThickSetsOnly(unittest.TestCase):
    def test_the_thick_sets_take_the_zones_and_the_thin_set_is_untouched(self):
        with tempfile.TemporaryDirectory() as d:
            two = pset([SQUARE], planes=("L1", "L2"))
            two["Planes"][1]["Polygons"][0]["Outer"] = [[x + 1.0, y] for x, y in SQUARE]
            files = {"pset-thick.json": two, "pset-thin.json": two, "pset-plane-L1.json": pset([SQUARE]),
                     "pset-plane-L2.json": pset([SQUARE], planes=("L2",))}
            for f, p in files.items():
                jdump(p, os.path.join(d, f))
            thin = jread(os.path.join(d, "pset-thin.json"), text=True)
            self.assertEqual(vzone.write_zoned_sets(d, R), 8)
            self.assertEqual(sorted(os.listdir(d)), sorted(list(files) + [
                "pset-thick.vz.json", "pset-plane-L1.vz.json", "pset-plane-L2.vz.json"]))
            self.assertEqual(jread(os.path.join(d, "pset-thin.json"), text=True), thin)
            got = {f: jread(os.path.join(d, f))["LocalSizes"] for f in os.listdir(d) if f.endswith(".vz.json")}
            self.assertEqual(len(got["pset-thick.vz.json"]), 8)
            for p in ("L1", "L2"):  # a plane's set: its own plane's four (as split_planes gives its LocalSizes)
                self.assertEqual({q["Plane"] for q in got["pset-plane-%s.vz.json" % p]}, {p})
                self.assertEqual(len(got["pset-plane-%s.vz.json" % p]), 4)


class TheOneRetry(unittest.TestCase):
    def test_the_trigger_is_g7_alone_on_the_thick_mesh_alone(self):
        self.assertTrue(vzone.thick_only_g7(gates_record(["G7"], thick=False)))
        self.assertFalse(vzone.thick_only_g7(gates_record(["G7"], thick=False, thin=False)))  # the thin fails too
        self.assertFalse(vzone.thick_only_g7(gates_record(["G7", "G8"], thick=False)))
        self.assertFalse(vzone.thick_only_g7(gates_record(["G8"])))

    def test_the_retry_tag(self):
        self.assertEqual(recipe.retry_tag(["G7"], False, True), "vzone")
        self.assertEqual(recipe.retry_tag(["G7"], False, False), "half")  # no zoned vertex: the half, as before
        self.assertEqual(recipe.retry_tag(["G4"], True, True), "gapgrade")
        self.assertEqual(recipe.retry_tag(["G4", "G7"], False, True), "half")
        self.assertIsNone(recipe.retry_tag(["NO-MESH"], False, True))
        self.assertEqual(recipe.numbers({"planes": []}, "vzone"), recipe.numbers({"planes": []}, "base"))

    def test_retry_zones_writes_only_where_the_record_triggers(self):
        for rec, n in ((gates_record(["G7"], thick=False), 4), (gates_record(["G7"], thick=False, thin=False), 0), (None, None)):
            with tempfile.TemporaryDirectory() as d:
                jdump(pset([SQUARE]), os.path.join(d, "pset-thick.json"))
                if rec is None:   # the record absent after a G7 the gates wrote: a lost file, an OSError (P10BC-R169b)
                    self.assertRaises(FileNotFoundError, vzone.retry_zones, d, "cr2", R)
                    continue
                jdump(rec, os.path.join(d, "gates-cr2.json"))
                self.assertEqual(vzone.retry_zones(d, "cr2", R), n)
                self.assertEqual(os.path.exists(os.path.join(d, "pset-thick.vz.json")), n > 0)


def levels_of(base_tag, level_failed):
    """the corner levels build_model makes after a passing BASE_TAG attempt, the worker mocked: each level's first mesh
    fails LEVEL_FAILED (a zoned one passes); returns [(the level calls' vertex_zones)], the levels' records."""
    calls = []

    def level(w, dev, d, tag, numbers, from_tag, R, gap_stations=False, vertex_zones=False):
        calls.append(vertex_zones)
        failed = [] if vertex_zones else list(level_failed)
        return {"tag": tag, "gates": {"pass": not failed, "failed": failed}}
    a0 = {"tag": base_tag, "recipe": [0.01, 0.25, 0.25, 0.5], "gap_stations": False, "gates": {"pass": True, "failed": []}}
    if base_tag == "vzone":
        a0["vertex_zones"] = True
    base = {"final": "PASS", "final_tag": base_tag, "attempts": [a0]}
    with tempfile.TemporaryDirectory() as d, mock.patch.object(build.gates, "DeviceIndex"), \
            mock.patch.object(build.mesh, "Worker") as worker, mock.patch.object(build.window, "main"), \
            mock.patch.object(build.mesh, "base_and_retry", return_value=base), \
            mock.patch.object(build, "level", side_effect=level), \
            mock.patch.object(build.vzone, "retry_zones", return_value=4) as rz, \
            mock.patch.object(build.capwidth, "retry_fires", return_value=False), \
            mock.patch.object(build.records, "lock_check", return_value={}):   # the other rule's trigger (it reads a record)
        worker.return_value.gmsh = {}
        rec = build.build_model(d, R, "PLAIN", list(recipe.PROFILE_OF_RECORD))
    return calls, rec["levels"], rz.call_count, rec["built"]


class LevelRetry(unittest.TestCase):
    def test_a_level_failing_g7_alone_takes_the_zones_once(self):
        calls, levels, nrz, built = levels_of("base", ["G7"])
        self.assertEqual((calls, nrz, built), ([False, True], 1, True))
        self.assertEqual((levels[0]["first"]["gates"]["failed"], levels[0]["gates"]["pass"]), (["G7"], True))

    def test_any_other_level_failure_ends_the_model_as_before(self):
        calls, levels, nrz, built = levels_of("base", ["G1"])
        self.assertEqual((calls, nrz, built, "first" in levels[0]), ([False], 0, False, False))

    def test_the_levels_of_a_zoned_attempt_keep_the_zones(self):
        calls, levels, nrz, built = levels_of("vzone", ["G7"])
        self.assertEqual((calls, nrz, built), ([True], 0, True))


class JobLine(unittest.TestCase):
    def test_the_ninth_token_only_when_the_zones_are_on(self):
        lines = []
        for vz in (False, True):
            w = mesh.Worker.__new__(mesh.Worker)
            w.p, w.done = mock.Mock(), mock.Mock()
            w.p.poll.return_value = None
            w.done.wait.side_effect = lambda t: setattr(w, "seen", True) or True   # the worker's DONE line
            self.assertEqual(w.job("/d", "cr2", (0.005, 0.25, 0.25, 0.5), 1.0, vertex_zones=vz), "DONE")
            lines.append(w.p.stdin.write.call_args[0][0])
        self.assertEqual(lines[0], "/d cr2 0.005 0.25 0.25 0.5 %r 0\n" % recipe.VERTEX_COLUMN_Z_RATIO)  # today's line
        self.assertEqual(lines[1], lines[0][:-1] + " 1\n")


if __name__ == "__main__":
    unittest.main()
