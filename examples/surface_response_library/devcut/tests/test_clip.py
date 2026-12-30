# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R43: THE CLIP OF A CUT THAT LEAVES THE DEVICE (the blind-route lane's BR-R5 / BR-R20 behaviour, ported; its tests
re-made on synthetic inputs): the device-aligned frame; the device's own side conditions; the clip record and its CLIP-BC
refusal; a cut of the synthetic device clipped at the device's box (its frame, its box, a refusal with nothing meshed); the
thick mesh re-tagged (ASCII and binary, idempotent, CLIP-NO-FACE); the legs (no edge on a clip face, a ground side in the
Ground, the clip-plane pieces out of the last slot so that the member's cell keeps its wedge up to the device's wall).
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import json
import os
import sys
import tempfile
import types
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build, clip, configure, cut, device, entry, frame, localdev, msh2, recipe, window  # noqa: E402
from devcut.tests import synth  # noqa: E402


class ClipFrame(unittest.TestCase):
    def test_the_nearest_signed_permutation_of_the_same_determinant(self):
        for th in np.linspace(-3.1, 3.1, 25):
            M = frame.rot(th)
            Ma = frame.clip_frame(M)
            self.assertEqual(np.linalg.det(Ma), 1.0)
            self.assertTrue(np.all(np.isin(Ma, [-1.0, 0.0, 1.0])) and np.all(np.abs(Ma).sum(1) == 1.0))
            self.assertLessEqual(np.arccos(np.clip(np.trace(Ma.T @ M) / 2, -1, 1)), np.pi / 4 + 1e-9)
        self.assertEqual(np.linalg.det(frame.clip_frame(frame.rot(0.3) @ np.diag([1.0, -1.0]))), -1.0)

    def test_an_aligned_frame_is_kept(self):
        for M in (np.eye(2), np.array([[0.0, 1.0], [-1.0, 0.0]]), np.diag([-1.0, 1.0])):
            self.assertTrue(np.array_equal(frame.clip_frame(M), M))


def side_mesh():
    """a box [0, 10] x [0, 20] x [-5, 5] with two triangles on each plan side: x0 40, x1 41, y0 42, y1 43 and 44."""
    X = np.array([[x, y, z] for z in (-5.0, 5.0) for y in (0.0, 20.0) for x in (0.0, 10.0)])
    q = {"x0": (0, 2, 6, 4), "x1": (1, 3, 7, 5), "y0": (0, 1, 5, 4), "y1": (2, 3, 7, 6)}
    tri = np.array([t for a, b, c, d in q.values() for t in ((a, b, c), (a, c, d))])
    return types.SimpleNamespace(xyz=X, tri=tri, trit=np.array([40, 40, 41, 41, 42, 42, 43, 44]))


class SideConditions(unittest.TestCase):
    def test_natural_ground_and_other_by_the_configuration(self):
        cfg = {"Boundaries": {"PMC": {"Attributes": [41]}, "PEC": {"Attributes": [42]}, "LumpedPort": [{"Attributes": [43]}],
                              "Postprocessing": {"Dielectric": [{"Type": "SA", "Attributes": [40]}]}}}
        self.assertEqual(device.side_conditions(cfg, side_mesh()),
                         {"x0": ["natural"], "x1": ["natural"], "y0": ["ground"], "y1": ["natural", "other:43"]})
        cfg = {"Boundaries": {"Ground": {"Attributes": [40]}, "Absorbing": {"Attributes": [41], "Order": 1}}}
        got = device.side_conditions(cfg, side_mesh())
        self.assertEqual((got["x0"], got["x1"], got["y1"]), (["ground"], ["other:41"], ["natural"]))


class ClipRecord(unittest.TestCase):
    def dev(self, side_bc):
        d = {"lo": np.array([0.0, 0.0, -10.0]), "hi": np.array([100.0, 50.0, 10.0])}
        if side_bc is not None:
            d["side_bc_json"] = np.array(json.dumps(side_bc))
        return d

    def corners(self, x0, x1, y0, y1):
        return np.array([[x, y] for x in (x0, x1) for y in (y0, y1)], float)

    def test_a_natural_side(self):
        sb = {"x0": ["natural"], "x1": ["natural"], "y0": ["ground"], "y1": ["natural", "other:7"]}
        r = cut.clip_record(self.dev(sb), np.array([95.0, 25.0]), np.eye(2), self.corners(80, 105, 10, 40))
        self.assertEqual(r["sides"], {"x1": {"axis": 0, "plane": 5.0, "device_side": "x1", "bc": "natural"}})
        self.assertIsNone(r["refused"])
        self.assertEqual((r["dev_lo_model"], r["dev_hi_model"]), ([-95.0, -25.0], [5.0, 25.0]))

    def test_a_turned_frame_finds_the_device_side_and_its_ground(self):
        sb = {"x0": ["natural"], "x1": ["natural"], "y0": ["ground"], "y1": ["natural"]}
        M = np.array([[0.0, -1.0], [1.0, 0.0]])          # model +x = device -y
        r = cut.clip_record(self.dev(sb), np.array([50.0, 3.0]), M, self.corners(40, 60, -4, 20))
        self.assertEqual(r["sides"]["x1"], {"axis": 0, "plane": 3.0, "device_side": "y0", "bc": "ground"})

    def test_any_other_condition_several_or_none_is_refused_clip_bc(self):
        sb = {"x0": ["natural"], "x1": ["natural"], "y0": ["ground"], "y1": ["natural", "other:7"]}
        r = cut.clip_record(self.dev(sb), np.array([50.0, 45.0]), np.eye(2), self.corners(40, 60, 30, 55))
        self.assertEqual(r["refused"], "CLIP-BC (y1: natural+other:7)")
        r = cut.clip_record(self.dev(None), np.array([50.0, 45.0]), np.eye(2), self.corners(40, 60, 30, 55))
        self.assertEqual(r["refused"], "CLIP-BC (y1: none)")


ALL_NATURAL = {k: ["natural"] for k in ("x0", "x1", "y0", "y1")}


def clipped_cut(root, side_bc, hi_x=25.0):
    """the synthetic device with its box ending at x = HI_X (the corner model's widest box reaches x ~ 28) and the corner
    problem cut from it; returns (the frame record, the model folder)."""
    dev = synth.device()
    dev["hi"] = np.array([hi_x, 40.0, 25.0])
    if side_bc is not None:
        dev["side_bc_json"] = np.array(json.dumps(side_bc))
    d = os.path.join(root, "m")
    return cut.cut_problem(localdev.Device(dev), synth.problem(), d, "clip"), d


class ClippedCut(unittest.TestCase):
    def test_a_cut_inside_the_device_is_not_clipped(self):
        with tempfile.TemporaryDirectory() as t:
            rec, d = clipped_cut(t, ALL_NATURAL, hi_x=40.0)
            self.assertTrue(rec["cut_inside_device"])
            self.assertNotIn("clip", entry.load(os.path.join(d, "frame.json")))
            self.assertNotIn("clip_json", np.load(os.path.join(d, "device.npz")).files)

    def test_the_box_stops_at_the_device_wall_in_an_aligned_frame(self):
        with tempfile.TemporaryDirectory() as t:
            rec, d = clipped_cut(t, ALL_NATURAL)
            c = rec["clip"]
            self.assertFalse(rec["cut_inside_device"])
            self.assertIsNone(c["refused"])
            self.assertTrue(np.all(np.isin(np.asarray(rec["M"]), [-1.0, 0.0, 1.0])))
            self.assertEqual([s["device_side"] for s in c["sides"].values()], ["x1"])
            (k, s), = c["sides"].items()
            window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, os.path.join(d, "w"), cut.PAD_UM,
                        synth.R)
            box = entry.load(os.path.join(d, "w", "facts.json"))["box"]
            j = {"x0": 0, "y0": 1, "x1": 2, "y1": 3}[k]
            self.assertEqual(box[j], s["plane"])      # the wall the device ends at is the model box's face
            M, O = np.asarray(rec["M"]), np.asarray(rec["O"])
            self.assertAlmostEqual(float(((np.array([25.0, 0.0]) - O) @ M.T)[s["axis"]]), s["plane"], places=9)

    def test_a_refused_clip_is_not_built_and_nothing_is_meshed(self):
        with tempfile.TemporaryDirectory() as t:
            rec, d = clipped_cut(t, dict(ALL_NATURAL, x1=["other:27"]))
            self.assertEqual(rec["clip"]["refused"], "CLIP-BC (x1: other:27)")
            b = build.build_model(d, synth.R, "PLAIN", list(recipe.PROFILE_OF_RECORD))
            self.assertEqual((b["cause"], b["built"], b["meshes"], b["number"]["word"]), ("CLIP-BC", False, {}, "CLIP-BC"))
            self.assertFalse(os.path.exists(os.path.join(d, "mesh")))
            self.assertEqual(entry.build_cause(b), ("MESH-GATE", ["CLIP-BC (x1: other:27)"]))   # X2 of page 7c3


CUBE_X = [(x, y, z) for z in (0, 1) for y in (0, 1) for x in (0, 1)]      # node k + 1
CUBE_T = [t for a, b, c, d in ((1, 3, 7, 5), (2, 4, 8, 6), (1, 2, 6, 5), (3, 4, 8, 7), (1, 2, 4, 3), (5, 6, 8, 7))
          for t in ((a, b, c), (a, c, d))]                                 # faces x0 x1 y0 y1 z0 z1, attribute 3


def raw(path):
    with open(path, "rb") as f:
        return f.read()


def put(path, data):
    with open(path, "wb") as f:
        f.write(data)


def cube(path, binary=False):
    """the unit cube's surface (12 triangles of attribute 3) and one tetrahedron (attribute 1), Gmsh 2.2 ASCII or binary."""
    if not binary:
        L = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", "8"]
        L += ["%d %g %g %g" % (k + 1, *p) for k, p in enumerate(CUBE_X)]
        L += ["$EndNodes", "$Elements", "13"] + ["%d 2 2 3 3 %d %d %d" % (k + 1, *t) for k, t in enumerate(CUBE_T)]
        put(path, "\n".join(L + ["13 4 2 1 1 1 2 3 5", "$EndElements", ""]).encode())
        return
    i4 = lambda *v: np.array(v, "<i4").tobytes()  # noqa: E731
    b = b"$MeshFormat\n2.2 1 8\n" + i4(1) + b"\n$EndMeshFormat\n$Nodes\n8\n"
    b += b"".join(i4(k + 1) + np.array(p, "<f8").tobytes() for k, p in enumerate(CUBE_X)) + b"\n$EndNodes\n$Elements\n13\n"
    b += i4(2, 12, 2) + b"".join(i4(k + 1, 3, 3, *t) for k, t in enumerate(CUBE_T)) + i4(4, 1, 2) + i4(13, 1, 1, 1, 2, 3, 5)
    put(path, b + b"\n$EndElements\n")


X1 = {"x1": {"axis": 0, "plane": 1.0, "device_side": "x1", "bc": "natural"}}
Y0G = {"y0": {"axis": 1, "plane": 0.0, "device_side": "y0", "bc": "ground"}}


class Retag(unittest.TestCase):
    def check(self, binary):
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "thick-base.msh2")
            cube(p, binary)
            before = raw(p)
            self.assertEqual(clip.retag(p, dict(X1, **Y0G), 3), {"x1": [2, 1.0], "y0": [2, 1.0]})
            m = msh2.read(p)
            self.assertEqual(sorted(m.trit.tolist()), [3] * 8 + [11461] * 2 + [11462] * 2)
            self.assertEqual(m.trit[2:4].tolist() + m.trit[4:6].tolist(), [11461, 11461, 11462, 11462])
            self.assertEqual(m.tett.tolist(), [1])
            after = raw(p)
            if binary:   # the physical tag of 4 triangles and nothing else
                self.assertEqual((len(after), sum(a != b for a, b in zip(before, after)) <= 16), (len(before), True))
            self.assertEqual(clip.retag(p, dict(X1, **Y0G), 3), {"x1": [2, 1.0], "y0": [2, 1.0]})   # idempotent
            self.assertEqual(raw(p), after)
            with self.assertRaises(clip.ClipNoFace) as x:   # the clip's one refusal (P10BC-R165 (2))
                clip.retag(p, {"x1": dict(X1["x1"], plane=2.0)}, 3)
            self.assertIn("CLIP-NO-FACE", str(x.exception))

    def test_ascii(self):
        self.check(False)

    def test_binary_in_place(self):
        self.check(True)

    def test_apply_moves_the_manifest_once_and_leaves_an_unclipped_cut_alone(self):
        with tempfile.TemporaryDirectory() as t:
            cube(os.path.join(t, "thick-base.msh2"))
            man = {"attributes": {"exterior_boundary": {"attribute": 3, "dimension": 2}}, "sha256": "", "bytes": 0,
                   "surface_area_um2": {"3": 6.0}}
            put(os.path.join(t, "thick-base.json"), json.dumps(man).encode())
            self.assertIsNone(clip.apply({}, t, "base"))
            self.assertEqual(entry.load(os.path.join(t, "thick-base.json")), man)
            dev = {"clip_json": np.array(json.dumps({"sides": X1}))}
            for _ in range(2):
                rec = clip.apply(dev, t, "base")
                m = entry.load(os.path.join(t, "thick-base.json"))
                self.assertEqual(m["surface_area_um2"], {"3": 5.0, "11461": 1.0})
            self.assertEqual(m["attributes"]["exterior_clip"], {"attribute": 11461, "dimension": 2})
            self.assertEqual(m["sha256"], msh2.sha256_file(os.path.join(t, "thick-base.msh2")))
            self.assertEqual((rec["sides"]["x1"]["triangles"], rec["sides"]["x1"]["attribute"]), (2, 11461))
            self.assertEqual(entry.load(os.path.join(t, "clip-base.json")), rec)


class Legs(unittest.TestCase):
    MANIFEST = {n: {"attribute": a, "dimension": d} for n, a, d in (
        ("substrate", 1, 3), ("vacuum", 2, 3), ("exterior_boundary", 3, 2), ("ground_air", 4, 2), ("ground_substrate", 5, 2),
        ("substrate_air", 6, 2), ("c1_l1_x_air", 7, 2), ("c1_l1_x_substrate", 8, 2), ("substrate_backside", 9, 2),
        ("exterior_clip", 11461, 2), ("exterior_clip_ground", 11462, 2))}
    DRIVE = {"rows": ["lift-001"] + ["mode-%03d" % j for j in range(80)], "K": 80,
             "groups": [{"group": 0, "attributes": [4, 5]}, {"group": 1, "attributes": [7, 8]}]}

    def leg(self, have):
        return configure.leg_config(self.DRIVE, self.MANIFEST, have, "/m/thick-base.msh2", "/t", "/o.csv",
                                    [0.0, 0.0, 1.0, 1.0], 0.0, 1.9, 2)["Boundaries"]

    def test_no_trace_no_edge_on_a_clip_face_and_a_ground_side_in_the_ground(self):
        plain, b = self.leg(set(range(3, 10))), self.leg(set(range(3, 10)) | {11461, 11462})
        self.assertEqual({tuple(p["Attributes"]) for p in b["PrescribedPotential"]}, {(3, 9)})
        for e in b["Postprocessing"]["Dielectric"]:
            self.assertEqual(e["EdgeExcludeAttributes"], [3, 9, 11461, 11462])
        self.assertEqual(b["Ground"], {"Attributes": [4, 5, 11462]})
        self.assertEqual(plain["Ground"], {"Attributes": [4, 5]})
        self.assertEqual(plain["Postprocessing"]["Dielectric"][0]["EdgeExcludeAttributes"], [3, 9])
        self.assertNotIn(11462, self.leg(set(range(3, 10)) | {11461})["Ground"]["Attributes"])

    def test_the_clip_plane_pieces_leave_the_last_slot(self):
        pset = {"Planes": [{"SurfaceZ": 0.0, "Polygons": [{"Outer": [[0.0, 0.0], [10.0, 0.0], [10.0, -3.0], [0.0, -3.0]],
                                                            "Holes": []}]}]}
        claim = [[0.0, 0.0, 0.0, 5.0, 0.0, 0.0]]
        on = lambda P: [p for p in P if p[0] == p[3] == 10.0]  # noqa: E731  (the pieces on the plane x = 10)
        self.assertEqual(len(on(configure.other_pieces(pset, 0.0, claim, [0.0, -5.0, 10.0, 5.0], 1.9))), 1)
        other = configure.other_pieces(pset, 0.0, claim, [0.0, -5.0, 10.0, 5.0], 1.9, clip_planes=[(0, 10.0)])
        self.assertEqual(on(other), [])
        self.assertEqual(len(other), 3)            # y = 0 from x = 5, y = -3 and x = 0 stay
        configure.check_partition(pset, 0.0, [claim], other)


class ReTagAfterAPassingGate(unittest.TestCase):
    """the base / retry attempt (devcut.mesh.attempt) and every level (devcut.build.level, the gap check leg's too) re-tag
    the thick mesh after a PASSING gate only, and record it; a cut without a clip record is left as it is."""

    def run_step(self, step, passing, clipped=True):
        from unittest import mock
        with tempfile.TemporaryDirectory() as t:
            cube(os.path.join(t, "thick-x.msh2"))
            put(os.path.join(t, "thick-x.json"), json.dumps({"attributes": {"exterior_boundary": {"attribute": 3,
                                                                                                  "dimension": 2}}}).encode())
            put(os.path.join(t, "mesh-x.json"), json.dumps({"thick": {"ok": True}, "thin": {"ok": True}}).encode())
            put(os.path.join(t, "thin-x.msh2"), b"")   # the thin mesh the record names (unread: the gates stubbed; R169b)
            w = types.SimpleNamespace(job=lambda *a, **k: "DONE", gmsh={}, region_size_max_um=None,
                                      wall_end_extent_um=None, far=None,
                                      gated=lambda tag, gates: None)   # the seed way's rule: no seed in this build
            dev = {"clip_json": np.array(json.dumps({"sides": X1}))} if clipped else {}
            g = {"pass": passing, "failed": [] if passing else ["G7"], "G8": {"thick_tets": 1}}
            with mock.patch.object(build.gates, "main", return_value=g):
                rec = step(w, dev, t, "x")
            return rec, sorted(set(msh2.read(os.path.join(t, "thick-x.msh2")).trit.tolist()))

    def test_the_attempt_and_the_level(self):
        from devcut import mesh
        steps = (lambda w, dev, t, tag: mesh.attempt(w, dev, t, tag, (0.1,), 1.9),
                 lambda w, dev, t, tag: build.level(w, dev, t, tag, (0.1,), "base", 1.9))
        for step in steps:
            rec, tags = self.run_step(step, True)
            self.assertEqual((tags, rec["clip"]["sides"]["x1"]["triangles"]), ([3, 11461], 2))
            rec, tags = self.run_step(step, False)
            self.assertEqual((tags, "clip" in rec), ([3], False))
            rec, tags = self.run_step(step, True, clipped=False)
            self.assertEqual((tags, "clip" in rec), ([3], False))


if __name__ == "__main__":
    unittest.main()
