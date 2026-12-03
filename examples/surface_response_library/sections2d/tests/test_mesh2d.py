# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

import hashlib
import json
import math
import os
import tempfile
import unittest

import numpy as np
from limit.profile import ProfileRefused
from sections2d import drive as DV
from sections2d import gates2d as GT
from sections2d import mesh2d as MH
from sections2d import smp as S
from sections2d.tests.test_smp import of_record

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures")

try:
    import gmsh  # noqa: F401

    HAVE_GMSH = True
except ImportError:
    HAVE_GMSH = False
needs_gmsh = unittest.skipUnless(HAVE_GMSH, "the mesher needs gmsh's Python API")


def jsonl(name):
    with open(os.path.join(FIXTURES, name)) as f:
        return [json.loads(line) for line in f]


def stored_smps():
    return {r["sha"]: r["smp"] for r in jsonl("smp_stored.jsonl")}


def mesh(smp, kind, h, tmp, **kw):
    """(the mesh sha256, the mesher's record, the arrays) of one leg."""
    path = os.path.join(tmp, "%s.msh" % kind)
    rec, data = MH.make_mesh(smp, kind, h, DV.knots(smp), path, **kw)
    with open(path, "rb") as f:
        digest = hashlib.sha256(f.read()).hexdigest()
    os.remove(path)
    return digest, rec, data


@needs_gmsh
class StoredLegTest(unittest.TestCase):
    """T-A on the fixture: stored legs remade byte for byte, their eight gates equal."""

    def test_the_stored_legs_are_remade_byte_for_byte(self):
        smps, rows = stored_smps(), jsonl("legs_stored.jsonl")
        self.assertEqual(len(rows), 4)
        with tempfile.TemporaryDirectory() as tmp:
            for row in rows:
                with self.subTest(sha=row["sha"][:12], kind=row["kind"]):
                    smp = smps[row["sha"]]
                    digest, rec, data = mesh(smp, row["kind"], row["h_um"], tmp)
                    self.assertEqual(digest, row["mesh_sha256"])
                    g, cls, ok = GT.gates(smp, data, row["kind"])
                    self.assertTrue(ok)
                    self.assertEqual(json.loads(json.dumps(g)), row["gates"])
                    self.assertLess(cls["h_edge_over_R"], 0.1)

    def test_the_retry_growth_gives_another_mesh(self):
        row = jsonl("legs_stored.jsonl")[0]
        smp = stored_smps()[row["sha"]]
        with tempfile.TemporaryDirectory() as tmp:
            digest, rec, _ = mesh(smp, row["kind"], row["h_um"], tmp, growth=MH.GROWTH / 2)
        self.assertNotEqual(digest, row["mesh_sha256"])
        self.assertEqual(rec["growth"], 0.05)


def flip_chip():
    raw = {
        "own": [[-5.7, -2.0, "gnd"], [0.0, 2.6, "sig"], [4.0, 5.7, "gnd"]],
        "own_label": "sig",
        "ground": ["gnd"],
        "facing": {"g": 4.8, "intervals": [[-5.7, -1.0, "gnd"], [1.5, 5.7, "gnd"]]},
    }
    return S.canonical(of_record(raw))


class GeometryTest(unittest.TestCase):
    """The straight-line graph: closed loops, one class per line, owned lines within R."""

    def test_the_loops_close_and_every_class_is_named(self):
        smp = flip_chip()
        for kind in ("thick", "thin"):
            edges = MH.final_edges(smp, kind, DV.knots(smp))
            self.assertEqual([e[0] for e in edges], [1, 2, 3])
            for reg, V, C, K in edges:
                self.assertEqual(V[0], V[-1])
                self.assertEqual(len(V), len(C) + 1)
                self.assertEqual(K, [None] * len(C))  # a vertical sharp profile: no arc
            attr = MH.attributes(edges)
            self.assertEqual(attr[("WALL", -1, 0)], 1)
            types = {c[0] for c in attr}
            want = (
                {"SA", "MS", "MA", "FSA", "FMS", "FMA"}
                if kind == "thick"
                else {"SA", "METAL"}
            )
            self.assertTrue(want <= types, (kind, types))

    def test_owned_lines_lie_within_r_of_the_edge_and_in_the_cell(self):
        smp = flip_chip()
        for reg, V, C, _ in MH.final_edges(smp, "thick", DV.knots(smp)):
            for p, q, c in zip(V[:-1], V[1:], C):
                m = ((p[0] + q[0]) / 2, (p[1] + q[1]) / 2)
                inside = (m[0] ** 2 + m[1] ** 2) ** 0.5 <= smp["R"]
                inside = inside and smp["cell"][0] <= m[0] <= smp["cell"][1]
                if c[0] in ("SA", "MS", "MA"):
                    self.assertEqual(c[2], int(inside), (p, q, c))
                else:
                    self.assertEqual(c[2], 0)

    def test_the_wall_is_split_at_every_free_knot(self):
        smp = flip_chip()
        kn = DV.knots(smp)
        wall = set()
        for reg, V, C, _ in MH.final_edges(smp, "thick", kn):
            wall |= {p for p, q, c in zip(V[:-1], V[1:], C) if c[0] == "WALL"}
        knots = {tuple(map(S.qz, p)) for p, g in zip(kn["xy"], kn["group"]) if g < 0}
        self.assertEqual(knots - wall, set())

    def test_the_singular_points_and_the_size_rule(self):
        smp = flip_chip()
        thick, thin = MH.singular_points(smp, "thick"), MH.singular_points(smp, "thin")
        self.assertEqual(
            len(thick), 3 * len(thin)
        )  # film corner, metal foot, pedestal foot
        self.assertIn((0.0, 0.1), thick)
        size = MH.size_rule([(0.0, 0.0)], 0.002)
        self.assertEqual(size(2, 0, 0.0, 0.0, 0.0, 0.0), 0.002)
        self.assertAlmostEqual(size(2, 0, 1.0, 0.0, 0.0, 0.0), 0.1, places=12)
        self.assertEqual(size(2, 0, 100.0, 0.0, 0.0, 0.0), 10.0)

    def test_a_facing_sheet_beyond_the_wall_draws_two_regions(self):
        raw = {"own": [[0.0, 5.7, "g"]], "own_label": "g", "ground": ["g"]}
        smp = S.canonical(of_record(dict(raw, facing={"g": 5.66, "intervals": []})))
        edges = MH.final_edges(smp, "thick", DV.knots(smp))
        self.assertEqual([e[0] for e in edges], [1, 2])


ROUND = {"angle_deg": 80.0, "r_top": 0.01, "r_bot": 0.01}


def edge(profile, **kw):
    """The isolated own edge (metal on x > 0) with the given profile."""
    raw = {"own": [[0.0, 5.7, "s"]], "own_label": "s", "profile": profile}
    return S.canonical(of_record(dict(raw, **kw)))


class ProfileTest(unittest.TestCase):
    """The drawn profile (note 7.8; W-P10a-14, W-P10a-15)."""

    def test_a_vertical_sharp_profile_gives_the_points_of_a2(self):
        (ped, kp), (film, kf) = MH.profile_shape(S.PROFILE)
        self.assertEqual(
            (ped, film, kp + kf),
            ([(0.0, -0.05), (0.0, 0.0)], [(0.0, 0.0), (0.0, 0.1)], [None] * 2),
        )
        self.assertIsNone(MH.profile_misfit(edge(S.PROFILE)))

    def test_the_fillets_are_tangent_to_their_faces(self):
        (ped, kp), (film, kf) = MH.profile_shape(dict(S.PROFILE, **ROUND))
        c = 1 / math.tan(math.radians(80.0))
        self.assertEqual((ped[-1], film[0]), ((0.0, 0.0), (0.0, 0.0)))  # the foot: sharp
        self.assertEqual(
            (ped[0][1], film[-1][1], kp, kf[0]), (-0.05, 0.1, kp[:1] + [None], None)
        )
        faces = (
            (1, 0),
            (c, -1),
            (-c, 1),
            (1, 0),
        )  # floor, etched wall, film face, top face
        for p, k, d in zip(
            (ped[0], ped[1], film[1], film[2]), kp[:1] * 2 + kf[1:] * 2, faces
        ):
            w = (p[0] - k[0], p[1] - k[1])
            self.assertAlmostEqual(math.hypot(*w), 0.01, places=12)
            self.assertAlmostEqual(w[0] * d[0] + w[1] * d[1], 0.0, places=12)

    @needs_gmsh
    def test_a_rounded_leg_has_its_arc_nodes_on_the_circle_at_r_over_8(self):
        smp = edge(ROUND)
        arcs = MH.arcs(smp, "thick")
        self.assertEqual(len(arcs), 2)  # one end inside: its top and its trench fillets
        self.assertEqual(MH.singular_points(smp, "thick"), [(0.0, 0.0)])  # the foot alone
        with tempfile.TemporaryDirectory() as tmp:
            data = mesh(smp, "thick", 0.004, tmp)[2]
        seen = 0
        for e in data["seg"].values():
            P = data["X"][e]
            for k, r, _, _ in arcs:
                if np.all(np.abs(np.hypot(P[..., 0] - k[0], P[..., 1] - k[1]) - r) < 1e-9):
                    seen += 1  # min(h, r / 8) = 1.25 nm at h = 4 nm (W5)
                    longest = np.linalg.norm(P[:, 1] - P[:, 0], axis=1).max()
                    self.assertLessEqual(longest, 1.05 * r / 8)
        self.assertEqual(seen, 2)
        self.assertTrue(GT.gates(smp, data, "thick")[2])

    @needs_gmsh
    def test_the_owned_circle_cuts_a_sloped_wall_and_an_arc_alike_in_both_loops(self):
        own = [[-5.7, -1.91, "g"], [0.0, 1.0, "s"], [1.905, 5.7, "g"]]  # feet just beyond R
        smp = edge(ROUND, own=own, ground=["g"])
        at_r = {1: set(), 2: set()}
        for reg, V, C, K in MH.final_edges(smp, "thick", DV.knots(smp)):
            for p, q, c, k in zip(V[:-1], V[1:], C, K):
                if (
                    c[0] == "SA"
                    and min(abs(math.hypot(*x) - smp["R"]) for x in (p, q)) < 2e-6
                ):
                    at_r[reg].add((k is not None, tuple(sorted((p, q)))))
        self.assertEqual(at_r[1], at_r[2])  # one line, one arc: the same points both ways
        self.assertEqual(sorted(arc for arc, _ in at_r[1]), [False, False, True, True])
        with tempfile.TemporaryDirectory() as tmp:
            data = mesh(smp, "thick", 0.004, tmp)[2]
        self.assertTrue(GT.gates(smp, data, "thick")[2])

    def test_a_profile_its_smp_cannot_hold_is_refused_by_name(self):
        cases = (
            ({"angle_deg": 2.0}, [[0.0, 2.0, "s"]], "the film [0, 2] (2 um)"),
            (ROUND, [[0.0, 2.6, "s"], [2.61, 5.7, "t"]], "the gap [2.6, 2.61] (0.01 um)"),
            (ROUND, [[0.0, 5.69, "s"]], "the floor from 5.69 to the box wall"),
            (ROUND, [[0.0, 5.6, "s"]], None),
            ({"r_top": 9e-5}, [[0.0, 5.7, "s"]], "r_top 9e-05 um is below 0.0001 um"),
        )
        for prof, own, want in cases:
            why = MH.profile_misfit(edge(prof, own=own))
            self.assertEqual(why if why is None else why[: len(want)], want, why)
        with tempfile.TemporaryDirectory() as tmp, self.assertRaises(ProfileRefused):
            mesh(edge({"angle_deg": 2.0}, own=[[0.0, 2.0, "s"]]), "thick", 0.004, tmp)


if __name__ == "__main__":
    unittest.main()
