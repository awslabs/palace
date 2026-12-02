# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

import hashlib
import json
import os
import tempfile
import unittest

from sections2d import drive as DV
from sections2d import gates2d as GT
from sections2d import mesh2d as MH
from sections2d import smp as S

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
    return S.canonical(raw)


class GeometryTest(unittest.TestCase):
    """The straight-line graph: closed loops, one class per line, owned lines within R."""

    def test_the_loops_close_and_every_class_is_named(self):
        smp = flip_chip()
        for kind in ("thick", "thin"):
            edges = MH.final_edges(smp, kind, DV.knots(smp))
            self.assertEqual([reg for reg, _, _ in edges], [1, 2, 3])
            for reg, V, C in edges:
                self.assertEqual(V[0], V[-1])
                self.assertEqual(len(V), len(C) + 1)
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
        for reg, V, C in MH.final_edges(smp, "thick", DV.knots(smp)):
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
        for reg, V, C in MH.final_edges(smp, "thick", kn):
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
        smp = S.canonical(dict(raw, facing={"g": 5.66, "intervals": []}))
        edges = MH.final_edges(smp, "thick", DV.knots(smp))
        self.assertEqual([reg for reg, _, _ in edges], [1, 2])


if __name__ == "__main__":
    unittest.main()
