# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE WALL BOUND AT A SHALLOW WALL END (MINORS-OWED 162 (a); the window mesher's structured_band.jl cap_wall_end_extent!):
its trigger is the mesh gate WALL-EXTENT's OWN bar, so a column it caps is one the gate refuses as it stands and no mesh
the gate passes moves. Read from the sources (the mesher is Julia; its own cases are test_wall_end_extent.jl):
  (1) the mesher's WALL_EXTENT_MARGIN is devcut.gates.WALL_EXTENT_MARGIN to the bit;
  (2) the trigger reads the points as the mesh file holds them: `written` prints with the msh2 writer's node format;
  (3) the bound reaches it: the builders' thick leg is the graded sweep; the builder's retry (BF-R11, R14: after every cap
      rung refused in plane) gives the 16th token, the window mesher's keyword wall_end_extent_um (the graded sweep only),
      and the gate's bound is that same WALL_DZ_MAX_R x R.
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import os
import re
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build, gates, mesh  # noqa: E402


def source(name):
    with open(os.path.join(mesh.WINDOW_MESHER, name)) as f:
        return f.read()


class WallEndBar(unittest.TestCase):
    def test_margin_is_the_gates(self):
        m = re.findall(r"^const WALL_EXTENT_MARGIN = ([0-9.eE+-]+)", source("structured_band.jl"), re.M)
        self.assertEqual(len(m), 1)
        self.assertEqual(float(m[0]), gates.WALL_EXTENT_MARGIN)
        self.assertIn("bound * (1.0 + WALL_EXTENT_MARGIN)", source("structured_band.jl"))

    def test_written_is_the_writers_format(self):
        fmt = re.findall(r'@printf\(stream, "%d (%\.[0-9]+g) %\.[0-9]+g %\.[0-9]+g\\n", index, point\[1\]',
                         source("PolygonWindowMesh.jl"))
        self.assertEqual(len(fmt), 1)
        self.assertIn('written(v::Float64) = parse(Float64, @sprintf("%s", v))' % fmt[0], source("structured_band.jl"))

    def test_bound_reaches_the_band(self):
        pwm = source("PolygonWindowMesh.jl")
        # BF-R11, R14: the band's bound is the window mesher's own keyword (the builder's retry), never z_interval_max_um
        self.assertIn("wall_end_extent_um=(sweep == :graded ? wall_end_extent_um : NaN)", pwm)
        self.assertNotIn("wall_end_extent_um=(sweep == :graded ? z_interval_max_um", pwm)
        thick = source(os.path.join("..", "..", "surface_response_library", "devcut", "mesher.jl"))
        self.assertIn("sweep=:graded", thick)
        self.assertIn("z_interval_max_um=zmax", thick)
        self.assertIn("wall_end_extent_um=wall_end", thick)
        # the same number both sides: the builder's retry passes WALL_DZ_MAX_R x R (written by repr: exact), as the gate's
        with open(build.__file__) as f:
            self.assertIn("bound = recipe.WALL_DZ_MAX_R * R", f.read())
        with open(mesh.__file__) as f:
            self.assertIn("kw.update(z_interval_max_um=recipe.WALL_DZ_MAX_R * R)", f.read())
        with open(gates.__file__) as f:
            self.assertIn("wall_bound(mt, man_t, R, recipe.WALL_DZ_MAX_R)", f.read())


if __name__ == "__main__":
    unittest.main()
