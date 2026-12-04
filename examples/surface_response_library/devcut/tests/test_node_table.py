# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""S-R6 (2), S-R8: THE NODE TABLE REACHES THE BUILD LIST. A leg's nodes = the smallest n with N m(n) / n <= 3/4 of a node,
N = its H1 unknowns at its Order from its thick mesh's counts (devcut.gates.mesh_counts); above the table a MEASUREMENT-LEG
on 4 nodes, a second one REFUSED-TABLE; the plan step's table (the harness's, by --node-table) replaces the default.
(The lane checks the default against the harness's own sprrun.build.leg_nodes on a grid of unknown counts.)
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import json
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import buildlist, configure, gates  # noqa: E402


class NodeTable(unittest.TestCase):
    def test_the_rulings_numbers_are_the_default(self):
        self.assertEqual(buildlist.NODE_TABLE, {"bytes_per_unknown": [73000, 73000, 92000], "node_bytes": 1594700000000,
                                                "share": [3, 4], "measurement_nodes": 4})

    def test_the_limits_of_one_two_and_three_nodes(self):
        for n, want in ((0, (1, "TABLE")), (16383904, (1, "TABLE")), (16383905, (2, "TABLE")), (32767808, (2, "TABLE")),
                        (32767809, (3, "TABLE")), (39000815, (3, "TABLE")), (39000816, (4, "MEASUREMENT-LEG"))):
            self.assertEqual(buildlist.leg_nodes(n), want, n)
        self.assertEqual(buildlist.leg_nodes(39000816, measured_before=1), (None, "REFUSED-TABLE"))
        self.assertEqual(buildlist.leg_nodes(39000815, measured_before=1), (3, "TABLE"))

    def test_a_table_given_replaces_the_default(self):
        t = dict(buildlist.NODE_TABLE, bytes_per_unknown=[146000, 146000, 184000])
        self.assertEqual(buildlist.leg_nodes(16383904, t), (2, "TABLE"))
        self.assertEqual(buildlist.leg_nodes(8191952, t), (1, "TABLE"))


class Unknowns(unittest.TestCase):
    def test_two_tetrahedra_on_one_face(self):
        c = gates.mesh_counts(np.array([[0, 1, 2, 3], [1, 2, 3, 4]]))
        self.assertEqual(c, {"V": 5, "E": 9, "F": 7, "T": 2})
        self.assertEqual([buildlist.unknowns(c, p) for p in (1, 2, 3, 4)], [5, 14, 30, 55])
        one = gates.mesh_counts(np.array([[7, 3, 9, 5]]))
        self.assertEqual(buildlist.unknowns(one, 4), 35)          # (p + 1)(p + 2)(p + 3) / 6 on one tetrahedron
        self.assertEqual(configure.ORDER, 4)

    def test_the_wide_vertex_numbering_path(self):
        tet = np.array([[0, 1, 2, 3], [1, 2, 3, 4]]) * (1 << 19) + 5
        self.assertEqual(gates.mesh_counts(tet), {"V": 5, "E": 9, "F": 7, "T": 2})


def model(root, counts):
    os.makedirs(os.path.join(root, "lib"))
    with open(os.path.join(root, "lib", "legs.json"), "w") as f:
        json.dump({"legs": [{"name": "thick-%s" % t, "tag": t, "sources": 83} for t in counts]}, f)
    with open(os.path.join(root, "build.json"), "w") as f:
        json.dump({"sizes": [{"tag": t, "thick_tets": c["T"], "thick_counts": c} for t, c in counts.items()]}, f)
    return root


class BuildList(unittest.TestCase):
    def test_nodes_by_the_table_and_a_second_measurement_leg_refused(self):
        small = {"V": 250000, "E": 1750000, "F": 3000000, "T": 1507538}             # 16,007,538 unknowns
        big = {k: 3 * v for k, v in small.items()}                                   # 48,022,614
        with tempfile.TemporaryDirectory() as d:
            rows = buildlist.model_rows(model(os.path.join(d, "a"), {"r": small, "r2": big}), "p", "/p.json", "3d/k")
            self.assertEqual([(r["layout"], r["node_word"], r["unknowns"], r["peak_gb"]) for r in rows],
                             [("r8g.48xlarge:1:192", "TABLE", 16007538, 1168.6),
                              ("r8g.48xlarge:4:192", "MEASUREMENT-LEG", 48022614, 1104.5)])
            with self.assertRaises(ValueError) as x:
                buildlist.model_rows(model(os.path.join(d, "b"), {"r": big, "r2": big}), "p", "/p.json", "3d/k")
            self.assertIn("REFUSED-TABLE", str(x.exception))
            t = dict(buildlist.NODE_TABLE, bytes_per_unknown=[146000, 146000, 184000, 184000])
            rows = buildlist.model_rows(os.path.join(d, "a"), "p", "/p.json", "3d/k", node_table=t)
            self.assertEqual([r["layout"] for r in rows], ["r8g.48xlarge:2:192", "r8g.48xlarge:4:192"])


if __name__ == "__main__":
    unittest.main()
