# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10b-3 (v), ruling P10BC-R40: a lumped-port square's GAP AXIS (the axis of the gap between the two leads that touch
its opposite sides, model frame, leads from the low side to the high side; UNDETERMINED else), recorded in facts.json as
geometry: information only, read by no gate, stamp, key or mesh rule (the polygon sets are the same whatever it says)."""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import cut, localdev, window  # noqa: E402
from devcut.tests import synth  # noqa: E402


def with_port(x0, x1, y0, y1, attr=77):
    """the synthetic device with one lumped-port square (two triangles on plane 0)."""
    dev = synth.device()
    n = len(dev["X"])
    dev["X"] = np.vstack([dev["X"], [(x0, y0, 0.0), (x1, y0, 0.0), (x1, y1, 0.0), (x0, y1, 0.0)]])
    dev["ports_tri"] = np.array([(n, n + 1, n + 2), (n, n + 2, n + 3)], np.int32)
    dev["ports_attr"] = np.full(2, attr, np.int32)
    return dev


def text(path):
    with open(path) as f:
        return f.read()


def written(dev):
    """facts.json and the polygon sets window.main writes for the synthetic problem's cut of DEV."""
    with tempfile.TemporaryDirectory() as d:
        cut.cut_problem(localdev.Device(dev), synth.problem(), d, "p")
        out = os.path.join(d, "w")
        window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, out, cut.PAD_UM, synth.R)
        files = {f: text(os.path.join(out, f)) for f in sorted(os.listdir(out)) if f.startswith("pset")}
        with open(os.path.join(out, "facts.json")) as f:
            return json.load(f), files


class GapAxis(unittest.TestCase):
    def test_the_gap_axis_is_the_model_frames_with_its_leads_low_to_high(self):
        # the synthetic cut's frame turns the layout by -90 deg (e1 = -y): a gap along layout x is the model's y
        f, _ = written(with_port(-6.0, 2.0, 10.0, 14.0))  # the ground at layout x = -6, the island at x = 2
        self.assertEqual(f["port_gap_axes"], [{"attribute": 77, "gap_axis": "y", "leads": ["ground", "c1_metal_a"]}])
        f, _ = written(with_port(10.0, 14.0, -6.0, 2.0))  # the ground at layout y = -6, the island at y = 2
        self.assertEqual(f["port_gap_axes"], [{"attribute": 77, "gap_axis": "x", "leads": ["c1_metal_a", "ground"]}])

    def test_a_square_without_two_opposite_leads_is_undetermined_and_not_refused(self):
        f, _ = written(with_port(4.0, 8.0, 4.0, 8.0))  # on the island: one conductor on every side
        self.assertEqual(f["port_gap_axes"], [{"attribute": 77, "gap_axis": "UNDETERMINED", "leads": []}])
        self.assertEqual(window.port_gap_axis({"x": [[], ["a"]], "y": [["a", "b"], ["b"]]}), ("UNDETERMINED", []))

    def test_no_port_writes_no_field(self):
        f, _ = written(synth.device())
        self.assertNotIn("port_gap_axes", f)

    def test_it_changes_no_polygon_set_and_nothing_reads_it(self):
        f0, sets0 = written(with_port(-6.0, 2.0, 10.0, 14.0))
        with mock.patch.object(window, "port_gap_axis", return_value=("x", ["planted", "leads"])):
            f1, sets1 = written(with_port(-6.0, 2.0, 10.0, 14.0))
        self.assertEqual(sets0, sets1)  # the meshers' inputs byte-equal whatever the field says
        self.assertNotEqual(f0["port_gap_axes"], f1["port_gap_axes"])
        self.assertEqual({k: v for k, v in f0.items() if k != "port_gap_axes"}, {k: v for k, v in f1.items() if k != "port_gap_axes"})
        pkg = os.path.join(HERE, "..")
        readers = sorted(n for n in os.listdir(pkg) if n.endswith((".py", ".jl")) and n != "window.py" and any(
            w in text(os.path.join(pkg, n)) for w in ("port_gap_axes", "gap_axis", "GapAxis")))
        self.assertEqual(readers, [])  # no gate, stamp, key, record or mesh rule of the builder reads it


if __name__ == "__main__":
    unittest.main()
