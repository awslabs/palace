# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R41 (decision 2493): THE BUILDERS READ NO PORT. A lumped-port square in the device changes nothing the cut writes
(the polygon sets and the facts byte for byte the same as without it: no port square, gap axis (R40's, withdrawn) or port
note), and no module of the builder but the device reader and the local device (which carry the device's arrays; their
port list is OWED with device.py's definition, P10BC-R44, R45) names a port record."""
import json
import os
import sys
import tempfile
import unittest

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


class ReadsNoPort(unittest.TestCase):
    def test_a_port_square_changes_nothing_the_cut_writes(self):
        f0, sets0 = written(synth.device())
        for sq in ((-6.0, 2.0, 10.0, 14.0), (10.0, 14.0, -6.0, 2.0), (4.0, 8.0, 4.0, 8.0)):  # across a gap; on the island
            f, sets = written(with_port(*sq))
            self.assertEqual(sets, sets0, sq)
            self.assertEqual(f, f0, sq)
        self.assertFalse([k for k in f0 if "port" in k])

    def test_no_module_of_the_builder_names_a_port_record(self):
        pkg = os.path.join(HERE, "..")
        words = ("ports_tri", "ports_attr", "port_squares", "port_gap_axes", "gap_axis", "GapAxis", "by_port", "LumpedPort")
        readers = sorted(n for n in os.listdir(pkg) if n.endswith((".py", ".jl")) and any(
            w in text(os.path.join(pkg, n)) for w in words))
        self.assertEqual(readers, ["device.py", "localdev.py"])


if __name__ == "__main__":
    unittest.main()
