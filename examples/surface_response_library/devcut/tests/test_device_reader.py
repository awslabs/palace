# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE DEVICE FROM ITS MESH AND CONFIGURATION (rule C1), THE GROUND (note 2.1), A SEVERED GROUND STAYS ONE CONDUCTOR (C4,
mutation M8), NO PORT DRAWN (F2, mutation M9), on the synthetic one-plane device of synth_mesh.py.
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import copy
import json
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import cut, device, jgap, localdev, msh2, window  # noqa: E402
from devcut.tests import synth_mesh  # noqa: E402

A = synth_mesh.ATTR


def island_problem(dev, R=1.9):
    """a plain window on the island's top edge (y = 5, x in [-3, 3]); its pieces: the island's ring (OWN, served)."""
    own = int(dev["metal_comp"][dev["metal_attr"] == A["island"]][0])
    ring = np.array([(-5.0, -5.0), (5.0, -5.0), (5.0, 5.0), (-5.0, 5.0), (-5.0, -5.0)])
    S = np.array([(3.0, 5.0), (-3.0, 5.0)])
    return {"kind": "window", "R": R, "O": np.array([0.0, 5.0]), "chord": np.array([[-1.0, 0.0], [0.0, -1.0]]), "S": [S],
            "z0": 0.0, "A": ring[:-1], "B": ring[1:], "lab": np.ones(4, np.int64), "cond": np.full(4, own),
            "own": own, "ground": [int(dev["ground_comp"])]}


class DeviceReader(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.mesh = os.path.join(cls.tmp.name, "device.msh")
        cls.config = synth_mesh.write(cls.mesh)
        cls.m = msh2.read(cls.mesh)
        cls.dev = device.read_device(cls.m, cls.config)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_spec_by_rule(self):
        spec = device.spec_from_config(self.config, self.m)
        want = {"metal": [A["ground"], A["island"], A["bump"]], "bump": [A["bump"]], "exterior": [A["exterior"]],
                "ports": [A["port"]], "gap": [A["gap"]], "substrate": [1], "vacuum": [3]}
        self.assertEqual({k: spec[k] for k in want}, want)
        self.assertNotIn("ground", spec)                               # P10BC-R36: the Ground block is not an input
        self.assertEqual(spec["mesh_sha256"], msh2.sha256_file(self.mesh))

    def test_conductors_and_ground(self):
        comp, attr = self.dev["metal_comp"], self.dev["metal_attr"]
        self.assertEqual(len(np.unique(comp)), 3)                       # the U, the island, the bump's triangle
        self.assertEqual(len(np.unique(comp[attr == A["ground"]])), 1)  # the U is one piece (joined by its row)
        self.assertEqual(self.dev["ground_comp"], int(comp[attr == A["ground"]][0]))  # no Ground block: the largest
        self.assertEqual(json.loads(str(self.dev["planes_json"])), [{"z": 0.0, "facing": "up", "substrate_thickness": 10.0}])

    def test_the_reference_metal_is_read_from_the_metal_alone(self):
        """P10BC-R36: the largest piece (the U) under every Ground block, the block's pieces recorded as information; one
        cut under a configuration without a Ground block, with one on the U, and with one on the island: every file the
        cut writes (kinds, the row, the local device, the polygon sets and facts the mesher reads) byte for byte equal."""
        u = int(self.dev["metal_comp"][self.dev["metal_attr"] == A["ground"]][0])
        isl = int(self.dev["metal_comp"][self.dev["metal_attr"] == A["island"]][0])
        seen = []
        for name, block, pieces in (("none", None, []), ("on-u", [A["ground"]], [u]), ("on-island", [A["island"]], [isl]),
                                    ("on-both", [A["ground"], A["island"]], sorted([u, isl]))):
            c = json.loads(json.dumps(self.config))
            if block:
                c["Boundaries"]["Ground"] = {"Attributes": block}
            d = device.read_device(self.m, c)
            self.assertEqual((int(d["ground_comp"]), json.loads(str(d["ground_block_json"]))), (u, {"pieces": pieces, "rule_piece": u}))
            out = os.path.join(self.tmp.name, "r36-" + name)
            cut.cut_problem(localdev.Device(d), island_problem(d), out, "r36")
            window.main(os.path.join(out, "device.npz"), os.path.join(out, "row.json"), 0, os.path.join(out, "w"), cut.PAD_UM, 1.9)
            files = {}
            for t, _, fs in os.walk(out):
                for f in fs:
                    with open(os.path.join(t, f), "rb") as fh:
                        files[os.path.relpath(os.path.join(t, f), out)] = fh.read()
            seen.append(files)
        self.assertIn("kinds.json", seen[0])
        self.assertTrue(all(s == seen[0] for s in seen[1:]))

    def test_a_tie_of_the_two_largest_pieces_is_refused(self):
        with self.assertRaisesRegex(ValueError, "GROUND-TIE"):
            device.ground_conductor([2.0, 5.0, 5.0 * (1.0 - 1e-12)])
        self.assertEqual(device.ground_conductor([2.0, 5.0, 5.0 * (1.0 - 1e-6)]), 1)

    def cut(self, name, R=1.9):
        d = os.path.join(self.tmp.name, name)
        P = island_problem(self.dev, R)
        rec = cut.cut_problem(localdev.Device(self.dev), P, d, name)
        window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, os.path.join(d, "w"), cut.PAD_UM, R)
        out = []
        for f in ("kinds.json", "w/pset-thick.json", "w/pset-thin.json", "w/facts.json"):
            with open(os.path.join(d, f)) as fh:
                out.append(json.load(fh))
        return (rec, *out)

    def test_one_piece_carrying_two_labels_is_one_conductor_not_of_the_class(self):
        """P10BC-R114 item 2 (for B1: a conductor's identity is the metal): the island's right half carries a second metal
        label, the two touching along x = 0 (by its labels: two conductors 0 um apart, of the class); the reader's
        conductor is the connected piece: one island, and the cut's class record is the one-label device's."""
        m2 = copy.copy(self.m)
        x = self.m.xyz[self.m.tri].mean(1)[:, 0]
        m2.trit = np.where((self.m.trit == A["island"]) & (x > 0.0), 12, self.m.trit)
        c2 = json.loads(json.dumps(self.config))
        c2["Boundaries"]["PEC"]["Attributes"].append(12)
        d2 = device.read_device(m2, c2)
        attr, comp = d2["metal_attr"], d2["metal_comp"]
        by_label = {a: [window.union_tris(d2["X"], d2["metal_tri"][attr == a])] for a in (A["island"], 12)}
        self.assertEqual(jgap.narrowest_pair(by_label), (0.0, [A["island"], 12]))
        self.assertEqual(len(np.unique(comp[np.isin(attr, [A["island"], 12])])), 1)
        self.assertEqual(len(np.unique(comp)), 3)
        out = os.path.join(self.tmp.name, "two-labels")
        cut.cut_problem(localdev.Device(d2), island_problem(d2), out, "two-labels")
        window.main(os.path.join(out, "device.npz"), os.path.join(out, "row.json"), 0, os.path.join(out, "w"), cut.PAD_UM, 1.9)
        with open(os.path.join(out, "w", "pset-thick.json")) as fh:
            cls = jgap.junction_gap_class(json.load(fh), 1.9)
        self.assertFalse(cls["class"])
        self.assertEqual(cls, jgap.junction_gap_class(self.cut("one-label")[2], 1.9))

    def test_severed_ground_is_one_conductor(self):
        """M8: the box cuts the U's row away; its two columns stay ONE conductor, the device's ground."""
        rec, kinds, thick, _, facts = self.cut("m8")
        labels = [q["Conductor"] for q in thick["Planes"][0]["Polygons"]]
        self.assertEqual(labels.count("ground"), 2)
        self.assertEqual(sorted(v["kind"] for v in kinds["conductors"].values()), ["GROUND", "OWN"])
        self.assertEqual(rec["conductors"], 2)
        self.assertEqual(facts["pieces_expected"], 3)

    def test_the_cut_reads_no_port(self):
        """P10BC-R41 (decision 2493): a port of R = 50 ohm, of L = 3 nH, of L = -3 nH and NO port give the same cut: the
        same polygon sets and facts, no port field in the facts, the class from the metal alone."""
        got = []
        for kind in ({"R": 50.0}, {"L": 3e-9}, {"L": -3e-9}, None):
            c = json.loads(json.dumps(self.config))
            port = {k: v for k, v in c["Boundaries"]["LumpedPort"][0].items() if k not in ("R", "L", "C")}
            c["Boundaries"]["LumpedPort"] = [dict(port, **kind)] if kind else []
            dev = device.read_device(self.m, c)
            d = os.path.join(self.tmp.name, "r41-%s" % (kind and list(kind.values())[0]))
            cut.cut_problem(localdev.Device(dev), island_problem(dev), d, "r41")
            window.main(os.path.join(d, "device.npz"), os.path.join(d, "row.json"), 0, os.path.join(d, "w"), cut.PAD_UM, 1.9)
            files = {}
            for f in ("pset-thick.json", "pset-thin.json", "facts.json"):
                with open(os.path.join(d, "w", f)) as fh:
                    files[f] = json.load(fh)
            got.append((jgap.junction_gap_class(files["pset-thick.json"], 1.9), files))
        self.assertEqual((got[0][0]["class"], got[0][0]["by_sentence"]), (False, False))
        self.assertFalse([k for k in got[0][1]["facts.json"] if "port" in k])
        self.assertFalse([n for n in got[0][1]["facts.json"]["notes"] if n.startswith("PORT-")])
        for g in got[1:]:
            self.assertEqual(g, got[0])

    def test_port_not_drawn(self):
        """F2: no port in either polygon set; M9: a port drawn fails the check."""
        _, _, thick, thin, _ = self.cut("f2")
        self.assertNotIn("Ports", thick)
        window.check_no_port(thick, thin)
        drawn = json.loads(json.dumps(thin))
        sq = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
        drawn["Planes"][0]["Polygons"].append({"Conductor": "port_%d" % A["port"], "Outer": sq, "Holes": []})
        with self.assertRaisesRegex(ValueError, "F2"):
            window.check_no_port(thick, drawn)
        with self.assertRaisesRegex(ValueError, "F2"):
            window.check_no_port(dict(thick, Ports=[{"Index": 1}]), thin)


class MetalTable(unittest.TestCase):
    """P10BC-R118: the one table's precedence (W-c1-3) and the reference metal beside an exterior-only conductor."""

    def test_a_refused_word_beside_a_metal_word_is_refused(self):
        b = {"Boundaries": {"PEC": {"Attributes": [10]}, "Conductivity": [{"Attributes": [10], "Conductivity": 1e7}]}}
        m = device.boundary_materials(b)[10]
        self.assertEqual((m["class"], m["word"]), ("REFUSED", "Conductivity"))

    def test_an_exterior_only_conductor_is_never_the_reference(self):
        from devcut.tests.test_metal_fixture import FIXTURE, load   # case M3: a box enclosure ALONE beside one film
        d = os.path.join(FIXTURE, "M3")
        dev = device.read_device(os.path.join(d, "mesh.msh2"), load(os.path.join(d, "config.json")))
        self.assertEqual(len(dev["comp_area"]), load(os.path.join(d, "expected.json"))["n_conductors"])
        film = int(dev["metal_comp"][0])
        self.assertEqual(int(dev["ground_comp"]), film)
        self.assertEqual(sorted(dev["comp_area"].tolist())[0], 0.0)   # the enclosure: exterior faces only, no chain area
