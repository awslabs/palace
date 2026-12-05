# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""ONE DEFINITION OF THE DEVICE'S METAL IN THE PRODUCT AND THE BUILDERS (P10BC-R44, R118): THE SHARED FIXTURE READ BY BOTH
SUITES. Every case of test/data/identificationv2/metal/ (made by test/identificationv2/metal/make_metal_fixture.py; the
product's test-identificationv2conductors.cpp reads the same cases) through devcut.device.boundary_materials and
device_metal on its msh2 and configuration gives the product's answer: per attribute the class, law, word and Ls; the
metal-kind triangles and the exterior faces (centroid keys round(c / 1e-9), the script's); the conductors AS A PARTITION and
their count; JOINED and ALONE as pieces; a refusal's words. Every expected value is the fixture's. Not mirrored here (the
contract CONTRACT-B1 names them): the printed notes, the outer classes per box plane, the TWO-PIECES nodes, C15's
coincident copies."""
import json
import os
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
from devcut import device, msh2  # noqa: E402

FIXTURE = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))),
                       "test", "data", "identificationv2", "metal")
KEY = 1e-9  # the fixture script's centroid key quantum (mesh units)


def keys(X, tri):
    """each triangle's centroid key, as the fixture script forms it: round(sum of the three vertices / 3 / KEY)."""
    V = X[tri]
    return [tuple(int(k) for k in row) for row in np.round((V[:, 0] + V[:, 1] + V[:, 2]) / 3 / KEY)]


def load(path):
    with open(path) as f:
        return json.load(f)


class TestSharedMetalFixture(unittest.TestCase):
    def test_the_fixture_is_present(self):
        self.assertTrue(os.path.isdir(FIXTURE), "the shared fixture %s is missing" % FIXTURE)
        for name in os.listdir(FIXTURE):
            for f in ("config.json", "expected.json", "mesh.msh2"):
                self.assertTrue(os.path.isfile(os.path.join(FIXTURE, name, f)), (name, f))

    def test_every_case_gives_the_products_answer(self):
        cases = sorted(os.listdir(FIXTURE))
        self.assertTrue(cases, "no case in %s" % FIXTURE)
        for name in cases:
            with self.subTest(case=name):
                self.check(name)

    def check(self, name):
        config, exp = load(os.path.join(FIXTURE, name, "config.json")), load(os.path.join(FIXTURE, name, "expected.json"))
        m = msh2.read(os.path.join(FIXTURE, name, "mesh.msh2"))
        self.assertEqual(m.xyz.min(0).tolist() + m.xyz.max(0).tolist(), [0.0] * 3 + [float(n) for n in exp["block"]])
        mat = device.boundary_materials(config)
        for a, row in exp["materials"].items():
            got = mat.get(int(a), {"class": "NONE"})
            self.assertEqual(got["class"], row["class"], "attribute %s" % a)
            if row["class"] != "NONE":
                self.assertEqual((got["word"], got["law"], got["ls"]), (row["word"], row["law"], row["ls"]), a)
        if exp["refusal"] is not None:
            with self.assertRaises(ValueError) as c:
                device.device_metal(config, m)
            self.assertTrue(str(c.exception).startswith("METAL: REFUSED: identification v2: "), str(c.exception))
            self.assertIn("attribute %d " % exp["refusal"]["attribute"], str(c.exception))
            for words in exp["refusal"]["contains"]:
                self.assertIn(words, str(c.exception))
            return
        dm = device.device_metal(config, m)
        tri = np.concatenate([m.tri[dm["chain"]], m.tri[dm["exterior"]]])
        lab = np.concatenate([dm["chain_comp"], dm["exterior_comp"]]).tolist()
        of_key, pieces = {}, {}
        for k, c in zip(keys(m.xyz, tri), lab):
            of_key.setdefault(k, set()).add(c)
            pieces.setdefault(c, set()).add(k)
        self.assertTrue(all(len(v) == 1 for v in of_key.values()), "a face's copies in two conductors")
        self.assertEqual(len(of_key), exp["metal_triangles"])
        self.assertEqual(set(keys(m.xyz, m.tri[dm["exterior"]])), {tuple(k) for k in exp["exterior"]})
        want = [frozenset(tuple(k) for k in p) for p in exp["pieces"]]
        self.assertEqual(len(pieces), exp["n_conductors"])
        self.assertEqual({frozenset(p) for p in pieces.values()}, set(want))
        chain_labels = set(dm["chain_comp"].tolist())
        alone = {frozenset(p) for c, p in pieces.items() if c not in chain_labels}
        self.assertEqual(alone, {want[i] for i in exp["alone"]})
        own = device.components(m.tri[dm["chain"]])   # the chain metal's own pieces (the exterior left out)
        joined = {frozenset(pieces[c]) for c in chain_labels if len(set(own[dm["chain_comp"] == c].tolist())) >= 2}
        self.assertEqual(joined, {want[i] for i in exp["joined"]})


if __name__ == "__main__":
    unittest.main()
