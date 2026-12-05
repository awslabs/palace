# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""B6 (design sec-scale 3): the equality check of a section across hosts, on planted entries."""

import json
import os
import shutil
import tempfile
import unittest

import numpy as np

from sections2d import equality as EQ
from sections2d import store as ST
from sections2d.tests.test_build import chip
from sections2d.tests.test_mesh2d import needs_gmsh
from sections2d.tests.test_store import LIBRARY, REC, make_work


@needs_gmsh
class EqualityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="sections2d-equal-")
        work = make_work(cls.tmp, "w", chip())
        cls.entry = os.path.join(cls.tmp, "a", ST.write_build(os.path.join(cls.tmp, "a"), work, LIBRARY, 0, REC)[1]["name"])

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def other(self, platform=None, cpu=None, mesh=None, **scale):
        """A copy of the entry as another host would store it: its platform, CPU part, a leg's mesh
        sha256 and arrays multiplied by (1 + the given relative step) where named."""
        d = tempfile.mkdtemp(dir=self.tmp)
        shutil.copytree(self.entry, os.path.join(d, "e"))
        d = os.path.join(d, "e")
        with open(os.path.join(d, "entry.json")) as f:
            e = json.load(f)
        rec = e["recorded"]
        rec["platform"] = platform or rec["platform"]
        rec["image"]["cpu_part"] = cpu or rec["image"]["cpu_part"]
        if mesh:
            rec["mesh_sha256"][sorted(rec["mesh_sha256"])[0]] = "0" * 64
        with open(os.path.join(d, "entry.json"), "w") as f:
            json.dump(e, f)
        with np.load(os.path.join(d, "entry.npz")) as z:
            A = {k: z[k] for k in z.files}
        for name, step in scale.items():
            A[name] = A[name] * (1.0 + step) if step else np.nextafter(A[name], np.inf)
        np.savez(os.path.join(d, "entry.npz"), **A)
        return d

    def test_one_host_reads_the_meshes_and_the_arrays(self):
        base = self.other(cpu="0xd40")  # the CPU part as a Graviton3 records it (any host runs the test)
        got = EQ.compare(base, self.other(cpu="0xd40"))
        self.assertEqual((got["verdict"], got["read"]), ("EQUAL", ["mesh_sha256", "arrays"]), got["failures"])
        got = EQ.compare(base, self.other(cpu="0xd40", mesh=True))
        self.assertEqual(got["failures"], ["mesh_sha256: the legs' meshes differ on one platform"])
        got = EQ.compare(base, self.other(cpu="0xd4f", mesh=True))  # another CPU: the meshes are not read
        self.assertEqual((got["verdict"], got["read"]), ("EQUAL", ["arrays"]))

    def test_across_platforms_the_arrays_at_their_digits(self):
        linux = "Linux-0.0-planted-aarch64-with-glibc0.0"  # a platform no host of the tests has
        cases = [
            (dict(Z=1e-9, w=1e-13, Q_s0_SA=1e-11, QC_s0_MS=1e-11, QX_s0_MA=1e-11), []),
            (dict(Z=1e-7), ["Z: below 8 digits"]),
            (dict(w=1e-11), ["w: below 12 digits"]),
            (dict(Q_s0_MS=1e-9), ["Q_s0_MS: below 10 digits"]),
            (dict(QX_s0_SA=1e-9), ["QX_s0_SA: below 10 digits"]),
            (dict(C=0), ["C: not bit for bit"]),
            (dict(xy=0), ["xy: not bit for bit"]),
            (dict(L=0), ["L: not bit for bit"]),
        ]
        for scale, fails in cases:
            with self.subTest(scale=sorted(scale)):
                got = EQ.compare(self.entry, self.other(platform=linux, mesh=True, **scale))
                self.assertEqual(got["read"], ["arrays"])
                self.assertEqual((got["verdict"], got["failures"]), ("DIFFERENT" if fails else "EQUAL", fails))
        self.assertEqual(EQ.digits_bar("Q_s0_SA"), 10)
        with self.assertRaises(ValueError):
            EQ.digits_bar("planted_s0")  # an array the check knows no bar for

    def test_an_array_with_no_bar_reads_different_by_its_name_never_raises(self):  # review MINOR-5
        pair = [self.other(), self.other(platform="Linux-0.0-planted-aarch64-with-glibc0.0")]
        for d in pair:
            with np.load(os.path.join(d, "entry.npz")) as z:
                A = {k: z[k] for k in z.files}
            np.savez(os.path.join(d, "entry.npz"), planted_s0=np.ones(3), **A)
        got = EQ.compare(*pair)
        self.assertEqual((got["verdict"], got["failures"], got["digits"]["planted_s0"]),
                         ("DIFFERENT", ["no bar: planted_s0"], float("inf")))


if __name__ == "__main__":
    unittest.main()
