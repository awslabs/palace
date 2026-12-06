# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""B6 (design sec-scale 3): the equality check of a section across hosts, on planted entries."""

import gzip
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

    def other(self, platform=None, cpu=None, mesh=None, src=None, **scale):
        """A copy of the entry (or of src) as another host would store it: its platform, CPU part, a leg's mesh
        sha256 and arrays multiplied by (1 + the given relative step) where named."""
        d = tempfile.mkdtemp(dir=self.tmp)
        shutil.copytree(src or self.entry, os.path.join(d, "e"))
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

    def test_a_version_2_pair_reads_each_cell_array_at_its_bar_in_the_one_table(self):  # ruling P10S-R5
        from sections2d.tests.test_store_v2 import LIBRARY2, REC2, built

        store, linux = os.path.join(self.tmp, "v2"), "Linux-0.0-planted-aarch64-with-glibc0.0"
        v2 = os.path.join(store, ST.write_build(store, built(self.tmp, "w2", chip(), 2), LIBRARY2, 0, REC2)[1]["name"])
        with np.load(os.path.join(v2, "entry.npz")) as z:
            cells = sorted(n for n in z.files if n in EQ.DIGITS and n not in ("Z", "w"))
            A = {k: z[k] if k not in cells or np.any(z[k]) else np.full_like(z[k], 3.0e-21) for k in z.files}
        np.savez(os.path.join(v2, "entry.npz"), **A)  # a planted level step where the planted Palace's DB is 0
        self.assertEqual(cells, ["DB_s0", "DC_s0", "DX_s0", "D_s0", "EC", "MR_s0", "VC_s0", "VM_s0", "VR_s0"])
        got = EQ.compare(v2, self.other(platform=linux, mesh=True, src=v2))
        self.assertEqual((got["verdict"], got["failures"]), ("EQUAL", []))
        for name in cells:
            with self.subTest(array=name):
                bar = EQ.DIGITS[name]
                got = EQ.compare(v2, self.other(platform=linux, mesh=True, src=v2, **{name: 10.0 ** -(bar + 1)}))
                self.assertEqual(got["verdict"], "EQUAL", got["failures"])
                got = EQ.compare(v2, self.other(platform=linux, mesh=True, src=v2, **{name: 10.0 ** -(bar - 1)}))
                self.assertEqual(got["failures"], ["%s: below %d digits" % (name, bar)])

    def retriangle(self, d, step=2):
        """the copy D's first leg remeshed by STEP triangles (records/build.json.gz, the stored build record)."""
        p = os.path.join(d, "records", "build.json.gz")
        with gzip.open(p) as f:
            rec = json.load(f)
        rec["attempts"][-1]["legs"][0]["triangles"] += step
        with gzip.open(p, "wt") as f:
            json.dump(rec, f)
        return d

    def test_two_platforms_and_a_leg_of_another_element_count_read_host_mesh_one_platform_different(self):  # P10BC-R164
        linux = "Linux-0.0-planted-aarch64-with-glibc0.0"
        self.assertTrue(all(isinstance(v, int) for v in EQ.leg_triangles(self.entry).values()))
        got = EQ.compare(self.entry, self.retriangle(self.other(platform=linux, mesh=True, Z=1e-7)))
        self.assertEqual((got["verdict"], got["failures"], len(got["host_mesh"])), ("HOST-MESH", [], 1))
        self.assertEqual(got["information"], ["Z: below 8 digits"])          # the arrays' readings: information only
        base = self.other(cpu="0xd40")                                         # one platform: a build difference
        got = EQ.compare(base, self.retriangle(self.other(cpu="0xd40", mesh=True)))
        self.assertEqual((got["verdict"], got["failures"]),
                         ("DIFFERENT", ["mesh_sha256: the legs' meshes differ on one platform"]))

    def test_host_mesh_needs_the_build_record_in_both_entries(self):  # P10BC-R165 (3) m6
        """an entry without records/build.json.gz holds no leg's element count: no leg reads moved, the bars judge."""
        linux = "Linux-0.0-planted-aarch64-with-glibc0.0"
        other = self.retriangle(self.other(platform=linux, mesh=True, Z=1e-7))
        self.assertEqual(EQ.compare(self.entry, other)["verdict"], "HOST-MESH")
        os.remove(os.path.join(other, "records", "build.json.gz"))
        self.assertIsNone(EQ.leg_triangles(other))
        for pair in ((self.entry, other), (other, self.entry)):
            got = EQ.compare(*pair)
            self.assertEqual((got["verdict"], got["failures"], "host_mesh" in got), ("DIFFERENT", ["Z: below 8 digits"], False))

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
