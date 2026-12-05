# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE PAGE OF RECORD 7c3 (decision 2514, SCH-R50) IN THE ENTRY WRITER AND ITS CHECK (rulings P10BC-R62, SCH-R49; F2, F4,
R9): F4's two checks C (a mode row dense, a lift row 0 or 1), the
cross terms QX stored from the legs' tables, the proof by F4's bar; a leg table changed by 1e-6 in one rows-rows entry, or
with two rows' traces swapped, is refused CHECK; C read bit for bit; a BUILT entry above 256 rows refused CHECK."""
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from devcut import drive, entry, entrycheck
from devcut.tests import synth_entry as se
from devcut.tests import test_entry as te

TABLE = os.path.join("runs", "thick-r", "fetched", "postpro", "surface-response-matrix.csv")


class PageF4(unittest.TestCase):
    setUp, tearDown, write, stored = te.EntryWriter.setUp, te.EntryWriter.tearDown, te.EntryWriter.write, te.EntryWriter.stored

    def edit_table(self, edit):
        """the synthetic model made, then each line of its r leg's response table passed through EDIT(fields) (in place)."""
        self.mdir, self.prob, self.q = se.write_model(self.tmp, ("base",))
        p = os.path.join(self.tmp, TABLE)
        with open(p) as f:
            head, *lines = f.read().splitlines()
        with open(p, "w") as f:
            f.write("\n".join([head] + [",".join(edit(ln.split(","))) for ln in lines]) + "\n")

    def refused(self):
        with self.assertRaises(entry.InputRefused) as x:
            self.write(raw=True)
        self.assertFalse(os.path.exists(self.target) or os.path.exists(self.target + ".partial"))
        return str(x.exception).split(":")[0]

    def test_a_built_entry_stores_c_and_the_cross_terms(self):
        self.write()
        e, A = self.stored()
        n = len(e["groups"]) - 1 + e["K"]
        self.assertEqual(A["C"].tobytes(), drive.check_rows(2, se.K).tobytes())
        self.assertEqual(A["C"].tobytes(), entrycheck.f4_weights(n, 1).tobytes())  # the check's own reading (SCH-R49)
        self.assertEqual(A["C"][:, 0].tolist(), [1.0, 1.0])                         # the one lift at 1 V in both checks
        for (t, s), q in self.q["base"].items():
            self.assertEqual(A["QX_s%d_%s" % (s, t)].shape, (2, n))
            self.assertTrue(np.allclose(A["QX_s%d_%s" % (s, t)], A["C"] @ q, rtol=1e-13, atol=0))
        self.assertIn("QX_s1_MA", entrycheck.member_names(e))
        entrycheck.check(self.target)

    def test_one_rows_rows_entry_changed_is_refused_check(self):
        """P10BC-R62 (4): a rows-rows DIAGONAL entry x (1 + 1e-6) and an off-diagonal one x (1 + 1e-4) (SA slot 0 at R) are
        refused CHECK. NAMED LIMIT (the page's Z6 resolution for a coupled off-diagonal; at K 80 5.7e-6 relative, where 1e-6
        was READ): at the one count (K 160, P10BC-R85 (3)) an off-diagonal entry of this synthetic share at 1e-6 is refused
        too, one at 1e-8 lies inside F4's bar and is READ."""
        for (i, j), rel, want in ((("5", "5"), 1e-6, "CHECK"), (("5", "7"), 1e-4, "CHECK"), (("5", "7"), 1e-6, "CHECK"),
                                  (("5", "7"), 1e-8, "STORED")):
            def bump(r):
                if r[0] == "1" and abs(float(r[2]) / (se.R * 1e-6) - 1.0) < 1e-9 and (r[3], r[4]) == (i, j):
                    r[5] = "%.17g" % (float(r[5]) * (1.0 + rel))
                return r
            shutil.rmtree(self.tmp)
            os.makedirs(self.tmp)
            self.edit_table(bump)
            self.assertEqual(self.write(raw=True)[0] if want == "STORED" else self.refused(), want, (i, j, rel))

    def test_a_rows_trace_swapped_with_another_rows_is_refused_check(self):
        swap = {"5": "9", "9": "5"}                       # the traces of rows 2 and 6 run in each other's place

        def swapped(r):
            r[3], r[4] = swap.get(r[3], r[3]), swap.get(r[4], r[4])
            return r
        self.edit_table(swapped)
        self.assertEqual(self.refused(), "CHECK")

    def planted(self, edit, rename=None):
        """the check's word on a copy of the stored entry whose arrays EDIT(A) changed (re-written stored; RENAME: member names)."""
        d = os.path.join(self.tmp, "plant")
        shutil.rmtree(d, ignore_errors=True)
        shutil.copytree(self.target, d)
        e, A = self.stored()
        edit(A)
        import io
        import zipfile
        with zipfile.ZipFile(os.path.join(d, "entry.npz"), "w") as z:
            for k in entrycheck.member_names(e):
                b = io.BytesIO()
                np.lib.format.write_array(b, np.ascontiguousarray(A[k]))
                z.writestr((rename or {}).get(k, k + ".npy"), b.getvalue(), zipfile.ZIP_STORED)
        e["npz_sha256"] = entrycheck.sha256(os.path.join(d, "entry.npz"))
        se.dump(os.path.join(d, "entry.json"), e)
        try:
            entrycheck.check(d)
        except entrycheck.EntryRefused as x:
            return x.name
        return "READ"

    def test_c_is_read_bit_for_bit(self):
        self.write()
        one_ulp = lambda A: A["C"].__setitem__((1, 40), np.nextafter(A["C"][1, 40], 2.0))  # noqa: E731
        sparse = lambda A: A["C"].__setitem__(slice(None), np.where(np.abs(A["C"]) > 0.9, A["C"], 0.0))  # noqa: E731
        self.assertEqual([self.planted(one_ulp), self.planted(sparse)], ["CHECK", "CHECK"])

    def test_no_triangle_and_a_member_without_npy_are_refused_by_the_pages_names(self):  # the page's Z5 (ddd)
        self.write()
        self.assertEqual(self.planted(lambda A: A.update(T=np.zeros((0, 3), np.int32))), "DEGENERATE")
        self.assertEqual(self.planted(lambda A: None, rename={"X": "X"}), "MEMBER-MISSING")

    def test_a_built_entry_of_257_rows_is_refused_check(self):   # SCH-R47: the writer stores it NOT-BUILT CHECK-ROWS
        e = {"groups": [{}] * 98, "K": 160, "state": "BUILT", "slots": 2, "owned_slots": 1, "converted_from": None}
        A = {"V": np.zeros((257, 4)), "group": np.full(4, -1), "X": None, "T": None}
        with mock.patch.object(entrycheck, "gram", return_value=np.eye(160)), \
                self.assertRaises(entrycheck.EntryRefused) as x:
            entrycheck.basis(e, A)
        self.assertEqual(x.exception.name, "CHECK")

    def test_a_cross_term_beyond_the_bar_is_refused_check(self):   # F4's bar: 1e-9 sqrt(|QC[k]| |Q_jj|) a cross term
        self.write()
        bump = lambda rel: lambda A: A["QX_s0_SA"].__setitem__((0, 1), A["QX_s0_SA"][0, 1] * (1.0 + rel))  # noqa: E731
        self.assertEqual([self.planted(bump(1e-6)), self.planted(bump(1e-13))], ["CHECK", "READ"])

    def test_slots_are_s1s_counts_or_the_not_built_zero(self):     # R9 SLOTS from entry.json alone (SCH-R45, R46)
        e = lambda st, n, o, cause=None, lo=(0.0,): {"state": st, "slots": n, "owned_slots": o,  # noqa: E731
                                                     "not_built": {"cause": cause}, "box": {"lo": list(lo)}}
        for ok in (e("BUILT", 2, 1), e("BUILT", 4, 3), e("NOT-BUILT", 0, 0, "LEG"), e("NOT-BUILT", 0, 0, "OWNERSHIP")):
            entrycheck.slots(ok)
        for bad in (e("BUILT", 3, 1), e("BUILT", 0, 0), e("BUILT", 1, 1), e("NOT-BUILT", 2, 1, "OWNERSHIP"),
                    e("NOT-BUILT", 2, 1, "CONDUCTORS", ())):
            with self.assertRaises(entrycheck.EntryRefused) as x:
                entrycheck.slots(bad)
            self.assertEqual(x.exception.name, "SLOTS", bad)


if __name__ == "__main__":
    unittest.main()
