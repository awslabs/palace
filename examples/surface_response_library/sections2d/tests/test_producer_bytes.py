# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10AE-R47 with the data rule of decision 2524: THE SECTION READER ON THE PRODUCER'S OWN BYTES.
fixtures/producer-synth/ is package P3b's recorder's station file (record_stations.py at the commit PROVENANCE.json
names; its own checker rc 0) of a SYNTHETIC layout (layout.json: the conductor labels, the chains, the claim parts;
fixtures/make_producer_synth.py made both). Every numeric code the reader interprets is pinned here by THE PRODUCER'S
BYTES read against the layout's truth, never by the reader's own constants: the relation, the claim kind, the claim
flags and the wall bits, the curvature (finite and NaN), the metal law, the image rows. The station record beside it is
the lookup stage's, hand-made here (test_stations.write_record)."""
import hashlib
import json
import os
import tempfile
import unittest

import numpy as np

from sections2d import smp as SM
from sections2d import stations as ST
from sections2d.tests import test_stations as TS

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "producer-synth")


def load(name):
    with open(os.path.join(HERE, name)) as f:
        return json.load(f)


class ProducerBytes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.truth, cls.prov = load("layout.json"), load("PROVENANCE.json")
        cls.tmp = tempfile.TemporaryDirectory()
        cls.st = ST.read(HERE, SM.R_UM, 0.02)
        sides = ((0.0, -1), (float(cls.truth["zf"]), 1))  # the own sheet's substrate below, the facing one above
        ST.read_record(cls.st, TS.write_record(os.path.join(cls.tmp.name, "rec"), HERE, sides))
        a, lab = cls.st.a, cls.truth["labels"]
        cls.own = np.where(a["chain"] == 0, lab["OWN"], lab["OTHER"])     # chain 0 the circle, chain 1 the rectangle
        parts = np.array(cls.truth["claims"]["parts"])
        row = parts[np.lexsort((parts[:, 2], parts[:, 1])), 0].astype(int)  # a ClaimSet id -> the layout's row
        cls.row = row[a["claim"]]
        cls.fold = ST.fold(cls.st, TS.PROCESS)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def trunc(self, j):
        return self.truth["claims"]["trunc_cond"][self.row[j]] > 0

    def test_read_whole_refused_none_and_the_skips_by_the_layout(self):
        f, a = self.fold, self.st.a
        self.assertEqual(f["refused"], {})
        trunc = np.array(self.truth["claims"]["trunc_cond"])[self.row] > 0
        self.assertEqual(f["skipped"]["NOT-SECTION"][0], int((a["chain"] == 1).sum()))
        self.assertEqual(f["skipped"]["TRUNC-COND"][0], int(trunc.sum()))
        self.assertLessEqual(set(f["skipped"]), {"NOT-SECTION", "TRUNC-COND", "WALL-RATE"})

    def test_relation_codes_are_the_producers(self):
        a = self.st.a
        k = np.repeat(np.arange(self.st.n), np.diff(a["m_off"]))            # each metal interval's station
        mine = a["m_conductor"] == self.own[k]
        same, other = np.unique(a["m_relation"][mine]), np.unique(a["m_relation"][~mine])
        self.assertEqual((same.size, other.size, int(mine.sum()) > 0, int((~mine).sum()) > 0), (1, 1, True, True))
        self.assertEqual((ST.RELATION_SAME, ST.RELATION_OTHER), (int(same[0]), int(other[0])))
        ns = ST.not_section(self.st)
        members = [j for j in range(self.st.n) if not ns[j] and not self.trunc(j)]
        for j in members:
            self.assertEqual(ST.raw_reading(self.st, j, TS.PROCESS)["own_label"], int(self.own[j]))

    def test_claim_kind_codes_are_the_producers(self):
        a = self.st.a
        sec = np.array(self.truth["claims"]["section"])[self.row] > 0      # a section claim's stations: a T1 stretch
        t1, d3 = np.unique(a["claim_kind"][sec]), np.unique(a["claim_kind"][~sec])
        self.assertEqual((t1.size, d3.size), (1, 1))
        self.assertEqual((ST.CLAIM_T1, ST.CLAIM_3D), (int(t1[0]), int(d3[0])))

    def test_claim_flag_bits_are_the_producers(self):
        a, c = self.st.a, self.truth["claims"]
        for name, want in (("s_taper", ST.FLAG_S_TAPER), ("trunc_cond", ST.FLAG_TRUNC_COND)):
            on = np.array(c[name])[self.row] > 0
            bits = [b for b in range(8) if (a["flags"][on] >> b & 1).all() and not (a["flags"][~on] >> b & 1).any()]
            self.assertEqual((int(on.sum()) > 0, bits), (True, [int(want).bit_length() - 1]), name)

    def test_wall_bits_are_the_producers(self):
        a = self.st.a
        walled = np.diff(a["w_off"]) > 0                                    # the stations holding the step's trace
        self.assertGreater(int(walled.sum()), 0)
        self.assertFalse((a["flags"][~walled] & ST.WALL_FLAGS).any())
        inside = np.unique(a["w_flags"])                                    # the step lies inside the faces' outline
        self.assertEqual((inside.tolist(), ST.FLAG_WALL_INSIDE), ([1], int(np.unique(a["flags"][walled] & 3)[0])))
        for j in np.nonzero(walled)[0]:
            (sheet, x_w, side, depth), = ST.walls_of(self.st, j)
            self.assertEqual((sheet, side), ("own", -1))                    # the vacuum beyond it, away from the metal
            self.assertLess(abs(abs(x_w) - self.truth["wall_x"]), 0.25)   # the chords inside the arc by 0.09 um at most

    def test_curvature_finite_on_the_statements_chain_and_nan_off_it(self):
        a, R = self.st.a, float(self.truth["R"])
        on = a["chain"] == 0                                                # the statement's one chain (P2's Read)
        self.assertTrue(np.isfinite(a["kap"][on]).all())
        self.assertTrue(np.isnan(a["kap"][~on]).all() and np.isnan(a["kR"][~on]).all())
        self.assertTrue(np.array_equal(ST.not_section(self.st), ~on))
        np.testing.assert_allclose(a["kap"][on], a["kR"][on] / R, rtol=1e-12)
        np.testing.assert_allclose(a["kap"][on], 1.0 / self.truth["circle"]["radius"], rtol=0.06)   # convex: kap > 0
        j = int(np.nonzero(on & ~np.array([self.trunc(i) for i in range(self.st.n)]))[0][0])
        self.assertEqual(ST.raw_reading(self.st, j, TS.PROCESS)["kappa"], float(a["kap"][j]))

    def test_metal_law_and_image_rows_as_the_producer_writes_them(self):
        a = self.st.a      # NOT SHOWN: an Ls sheet (m_law 1) and image rows: the producer writes neither (PEC stand-in)
        self.assertEqual((np.unique(a["m_law"]).tolist(), int(a["i_off"].max()), a["i_x"].size), ([0], 0, 0))

    def test_provenance_the_producers_checker_and_this_generator(self):
        p = self.prov
        self.assertEqual((p["check_stations"]["rc"], p["check_stations"]["findings"], p["producer"]["branch"]),
                         (0, [], "idv2-p3b"))
        gen = os.path.join(os.path.dirname(HERE), "make_producer_synth.py")
        with open(gen, "rb") as f:
            self.assertEqual(hashlib.sha256(f.read()).hexdigest(), p["generator_sha256"])
