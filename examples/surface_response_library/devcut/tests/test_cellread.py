# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""devcut.cellread (page 7e's F8; CONTRACT-B2 3): the cell arrays of one keyed leg against a synthetic leg in closed form
(devcut.tests.synth_cell: constant gradients, so D = 1/2 eps V a_i . a_j exactly), the units and frames, the refusals of a
broken leg by name, and the writer's R12 state against the tool of record's on the same arrays."""
import importlib.util
import os
import tempfile
import unittest

import numpy as np

from devcut import cellread as CR
from devcut.tests import synth_cell as SC

REF_PATH = os.path.join(os.path.dirname(__file__), "..", "..", "sections2d", "tests", "fixtures", "schema2_reference.py")
_spec = importlib.util.spec_from_file_location("schema2_reference", REF_PATH)
REF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(REF)

N, SLOTS = 5, [0, 1]
VOLS = {(0, 2): 63.33e-18, (0, 3): 63.40e-18, (1, 2): 41.0e-18, (1, 3): 41.02e-18}   # m^3
CENTS = {k: np.array([1.5e-6, -2.25e-6, 4.8e-6]) + 1e-8 * k[1] for k in VOLS}        # m


def close(a, b, rel=1e-11):
    return np.allclose(a, b, rtol=rel, atol=rel * np.abs(b).max())


class TestClosedForm(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.post = os.path.join(self.tmp.name, "postpro")

    def tearDown(self):
        self.tmp.cleanup()

    def test_a_3d_leg_gives_the_closed_form_in_the_pages_units(self):
        A, C = SC.gradients(N)
        Q = SC.write_leg(self.post, A, VOLS, CENTS)
        got = CR.read_leg_cells(self.post, N, N + 2, SLOTS, 3)
        self.assertTrue(close(got["EC"], np.diag(Q)[:2]))
        for s in SLOTS:
            a, F3, F2 = got["slots"][s], SC.form(A, VOLS[(s, 3)]), SC.form(A, VOLS[(s, 2)])
            self.assertTrue(close(a["D"], F3[2:, 2:]) and close(a["DX"], F3[:2, 2:]) and close(a["DC"], np.diag(F3)[:2]))
            self.assertTrue(close(a["DC"], np.einsum("kj,jl,kl->k", C, F3[2:, 2:], C)))   # F4: c_k^T D c_k
            self.assertTrue(close(a["DB"], 0.5 * SC.EPS * abs(VOLS[(s, 3)] - VOLS[(s, 2)]) * (A[:2] ** 2).sum(1), 1e-9))
            self.assertAlmostEqual(a["VC"][0], VOLS[(s, 3)] * 1e18, places=9)                  # m^3 -> um^3
            self.assertTrue(np.allclose(a["VM"], CENTS[(s, 3)] * 1e6, rtol=0, atol=1e-10))     # m -> um, the mesh frame
            self.assertEqual((a["D"].shape, a["DX"].shape, a["VC"].shape, a["VM"].shape), ((N, N), (2, N), (1,), (3,)))
            self.assertEqual(sorted(got["levels"][s]), [2, 3])

    def test_a_2d_leg_of_a_1_um_slice_and_its_device_drives_never_rows_of_d(self):
        A, _ = SC.gradients(N, n_dev=3, dim=2)
        vols = {(0, 2): 9.10e-12, (0, 3): 9.12e-12}                                          # m^2
        cents = {k: np.array([-0.4e-6, 0.3e-6]) for k in vols}
        SC.write_leg(self.post, A, vols, cents, dim=2, domain=1e-10)
        a = CR.read_leg_cells(self.post, N, N + 5, [0], 2)["slots"][0]
        self.assertTrue(close(a["D"], SC.form(A, 9.12e-12 * 1e-6)[2:2 + N, 2:2 + N]))      # J of the 1-um slice
        self.assertAlmostEqual(a["VC"][0], 9.12, places=9)                                     # m^2 -> um^2 = um^3 a slice
        self.assertEqual((a["D"].shape, a["VM"].shape), ((N, N), (2,)))

    def test_a_broken_leg_is_refused_by_name_never_read(self):
        A, _ = SC.gradients(N)
        plants = {"a missing row": dict(skip={(1, 3, 2, 4)}), "a row twice": dict(twice={(0, 2, 1, 1)}),
                  "a slot not owned": dict(vols={**VOLS, (2, 3): 1e-18})}
        for what, kw in plants.items():
            with self.subTest(what), tempfile.TemporaryDirectory() as d:
                post = os.path.join(d, "postpro")
                SC.write_leg(post, A, kw.get("vols", VOLS), {**CENTS, (2, 3): np.zeros(3)}, skip=kw.get("skip", ()),
                             twice=kw.get("twice", ()))
                with self.assertRaises(CR.CellLegRefused) as x:
                    CR.read_leg_cells(post, N, N + 2, SLOTS, 3)
                self.assertTrue(str(x.exception).startswith("CELL-LEG: "))
        SC.write_leg(self.post, A, VOLS, CENTS)
        for kw in (dict(n_src=N + 3), dict(slots=[0, 1, 2]), dict(dim=2)):   # another source count, slot set or dimension
            with self.subTest(kw), self.assertRaises(CR.CellLegRefused):
                CR.read_leg_cells(self.post, N, kw.get("n_src", N + 2), kw.get("slots", SLOTS), kw.get("dim", 3))
        os.remove(os.path.join(self.post, CR.VOLUME))
        with self.assertRaises(CR.CellLegRefused):
            CR.read_leg_cells(self.post, N, N + 2, SLOTS, 3)


STAMP = {"rule": "I7-O1", "R_um": 1.9, "levels": [2, 3], "quadrature": "mfem-tet-order6-24pt",
         "subdivision": "red, shortest-diagonal, ties lexicographic", "routine_version": "test", "gate": "PASS"}


class TestWriterState(unittest.TestCase):   # R12 as the reader gives it (the tool of record r12, its cell_state)
    def arrays(self):
        A, C = SC.gradients(N)
        S = []
        for s, V in ((0, 63.4e-18), (1, 41.0e-18)):
            F = SC.form(A, V)
            S.append({"D": F[2:, 2:], "DC": np.diag(F)[:2].copy(), "DX": F[:2, 2:].copy(), "DB": 1e-6 * np.diag(F)[:2],
                      "VC": np.array([V * 1e18]), "VM": np.array([1.0, 2.0, 0.0]), "VR": np.array([V * 1e18 * (1 + 1e-4)]),
                      "MR": np.array([1.0, 2.05, 0.0])})
        return S, np.diag(SC.form(A, 200e-18))[:2].copy(), C

    def both(self, stamp, S, EC, C):
        e = {"cell": stamp, "entry_version": 2, "owned_slots": len(S), "stamps": {"R_um": 1.9}}
        A = dict({"%s_s%d" % (k, i): v for i, s in enumerate(S) for k, v in s.items()}, C=C, EC=EC)
        return CR.cell_state(stamp, S, EC, C, 1.9)[0], REF.cell_state(e, A)[0]

    def test_the_state_and_its_cause_are_the_tools_on_every_plant(self):
        S, EC, C = self.arrays()
        V0 = np.linalg.svd(C)[2][-1]     # C V0 = 0: a PSD plant that moves neither check (F4: unseen by IDENTITY)
        self.assertEqual(self.both(STAMP, S, EC, C), ("D-READ", "D-READ"))
        plants = {"G-CELL": lambda S, EC, st: st.update(gate="G-CELL"),
                  "IDENTITY": lambda S, EC, st: S[1]["DC"].__setitem__(0, S[1]["DC"][0] * (1 + 1e-6)),
                  "PSD": lambda S, EC, st: S[0].update(D=S[0]["D"] - 2.0 * np.abs(S[0]["D"]).max() * np.outer(V0, V0)),
                  "SHARE": lambda S, EC, st: EC.__setitem__(1, 0.5 * (S[0]["DC"][1] + S[1]["DC"][1])),
                  "LEVEL": lambda S, EC, st: S[0]["DB"].__setitem__(1, 2e-3 * EC[1]),
                  "CELL": lambda S, EC, st: S[1]["VR"].__setitem__(0, S[1]["VC"][0] * 1.01)}
        for cause, plant in plants.items():
            with self.subTest(cause):
                S, EC, C = self.arrays()
                st = dict(STAMP)
                plant(S, EC, st)
                self.assertEqual(self.both(st, S, EC, C), ("D-REFUSED " + cause,) * 2)
        S, EC, C = self.arrays()
        self.assertEqual(self.both(dict(STAMP, R_um=1.9000001), S, EC, C), ("D-REFUSED CELL",) * 2)
        self.assertEqual(CR.cell_state(None, S, EC, C, 1.9)[0], "D-ABSENT")


if __name__ == "__main__":
    unittest.main()
