# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""CURVED SECTIONS' CELL ARRAYS (P10BC-R104, MINORS-OWED 57; the ecell lane's A2 for the builders): a curved section's leg is
solved in the (r, z) half-plane of a body of revolution and Palace's cut-cell routine weights it by 2 pi r (decision 2545):
its cell-volume.csv holds V (m^3) of the revolved cell and its mean (r, z); its energies are the whole revolution's.
devcut.cellread reads that form by name (axisymmetric), sections2d.axisym.per_length_cells puts it in a straight section's
per-um form (D, DC, DX, DB, EC and VC / (2 pi r_e); VM, a ratio, only moved to the SMP's frame), and devcut.cellref's
reference takes the radial weight r / r_e = 1 - kappa x (VR the equivalent area, MR the revolved mean). Known answers in
closed form: a disk at the foot, A_eq = pi R^2 and mean x = -kappa R^2 / 4; a half-disk on the own side, A_eq =
A_p (1 - kappa x_p) with x_p = -4 R / (3 pi)."""
import math
import os
import tempfile
import unittest

import numpy as np

from devcut import cellread, cellref
from sections2d import axisym as AX

R = 1.9
BOX = ([-6.0, -6.0], [6.0, 6.0])
HALF = [(None, [0.0, -R], [R, R])]   # metal over x in [0, R]: the cell is the half-disk x < 0


def ref(kappa, films=()):
    V, M, _ = cellref.reference_2d([[0.0, 0.0]], [0], 0, R, BOX[0], BOX[1], list(films), kappa=kappa)
    return V[0], M


class RadialWeight(unittest.TestCase):
    def test_a_disk_keeps_its_area_and_its_mean_moves_by_kappa_r2_over_4(self):
        for kappa in (0.05, -0.05, 0.3, -0.032282, 0.042101):
            V, M = ref(kappa)
            self.assertAlmostEqual(V / (math.pi * R * R), 1.0, delta=2e-4)
            self.assertAlmostEqual(M[0], -kappa * R * R / 4.0, delta=5e-5)
            self.assertAlmostEqual(M[1], 0.0, delta=5e-5)

    def test_a_half_disk_on_the_own_side(self):
        Ap, xp = math.pi * R * R / 2.0, -4.0 * R / (3.0 * math.pi)
        for kappa in (0.3, -0.3, 0.042101):
            A_eq = Ap * (1.0 - kappa * xp)
            V, M = ref(kappa, HALF)
            self.assertAlmostEqual(V / A_eq, 1.0, delta=2e-4)
            self.assertAlmostEqual(M[0], (Ap * xp - kappa * math.pi * R ** 4 / 8.0) / A_eq, delta=5e-5)
            self.assertGreater(abs(V / Ap - 1.0), 0.9 * abs(kappa * xp))      # the weight is seen, not lost in the bar

    def test_no_curvature_is_the_straight_reference_bit_for_bit(self):
        a = cellref.reference_2d([[0.0, 0.0], [2.5, 0.0]], [0, 1], 0, R, BOX[0], BOX[1], HALF)
        b = cellref.reference_2d([[0.0, 0.0], [2.5, 0.0]], [0, 1], 0, R, BOX[0], BOX[1], HALF, kappa=0.0)
        self.assertTrue(all(np.array_equal(x, y) for x, y in zip(a, b)))
        with self.assertRaises(ValueError):
            cellref.reference(cellref.Cell(np.zeros((1, 2, 3)), [0], 0, R, ([-6.0] * 3, [6.0] * 3)), [-2.0] * 3,
                              [2.0] * 3, [0.0] * 3, kappa=0.1)


class PerLengthForm(unittest.TestCase):
    def test_the_revolution_in_a_straight_sections_form(self):
        for kappa in (0.05, -0.05):
            smp, r_e = {"kappa": kappa}, 20.0
            f = 1.0 / (2.0 * math.pi * r_e)
            vm = [r_e - 0.3 if kappa > 0 else r_e + 0.3, 0.7]          # the mean at section x = 0.3, z = 0.7
            s = {"D": np.eye(2), "DC": np.ones(2), "DX": np.ones((2, 2)), "DB": np.ones(2), "VC": np.array([5.0]),
                 "VM": np.array(vm)}
            cells = {"EC": np.array([3.0, 4.0]), "slots": {0: s},
                     "levels": {0: {L: {"VC": 5.0, "VM": vm, "DC": [1.0, 1.0]} for L in (2, 3)}}}
            out = AX.per_length_cells(smp, cells)
            o = out["slots"][0]
            for k in ("D", "DC", "DX", "DB", "VC"):
                self.assertTrue(np.array_equal(o[k], s[k] * f), k)
            self.assertTrue(np.allclose(o["VM"], [0.3, 0.7], rtol=0.0, atol=1e-14))
            self.assertEqual(out["EC"].tolist(), (np.array([3.0, 4.0]) * f).tolist())
            self.assertEqual(out["levels"][0][3]["VC"], 5.0 * f)
            self.assertTrue(np.allclose(AX.section_xy(smp, AX.place_xy(smp, [[0.3, 0.7]])), [[0.3, 0.7]], atol=1e-14))


class AxisymmetricVolumeFile(unittest.TestCase):
    def write(self, d, head):
        with open(os.path.join(d, cellread.VOLUME), "w") as f:
            f.write("Slot,Level,%s,x (m),y (m)\n0,2,1.0e-17,2.0e-05,1.0e-07\n0,3,1.0e-17,2.0e-05,1.0e-07\n" % head)

    def test_the_revolved_volume_is_read_by_name_and_each_form_refuses_the_other(self):
        with tempfile.TemporaryDirectory() as d:
            self.write(d, "V (m^3)")
            V = cellread.cell_volumes(d, [0], 2, axisymmetric=True)
            self.assertAlmostEqual(V[(0, 3)][0], 10.0, places=12)                 # um^3 of the revolution
            self.assertTrue(np.allclose(V[(0, 3)][1], [20.0, 0.1]))             # the mean (r, z) in um
            with self.assertRaisesRegex(cellread.CellLegRefused, "CELL-LEG"):
                cellread.cell_volumes(d, [0], 2)
            self.write(d, "A (m^2)")
            with self.assertRaisesRegex(cellread.CellLegRefused, "CELL-LEG"):
                cellread.cell_volumes(d, [0], 2, axisymmetric=True)


if __name__ == "__main__":
    unittest.main()
