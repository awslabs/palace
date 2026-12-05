# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""TEST CODE: A SYNTHETIC KEYED LEG IN CLOSED FORM (CONTRACT-B2 3): every source a linear potential phi_i(x) = a_i . x in one
material of permittivity EPS (F/m), so a cell's energy form is exactly 1/2 EPS V a_i . a_j with V its volume in m^3 (a 2D leg:
its area in m^2 times the 1-um slice); CHECK and CHECK2 exact combinations C of the basis rows (F4), a section's device drives
after the rows. The cut-cell key's two files and the domain matrix are written as Palace writes them (padded, %+.12e)."""
import os

import numpy as np

EPS = 8.8541878128e-12 * 11.45
SLICE_M = 1e-6            # a 2D leg's Lc: J of a 1-um slice


def gradients(n_rows, n_dev=0, dim=3, seed=5):
    """(A, C): A (2 + N_ROWS + N_DEV, DIM) V/m, CHECK and CHECK2 = C @ the rows' gradients; C (2, N_ROWS) with a lift 1 and
    +-1 weights (F4's form: SCH-R49)."""
    r = np.random.RandomState(seed)
    G = r.standard_normal((n_rows, dim)) * 1e5
    C = np.zeros((2, n_rows))
    C[:, 0] = 1.0
    C[1, 1:] = r.choice([-1.0, 1.0], n_rows - 1)
    return np.vstack([C @ G, G, r.standard_normal((n_dev, dim)) * 1e5]), C


def form(A, vol_m3):
    """the energy form 1/2 EPS V A A^T (J) of fields of constant gradients A in a cell of volume VOL_M3."""
    return 0.5 * EPS * vol_m3 * (A @ A.T)


def write_leg(post, A, vols, cents, dim=3, domain=1e-15, skip=(), twice=()):
    """POST/cell-response-matrix.csv, cell-volume.csv and domain-response-matrix.csv of a leg of sources A: VOLS {(slot, level):
    V (m^3; 2D: A m^2)}, CENTS {(slot, level): (DIM,) m}; DOMAIN the whole domain's volume (m^3; 2D m^2). SKIP / TWICE: the
    matrix rows (slot, level, i, j) left out or written twice (plants)."""
    os.makedirs(post, exist_ok=True)
    n, w = len(A), (lambda v: SLICE_M * v) if dim == 2 else (lambda v: v)
    m = ["Slot,Level,basis_i,basis_j,%27s" % "D_ij (J)"]
    for (s, L), v in sorted(vols.items()):
        M = form(A, w(v))
        for i in range(n):
            for j in range(i, n):
                k = (s, L, i + 1, j + 1)
                m += [] if k in skip else ["%4d,%5d,%7d,%7d,%+27.12e" % (k + (M[i, j],))] * (2 if k in twice else 1)
    head = ["Slot", "Level", "%27s" % ("V (m^3)" if dim == 3 else "A (m^2)")] + ["%27s" % ("%s (m)" % a) for a in "xyz"[:dim]]
    vrows = [",".join(["%4d" % s, "%5d" % L] + ["%+27.12e" % x for x in [v] + list(cents[(s, L)])]) for (s, L), v in
             sorted(vols.items())]
    Q = form(A, w(domain))
    d = ["basis_i,basis_j,%27s" % "Q_ij (J)"] + ["%7d,%7d,%+27.12e" % (i + 1, j + 1, Q[i, j]) for i in range(n) for j in range(i, n)]
    for name, lines in (("cell-response-matrix.csv", m), ("cell-volume.csv", [",".join(head)] + vrows),
                        ("domain-response-matrix.csv", d)):
        with open(os.path.join(post, name), "w") as f:
            f.write("\n".join(lines) + "\n")
    return Q
