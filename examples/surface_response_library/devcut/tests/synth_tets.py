# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""TEST CODE: a structured tetrahedral box (each cube cut into six tetrahedra about its main diagonal) with tagged
triangles on the plane z = 0 (metal sheets as pairs of grid-cell triangles on the tetrahedra's faces), in devcut.msh2's
Mesh form: the gates' counting and size readings without a mesher (G1, G5, G7)."""
import numpy as np

from devcut import msh2

KUHN = [(0, 1, 3, 7), (0, 1, 5, 7), (0, 2, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7), (0, 4, 6, 7)]


def box(nx, ny, nz, h, z0, sheets):
    """nx x ny x nz cubes of side h from (0, 0, z0) (substrate tag 1 below z = 0, vacuum 2 above); sheets: {tag: [(i, j)]}
    the grid cells of the plane z = 0 that carry the tag."""
    def idx(i, j, k):
        return (k * (ny + 1) + j) * (nx + 1) + i
    X = np.array([(i * h, j * h, z0 + k * h) for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)])
    tet, tett = [], []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                c = [idx(i + (b & 1), j + (b >> 1 & 1), k + (b >> 2 & 1)) for b in range(8)]
                tet += [[c[v] for v in t] for t in KUHN]
                tett += [1 if z0 + (k + 0.5) * h < 0 else 2] * 6
    k0 = int(round(-z0 / h))
    tri, trit = [], []
    for tag, cells in sheets.items():
        for i, j in cells:
            a, b, c, d = idx(i, j, k0), idx(i + 1, j, k0), idx(i, j + 1, k0), idx(i + 1, j + 1, k0)
            tri += [[a, b, d], [a, d, c]]
            trit += [tag, tag]
    T = np.array(tet, np.int64)
    neg = np.linalg.det(X[T][:, 1:] - X[T][:, :1]) < 0  # every tetrahedron positively oriented, as a mesher writes them
    T[neg] = T[neg][:, [0, 2, 1, 3]]
    return msh2.Mesh("synthetic", "0" * 64, X.astype(float), np.array(tri, np.int32).reshape(-1, 3),
                     np.array(trit, np.int32), T.astype(np.int32), np.array(tett, np.int32), {})


def cells(i0, i1, j0, j1):
    return [(i, j) for j in range(j0, j1) for i in range(i0, i1)]
