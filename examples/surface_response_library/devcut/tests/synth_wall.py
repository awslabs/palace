# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""TEST CODE: a synthetic wall for the drive set: the six faces of the box [0, A] x [0, A] x [-H, H] on a conforming grid
(rows at z = 0, the sheet), its triangles wound at random, and contacts where sheet metal crosses a side face."""
import numpy as np

A, H, N = 10.0, 5.0, 10


def box_wall(n=N, seed=3, z=(-H, H), zrows=(0.0,)):
    """X (nv, 3) on the boundary of [0, A]^2 x Z (grid rows at ZROWS inside it too) and T (nt, 3) with half the triangles
    turned (the mesher's mixed winding)."""
    zg = sorted(set(np.linspace(z[0], z[1], n + 1).tolist()) | {v for v in zrows if z[0] < v < z[1]})
    g = [np.linspace(0.0, A, n + 1), np.linspace(0.0, A, n + 1), np.array(zg)]
    pts, tris, index = [], [], {}

    def vid(p):
        key = tuple(np.round(p, 9))
        if key not in index:
            index[key] = len(pts)
            pts.append(p)
        return index[key]

    for k in range(3):
        u, v = [j for j in range(3) if j != k]
        for side in (0, -1):
            for i in range(len(g[u]) - 1):
                for j in range(len(g[v]) - 1):
                    q = []
                    for a, b in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)):
                        p = np.zeros(3)
                        p[k], p[u], p[v] = g[k][side], g[u][a], g[v][b]
                        q.append(vid(p))
                    tris += [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
    T = np.array(tris, np.int32)
    turn = np.random.RandomState(seed).rand(len(T)) < 0.5
    T[turn] = T[turn][:, [0, 2, 1]]
    return np.array(pts), T


def crossing(X, cond, c, face, lo, hi, z=0.0):
    """mark conductor C on the wall vertices where its sheet (at Z) crosses FACE ('x0', 'x1', 'y0', 'y1') over [lo, hi]
    of the face's other plan coordinate; returns cond."""
    ax, val = {"x0": (0, 0.0), "x1": (0, A), "y0": (1, 0.0), "y1": (1, A)}[face]
    t = X[:, 1 - ax]
    on = (np.abs(X[:, 2] - z) < 1e-9) & (np.abs(X[:, ax] - val) < 1e-9) & (t >= lo - 1e-9) & (t <= hi + 1e-9)
    cond[on] = c
    return cond


def device(metal):
    """a cut's device.npz-like dict holding sheet triangles: METAL = [(conductor, z, (x0, y0, x1, y1)), ...], two triangles a
    rectangle; planes z 0 and 4.8."""
    X, T, C = [], [], []
    for c, z, (x0, y0, x1, y1) in metal:
        k = len(X)
        X += [[x0, y0, z], [x1, y0, z], [x1, y1, z], [x0, y1, z]]
        T += [[k, k + 1, k + 2], [k, k + 2, k + 3]]
        C += [c, c]
    return {"X": np.array(X, float), "metal_tri": np.array(T, np.int32), "metal_comp": np.array(C, np.int32),
            "ground_comp": np.int64(0), "planes_json": np.array('[{"z": 0.0}, {"z": 4.8}]')}
