# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""TEST CODE: a synthetic one-plane device written as a Gmsh 2.2 ASCII mesh with its Palace configuration, for the
device reader (rule C1) and the severed ground (C4, M8). Plane z = 0 (substrate below, vacuum above); a U-shaped ground of
5-um grid cells (columns x in [-15, -10] and [10, 15], joined by the row y in [-25, -20]); a signal island [-5, 5]^2; a
lumped-port square in the gap above the island; a non-horizontal metal triangle (a bump's form); the exterior box faces."""
import json

import numpy as np

CELL, N = 5.0, 10                      # the plane's grid: 10 x 10 cells of 5 um over [-25, 25]^2
Z_LO, Z_HI = -10.0, 10.0
ATTR = {"ground": 9, "island": 11, "bump": 131, "port": 27, "gap": 26, "exterior": 132}


def _cells():
    u = [(i, j) for j in range(N) for i in range(N) if i in (2, 7) or (j == 0 and 2 <= i <= 7)]
    return {"ground": u, "island": [(i, j) for j in (4, 5) for i in (4, 5)]}


def write(path):
    """the mesh at path; returns the configuration (a dict) that goes with it."""
    vid = {}
    X = []

    def v(x, y, z):
        k = (round(x, 9), round(y, 9), round(z, 9))
        if k not in vid:
            vid[k] = len(X)
            X.append(k)
        return vid[k] + 1
    tris, tets = [], []
    g = lambda i: -25.0 + CELL * i  # noqa: E731
    for name, cells in _cells().items():
        for i, j in cells:
            a, b, c, d = v(g(i), g(j), 0), v(g(i + 1), g(j), 0), v(g(i + 1), g(j + 1), 0), v(g(i), g(j + 1), 0)
            tris += [(ATTR[name], a, b, c), (ATTR[name], a, c, d)]
    p = [v(-1, 6, 0), v(1, 6, 0), v(1, 8, 0), v(-1, 8, 0)]          # the port square (in the gap above the island)
    tris += [(ATTR["port"], p[0], p[1], p[2]), (ATTR["port"], p[0], p[2], p[3])]
    s = [v(-8, 8, 0), v(8, 8, 0), v(8, 9, 0)]                         # a gap face (SA)
    tris += [(ATTR["gap"], *s)]
    tris += [(ATTR["bump"], v(20, 20, 0), v(21, 20, 0), v(20, 20, 2))]  # not horizontal: the bump rule
    for z in (Z_LO, Z_HI):                                             # the exterior: two faces of the box
        q = [v(-25, -25, z), v(25, -25, z), v(25, 25, z), v(-25, 25, z)]
        tris += [(ATTR["exterior"], q[0], q[1], q[2]), (ATTR["exterior"], q[0], q[2], q[3])]
    for x in np.arange(-25.0, 25.0, CELL):                             # substrate (1) below and vacuum (3) above
        for y in np.arange(-25.0, 25.0, CELL):
            base = [v(x, y, 0), v(x + CELL, y, 0), v(x, y + CELL, 0)]
            tets += [(1, *base, v(x, y, Z_LO)), (3, *base, v(x, y, Z_HI))]
    with open(path, "w") as f:
        f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n%d\n" % len(X))
        f.writelines("%d %.17g %.17g %.17g\n" % (k + 1, *x) for k, x in enumerate(X))
        f.write("$EndNodes\n$Elements\n%d\n" % (len(tris) + len(tets)))
        n = 0
        for t in tris:
            n += 1
            f.write("%d 2 2 %d %d %d %d %d\n" % (n, t[0], t[0], *t[1:]))
        for t in tets:
            n += 1
            f.write("%d 4 2 %d %d %d %d %d %d\n" % (n, t[0], t[0], *t[1:]))
        f.write("$EndElements\n")
    return json.loads(json.dumps({
        "Boundaries": {"PEC": {"Attributes": [ATTR["ground"], ATTR["island"], ATTR["bump"], ATTR["exterior"]]},
                       "LumpedPort": [{"Index": 1, "R": 50.0, "Direction": "+Y", "Attributes": [ATTR["port"]]}],
                       "Postprocessing": {"Dielectric": [{"Index": 1, "Type": "SA", "Attributes": [ATTR["gap"]]},
                                                         {"Index": 2, "Type": "MS", "Attributes": [ATTR["ground"]]}]}},
        "Domains": {"Materials": [{"Attributes": [1], "Permittivity": 11.45}, {"Attributes": [3], "Permittivity": 1.0}]}}))
