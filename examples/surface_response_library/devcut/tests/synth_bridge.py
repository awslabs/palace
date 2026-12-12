# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""TEST CODE: synthetic devices with a free-standing metal plane (an air bridge), as msh2.Mesh objects with their Palace
configuration, for the device reader's planes and the cut's free-metal refusals. A grid of 5-um cells over [-30, 30]^2;
plane z = 0 on a substrate (below) under vacuum: one U-shaped ground (attribute 9: the cells with x <= -10 or x >= 10 and
the row y in [-30, -25]) and a strip (attribute 11: x in [-5, 5], y in [-20, 30]); a bridge (attribute 12) over the strip:
its top at z = H (x in [-L, L], y in [Y0, Y0 + 5]; TOP_SPLIT x TOP_SPLIT rectangles, two triangles each) and its two legs
(x = -L and x = L) down to the ground at z = 0. Options: the substrate under the cells with x < DIE_X only (a die edge: the
plane overhangs it); a second chip (substrate above z = G, attribute 2) with UPPER_CELLS cells of metal (attribute 13) on
its face. Every volume layer is one tetrahedron per cell whose base lies on the layer's lower level and whose apex lies on
its upper level, so a level is touched exactly by the layers that meet it."""
import numpy as np

from devcut import msh2

CELL, LO, HI = 5.0, -30.0, 30.0
ATTR = {"ground": 9, "strip": 11, "bridge": 12, "upper": 13}
SUB, SUB_UP, VAC = 1, 2, 3


def make(H=10.0, Y0=0.0, L=10.0, top_split=1, die_x=None, G=None, upper_cells=0, bridge=True, post=None, pedestal=None,
         leg_from_top=False):
    """(msh2.Mesh, configuration dict) of the device described in the module's text; POST (x, y): one more metal triangle
    of the bridge's attribute, not horizontal (z 0 .. 2) and joined to nothing; PEDESTAL (x, y): one more substrate
    tetrahedron on the cell at (x, y), its apex at z = H (a substrate vertex at the bridge top's z, away from the bridge)."""
    vid, X, tris, tets = {}, [], [], []

    def v(x, y, z):
        k = (round(float(x), 9), round(float(y), 9), round(float(z), 9))
        if k not in vid:
            vid[k] = len(X)
            X.append(k)
        return vid[k]

    def quad(attr, a, b, c, d):
        tris.extend([(attr, a, b, c), (attr, a, c, d)])
    cells = [(x, y) for x in np.arange(LO, HI, CELL) for y in np.arange(LO, HI, CELL)]
    for x, y in cells:
        attr = (ATTR["ground"] if (x <= -15 or x >= 10 or y <= LO) else
                ATTR["strip"] if (-5 <= x < 5 and y >= -20) else None)
        if attr is not None:
            quad(attr, v(x, y, 0), v(x + CELL, y, 0), v(x + CELL, y + CELL, 0), v(x, y + CELL, 0))
    if bridge:
        s, t = 2.0 * L / top_split, CELL / top_split
        for i in range(top_split):
            for j in range(top_split):
                x0, y0 = -L + i * s, Y0 + j * t
                quad(ATTR["bridge"], v(x0, y0, H), v(x0 + s, y0, H), v(x0 + s, y0 + t, H), v(x0, y0 + t, H))
        for x in (-L, L):
            for j in range(top_split):
                q = [v(x, Y0 + j * t, 0), v(x, Y0 + (j + 1) * t, 0), v(x, Y0 + (j + 1) * t, H), v(x, Y0 + j * t, H)]
                quad(ATTR["bridge"], *(q[2:] + q[:2] if leg_from_top else q))   # LEG_FROM_TOP: the top's vertices first
    if post is not None:
        tris.append((ATTR["bridge"], v(post[0], post[1], 0), v(post[0] + 1, post[1], 0), v(post[0], post[1], 2)))
    top = (G + 10.0) if G is not None else 30.0
    zs = sorted({-10.0, 0.0, top} | ({H} if bridge else set()) | ({G} if G is not None else set()))
    for x, y in cells:
        for z0, z1 in zip(zs[:-1], zs[1:]):
            mat = (SUB if (die_x is None or x < die_x) else VAC) if z1 <= 0 else SUB_UP if (G is not None and z0 >= G) else VAC
            tets.append((mat, v(x, y, z0), v(x + CELL, y, z0), v(x, y + CELL, z0), v(x, y, z1)))
    if pedestal is not None:
        px, py = pedestal
        tets.append((SUB, v(px, py, 0), v(px + CELL, py, 0), v(px, py + CELL, 0), v(px, py, H)))
    for x, y in ([c for c in cells if c[0] >= 10][:upper_cells] if G is not None else []):
        quad(ATTR["upper"], v(x, y, G), v(x + CELL, y, G), v(x + CELL, y + CELL, G), v(x, y + CELL, G))
    t_, T = np.array(tris, np.int64), np.array(tets, np.int64)
    m = msh2.Mesh("synth-bridge", "0" * 64, np.array(X, float), t_[:, 1:], t_[:, 0].astype(np.int32), T[:, 1:],
                  T[:, 0].astype(np.int32), {})
    metal = [ATTR["ground"], ATTR["strip"]] + ([ATTR["bridge"]] if bridge or post else []) + ([ATTR["upper"]] if upper_cells else [])
    mats = [{"Attributes": [SUB], "Permittivity": 11.45}, {"Attributes": [VAC], "Permittivity": 1.0}]
    if G is not None:
        mats.append({"Attributes": [SUB_UP], "Permittivity": 11.45})
    return m, {"Boundaries": {"PEC": {"Attributes": metal}}, "Domains": {"Materials": mats}}


def strip_problem(dev, yc, R=1.9, half=3.0):
    """a plain window on the strip's edge x = 5 (the metal at x < 5), its claim y in [yc - half, yc + half]; its pieces:
    the strip's ring (OWN, served)."""
    own = int(dev["metal_comp"][dev["metal_attr"] == ATTR["strip"]][0])
    ring = np.array([(-5.0, -20.0), (5.0, -20.0), (5.0, 30.0), (-5.0, 30.0), (-5.0, -20.0)])
    return {"kind": "window", "R": R, "O": np.array([5.0, yc]), "chord": np.array([[0.0, 1.0], [-1.0, 0.0]]),
            "S": [np.array([(5.0, yc - half), (5.0, yc + half)])], "z0": 0.0, "A": ring[:-1], "B": ring[1:],
            "lab": np.ones(4, np.int64), "cond": np.full(4, own), "own": own, "ground": [int(dev["ground_comp"])]}
