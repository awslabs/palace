# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""TEST CODE (from the device-cut lane's tests): a SYNTHETIC two-plane device (rectangles of metal as triangle pairs) and a corner model problem on it, and
the rigid motions / renumberings the builder's answer must not depend on (rule F1, note 3.1)."""
import json

import numpy as np

from limit.profile import MATCHING_RADIUS_UM

R = MATCHING_RADIUS_UM   # the profile's literal (P10BC-R134)
RECTS = [(0, 0, (-30, 30, -30, -6)), (0, 0, (-30, -6, -6, 30)), (0, 1, (2, 24, 2, 24)),   # (plane, piece, box)
         (1, 0, (-30, 30, 10, 30))]
ZS = (0.0, 4.8)
ARM = 8.5 * R


def device():
    """the npz-like dict of the synthetic device (no tetrahedra: the prep and the polygon set only)."""
    X, T, C = [], [], []
    for k, c, (x0, x1, y0, y1) in RECTS:
        n = len(X)
        X += [(x0, y0, ZS[k]), (x1, y0, ZS[k]), (x1, y1, ZS[k]), (x0, y1, ZS[k])]
        T += [(n, n + 1, n + 2), (n, n + 2, n + 3)]
        C += [c, c]
    planes = [{"z": 0.0, "facing": "up", "substrate_thickness": 525.0}, {"z": 4.8, "facing": "down", "substrate_thickness": 525.0}]
    e = np.zeros((0, 3), np.int32)
    return {"X": np.array(X, float), "metal_tri": np.array(T, np.int32), "metal_attr": np.full(len(T), 9, np.int32),
            "metal_comp": np.array(C, np.int32), "ground_comp": np.int64(0), "ports_tri": e, "ports_attr": np.zeros(0, np.int32),
            "bump_tri": e, "bump_attr": np.zeros(0, np.int32), "tet": np.zeros((0, 4), np.int32), "tett": np.zeros(0, np.int32),
            "lo": np.array([-40.0, -40.0, -20.0]), "hi": np.array([40.0, 40.0, 25.0]), "planes_json": np.array(json.dumps(planes)),
            "names_json": np.array(json.dumps({"9": "metal_a"})), "spec_json": np.array(json.dumps({"name": "synthetic", "vacuum": []}))}


def chord(S):
    e1 = (S[-1] - S[0]) / np.linalg.norm(S[-1] - S[0])
    return np.array([e1, [-e1[1], e1[0]]])


def problem():
    """the convex island corner at (2, 2) on plane 0 with its 8.5-R arms (metal on the left), its pieces labelled as base
    12 labels them (served 0, own 1, ground 2; facing sheet + 4)."""
    import shapely
    from shapely.geometry import box
    from shapely.geometry.polygon import orient
    S = np.array([(2.0, 2.0 + ARM), (2.0, 2.0), (2.0 + ARM, 2.0)])
    A, B, lab = [], [], []
    for k, c in ((0, 0), (0, 1), (1, 0)):
        u = orient(shapely.union_all([box(x0, y0, x1, y1) for kk, cc, (x0, x1, y0, y1) in RECTS if (kk, cc) == (k, c)]), 1.0)
        P = np.asarray(u.exterior.coords)
        A += P[:-1].tolist(); B += P[1:].tolist()
        lab += [4 * k + (1 if c == 1 else 2)] * (len(P) - 1)
    A += S[:-1].tolist(); B += S[1:].tolist(); lab += [0, 0]
    return {"kind": "single vertex", "R": R, "O": np.array([2.0, 2.0]), "chord": chord(S), "S": [S], "z0": 0.0, "zf": 4.8,
            "A": np.array(A), "B": np.array(B), "lab": np.array(lab), "own": 1, "ground": [0],
            "cond": np.isin(lab, (0, 1)).astype(np.int64)}  # the labels' partition = the metal's (P10BC-R32)


def moved(dev, P, deg=0.0, shift=(0.0, 0.0), mirror=False):
    """the device and the problem under the plan motion x -> Rot(deg) Mir x + shift (metal kept on the left: a mirrored
    problem's stretch and pieces are reversed, as base 12 reads a mirror)."""
    a = np.radians(deg)
    Q = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]]) @ (np.diag([-1.0, 1.0]) if mirror else np.eye(2))
    f = lambda Y: np.asarray(Y, float) @ Q.T + np.asarray(shift, float)  # noqa: E731
    d = dict(dev)
    X = dev["X"].copy()
    X[:, :2] = f(X[:, :2])
    d["X"] = X
    c = f(np.array([[dev["lo"][0], dev["lo"][1]], [dev["hi"][0], dev["hi"][1]], [dev["lo"][0], dev["hi"][1]], [dev["hi"][0], dev["lo"][1]]]))
    d["lo"], d["hi"] = np.r_[c.min(0), dev["lo"][2]], np.r_[c.max(0), dev["hi"][2]]
    p = dict(P)
    S = [f(s)[::-1] if mirror else f(s) for s in P["S"]]
    A, B = (f(P["B"]), f(P["A"])) if mirror else (f(P["A"]), f(P["B"]))
    p.update(S=S, O=f(P["O"][None])[0], chord=chord(S[0]), A=A, B=B)
    return d, p


def renumbered(dev, P, seed=7):
    """the same device with its vertices, triangles (and their vertex order) and metal pieces renumbered; the problem's
    pieces permuted (the ground keeps the device's ground id: ground_comp follows it)."""
    r = np.random.default_rng(seed)
    d = dict(dev)
    perm = r.permutation(len(dev["X"]))
    inv = np.empty_like(perm)
    inv[perm] = np.arange(len(perm))
    d["X"] = dev["X"][perm]
    t = r.permutation(len(dev["metal_tri"]))
    d["metal_tri"] = inv[dev["metal_tri"][t][:, ::-1]].astype(np.int32)
    d["metal_attr"] = dev["metal_attr"][t]
    cmap = {0: 5, 1: 3}
    d["metal_comp"] = np.array([cmap[c] for c in dev["metal_comp"][t].tolist()], np.int32)
    d["ground_comp"] = np.int64(cmap[int(dev["ground_comp"])])
    p = dict(P)
    k = r.permutation(len(P["A"]))
    p.update(A=P["A"][k], B=P["B"][k], lab=P["lab"][k], cond=np.array([cmap[c] for c in P["cond"][k].tolist()], np.int64),
             own=cmap[int(P["own"])], ground=[cmap[int(g)] for g in P["ground"]])  # the problem is in the device's numbering
    return d, p
