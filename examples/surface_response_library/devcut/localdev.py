# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""RULE F1: THE DEVICE IN THE MODEL'S FRAME. The device (device.read_device's dict, read once: Device) is cropped to the
elements whose box reaches within rc of the origin, mapped into the frame (O, M) (plan; z kept), every coordinate snapped to
SNAP_UM (the mesher's own cross-plane snap), the metal pieces renamed by kind (ground 0; the others 1.. by their smallest
vertex in the frame) so that nothing depends on the input's numbering, position, turn or mirror."""
import numpy as np

from .jsonio import canonical_zero

SNAP_UM = 1e-6
KEYS_TRI = (("metal_tri", ("metal_attr", "metal_comp")), ("ports_tri", ("ports_attr",)), ("bump_tri", ("bump_attr",)),
            ("tet", ("tett",)))


class Device(dict):
    """the device npz in memory with the plan boxes of every element set (computed once)."""
    def __init__(self, src):
        z = np.load(src) if isinstance(src, str) else src          # a path, or an npz-like dict (tests)
        super().__init__({k: z[k] for k in (z.files if isinstance(src, str) else z)})
        self.path = src if isinstance(src, str) else None
        self.box = {}
        for k, _ in KEYS_TRI:
            V = self["X"][self[k]][:, :, :2]
            self.box[k] = (V.min(1), V.max(1))


def box_dist(lo, hi, O):
    """the plan distance from O to each element's box (0 inside)."""
    d = np.maximum(np.maximum(lo - O, O - hi), 0.0)
    return np.hypot(d[:, 0], d[:, 1])


def snap(x):
    """F1's snap at SNAP_UM, leaving with the one canonical zero (F1-ZERO, P10BC-R17)."""
    return canonical_zero(np.round(np.asarray(x, float) / SNAP_UM) * SNAP_UM)


def local_device(dev, O, M, rc):
    """the npz-like dict of the device cropped to rc around O and mapped into the frame (O, M). Element sets keep the
    device's order (the builder's outputs are made order-free downstream); vertices are renumbered by first use."""
    O = np.asarray(O, float)
    keep = {k: np.flatnonzero(box_dist(*dev.box[k], O) <= rc) for k, _ in KEYS_TRI}
    used = np.unique(np.concatenate([dev[k][keep[k]].ravel() for k, _ in KEYS_TRI]))
    new = np.full(len(dev["X"]), -1, np.int64)
    new[used] = np.arange(len(used))
    X = dev["X"][used].copy()
    X[:, :2] = (X[:, :2] - O) @ np.asarray(M, float).T
    out = {"X": snap(X)}
    for k, attrs in KEYS_TRI:
        out[k] = new[dev[k][keep[k]]].astype(np.int32)
        for a in attrs:
            out[a] = dev[a][keep[k]]
    return out, used


def rename_conductors(out, ground):
    """ground -> 0; every other metal piece -> 1.. in the order of its smallest metal vertex in the frame (x, y, z)."""
    mc, X = out["metal_comp"], out["X"]
    first = {}
    for c in np.unique(mc).tolist():
        if c == ground:
            continue
        V = X[np.unique(out["metal_tri"][mc == c])]
        first[c] = tuple(V[np.lexsort((V[:, 2], V[:, 1], V[:, 0]))[0]])
    order = sorted(first, key=lambda c: first[c])
    m = {ground: 0, **{c: i + 1 for i, c in enumerate(order)}}
    out["metal_comp"] = np.array([m[c] for c in mc.tolist()], np.int32) if len(mc) else mc
    out["ground_comp"] = np.int64(0)
    return m


def finish(dev, out, rc):
    """the device's scalar records, its plan box made unbounded (a cut leaving the device's box is found by devcut.cut
    against the device's own box and clipped there, P10BC-R43: cut.cut_problem then sets the plan box to the device's)."""
    for k in ("planes_json", "names_json", "spec_json"):
        out[k] = dev[k]
    if "free_planes_json" in dev:   # only where the device has a free-standing metal plane (devcut.device)
        out["free_planes_json"] = dev["free_planes_json"]
    out["lo"] = np.array([-1e9, -1e9, float(dev["lo"][2])])
    out["hi"] = np.array([1e9, 1e9, float(dev["hi"][2])])
    out["crop_rc_um"] = np.float64(rc)
    return out

