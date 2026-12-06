# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE CLIP FACE OF A CUT THAT LEAVES THE DEVICE (ruling P10BC-R43; the blind-route lane's clip, BR-R5 / BR-R20, ported).
devcut.cut clips such a cut at the device's plan box (frame.json and device.npz 'clip'). The window mesher gives every side
face of the box exterior_boundary, on which the legs prescribe the device's potential (the wall trace and drive). On a
clipped side the DEVICE'S OWN condition holds instead: after a passing gate its THICK triangles become 11461
'exterior_clip' (natural: Palace's homogeneous Neumann, nothing written) or 11462 'exterior_clip_ground' (joined to the
model's Ground by devcut.configure): no trace, no drive, no edge there (WALL_NAMES does not hold them; the Dielectric
entries exclude them). The thin mesh is not solved by the builder: it is not re-tagged (named in the record). ASCII and
binary msh2 are re-tagged in place (the physical tag, the first of each triangle; nothing else); a re-tag made before is
recognised (idempotent); a clipped side with no triangle is refused (ValueError CLIP-NO-FACE)."""
import hashlib
import json
import os

import numpy as np

from . import msh2
from .jsonio import write_json

CLIP_ATTR = {"natural": 11461, "ground": 11462}   # by the device's own condition on the side
CLIP_NAME = {"natural": "exterior_clip", "ground": "exterior_clip_ground"}
TOL_UM = 1e-6                                     # a triangle lies on a side's plane within this


class ClipNoFace(ValueError):
    """CLIP-NO-FACE: a clipped side of the thick mesh holds no exterior triangle (the one refusal of the clip; P10BC-R165
    (2): any other exception of the clip is a fault, never this word)."""


def _binary_triangles(b):
    """a binary msh2 (msh2._binary's reading): node coordinates by id, the triangles' node ids and the byte offsets of
    their physical tags."""
    i = b.find(b"$Nodes\n") + 7
    k = b.find(b"\n", i)
    nn = int(b[i:k])
    arr = np.frombuffer(b, dtype=np.dtype([("id", "<i4"), ("x", "<f8", (3,))]), count=nn, offset=k + 1)
    X = np.zeros((int(arr["id"].max()) + 1, 3))
    X[arr["id"]] = arr["x"]
    i = b.find(b"$Elements\n", k + 1 + nn * 28) + 10
    k = b.find(b"\n", i)
    ne, p, T, off, seen = int(b[i:k]), k + 1, [np.zeros((0, 3), np.int64)], [np.zeros(0, np.int64)], 0
    while seen < ne:
        et, num, nt = (int(v) for v in np.frombuffer(b, dtype="<i4", count=3, offset=p))
        p += 12
        L = 1 + nt + msh2.NNODES[et]
        if et == 2:
            T.append(np.frombuffer(b, dtype="<i4", count=num * L, offset=p).reshape(num, L)[:, 1 + nt:4 + nt])
            off.append(p + 4 * (np.arange(num, dtype=np.int64) * L + 1))
        p, seen = p + num * L * 4, seen + num
    return X, np.concatenate(T).astype(np.int64), np.concatenate(off)


def retag(path, sides, wall):
    """the triangles of attribute WALL (or of a clip attribute) lying on a clipped side's plane -> CLIP_ATTR of its
    condition, in place; returns {side: [triangles, area um2]}."""
    with open(path, "rb") as f:
        b = bytearray(f.read())
    binary = bytes(b).split(b"\n", 2)[1].split()[1:2] == [b"1"]
    if binary:
        X, T, off = _binary_triangles(bytes(b))
        tag = np.array([int.from_bytes(b[o:o + 4], "little", signed=True) for o in off.tolist()], np.int64)
    else:
        L = b.decode().split("\n")
        n0, e0 = L.index("$Nodes"), L.index("$Elements")
        N = np.array([s.split() for s in L[n0 + 2:L.index("$EndNodes")]], float)
        X = np.zeros((int(N[:, 0].max()) + 1, 3))
        X[N[:, 0].astype(np.int64)] = N[:, 1:4]
        rows = [(i, s.split()) for i, s in enumerate(L[e0 + 2:L.index("$EndElements")], start=e0 + 2)]
        rows = [(i, f) for i, f in rows if f[1] == "2"]
        T = np.array([[int(v) for v in f[3 + int(f[2]):6 + int(f[2])]] for _, f in rows], np.int64).reshape(-1, 3)
        tag = np.array([int(f[3]) for _, f in rows], np.int64)
    P, got, free = X[T], {}, np.isin(tag, [wall, *CLIP_ATTR.values()])
    for k, s in sides.items():
        on = free & np.all(np.abs(P[:, :, s["axis"]] - s["plane"]) < TOL_UM, axis=1)
        free &= ~on
        got[k] = [int(on.sum()), float(0.5 * np.linalg.norm(np.cross(P[on, 1] - P[on, 0], P[on, 2] - P[on, 0]), axis=1).sum())]
        for j in np.flatnonzero(on).tolist():
            if binary:
                b[int(off[j]):int(off[j]) + 4] = CLIP_ATTR[s["bc"]].to_bytes(4, "little", signed=True)
            else:
                i, f = rows[j]
                L[i] = " ".join(f[:3] + [str(CLIP_ATTR[s["bc"]])] + f[4:])
    if any(c == 0 for c, _ in got.values()):
        raise ClipNoFace("CLIP-NO-FACE: no exterior triangle on a clipped side of %s: %s" % (os.path.basename(path), got))
    with open(path + ".clip-tmp", "wb") as f:
        f.write(bytes(b) if binary else "\n".join(L).encode())
    os.replace(path + ".clip-tmp", path)
    return got


def apply(dev, d, tag):
    """after a passing gate: the THICK mesh of TAG in the mesh folder D re-tagged on the clip record's sides (dev's
    'clip_json', devcut.cut) and its manifest with it (the clip names; its sha256, bytes and surface counts and areas made
    true to the file again, moved once only); the record clip-TAG.json; None for a cut that is not clipped."""
    if "clip_json" not in dev:
        return None
    sides = json.loads(str(dev["clip_json"]))["sides"]
    mp, jp = (os.path.join(d, "thick-%s.%s" % (tag, e)) for e in ("msh2", "json"))
    with open(jp) as f:
        m = json.load(f)
    wall = int(m["attributes"]["exterior_boundary"]["attribute"])
    again = any(CLIP_NAME[s["bc"]] in m["attributes"] for s in sides.values())
    got = retag(mp, sides, wall)
    for k, s in sides.items():
        a, (c, area) = CLIP_ATTR[s["bc"]], got[k]
        m["attributes"][CLIP_NAME[s["bc"]]] = {"attribute": a, "dimension": 2}
        for key, v in (("surface_attribute_counts", c), ("surface_area_um2", area)):
            if key in m and not again:
                m[key][str(wall)] = m[key].get(str(wall), 0) - v
                m[key][str(a)] = m[key].get(str(a), 0) + v
    with open(mp, "rb") as f:
        raw = f.read()
    m.update({k: v for k, v in (("sha256", hashlib.sha256(raw).hexdigest()), ("bytes", len(raw))) if k in m})
    write_json(jp, m, indent=2)
    rec = {"sides": {k: dict(s, attribute=CLIP_ATTR[s["bc"]], triangles=got[k][0], area_um2=got[k][1])
                     for k, s in sides.items()},
           "thin": "not re-tagged: the builder solves no thin leg (P10BC-R43's clip face is the thick legs')"}
    write_json(os.path.join(d, "clip-%s.json" % tag), rec, indent=1)
    return rec
