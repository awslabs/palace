# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE CLOSED CONDUCTOR SHELL OF THE MATERIAL GATE G6 (ruling P10BC-R22; P10b-3 FIX-NOTE s.12a), FROM THE DEVICE'S MESH
ALONE. A region of the device's volume closed by the PEC faces of ONE connected conductor holds no charge and so no field
(its potential is that conductor's constant): its material enters no energy. A probe is EXEMPT iff the flood from the
device element holding it, across element faces that carry no PEC triangle, ENDS inside the search region (the cut's
FINAL box and z, enlarged on every side by their largest half-width) without reaching a non-PEC boundary face of the
device or a second conductor (its PEC faces are one connected set). The flood's visited set is the element's COMPONENT:
the cut (closed_shells) writes the components that are closed and of one conductor, with their extents; the gate
(exempt) decides on the final box, which the window makes after the cut. PEC = the device's metal (rule C1: PEC, Ground,
Terminal and the Ls sheets that the library serves by PEC models) and its bump faces."""
from collections import defaultdict, deque

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from . import localdev

FACES = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])
INSIDE_TOL_UM = 1e-9  # the flood's inside test: an element lies inside the region within this
SHELLS_FILE = "device-shells.npz"


class ShellsError(RuntimeError):
    """a final search region outside the widest one the cut's crop was made for: a fault of the builder, not of a model."""


def search_region(box, z):
    """the box (x0, y0, x1, y1) and z (zlo, zhi) enlarged on every side by their largest half-width (R22's H)."""
    x0, y0, x1, y1 = box
    h = 0.5 * max(x1 - x0, y1 - y0, z[1] - z[0])
    return np.array([x0 - h, y0 - h, z[0] - h]), np.array([x1 + h, y1 + h, z[1] + h])


def one_connected(faces):
    """whether a non-empty set of triangles (vertex triples) is one set connected through shared vertices."""
    by_v = defaultdict(list)
    faces = [tuple(f) for f in faces]
    for n, f in enumerate(faces):
        for v in f:
            by_v[v].append(n)
    seen, q = {0}, deque([0])
    while q:
        for v in faces[q.popleft()]:
            for m in by_v[v]:
                if m not in seen:
                    seen.add(m)
                    q.append(m)
    return len(seen) == len(faces)


def components(X, T, metal_tri, bump_tri):
    """the flood components of a tetrahedral crop (X, T): the elements joined across faces that carry no PEC triangle.
    Returns (lab: the component of each element, closed: per component, no face without a neighbour PEC faces apart,
    lo, hi: its extent, kind: per face entry (element e's face f at 4 e + f) 1 metal | 2 bump, 0 none)."""
    T = np.asarray(T, np.int64)
    F = np.sort(T[:, FACES].reshape(-1, 3), axis=1)
    P = [np.sort(np.asarray(t, np.int64).reshape(-1, 3), axis=1) for t in (metal_tri, bump_tri)]
    u, inv = np.unique(np.vstack([F] + P), axis=0, return_inverse=True)
    inv, nf, nm = inv.ravel(), len(F), len(P[0])
    kind_u = np.zeros(len(u), np.int8)
    kind_u[inv[nf:nf + nm]] |= 1
    kind_u[inv[nf + nm:]] |= 2
    fi, owner = inv[:nf], np.repeat(np.arange(len(T)), 4)
    order = np.argsort(fi, kind="stable")
    fs = fi[order]
    cross = (fs[1:] == fs[:-1]) & (kind_u[fs[:-1]] == 0)
    a, b = owner[order[:-1][cross]], owner[order[1:][cross]]
    ncomp, lab = connected_components(coo_matrix((np.ones(len(a)), (a, b)), shape=(len(T), len(T))), directed=False)
    opened = np.zeros(ncomp, bool)
    opened[lab[owner[(np.bincount(fi, minlength=len(u))[fi] == 1) & (kind_u[fi] == 0)]]] = True
    V = np.asarray(X, float)[T]
    lo, hi = np.full((ncomp, 3), np.inf), np.full((ncomp, 3), -np.inf)
    np.minimum.at(lo, lab, V.min(1))
    np.maximum.at(hi, lab, V.max(1))
    return lab, ~opened, lo, hi, kind_u[fi]


def widest_region(cb, margin, z):
    """the widest search region the window can make for the claim box cb (row.json's claim_bbox: x0, x1, y0, y1): its
    walls at most margin outside cb, z the widest (window.widest_z); plus SNAP_UM on every side (the walls' round-off)."""
    lo, hi = search_region((cb[0] - margin, cb[2] - margin, cb[1] + margin, cb[3] + margin), z)
    return lo - localdev.SNAP_UM, hi + localdev.SNAP_UM


def closed_shells(dev, O, M, rc, lo, hi):
    """the cut's facts for device.npz (dev's crop at rc about O in the frame M): its elements whose component, on a crop
    of dev that holds the whole region [lo, hi], is closed, of one conductor and inside that region; the npz dict
    (indices into device.npz's tet array, each element's component, the components' extents and PEC kinds), or None."""
    rs = float(np.hypot(max(abs(lo[0]), abs(hi[0])), max(abs(lo[1]), abs(hi[1]))))
    big, _ = localdev.local_device(dev, O, M, rs)
    if not len(big["tet"]):
        return None
    lab, closed, clo, chi, kind = components(big["X"], big["tet"], big["metal_tri"], big["bump_tri"])
    F = np.sort(np.asarray(big["tet"], np.int64)[:, FACES].reshape(-1, 3), axis=1)
    ent = np.flatnonzero(kind > 0)
    inside = np.all((clo >= lo - INSIDE_TOL_UM) & (chi <= hi + INSIDE_TOL_UM), axis=1)
    shells = [c for c in np.flatnonzero(closed & inside).tolist()
              if (ent[lab[ent // 4] == c]).size and one_connected(F[ent[lab[ent // 4] == c]])]
    small = np.flatnonzero(localdev.box_dist(*dev.box["tet"], np.asarray(O, float)) <= rc)
    bigk = np.flatnonzero(localdev.box_dist(*dev.box["tet"], np.asarray(O, float)) <= rs)
    pos = np.minimum(np.searchsorted(bigk, small), len(bigk) - 1)
    comp = np.where(bigk[pos] == small, lab[pos], -1)
    listed = np.flatnonzero(np.isin(comp, shells))
    if not len(listed):
        return None
    cs = np.array(list(dict.fromkeys(comp[listed].tolist())), np.int64)  # in the order of their first listed element
    k = {c: i for i, c in enumerate(cs.tolist())}
    kinds = [int(np.bitwise_or.reduce(kind[ent[lab[ent // 4] == c]])) for c in cs.tolist()]
    return {"tet": listed.astype(np.int64), "comp": np.array([k[c] for c in comp[listed].tolist()], np.int64),
            "lo": clo[cs], "hi": chi[cs], "kinds": np.array(kinds, np.int8),
            "elements": np.bincount(lab, minlength=len(clo))[cs].astype(np.int64), "region_lo": lo, "region_hi": hi,
            "crop_rc_um": np.float64(rs)}


def exempt(sh, tets, box, z):
    """THE GATE'S DECISION, after the box is final: for device.npz elements tets (-1: none), whether each is EXEMPT (listed
    by the cut, and its component inside the search region of the FINAL box and z); sh = the cut's device-shells.npz.
    Returns the mask and the count of listed components inside the final region."""
    tets = np.asarray(tets, np.int64)
    lo, hi = search_region(box, z)
    if np.any(lo < sh["region_lo"] - INSIDE_TOL_UM) or np.any(hi > sh["region_hi"] + INSIDE_TOL_UM):
        raise ShellsError("SHELLS: the final search region %s..%s leaves the widest %s..%s"
                          % (lo.tolist(), hi.tolist(), sh["region_lo"].tolist(), sh["region_hi"].tolist()))
    ok = np.all((sh["lo"] >= lo - INSIDE_TOL_UM) & (sh["hi"] <= hi + INSIDE_TOL_UM), axis=1)
    pos = np.minimum(np.searchsorted(sh["tet"], tets), len(sh["tet"]) - 1)
    return (tets >= 0) & (sh["tet"][pos] == tets) & ok[sh["comp"][pos]], int(ok.sum())
