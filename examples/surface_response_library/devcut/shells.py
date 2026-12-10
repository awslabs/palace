# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE CLOSED CONDUCTOR SHELL OF THE MATERIAL GATE G6 (ruling P10BC-R22; P10b-3 FIX-NOTE s.12a), FROM THE DEVICE'S MESH
ALONE. A region of the device's volume closed by the PEC faces of ONE connected conductor holds no charge and so no field
(its potential is that conductor's constant): its material enters no energy. A probe is EXEMPT iff the flood from the
device element holding it, across element faces that carry no PEC triangle, ENDS inside the search region (the cut's
FINAL box and z, enlarged on every side by their largest half-width) without reaching a non-PEC boundary face of the
device or a second conductor (its PEC faces are one connected set), OR (BF-R4 (2)) ends so anywhere in the device (the
flood followed whatever its extent: follow) and its plan footprint clipped to the final box is the model's bumps' there
(footprint_equal). The flood's visited set is the element's COMPONENT:
the cut (closed_shells) writes the components that are closed and of one conductor, with their extents; the gate
(exempt) decides on the final box, which the window makes after the cut. PEC = the device's metal (device.device_metal's
chain metal: the product's one table, P10BC-R118) and its bump faces."""
import numpy as np
import shapely
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from shapely.geometry import Polygon

from . import device, localdev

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
    """whether a non-empty set of triangles (vertex triples) is ONE conductor's piece by the builders' one rule of a
    conductor's identity (device.components: shared edges, P10BC-R118): faces meeting at a vertex only are two."""
    return len(np.unique(device.components(np.asarray([tuple(f) for f in faces], np.int64)))) == 1


def components(X, T, metal_tri, bump_tri):
    """the flood components of a tetrahedral crop (X, T): the elements joined across faces that carry no PEC triangle.
    Returns (lab: the component of each element, closed: per component, no face without a neighbour PEC faces apart,
    lo, hi: its extent, kind: per face entry (element e's face f at 4 e + f) 1 metal | 2 bump, 0 none, open: per face
    entry, a face without a neighbour in the crop and without a PEC triangle, metal: per face entry, its metal triangle's
    index in metal_tri or -1)."""
    T = np.asarray(T, np.int64)
    F = np.sort(T[:, FACES].reshape(-1, 3), axis=1)
    P = [np.sort(np.asarray(t, np.int64).reshape(-1, 3), axis=1) for t in (metal_tri, bump_tri)]
    u, inv = np.unique(np.vstack([F] + P), axis=0, return_inverse=True)
    inv, nf, nm = inv.ravel(), len(F), len(P[0])
    kind_u = np.zeros(len(u), np.int8)
    kind_u[inv[nf:nf + nm]] |= 1
    kind_u[inv[nf + nm:]] |= 2
    metal_u = np.full(len(u), -1, np.int64)
    metal_u[inv[nf:nf + nm]] = np.arange(nm)
    fi, owner = inv[:nf], np.repeat(np.arange(len(T)), 4)
    order = np.argsort(fi, kind="stable")
    fs = fi[order]
    cross = (fs[1:] == fs[:-1]) & (kind_u[fs[:-1]] == 0)
    a, b = owner[order[:-1][cross]], owner[order[1:][cross]]
    ncomp, lab = connected_components(coo_matrix((np.ones(len(a)), (a, b)), shape=(len(T), len(T))), directed=False)
    opened, open_f = np.zeros(ncomp, bool), (np.bincount(fi, minlength=len(u))[fi] == 1) & (kind_u[fi] == 0)
    opened[lab[owner[open_f]]] = True
    V = np.asarray(X, float)[T]
    lo, hi = np.full((ncomp, 3), np.inf), np.full((ncomp, 3), -np.inf)
    np.minimum.at(lo, lab, V.min(1))
    np.maximum.at(hi, lab, V.max(1))
    return lab, ~opened, lo, hi, kind_u[fi], open_f, metal_u[fi]


def widest_region(cb, margin, z):
    """the widest search region the window can make for the claim box cb (row.json's claim_bbox: x0, x1, y0, y1): its
    walls at most margin outside cb, z the widest (window.widest_z); plus SNAP_UM on every side (the walls' round-off)."""
    lo, hi = search_region((cb[0] - margin, cb[2] - margin, cb[1] + margin, cb[3] + margin), z)
    return lo - localdev.SNAP_UM, hi + localdev.SNAP_UM


def open_in_device(dev, used, tet, fe, near, reach, rs):
    """of the open face entries FE of a crop (its elements TET in the crop's vertex numbering, USED its vertices as the
    device's; the crop = the device's elements of plan box distance NEAR <= RS), those that no device element outside the
    crop shares, i.e. open in the device: a neighbour shares three vertices, so its distance is at most the crop element's
    REACH (distance + plan diagonal); only the elements of the ring RS < NEAR <= the largest reach are read."""
    Fo = np.sort(used[np.asarray(tet, np.int64)[fe // 4][np.arange(len(fe))[:, None], FACES[fe % 4]]], axis=1)
    ring = np.flatnonzero((near > rs) & (near <= reach.max())) if len(fe) else np.zeros(0, np.int64)
    if not len(ring):
        return np.ones(len(fe), bool)
    Fr = np.sort(np.asarray(dev["tet"], np.int64)[ring][:, FACES].reshape(-1, 3), axis=1)
    _, inv = np.unique(np.vstack([Fo, Fr]), axis=0, return_inverse=True)
    inv = inv.ravel()
    shared = np.zeros(inv.max() + 1, bool)
    shared[inv[len(Fo):]] = True
    return ~shared[inv[:len(Fo)]]


def follow(dev, O, M, rc, rs):
    """BF-R4 (2), THE FLOOD FOLLOWS THE COMPONENT WHATEVER ITS EXTENT: the components of dev's crop about O of plan radius
    RS, the radius doubled while a component holding an element of the cut's crop (plan radius RC) is open only at the
    crop's rim (none of its open faces open in the device: open_in_device) and meets at most one of the device's
    conductors (metal_comp, the whole device's pieces: a component meeting two is no conductor's shell, whatever lies
    beyond); the whole device ends it. Returns (the crop, its elements as device indices, components(...), the radius), or
    None for an empty crop."""
    d = localdev.box_dist(*dev.box["tet"], np.asarray(O, float))
    diag = np.hypot(*(dev.box["tet"][1][:, :2] - dev.box["tet"][0][:, :2]).T)
    while True:
        big, used = localdev.local_device(dev, O, M, rs)
        bigk = np.flatnonzero(d <= rs)
        if not len(bigk):
            return None
        c = components(big["X"], big["tet"], big["metal_tri"], big["bump_tri"])
        fe, p = np.flatnonzero(c[5]), np.flatnonzero(c[6] >= 0)
        sure, held = np.zeros(len(c[1]), bool), np.zeros(len(c[1]), bool)
        sure[c[0][fe[open_in_device(dev, used, big["tet"], fe, d, d[bigk[fe // 4]] + diag[bigk[fe // 4]], rs)] // 4]] = True
        pairs = np.unique(np.stack([c[0][p // 4], np.asarray(big["metal_comp"], np.int64)[c[6][p]]], 1), axis=0)
        sure[np.flatnonzero(np.bincount(pairs[:, 0], minlength=len(sure)) > 1)] = True   # two of the device's conductors
        held[c[0][d[bigk] <= rc]] = True
        if len(bigk) == len(d) or not (held & ~c[1] & ~sure).any():
            return big, bigk, c, rs
        rs *= 2.0


def closed_shells(dev, O, M, rc, lo, hi):
    """the cut's facts for device.npz (dev's crop at rc about O in the frame M): its elements whose component is closed and
    of one conductor WHATEVER ITS EXTENT (BF-R4 (2): follow, from a crop of dev that holds the whole region [lo, hi]); the
    npz dict (indices into device.npz's tet array, each element's component, the components' extents, PEC kinds and plan
    footprints: foot_tri, each PEC face of the component projected, foot_comp its component), or None."""
    got = follow(dev, O, M, rc, float(np.hypot(max(abs(lo[0]), abs(hi[0])), max(abs(lo[1]), abs(hi[1])))))
    if got is None:
        return None
    big, bigk, (lab, closed, clo, chi, kind, _, _), rs = got
    F = np.sort(np.asarray(big["tet"], np.int64)[:, FACES].reshape(-1, 3), axis=1)
    ent = np.flatnonzero(kind > 0)
    shells = [c for c in np.flatnonzero(closed).tolist()
              if (ent[lab[ent // 4] == c]).size and one_connected(F[ent[lab[ent // 4] == c]])]
    small = np.flatnonzero(localdev.box_dist(*dev.box["tet"], np.asarray(O, float)) <= rc)
    pos = np.minimum(np.searchsorted(bigk, small), len(bigk) - 1)
    comp = np.where(bigk[pos] == small, lab[pos], -1)
    listed = np.flatnonzero(np.isin(comp, shells))
    if not len(listed):
        return None
    cs = np.array(list(dict.fromkeys(comp[listed].tolist())), np.int64)  # in the order of their first listed element
    k = {c: i for i, c in enumerate(cs.tolist())}
    kinds = [int(np.bitwise_or.reduce(kind[ent[lab[ent // 4] == c]])) for c in cs.tolist()]
    foot = [big["X"][F[ent[lab[ent // 4] == c]]][:, :, :2] for c in cs.tolist()]   # BF-R4 (2): the plan footprints
    return {"tet": listed.astype(np.int64), "comp": np.array([k[c] for c in comp[listed].tolist()], np.int64),
            "lo": clo[cs], "hi": chi[cs], "kinds": np.array(kinds, np.int8),
            "elements": np.bincount(lab, minlength=len(clo))[cs].astype(np.int64), "region_lo": lo, "region_hi": hi,
            "crop_rc_um": np.float64(rs), "foot_tri": np.concatenate(foot),
            "foot_comp": np.repeat(np.arange(len(foot), dtype=np.int64), [len(f) for f in foot])}


def footprint_equal(sh, c, box, bumps, tol):
    """BF-R4 (2): whether listed component C's plan footprint (its PEC faces projected) clipped to BOX (x0, y0, x1, y1)
    equals the model's bump footprints BUMPS (shapely polygons) that meet it, clipped there: their boundaries off the box's
    walls (a band of TOL) within TOL of each other (both empty: each covers the box)."""
    B = shapely.box(*box)
    tri = [Polygon(t) for t in sh["foot_tri"][sh["foot_comp"] == c]]
    D = shapely.union_all([t for t in tri if t.area > 0]).intersection(B)
    S = shapely.union_all([b for b in bumps if b.intersection(D).area > 0]).intersection(B)
    if D.is_empty or S.is_empty:
        return False
    walls = B.exterior.buffer(tol)
    bD, bS = D.boundary.difference(walls), S.boundary.difference(walls)
    if bD.is_empty or bS.is_empty:
        return bool(bD.is_empty and bS.is_empty)
    return bool(bD.hausdorff_distance(bS) <= tol)


def exempt(sh, tets, box, z, bumps=None, tol=None):
    """THE GATE'S DECISION, after the box is final: for device.npz elements tets (-1: none), whether each is EXEMPT (listed
    by the cut, and its component inside the search region of the FINAL box and z (P10BC-R22), or, BUMPS given, its plan
    footprint in the box the model's bumps' within TOL: footprint_equal, BF-R4 (2)); sh = the cut's device-shells.npz.
    Returns the mask and the count of listed components exempt in the final box."""
    tets = np.asarray(tets, np.int64)
    lo, hi = search_region(box, z)
    if np.any(lo < sh["region_lo"] - INSIDE_TOL_UM) or np.any(hi > sh["region_hi"] + INSIDE_TOL_UM):
        raise ShellsError("SHELLS: the final search region %s..%s leaves the widest %s..%s"
                          % (lo.tolist(), hi.tolist(), sh["region_lo"].tolist(), sh["region_hi"].tolist()))
    ok = np.all((sh["lo"] >= lo - INSIDE_TOL_UM) & (sh["hi"] <= hi + INSIDE_TOL_UM), axis=1)
    if bumps is not None and "foot_tri" in sh:
        ok |= np.array([not k and footprint_equal(sh, c, box, bumps, tol) for c, k in enumerate(ok.tolist())], bool)
    pos = np.minimum(np.searchsorted(sh["tet"], tets), len(sh["tet"]) - 1)
    return (tets >= 0) & (sh["tet"][pos] == tets) & ok[sh["comp"][pos]], int(ok.sum())
