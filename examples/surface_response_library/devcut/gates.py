# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE GATES G1-G8 of one model's thin and thick meshes (design note P10b+c 4.2-4.3; ported from the builders' tools/v3/
gates.py, sha16 ee53a1ab48bb7250, the file every builder lane ran). Thresholds (no gate relaxed):
G1 quality: no inverted or degenerate tetrahedron; min SICN >= 1e-4 (the resolved region of the thick reference of record
   D3-prime reaches 9.79e-5; 1e-4 is that value rounded up by 2 %; the pass share at 9.79e-5 and 1e-3 is printed beside).
G2 film (thick): >= 2 element layers through t = 0.1 um on every metal sidewall; the sidewall area present; the
   sidewalls' z-extent = the film (zp to zp + t) within WALL_TOL_UM = 1e-6 um (P10BC-R26).
G3 overetch (thick): >= 2 element layers through 0.05 um on every trench wall; the wall area present; the trench walls'
   z-extent = the over-etch depth within WALL_TOL_UM (a pocket's walls, on its outline, are B6's and not read here).
G4 narrowest gap (fix round, minor 4): >= 2.5 elements across EVERY gap ray within 1.5 x the narrowest gap (at most 40
   rays, build_window.narrowest), thick and thin; the elements across the narrowest metal printed beside (not gated).
G5 conductors: connected metal pieces thin = thick = the polygon set (devcut/conductors.py).
G6 material probes: a 9 x 9 grid at 10 depths per plane (6, and 0.9 and 1.1 of the film and of the over-etch depth:
   PROFILE_PROBES, P10BC-R26); thin and thick against the device and the stamp; 1e-3 um of plan
   tolerance on EVERY plane (the round-1 widening on the upper plane is gone: one plan mesh per plane moves no edge).
   CUT-DOMAIN (a class, not a gate): a probe where the DEVICE has no element (outside a bump column) is not compared and
   the window is named CUT-DOMAIN: it leaves the device's meshed domain (the jagged edge of a cut of the chip's elements).
   A cut leaving the device's plan BOX is clipped there before (devcut.cut, P10BC-R43): its probes lie inside the device.
   PRISM DEVIATION (minor 6): both meshes model a pocket as B6's VERTICAL prism; the device's pocket wall slopes (by up to
   0.25 um, the review's reading): probes within POCKET_WALL_TOL of the prism's wall, at the pocket's depths, are not
   compared (counted: pocket_wall_points_skipped).
G6b footprint per plane (fix round, MAJOR-2): the metal footprint of each mesh on each plane (thick: the metal-substrate
   faces; thin: the metal sheets) against the DEVICE's (its metal triangles in the box): symmetric-difference area,
   Hausdorff distance of the edges, edge length moved by more than 1 nm; FAIL on any claim-edge point more than 1 nm off.
G7 size at the matching radius: the longest edge of the surface triangles at in-plane distance R from the claim's edges
   <= G7_BAR_R x R, G7_BAR_R = 1.12 (P10BC-R3: the bar every builder lane ran; a constant, no variable changes it);
   h_max / R in every record; the 0.5-R figure (pass_declared, H_R_DECLARED) is PRINT-ONLY, never a verdict; the
   longest tetrahedron edge at R in 8 directions of the normal plane printed, not gated.
G8 caps: tetrahedra <= N_el,max = 5.2 M (P10BC-R6: the window's cap, a corner model's too).
WALL-EXTENT (P10BC-R91, R98, R100; ME-R41 (2)): BOTH EXTENTS of every wall triangle of the thick mesh (along z, and its larger
extent along x or y: lateral and top / bottom faces alike) within the one wall bound recipe.WALL_DZ_MAX_R x R (the outcome of
the wall bound and the cap ladder, read from the mesh, not assumed); the longest wall edge of any direction recorded.
The device is read once per process (DeviceIndex: arrays in memory, the bounding boxes of its tetrahedra). R is the
problem's (an input, C2), never a constant here.
    gates.main(MODEL_MESH_DIR, TAG, DEVICE, R)     (meshes thick-TAG.msh2, thin-TAG.msh2)
"""
import json
import os

import numpy as np
from scipy.spatial import cKDTree
import shapely
from shapely.geometry import LineString, Point, Polygon

from . import conductors as conductor_count
from . import msh2, recipe
from . import shells

FILM, OE = 0.1, 0.05  # the film and the overetch of the profile of record (um; recipe.PROFILE_OF_RECORD)
SICN_FLOOR, N_FILM, N_OE, N_GAP, N_EL_MAX = 1e-4, 2.0, 2.0, 2.5, 5.2e6
G7_BAR_R = 1.12  # G7's bar in R (P10BC-R3)
POCKET_WALL_TOL = 0.25  # G6: probes this close (plan, um) to a pocket's wall are not compared (the prism deviation)
MOVE_TOL = 1e-3  # G6b: a claim-edge point farther than this (um) from the mesh footprint's edge fails
H_R_DECLARED = 0.5  # PRINT-ONLY (P10BC-R3): the declared figure printed beside G7, never a verdict
WALL_NAMES = ("exterior_boundary", "substrate_backside")  # the wall (devcut.drive.WALL_NAMES: the drive set's)
WALL_EXTENT_MARGIN = 1e-6  # WALL-EXTENT: relative round-off margin on the bound (basis: coordinates at 17 digits; NONE)
GATE_NAMES = ("G1", "G2", "G3", "G4", "G5", "G6", "G6b", "G7", "G8", "WALL-EXTENT")   # a failed one ends the attempt (its word)
WALL_TOL_UM = 1e-6  # G2 / G3 (P10BC-R26): a sidewall's / a trench wall's z-extent against the profile's film / over-etch
PROFILE_PROBES = (0.9 * FILM, 1.1 * FILM, -0.9 * OE, -1.1 * OE)  # G6 (P10BC-R26): just inside / outside film and trench
W_REG = np.linalg.inv(np.array([[1.0, 0.5, 0.5], [0.0, np.sqrt(3) / 2, np.sqrt(3) / 6], [0.0, 0.0, np.sqrt(2.0 / 3.0)]]))


def bars():
    """every gate bar, for the build record (C6); H_R_DECLARED is printed, never a verdict (P10BC-R3)."""
    return {"G1_sicn_floor": SICN_FLOOR, "G2_film_layers": N_FILM, "G3_overetch_layers": N_OE, "G4_gap_elements": N_GAP,
            "G7_bar_R": G7_BAR_R, "G7_declared_R_print_only": H_R_DECLARED, "G8_max_tets": N_EL_MAX,
            "G6_pocket_wall_tol_um": POCKET_WALL_TOL, "G6b_move_tol_um": MOVE_TOL, "film_um": FILM, "overetch_um": OE,
            "G2_G3_wall_tol_um": WALL_TOL_UM, "G6_profile_probes_um": list(PROFILE_PROBES)}


def quality(m):
    V = m.xyz[m.tet]
    E = np.transpose(V[:, 1:] - V[:, :1], (0, 2, 1))  # columns: edges from vertex 0
    det = np.linalg.det(E)
    A = E @ W_REG
    ok = np.abs(det) > 0
    Ai = np.zeros_like(A)
    Ai[ok] = np.linalg.inv(A[ok])
    kappa = np.linalg.norm(A, axis=(1, 2)) * np.linalg.norm(Ai, axis=(1, 2))
    sicn = np.where(ok, 3.0 / np.maximum(kappa, 1e-300), 0.0)
    sgn = np.sign(np.median(det))
    inverted = int(np.sum(det * sgn <= 0))
    s = sicn * np.where(det * sgn > 0, 1.0, -1.0)
    L = np.max(np.linalg.norm(V[:, [1, 2, 3, 2, 3, 3]] - V[:, [0, 0, 0, 1, 1, 2]], axis=2), axis=1)
    return {"tets": int(len(m.tet)), "inverted": inverted, "sicn_min": float(s.min()), "sicn_p01": float(np.quantile(s, 0.01)),
            "sicn_median": float(np.median(s)), "share_below_floor": float(np.mean(s < SICN_FLOOR)),
            "pass": inverted == 0 and float(s.min()) >= SICN_FLOOR}, L


def tri_groups(m, names):
    out = {}
    for (d, t), n in m.names.items():
        if d == 2 and n in names:
            out[n] = t
    return out


def layers(m, tags, zlo, zhi, thick):
    """Vertical triangles of the given tags inside z in [zlo, zhi]: the number of element layers through thick."""
    sel = np.isin(m.trit, tags)
    P = m.xyz[m.tri[sel]]
    if not len(P):
        return None, 0.0
    n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    a = 0.5 * np.linalg.norm(n, axis=1)
    vert = np.abs(n[:, 2]) <= 1e-6 * np.linalg.norm(n, axis=1)
    z = P[:, :, 2]
    inz = (z.min(1) >= zlo - 1e-7) & (z.max(1) <= zhi + 1e-7)
    s = vert & inz
    if not s.any():
        return None, 0.0
    dz = np.ptp(z[s], axis=1)
    return float(thick / dz.max()), float(a[s].sum())


def wall_z(m, tags, zlo, zhi, outline=None):
    """G2 / G3 (P10BC-R26): [lowest, highest] z of the WALLS through (zlo, zhi): the vertical triangles of the tags that
    overlap it and every vertical triangle of the tags joined to them through shared vertices (a wall that goes on past
    the interval), leaving out those whose centre lies within 1e-3 um (plan) of `outline` (a pocket's walls); None when
    there is none."""
    T = m.tri[np.isin(m.trit, tags)]
    P = m.xyz[T]
    if not len(P):
        return None
    n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    z = P[:, :, 2]
    vert = np.abs(n[:, 2]) <= 1e-6 * np.linalg.norm(n, axis=1)
    if outline is not None and not outline.is_empty and vert.any():
        c = P[vert].mean(axis=1)
        vert[np.flatnonzero(vert)[shapely.distance(outline, shapely.points(c[:, :2])) < 1e-3]] = False
    s = vert & (z.max(1) > zlo + 1e-7) & (z.min(1) < zhi - 1e-7)
    if not s.any():
        return None
    grow = s
    while grow.any():
        grow = vert & ~s & np.isin(T, np.unique(T[grow])).any(axis=1)
        s |= grow
    return [float(z[s].min()), float(z[s].max())]


def wall_height_ok(w, zlo, zhi):
    """G2 / G3 (P10BC-R26): the walls' z-extent w (wall_z) is [zlo, zhi] (the profile's film / trench) within WALL_TOL_UM."""
    return w is not None and max(abs(w[0] - zlo), abs(w[1] - zhi)) <= WALL_TOL_UM


def film_and_trench(mt, th, pl, cavities, has_edges):
    """G2 and G3 of the plane pl of the thick mesh mt (th: its surface attributes by name): the element layers through
    the film and the over-etch depth, the wall areas, the walls' z-extent against the profile (P10BC-R26)."""
    zp, s = pl["SurfaceZ"], (1.0 if pl["Facing"] == "up" else -1.0)
    metal_air = [v for k, v in th.items() if k.endswith("_air") and not k.startswith("substrate")]
    sub_air = [th["substrate_air"]] if "substrate_air" in th else []
    zf, zo = sorted([zp, zp + s * FILM]), sorted([zp, zp - s * OE])
    nf, af = layers(mt, metal_air, zf[0], zf[1], FILM)
    no, ao = layers(mt, sub_air, zo[0], zo[1], OE)
    pockets = [Polygon(f["Outer"], f["Holes"]) for c_ in cavities if c_["Plane"] == pl["Name"] for f in c_["Polygons"]]
    wf = wall_z(mt, metal_air, zf[0], zf[1])
    wo = wall_z(mt, sub_air, zo[0], zo[1], shapely.union_all(pockets).boundary if pockets else None)
    hf, ho = wall_height_ok(wf, *zf), wall_height_ok(wo, *zo)
    return ({"plane": pl["Name"], "edges": has_edges, "n_film": nf, "wall_area": af, "wall_z": wf,
             "pass": (not has_edges) or (nf is not None and nf >= N_FILM and hf)},
            {"plane": pl["Name"], "edges": has_edges, "n_overetch": no, "wall_area": ao, "wall_z": wo,
             "pass": (not has_edges) or (no is not None and no >= N_OE and ho)})


def gap_elements(m, tags, z, ends):
    """Elements across the narrowest gap: the gap width over the longest chord of the floor triangles (at z) on the ray."""
    sel = np.isin(m.trit, tags)
    P = m.xyz[m.tri[sel]]
    flat = np.all(np.abs(P[:, :, 2] - z) < 1e-6, axis=1)
    P = P[flat]
    p, q = np.array(ends[0]), np.array(ends[1])
    g = float(np.linalg.norm(q - p))
    lo, hi = np.minimum(p, q), np.maximum(p, q)
    bb = (P[:, :, 0].max(1) >= lo[0]) & (P[:, :, 0].min(1) <= hi[0]) & (P[:, :, 1].max(1) >= lo[1]) & (P[:, :, 1].min(1) <= hi[1])
    seg = LineString([p, q])
    chords = [Polygon(t[:, :2]).intersection(seg).length for t in P[bb]]
    chords = [c for c in chords if c > 1e-9]
    if not chords:
        return None, g, 0
    return float(g / max(chords)), g, len(chords)


def g4_pass(n_thick, n_thin):
    """G4's verdict on a plane: at least N_GAP elements across its worst ray on both legs (None: no element read)."""
    return n_thick is not None and n_thin is not None and n_thick >= N_GAP and n_thin >= N_GAP


class DeviceIndex(dict):
    """the device npz read ONCE per process, with the bounding boxes of its tetrahedra (fix round, minor 8)."""
    def __init__(self, path):
        z = np.load(path)
        super().__init__({k: z[k] for k in z.files})
        self.path = path
        V = self["X"][self["tet"]]
        self.vmin, self.vmax = V.min(1), V.max(1)
        sp = os.path.join(os.path.dirname(path), shells.SHELLS_FILE)  # P10BC-R22: the cut's closed shells, if any
        self.shells = {k: v for k, v in np.load(sp).items()} if os.path.exists(sp) else None


def device(dev):
    return dev if isinstance(dev, DeviceIndex) else DeviceIndex(dev)


def union_of(T):
    """the union of plan triangles (n x 3 x 2), clockwise or not."""
    if not len(T):
        return Polygon()
    polys = shapely.polygons(T)
    polys = shapely.normalize(polys)
    try:
        g = shapely.make_valid(shapely.coverage_union_all(polys))
    except Exception:
        g = shapely.union_all(polys)
    # seal the hairline seams a union of triangles can keep (they would read as edges inside the metal): 1e-6 um
    return g.buffer(1e-6, join_style="mitre").buffer(-1e-6, join_style="mitre")


def footprint(facts, pset, dev, mt, mn, man_t, man_n):
    """G6b per plane: each mesh's metal footprint against the device's (inside the box, box walls excluded)."""
    (x0, x1), (y0, y1) = pset["Box"]["X"], pset["Box"]["Y"]  # the meshes' box (facts' box is not rounded)
    B = Polygon([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
    walls = B.exterior.buffer(1e-6)
    th = {k: v["attribute"] for k, v in man_t["attributes"].items() if v["dimension"] == 2}
    ms = [v for k, v in th.items() if k.endswith("_substrate") and not k.startswith("substrate")]
    tn = man_n["Attributes"]
    sheets = [v for k, v in tn.items() if not k.startswith(("gap_", "port_", "substrate", "vacuum", "exterior", "bump"))]
    X, mtri = dev["X"], dev["metal_tri"]
    P = X[mtri]
    claim = np.array(facts["claim_pts"])
    out = []
    for pl in pset["Planes"]:
        z = pl["SurfaceZ"]
        on = np.all(np.abs(P[:, :, 2] - z) < 1e-6, axis=1) & (P[:, :, 0].max(1) >= x0) & (P[:, :, 0].min(1) <= x1) & \
            (P[:, :, 1].max(1) >= y0) & (P[:, :, 1].min(1) <= y1)
        D = union_of(P[on][:, :, :2]).intersection(B)
        bD = D.boundary.difference(walls)
        cp = claim[np.abs(claim[:, 2] - z) < 1e-6][:, :2] if abs(facts["claim_z"] - z) < 1e-6 else np.zeros((0, 2))
        rec = {"plane": pl["Name"], "device_area_um2": float(D.area), "claim_points": int(len(cp))}
        for side, m, tags in (("thick", mt, ms), ("thin", mn, sheets)):
            T = m.xyz[m.tri[np.isin(m.trit, tags)]]
            T = T[np.all(np.abs(T[:, :, 2] - z) < 1e-6, axis=1)]
            S = union_of(T[:, :, :2]).intersection(B)
            bS = S.boundary.difference(walls)
            moved = bD.difference(bS.buffer(MOVE_TOL)) if not bD.is_empty else bD
            dc = shapely.distance(shapely.points(cp), bS).max() if len(cp) and not bS.is_empty else (0.0 if not len(cp) else np.inf)
            rec[side] = {"area_um2": float(S.area), "symdiff_um2": float(D.symmetric_difference(S).area),
                         "hausdorff_um": float(bD.hausdorff_distance(bS)) if not (bD.is_empty or bS.is_empty) else
                         (0.0 if bD.is_empty and bS.is_empty else None),
                         "moved_edge_um": float(moved.length), "claim_max_move_um": float(dc),
                         "pass": bool(dc <= MOVE_TOL)}
        rec["pass"] = rec["thick"]["pass"] and rec["thin"]["pass"]
        out.append(rec)
    return out


class Locator:
    def __init__(self, m):
        self.V = m.xyz[m.tet]
        self.tag = m.tett
        self.tree = cKDTree(self.V.mean(1))
        self.T = np.transpose(self.V[:, 1:] - self.V[:, :1], (0, 2, 1))
        self.bmin, self.bmax = self.V.min(1), self.V.max(1)

    def find(self, pts, k=48):
        out = np.full(len(pts), -1)
        _, cand = self.tree.query(pts, k=min(k, len(self.V)))
        for i, p in enumerate(pts):
            c = cand[i]
            lam = np.linalg.solve(self.T[c], (p - self.V[c, 0])[..., None])[..., 0]
            l4 = np.concatenate([1 - lam.sum(1, keepdims=True), lam], 1)
            ok = np.nonzero((l4 >= -1e-9).all(1))[0]
            if len(ok):
                out[i] = c[ok[0]]
                continue
            b = np.nonzero(((self.bmin <= p + 1e-9) & (self.bmax >= p - 1e-9)).all(1))[0]
            if len(b):  # long thin elements: the nearest centroids may miss the holder
                lam = np.linalg.solve(self.T[b], (p - self.V[b, 0])[..., None])[..., 0]
                l4 = np.concatenate([1 - lam.sum(1, keepdims=True), lam], 1)
                ok = np.nonzero((l4 >= -1e-9).all(1))[0]
                if len(ok):
                    out[i] = b[ok[0]]
        return out


def conductors(mt, mn, man_thick, man_thin):
    """G5: the conductor count on thick (A) against thin (B); the metal of each side from its mesh record (ground, then
    the terminals; a thin port sheet is not metal, as the programme's conductor check reads a lumped port)."""
    th = {k: v["attribute"] for k, v in man_thick["attributes"].items() if v["dimension"] == 2}
    terms = sorted({k.rsplit("_", 1)[0] for k in th if k.endswith(("_air", "_substrate")) and not k.startswith(("ground", "substrate"))})
    metal_a = {th[k]: "Ground" for k in ("ground_air", "ground_substrate") if k in th}
    metal_a.update({th[t + s]: "Terminal %d" % (i + 1) for i, t in enumerate(terms) for s in ("_air", "_substrate")})
    tn = man_thin["Attributes"]
    metal = {k: v for k, v in tn.items() if not k.startswith(("gap_", "substrate", "vacuum", "exterior"))}
    lumped = [v for k, v in metal.items() if k.startswith("port_")]
    gnd_b = [v for k, v in metal.items() if k.startswith(("ground_", "bump_surface"))]
    rest = sorted(v for k, v in metal.items() if v not in gnd_b and v not in lumped)
    metal_b = {a: "Ground" for a in gnd_b}
    metal_b.update({a: "Terminal %d" % (i + 1) for i, a in enumerate(rest)})
    a, b = conductor_count.side(mt, metal_a), conductor_count.side(mn, metal_b)
    verdict, diffs = conductor_count.check_pair(a, b)
    return a["conductors"], b["conductors"], verdict, diffs, {"thick": a, "thin": b}


def probes(d, facts, pset, dev, mt, mn, Ls):
    """G6: material class at a grid of points: thin = device; thick = device with the stamp (film, overetch, pocket)."""
    x0, y0, x1, y1 = facts["box"]
    zlo, zhi = facts["z"]
    xs, ys = np.linspace(x0 + 0.25, x1 - 0.25, 9), np.linspace(y0 + 0.25, y1 - 0.25, 9)
    sub_dev = set(json.loads(str(dev["spec_json"]))["substrate"])
    Xd = dev["X"]
    mdev = type("M", (), {})()
    mdev.xyz, mdev.tet, mdev.tett = Xd, dev["tet"], dev["tett"]
    # the device tets whose bounding box meets the window (a coarse device has tetrahedra far larger than the window);
    # the boxes are computed once per process (DeviceIndex)
    vmin, vmax = dev.vmin, dev.vmax
    near = ((vmax[:, 0] >= x0 - 1) & (vmin[:, 0] <= x1 + 1) & (vmax[:, 1] >= y0 - 1) & (vmin[:, 1] <= y1 + 1) &
            (vmax[:, 2] >= zlo - 1) & (vmin[:, 2] <= zhi + 1))
    mdev.tet, mdev.tett = mdev.tet[near], mdev.tett[near]
    near_idx, sh, n_exempt = np.flatnonzero(near), getattr(dev, "shells", None), 0  # P10BC-R22 (FIX-NOTE s.12a)
    locs = {"device": Locator(mdev), "thick": Ls["thick"], "thin": Ls["thin"]}
    nsub_thin = len(pset["Planes"])
    cls = {"device": lambda t: "substrate" if t in sub_dev else "vacuum",
           "thick": lambda t: "substrate" if t == 1 else "vacuum",
           "thin": lambda t: "substrate" if t <= nsub_thin else "vacuum"}
    metal = [shapely.union_all([Polygon(q["Outer"], q["Holes"]) for q in pl["Polygons"]]) if pl["Polygons"] else Polygon()
             for pl in pset["Planes"]]
    cav = {c_["Plane"]: (shapely.union_all([Polygon(f["Outer"], f["Holes"]) for f in c_["Polygons"]]), c_["Depth"])
           for c_ in pset.get("Cavities", [])}
    rows, mism = [], {"thin": 0, "thick": 0}
    n_pts, void, wall_skip = 0, 0, 0
    bumps = [Polygon(b["Footprint"]) for b in pset.get("Bumps", [])]
    for k, pl in enumerate(pset["Planes"]):
        s = 1.0 if pl["Facing"] == "up" else -1.0
        zp = pl["SurfaceZ"]
        for off in (-2.0, -0.5, -0.025, 0.05, 0.5, 2.0) + PROFILE_PROBES:
            z = zp + s * off
            if not (zlo + 1e-3 < z < zhi - 1e-3):
                continue
            pts = np.array([[x, y, z] for y in ys for x in xs])
            tol = 1e-3
            keep = np.array([metal[k].boundary.distance(Point(p[:2])) > tol if not metal[k].is_empty else True for p in pts])
            pts = pts[keep]
            got = {}
            for side, L in locs.items():
                idx = L.find(pts)
                got[side] = ["metal" if i < 0 else cls[side](int((L.tag)[i])) for i in idx]
                if side == "device" and sh is not None:  # the device element of each probe, as device.npz's index
                    idx = np.asarray(idx, np.int64)
                    ex = shells.exempt(sh, np.where(idx >= 0, near_idx[np.maximum(idx, 0)], -1), facts["box"], facts["z"],
                                       bumps, MOVE_TOL)[0]   # BF-R4 (2): a shell beyond the region by the bumps' footprint
            for i, p in enumerate(pts):
                if pl["Name"] in cav and -cav[pl["Name"]][1] - POCKET_WALL_TOL < s * (z - zp) < 0 and \
                        cav[pl["Name"]][0].boundary.distance(Point(p[:2])) < POCKET_WALL_TOL:
                    wall_skip += 1  # the PRISM DEVIATION: both meshes model B6's vertical prism, the device's wall slopes
                    continue
                if got["device"][i] == "metal" and not any(b.contains(Point(p[:2])) for b in bumps):
                    void += 1  # no device element here and no bump column: the device's mesh ends (a cut's edge)
                    continue
                on_metal = (not metal[k].is_empty) and metal[k].contains(Point(p[:2]))
                exp_thick = got["device"][i]
                if 0 < s * (z - zp) < FILM and on_metal:
                    exp_thick = "metal"
                if -OE < s * (z - zp) < 0 and not on_metal:
                    exp_thick = "vacuum"
                if pl["Name"] in cav and cav[pl["Name"]][0].contains(Point(p[:2])) and -cav[pl["Name"]][1] < s * (z - zp) < 0:
                    exp_thick = "vacuum"
                # the device's own sheet: metal only as a void column (bumps); the set is the device read from the mesh
                # P10BC-R22: inside a closed conductor shell a model with no volume there or the device's material passes
                shell = sh is not None and bool(ex[i])
                thin_ok = got["thin"][i] == got["device"][i] or (shell and got["thin"][i] == "metal")
                thick_ok = got["thick"][i] == exp_thick or (shell and got["thick"][i] in ("metal", got["device"][i]))
                n_exempt += int((got["thin"][i] != got["device"][i] and thin_ok) or (got["thick"][i] != exp_thick and thick_ok))
                if not thin_ok:
                    mism["thin"] += 1
                if not thick_ok:
                    mism["thick"] += 1
                    if len(rows) < 12:
                        rows.append({"p": p.round(4).tolist(), "thick": got["thick"][i], "expected": exp_thick})
            n_pts += len(pts)
    return {"points": n_pts, "mismatch": mism, "examples": rows, "device_void_points": void,
            "pocket_wall_points_skipped": wall_skip,
            **({"shell_exempt": {"probes": n_exempt, "components": int(len(sh["lo"]))}} if n_exempt else {}),
            "pass": mism["thin"] == 0 and mism["thick"] == 0}


def size_at_R(facts, meshes, Ls, R):
    """G7: the longest edge of the tetrahedra holding points at distance R from the claim's edges (8 directions in the
    normal plane of the edge, the tangent from the neighbouring claim points)."""
    P = np.array(facts["claim_pts"])
    x0, y0, x1, y1 = facts["box"]
    zlo, zhi = facts["z"]
    pick = np.unique(np.linspace(0, len(P) - 1, min(24, len(P))).round().astype(int))
    tree = cKDTree(P[:, :2])
    pts = []
    for i in pick:
        nb = P[tree.query_ball_point(P[i, :2], 1.0)][:, :2]
        if len(nb) < 2:
            continue
        u, sv, vt = np.linalg.svd(nb - nb.mean(0))
        t = vt[0]
        n = np.array([-t[1], t[0], 0.0])
        for th in np.deg2rad(22.5 + 45.0 * np.arange(8)):
            q = P[i] + R * (np.cos(th) * n + np.sin(th) * np.array([0, 0, 1.0]))
            if x0 < q[0] < x1 and y0 < q[1] < y1 and zlo < q[2] < zhi:
                pts.append(q)
    pts = np.array(pts)
    out = {}
    for side, (m, L) in meshes.items():
        idx = Ls[side].find(pts) if len(pts) else np.array([], dtype=int)
        h = Ls["len_" + side][idx[idx >= 0]]
        out[side] = {"points": int(len(pts)), "located": int(np.sum(idx >= 0)),
                     "h_max_over_R": float(h.max() / R) if len(h) else None,
                     "h_median_over_R": float(np.median(h) / R) if len(h) else None,
                     "pass": bool(len(h) and h.max() <= G7_BAR_R * R)}
    return out


def main(d, tag, dev_path, R):
    facts = json.load(open(os.path.join(d, "facts.json")))
    pset = json.load(open(os.path.join(d, "pset-thick.json")))
    res = {"id": facts["id"], "tag": tag}
    fth, fti = os.path.join(d, "thick-%s.msh2" % tag), os.path.join(d, "thin-%s.msh2" % tag)
    if not (os.path.exists(fth) and os.path.exists(fti)):
        res["pass"], res["failed"] = False, ["NO-MESH"]
        json.dump(res, open(os.path.join(d, "gates-%s.json" % tag), "w"), indent=1)
        return res
    mt, mn = msh2.read(fth), msh2.read(fti)
    man_t = json.load(open(os.path.join(d, "thick-%s.json" % tag)))
    man_n = json.load(open(os.path.join(d, "thin-%s.json" % tag)))
    res["G1"] = {}
    Ls = {}
    for side, m in (("thick", mt), ("thin", mn)):
        res["G1"][side], Ls["len_" + side] = quality(m)
    th = {k: v["attribute"] for k, v in man_t["attributes"].items() if v["dimension"] == 2}
    res["G2"], res["G3"], res["G4"] = [], [], []
    for k, pl in enumerate(pset["Planes"]):
        zp, s = pl["SurfaceZ"], (1.0 if pl["Facing"] == "up" else -1.0)
        has_edges = facts["planes"][k]["narrowest"]["gap"] is not None or facts["planes"][k]["narrowest"]["metal"] is not None
        g2, g3 = film_and_trench(mt, th, pl, pset.get("Cavities", []), has_edges)
        res["G2"].append(g2)
        res["G3"].append(g3)
        gap = facts["planes"][k]["narrowest"]["gap"]
        if gap is None:
            res["G4"].append({"plane": pl["Name"], "gap": None, "pass": True})
            continue
        gap_thin = [v for k_, v in man_n["Attributes"].items()
                    if k_ == "gap_" + pl["Name"] or (k_.startswith("port_") and k_.endswith("_" + pl["Name"]))]
        rays = gap.get("rays") or [{"width": gap["width"], "ends": gap["ends"]}]
        nt = [gap_elements(mt, [th.get("substrate_air", -1)], zp - s * OE, r["ends"])[0] for r in rays]
        nn = [gap_elements(mn, gap_thin, zp, r["ends"])[0] for r in rays]  # a port square fills its gap on the thin side
        n_thick = None if any(x is None for x in nt) else min(nt)
        n_thin = None if any(x is None for x in nn) else min(nn)
        rec4 = {"plane": pl["Name"], "gap_um": gap["width"], "rays": len(rays), "rays_within": gap.get("rays_within"),
                "n_thick": n_thick, "n_thin": n_thin,
                "worst_ray_um": rays[int(np.argmin([x if x is not None else -1 for x in nt]))]["width"],
                "pass": g4_pass(n_thick, n_thin)}
        met = facts["planes"][k]["narrowest"]["metal"]
        if met is not None:  # printed, not gated
            ms_all = [v for k_, v in th.items() if k_.endswith("_substrate") and not k_.startswith("substrate")]
            sh = [v for k_, v in man_n["Attributes"].items() if k_.endswith("_" + pl["Name"]) and
                  not k_.startswith(("gap_", "port_", "bump"))]
            rec4.update({"metal_um": met["width"], "n_metal_thick": gap_elements(mt, ms_all, zp, met["ends"])[0],
                         "n_metal_thin": gap_elements(mn, sh, zp, met["ends"])[0]})
        res["G4"].append(rec4)
    na, nb, verdict, diffs, _ = conductors(mt, mn, man_t, man_n)
    res["G5"] = {"thick": na, "thin": nb, "expected": facts["pieces_expected"], "check": verdict, "differences": diffs,
                 "pass": na == nb == facts["pieces_expected"]}
    dev = device(dev_path)
    Ls["thick"], Ls["thin"] = Locator(mt), Locator(mn)
    res["G6"] = probes(d, facts, pset, dev, mt, mn, Ls)
    res["G6b"] = footprint(facts, pset, dev, mt, mn, man_t, man_n)
    res["G7"] = surface_size_at_R(facts, pset, {"thick": mt, "thin": mn}, R)
    res["G7_volume"] = size_at_R(facts, {"thick": (mt, None), "thin": (mn, None)}, Ls, R)  # printed, not gated
    res["G8"] = dict(caps(len(mt.tet), len(mn.tet)), thick_counts=mesh_counts(mt.tet),
                     edge_in_um=facts["edge_in_um"], edge_in_over_E_cap=facts["edge_in_um"] / (60 * R))
    failed = []
    for side in ("thick", "thin"):  # G1's floor: the share at the record's own minimum and at 1e-3 (printed)
        q = res["G1"][side]
        q["pass_at_9.79e-5"] = q["inverted"] == 0 and q["sicn_min"] >= 9.79e-5
        q["pass_at_1e-3"] = q["inverted"] == 0 and q["sicn_min"] >= 1e-3
    res["WALL-EXTENT"] = wall_bound(mt, man_t, R, recipe.WALL_DZ_MAX_R)   # P10BC-R91, R100: checked on every model
    for gname in GATE_NAMES:
        v = res[gname]
        ok = all(x["pass"] for x in v) if isinstance(v, list) else (v["pass"] if "pass" in v else all(x["pass"] for x in v.values()))
        if not ok:
            failed.append(gname)
    if res["G6"]["device_void_points"]:  # class CUT-DOMAIN: the window leaves the device's meshed domain
        failed.append("CUT-DOMAIN")
    res["failed"], res["pass"] = failed, not failed
    json.dump(res, open(os.path.join(d, "gates-%s.json" % tag), "w"), indent=1, default=float)
    print(json.dumps({"id": res["id"], "tag": tag, "pass": res["pass"], "failed": failed}))
    return res


def wall_bound(m, man, R, bound_R):
    """WALL-EXTENT (P10BC-R91, R98, R100; ME-R41 (2)): THE ONE WALL BOUND READ FROM THE THICK MESH, over the wall's triangles
    (WALL_NAMES: the lateral faces and the top / bottom faces alike) BOTH EXTENTS of every triangle: along z (longest_z_R; a
    tall diagonal counts) and its larger extent along x or y (axis_xy_R: a lateral face's horizontal extent, a top / bottom
    face's in-plane extents), each against BOUND_R x R (x (1 + WALL_EXTENT_MARGIN)); the reading that failed named in
    failed_extents ('z', 'axis_xy': the cap ladder walks on 'axis_xy'); the longest edge of any direction (information);
    BOUND_R NaN: the bound off, the gate passes (the extents recorded)."""
    walls = [int(v["attribute"]) for k, v in man["attributes"].items() if k in WALL_NAMES]
    X = m.xyz[m.tri[np.isin(m.trit, walls)]]
    E = X[:, [1, 2, 0]] - X
    ez = float(np.ptp(X[..., 2], axis=1).max()) if len(X) else 0.0
    exy = float(np.maximum(np.ptp(X[..., 0], axis=1), np.ptp(X[..., 1], axis=1)).max()) if len(X) else 0.0
    ea = float(np.linalg.norm(E, axis=2).max()) if len(X) else 0.0
    off = bool(np.isnan(bound_R))
    lim = None if off else float(bound_R) * R * (1.0 + WALL_EXTENT_MARGIN)
    failed = [] if off else [n for n, e in (("z", ez), ("axis_xy", exy)) if not e <= lim]
    rec = {"longest_z_R": ez / R, "axis_xy_R": exy / R, "longest_any_R": ea / R, "bound_R": None if off else float(bound_R),
           "margin": WALL_EXTENT_MARGIN, "triangles": int(len(X)), "failed_extents": failed, "pass": not failed}
    if not off and not len(X):                        # P10BC-R97 (3), MINOR-1: no wall to read is no bound met
        rec.update({"pass": False, "cause": "no wall triangles"})
    return rec


def mesh_counts(tet):
    """THE NODE TABLE'S INPUT (S-R6 (2), S-R8; printed beside G8, not gated): the vertices, edges, faces and tetrahedra of
    a thick mesh (devcut.buildlist.unknowns: a leg's H1 unknowns at its Order)."""
    t = np.sort(np.asarray(tet, np.int64), axis=1)
    n = int(t.max()) + 1 if len(t) else 1
    e = t[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    f = t[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]].reshape(-1, 3)
    nf = len(np.unique((f[:, 0] * n + f[:, 1]) * n + f[:, 2])) if n < 2 ** 20 else len(np.unique(f, axis=0))
    return {"V": int(len(np.unique(t))), "E": int(len(np.unique(e[:, 0] * n + e[:, 1]))), "F": int(nf), "T": int(len(t))}


def caps(thick_tets, thin_tets):
    """G8: both meshes within the element cap N_EL_MAX (round 3: a function of its own, for its test)."""
    return {"thick_tets": thick_tets, "thin_tets": thin_tets,
            "pass": thick_tets <= N_EL_MAX and thin_tets <= N_EL_MAX}


def surface_size_at_R(facts, pset, meshes, R):
    """G7 (gated): on the participation surfaces (horizontal boundary triangles within 0.2 um of each plane: metal
    faces and the gap floor), the longest edge of the triangles holding the points at in-plane distance R on both sides of
    the claim's edges (the near-edge size of the mesh-class check, read at the matching radius)."""
    P = np.array(facts["claim_pts"])
    pick = np.unique(np.linspace(0, len(P) - 1, min(48, len(P))).round().astype(int))
    tree = cKDTree(P[:, :2])
    x0, y0, x1, y1 = facts["box"]
    targets = []
    for i in pick:
        nb = P[tree.query_ball_point(P[i, :2], 1.0)][:, :2]
        if len(nb) < 2:
            continue
        t = np.linalg.svd(nb - nb.mean(0))[2][0]
        n = np.array([-t[1], t[0]])
        for sgn in (1.0, -1.0):
            q = P[i, :2] + sgn * R * n
            if x0 < q[0] < x1 and y0 < q[1] < y1:
                targets.append((q, P[i, 2]))
    out = {}
    for side, m in meshes.items():
        T = m.xyz[m.tri]
        flat = np.ptp(T[:, :, 2], axis=1) < 1e-9
        T = T[flat]
        L = np.max(np.linalg.norm(T[:, [1, 2, 0]] - T[:, [0, 1, 2]], axis=2), axis=1)
        hs = []
        for q, zp in targets:
            c = np.nonzero((np.abs(T[:, 0, 2] - zp) < 0.2) & (T[:, :, 0].min(1) <= q[0]) & (T[:, :, 0].max(1) >= q[0]) &
                           (T[:, :, 1].min(1) <= q[1]) & (T[:, :, 1].max(1) >= q[1]))[0]
            if not len(c):
                continue
            a, b, cc = T[c, 0, :2], T[c, 1, :2], T[c, 2, :2]
            d = (b[:, 1] - cc[:, 1]) * (a[:, 0] - cc[:, 0]) + (cc[:, 0] - b[:, 0]) * (a[:, 1] - cc[:, 1])
            l1 = ((b[:, 1] - cc[:, 1]) * (q[0] - cc[:, 0]) + (cc[:, 0] - b[:, 0]) * (q[1] - cc[:, 1])) / d
            l2 = ((cc[:, 1] - a[:, 1]) * (q[0] - cc[:, 0]) + (a[:, 0] - cc[:, 0]) * (q[1] - cc[:, 1])) / d
            ok = (l1 >= -1e-9) & (l2 >= -1e-9) & (1 - l1 - l2 >= -1e-9)
            if ok.any():
                hs.append(L[c[ok]].max())
        hs = np.array(hs)
        out[side] = {"targets": len(targets), "located": int(len(hs)),
                     "h_max_over_R": float(hs.max() / R) if len(hs) else None,
                     "h_p95_over_R": float(np.quantile(hs, 0.95) / R) if len(hs) else None,
                     "h_median_over_R": float(np.median(hs) / R) if len(hs) else None,
                     "share_above_declared": float(np.mean(hs > H_R_DECLARED * R)) if len(hs) else None,
                     "pass_declared": bool(len(hs) and hs.max() <= H_R_DECLARED * R),
                     "pass": bool(len(hs) and hs.max() <= G7_BAR_R * R)}
    out["pass"] = all(v["pass"] for v in out.values())
    return out
