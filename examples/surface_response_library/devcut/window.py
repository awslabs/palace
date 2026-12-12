# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE WINDOW OF ONE CUT (design note P10b+c 3.4, steps 3-4): one model's claim row -> its polygon sets (the window
mesher's schema), the chip description of the thin mesher, and the facts the gates compare against.

The box: the claim's box grown by MODEL_CUT_R (3 R + the pad) in plan, then its walls moved outward by rule B2r; in z, the
planes within 3 R of the claim's plane, each keeping max(3 R, Z_KEEP R) + the pad of its own side (Z_KEEP the build's rung of
devcut.recipe.DEPTH_LADDER_R: 3 R first, P10BC-R85 (1)). Inside it: every metal
sheet of every plane cut from the device's metal triangles (union per conductor, clipped to the box), bump footprints,
etched pockets (rule B6, from the device's volumes). NO LUMPED PORT IS DRAWN (rule F2, P10BC-R5) AND NONE IS READ (P10BC-R41,
decision 2493: no port square, gap axis or port note in the facts). Process stamp: film 0.1 um, overetch 0.05 um. R is an input (choice C2): no R is a constant of this module.
"""
import json
import os

import numpy as np
import shapely
import shapely.prepared
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from shapely.geometry import LineString, Point, Polygon, box as sbox
from shapely.geometry.polygon import orient

from . import gates, mesh, recipe, split_planes
from .jsonio import write_json
from .localdev import SNAP_UM

POCKET_SLICE_UM = 0.06  # B6 reads the pocket's footprint this far below the surface (under the 0.05-um overetch)
B2_STEP, B2_STEPS = 0.1, 19  # B2r: 0.1-um outward wall moves, at most 19 a wall (microns: C2 as ruled)
RAY_FACTOR = 1.5   # G4 reads every gap / metal ray within this factor of the narrowest
CORNER_FACTOR = 5.0  # a ray whose ends are closer than this x its length along one ring ...
CORNER_DEG = 30.0    # ... on edges meeting at more than this spans a corner, not a gap
MAX_RAYS = 40
# BUILDER RULE B8 (round 3: the PORT-LOCAL REFINEMENT): every gap of a plane narrower than B8_GAP (the lead gap under and
# beside a junction port, and a neighbouring junction's gap that the box wall cuts) gets a plan size of at most its width /
# B8_DIVISOR in the boxes covering its rays (cells of B8_CELL, the rays buffered by max(width, B8_MARGIN)), in BOTH meshers
B8_GAP, B8_DIVISOR, B8_MARGIN, B8_CELL = 1.0, 4.0, 0.25, 0.5
B10_STEP, B10_TURN_TOL, B10_NEIGHBOUR, B10_RAMP = 0.01, 30.0, 10.0, 0.05  # B10 (round 3): sub-r ring steps
SLIVER_WIDTH = 0.05      # B7 (fix round): same-conductor slits and metal slivers narrower than the 50-nm overetch ...
SLIVER_MIN_LENGTH = 0.5  # ... and at least this long (um) are below the stamp's resolution: filled / removed
FILM, OVERETCH = 0.1, 0.05
# B1': every plane keeps max(3 R, Z_KEEP R) + the pad of its sides; Z_KEEP the rung of devcut.recipe.DEPTH_LADDER_R that the
# build asks (its first, 3 R, unless the graded sweep refused it: P10BC-R85 (1)); the widest z (the cut's crop) the top rung
POCKET_SEARCH_UM = 100.0  # pockets(): a pocket's floor is searched this far below its plane (B1's deepest keep)
# BUILDER RULE B14 (P10b-3 fix (vi), P10BC-R28): a union is kept when its pieces tile it within UNION_REL_TOL of their
# sum (round-off <= 6.5e-16 on 1,392 sound unions of 549 cuts) or union_holds reads it sound at F1's SNAP_UM; else it is
# redone on UNION_GRID_UM (1/1000 of SNAP_UM; DESIGN-L m799's pocket: off by 1.3e-11 at 1e-9 um, 9.1e-11 at 1e-8 um)
UNION_REL_TOL, UNION_GRID_UM = 1e-10, 1e-9


class UnionError(RuntimeError):
    """NOT-BUILT, cause UNION (B14): a union that does not hold its pieces, plainly and on the UNION_GRID_UM grid."""


class CutGeometryError(RuntimeError):
    """NOT-BUILT, cause CUT-GEOMETRY (P10BC-R118 (4)): the geometry library raised inside the window or corner cut (main);
    the build record keeps the exception's first line. The metal is never repaired (no buffer(0), no make_valid)."""

    def __init__(self, error):
        super().__init__("CUT-GEOMETRY: %s: %s" % (type(error).__name__, (str(error).splitlines() or [""])[0]))


class InvalidCutPolygon(ValueError):
    """P10BC-R121 MINOR-3: a polygon of the cut (plane, cavity, die or bump footprint), as written, that is not a valid polygon although the geometry
    library raised on nothing (the chain of CutGeometryError: where, and the library's reason)."""


def check_valid(pset):
    """P10BC-R121 MINOR-3, before anything is written: every polygon of PSET that a written file holds as rings (the planes,
    the cavities, the die footprints of B13 and the bump footprints; P10BC-R139 F1) is a valid polygon, its rings as
    written; the first that is not raises CutGeometryError (InvalidCutPolygon), the metal never repaired."""
    sets = [("plane %s" % pl["Name"], pl["Polygons"]) for pl in pset["Planes"]]
    sets += [("cavity of plane %s" % c["Plane"], c["Polygons"]) for c in pset.get("Cavities", [])]
    sets += [("die footprint of plane %s" % d["Plane"], d["Polygons"]) for d in pset.get("DieFootprint", [])]
    sets += [("bump %d" % k, [{"Outer": b["Footprint"], "Holes": []}]) for k, b in enumerate(pset.get("Bumps", []))]
    for what, polys in sets:
        for k, q in enumerate(polys):
            try:
                why = shapely.is_valid_reason(Polygon(q["Outer"], q["Holes"]))
            except (ValueError, shapely.errors.ShapelyError) as e:   # a ring the library cannot even make
                why = "%s: %s" % (type(e).__name__, e)
            if why != "Valid Geometry":
                raise CutGeometryError(InvalidCutPolygon("%s polygon %d: %s" % (what, k, why)))


def union_holds(u, pieces, total):
    """B14's reading of a union u of pieces whose areas sum to total: every piece covered but for a band of F1's SNAP_UM
    along its own boundary (a piece thinner than the coordinate quantum is below the cut's precision), and u no larger
    than the pieces' sum + that band along u's outline (pieces that overlap are sound; a union adds no area)."""
    lost = shapely.area(shapely.difference(pieces, u))
    return bool(np.all(lost <= SNAP_UM * shapely.length(pieces))) and u.area <= total + SNAP_UM * u.boundary.length


def tiling_union(pieces, what):
    """BUILDER RULE B14: a union the builder makes must hold every one of its pieces and nothing else. GEOS 3.14.1's
    union_all returned a valid set that dropped whole pieces (DESIGN-L m799, m949 pocket slices). The plain union is kept when
    its pieces tile it (|sum of their areas - its area| <= UNION_REL_TOL x the sum) or when union_holds reads it sound;
    else the union on the UNION_GRID_UM grid is read the same way; a union that fails both raises UnionError."""
    u = shapely.union_all(pieces)
    total = float(sum(p.area for p in pieces))
    if abs(total - u.area) <= UNION_REL_TOL * total or union_holds(u, pieces, total):
        return u
    g = shapely.union_all(pieces, grid_size=UNION_GRID_UM)
    if union_holds(g, pieces, total):
        return g
    raise UnionError("UNION: %s: %.9g um2 of its pieces' %.9g (plain union %.9g)" % (what, g.area, total, u.area))


def polys_of(g):
    if g.is_empty:
        return []
    if g.geom_type == "Polygon":
        return [g]
    return [p for p in getattr(g, "geoms", []) if p.geom_type == "Polygon" and p.area > 0]


def union_tris(X, tris, what="a sheet's triangles"):
    return tiling_union([Polygon(X[t][:, :2]) for t in tris], what) if len(tris) else Polygon()


def unstep(c, B):
    """BUILDER RULE B10 (round 3): a STEP of a metal ring shorter than B10_STEP (the first band row r: the device mesh's
    tile seam leaves 3.7-nm steps) is replaced by a RAMP: an edge of that length between two turns of OPPOSITE sign, each
    within B10_TURN_TOL of 90 deg, its neighbours at least max(B10_NEIGHBOUR x its length, 2 B10_RAMP) long, neither end
    on the box wall, becomes its midpoint joined to the two points B10_RAMP along its neighbours (the footprint moves by at
    most half the step at the step and not at all beyond B10_RAMP from it). Returns (ring, steps replaced)."""
    x0, y0, x1, y1 = B.bounds
    n = len(c)
    if n < 5:
        return c, 0
    on_wall = lambda v: min(abs(v[0] - x0), abs(v[0] - x1), abs(v[1] - y0), abs(v[1] - y1)) < 1e-7  # noqa: E731
    P = np.asarray(c, float)
    rnd = lambda q: [round(float(q[0]), 6), round(float(q[1]), 6)]  # noqa: E731

    def turn(i):
        a, b = P[i] - P[i - 1], P[(i + 1) % n] - P[i]
        return np.degrees(np.arctan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1]))
    drop, ramp = set(), {}
    for i in range(n):
        j = (i + 1) % n
        e = np.linalg.norm(P[j] - P[i])
        if not 0.0 < e < B10_STEP or i in drop or j in drop or i in ramp or (i - 1) % n in ramp:
            continue
        before, after = np.linalg.norm(P[i] - P[i - 1]), np.linalg.norm(P[(j + 1) % n] - P[j])
        t1, t2 = turn(i), turn(j)
        if (t1 * t2 < 0 and abs(abs(t1) - 90.0) <= B10_TURN_TOL and abs(abs(t2) - 90.0) <= B10_TURN_TOL
                and min(before, after) >= max(B10_NEIGHBOUR * e, 2.0 * B10_RAMP)
                and not on_wall(c[i]) and not on_wall(c[j])):
            a = P[i] + (P[i - 1] - P[i]) * (B10_RAMP / before)
            b = P[j] + (P[(j + 1) % n] - P[j]) * (B10_RAMP / after)
            ramp[i] = [rnd(a), rnd(0.5 * (P[i] + P[j])), rnd(b)]
            drop.add(j)
    if not ramp:
        return c, 0
    out = []
    for i, v in enumerate(c):
        if i in drop:
            continue
        out.extend(ramp.get(i, [v]))
    return out, len(ramp)


def ring(coords):
    """the ring's vertices rounded to 1e-6 um, with the vertices that the rounding makes coincide dropped (fix round:
    pocket cut w250 had a zero-length edge, which both meshers refuse)."""
    c = [[round(float(x), 6), round(float(y), 6)] for x, y in np.asarray(coords)[:-1]]
    out = [v for i, v in enumerate(c) if v != c[i - 1]] if len(c) > 1 else c
    return out



def canonical_ring(r):
    """bld-cut rule F1: the same ring started at its smallest vertex (x, then y); the sense is kept."""
    if not r:
        return r
    i = min(range(len(r)), key=lambda k: (r[k][0], r[k][1]))
    return r[i:] + r[:i]


def canonical_polygons(pset):
    """bld-cut rule F1: every ring canonical, holes and polygons sorted by (conductor, the whole ring; P10BC-R139 F2: two
    polygons touching at their common smallest vertex do not tie), bumps by footprint, each cavity's polygons as the plane's
    (P10BC-R121 MINOR-1): the polygon set does not depend on the order of the device's triangles or pieces."""
    for pl in pset["Planes"]:
        for q in pl["Polygons"]:
            q["Outer"] = canonical_ring(q["Outer"])
            q["Holes"] = sorted(canonical_ring(h) for h in q["Holes"])
        pl["Polygons"].sort(key=lambda q: (q["Conductor"], q["Outer"], q["Holes"]))
    if pset.get("Bumps"):
        for b in pset["Bumps"]:
            b["Footprint"] = canonical_ring(b["Footprint"])
        pset["Bumps"].sort(key=lambda b: (b["Conductor"], b["Footprint"]))
    for c in pset.get("Cavities", []):
        for q in c["Polygons"]:
            q["Outer"] = canonical_ring(q["Outer"])
            q["Holes"] = sorted(canonical_ring(h) for h in q["Holes"])
        c["Polygons"].sort(key=lambda q: (q["Outer"], q["Holes"]))

def clean_slivers(u, B):
    """BUILDER RULE B7 (fix round, minor 5): on ONE conductor's metal of one plane, a slit (a non-metal strip between two
    parts of the SAME conductor) or a metal sliver narrower than SLIVER_WIDTH (the 50-nm overetch: below the stamp's
    resolution) and at least SLIVER_MIN_LENGTH long is filled / removed; a sliver whose removal would split the
    conductor is kept. Corner residues of the morphological closing / opening (about SLIVER_WIDTH long) are left alone.
    Returns the cleaned metal and the record (counts, areas in um^2)."""
    h = 0.5 * SLIVER_WIDTH
    kw = {"join_style": "mitre", "mitre_limit": 10.0}
    rec = {"slits": 0, "slit_area_um2": 0.0, "slivers": 0, "sliver_area_um2": 0.0, "pieces": []}
    if u.is_empty:
        return u, rec

    def thin_long(g):
        if g.area < 1e-6:
            return False
        c = np.array(g.minimum_rotated_rectangle.exterior.coords)
        L = max(np.linalg.norm(c[1] - c[0]), np.linalg.norm(c[2] - c[1]))
        return L >= SLIVER_MIN_LENGTH and g.area / L < SLIVER_WIDTH

    fill = [g for g in polys_of(u.buffer(h, **kw).buffer(-h, **kw).intersection(B).difference(u)) if thin_long(g)]
    cut = [g for g in polys_of(u.difference(u.buffer(-h, **kw).buffer(h, **kw))) if thin_long(g)]
    if fill:
        u = u.union(shapely.union_all(fill))
        rec["slits"], rec["slit_area_um2"] = len(fill), float(sum(g.area for g in fill))
    if cut:
        v = u.difference(shapely.union_all(cut))
        if len(polys_of(v)) == len(polys_of(u)):
            u = v
            rec["slivers"], rec["sliver_area_um2"] = len(cut), float(sum(g.area for g in cut))
        else:
            cut = []
    rec["pieces"] = [[round(c, 4) for c in g.centroid.coords[0]] for g in fill + cut]
    return shapely.simplify(u, 1e-9), rec


def narrowest(planes_metal, B, R, step=0.05):
    """Per plane: the narrowest gap (across non-metal, between metal boundaries) and the narrowest metal width, by rays
    along the boundary normals; the ray's ends are returned for the mesh measurement. Box walls are not metal edges."""
    out = []
    wall = B.exterior
    for k, metal in enumerate(planes_metal):
        best = {"gap": (np.inf, None), "metal": (np.inf, None)}
        rays = {"gap": [], "metal": []}
        if metal.is_empty:
            out.append({"gap": None, "metal": None})
            continue
        bnd = metal.boundary
        prep = shapely.prepared.prep(metal)
        rings = [r for g in polys_of(metal) for r in [g.exterior] + list(g.interiors)]

        def corner(p, q, w, tp):
            """the ray's two ends lie on one ring within CORNER_FACTOR x its length along it, on edges that meet at more
            than CORNER_DEG: the two sides of one corner (a notch's tip), not a gap or a width (fix round)."""
            for r in rings:
                if r.distance(Point(p)) < 1e-9 and r.distance(Point(q)) < 1e-9:
                    a, b = r.project(Point(p)), r.project(Point(q))
                    if min(abs(a - b), r.length - abs(a - b)) >= CORNER_FACTOR * w:
                        return False
                    q0 = np.array(r.interpolate(max(0.0, b - 1e-3)).coords[0])
                    q1 = np.array(r.interpolate(min(r.length, b + 1e-3)).coords[0])
                    tq = (q1 - q0) / max(np.linalg.norm(q1 - q0), 1e-300)
                    return np.degrees(np.arccos(min(1.0, abs(float(np.dot(tp, tq)))))) > CORNER_DEG
            return False
        edges = bnd.difference(wall.buffer(1e-7))
        for line in getattr(edges, "geoms", [edges]):
            if line.is_empty or line.length < 1e-9:
                continue
            n = max(2, int(np.ceil(line.length / step)))
            verts = [line.project(Point(c)) for c in line.coords]
            for s in np.linspace(0.0, line.length, n + 1)[1:-1]:
                if min(abs(s - v) for v in verts) < 0.5 * step:
                    continue  # next to a vertex the two normals disagree: no ray there
                p = np.array(line.interpolate(s).coords[0])
                if wall.distance(Point(p)) < 1e-6:
                    continue  # a station on the box wall: the cut's, not the layout's (fix round)
                a = np.array(line.interpolate(max(0.0, s - 1e-3)).coords[0])
                b = np.array(line.interpolate(min(line.length, s + 1e-3)).coords[0])
                tng = b - a
                if np.linalg.norm(tng) < 1e-12:
                    continue
                tng /= np.linalg.norm(tng)
                nrm = np.array([tng[1], -tng[0]])
                d_in = nrm if prep.contains(Point(p + 1e-5 * nrm)) else -nrm  # into the metal
                for side, d in (("metal", d_in), ("gap", -d_in)):
                    seg = LineString([p + 1e-5 * d, p + 40 * R * d])
                    hit = seg.intersection(bnd)
                    if hit.is_empty:
                        continue
                    pts = [np.array(g.coords[0]) for g in getattr(hit, "geoms", [hit]) if not g.is_empty]
                    dist = [np.linalg.norm(q - p) for q in pts]
                    j = int(np.argmin(dist))
                    q = pts[j]
                    if wall.distance(Point(q)) < 1e-6:
                        continue  # the ray reached the box wall: not a gap of the layout
                    if corner(p, q, dist[j], tng):
                        continue
                    rays[side].append((float(dist[j]), [p.tolist(), q.tolist()]))
                    if dist[j] < best[side][0]:
                        best[side] = (float(dist[j]), [p.tolist(), q.tolist()])
        rec = {}
        for key, v in best.items():
            if v[1] is None:
                rec[key] = None
                continue
            # G4 (fix round, minor 4): every ray within RAY_FACTOR x the narrowest, at most MAX_RAYS (the narrowest
            # ones first, then spread evenly over the rest)
            near = sorted([r for r in rays[key] if r[0] <= RAY_FACTOR * v[0]], key=lambda r: r[0])
            if len(near) > MAX_RAYS:
                near = near[:MAX_RAYS // 2] + [near[i] for i in np.linspace(MAX_RAYS // 2, len(near) - 1,
                                                                            MAX_RAYS - MAX_RAYS // 2).astype(int)]
            rec[key] = {"width": v[0], "ends": v[1], "rays": [{"width": r[0], "ends": r[1]} for r in near],
                        "rays_within": len([r for r in rays[key] if r[0] <= RAY_FACTOR * v[0]])}
        zones = local_zones(rays["gap"])  # B8 (round 3); absent where B8 does not act (round 2's facts unchanged)
        if zones:
            rec["local_zones"] = zones
        out.append(rec)
    return out


def local_zones(gap_rays):
    """B8: the zones of the gap rays narrower than B8_GAP: the rays buffered by max(width, B8_MARGIN), unioned; each zone
    -> its size (its narrowest ray / B8_DIVISOR), its margin and the axis-aligned boxes covering it (B8_CELL cells that meet
    the zone, merged along x per row of cells)."""
    narrow = [(w, e) for w, e in gap_rays if w < B8_GAP]
    if not narrow:
        return []
    shapes = [LineString(e).buffer(max(w, B8_MARGIN)) for w, e in narrow]
    u = shapely.unary_union(shapes)
    zones = []
    for z in polys_of(u):
        ws = [w for (w, e), sh in zip(narrow, shapes) if sh.intersects(z)]
        x0, y0, x1, y1 = z.bounds
        nx, ny = max(1, int(np.ceil((x1 - x0) / B8_CELL))), max(1, int(np.ceil((y1 - y0) / B8_CELL)))
        cx, cy = (x1 - x0) / nx, (y1 - y0) / ny
        prep = shapely.prepared.prep(z)
        boxes = []
        for j in range(ny):
            run = None
            for i in range(nx + 1):
                hit = i < nx and prep.intersects(sbox(x0 + i * cx, y0 + j * cy, x0 + (i + 1) * cx, y0 + (j + 1) * cy))
                if hit and run is None:
                    run = i
                elif not hit and run is not None:
                    boxes.append([x0 + run * cx, y0 + j * cy, x0 + i * cx, y0 + (j + 1) * cy])
                    run = None
        zones.append({"gap": min(ws), "size": min(ws) / B8_DIVISOR, "margin": max(min(ws), B8_MARGIN), "rays": len(ws),
                      "boxes": boxes})
    return zones


TET_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def plane_crossings(v, zs):
    """the points where the edges of the tetrahedron v (4 x 3) cross the plane z = zs, each read from the edge's LOWER end:
    an edge shared by several tetrahedra (listed in any vertex order) gives one point, bit for bit. Read from either end,
    two tetrahedra's sections met along a slit of round-off width (1.1e-15 um at a pocket slice), a zero-width spike of
    their union whose mitre seal GEOS 3.14.1 returned as an invalid ring (P10BC-R114)."""
    pts = []
    for a, b in TET_EDGES:
        if (v[a, 2] - zs) * (v[b, 2] - zs) < 0:
            lo, hi = (v[a], v[b]) if v[a, 2] < v[b, 2] else (v[b], v[a])
            pts.append(lo[:2] + (zs - lo[2]) / (hi[2] - lo[2]) * (hi[:2] - lo[:2]))
    return pts


class PocketError(RuntimeError):
    """NOT-BUILT with the word of B6's refusals (BF-R19 (3), D1): POCKET-DEPTHS, POCKET-FILLED or POCKET-DOWN: a pocket the
    window's model (one vertical prism of vacuum of the deepest depth, under an up-facing plane only) does not hold."""


def slice_area(V, zs, g):
    """the area inside the polygon g of the cross-sections at z = zs of the tetrahedra V (n x 4 x 3), each read by
    plane_crossings (B6's); overlaps count twice: a reading of presence, not a footprint."""
    cuts = [shapely.convex_hull(shapely.MultiPoint(q)) for q in (plane_crossings(v, zs) for v in V) if len(q) >= 3]
    return float(shapely.area(shapely.intersection(np.array(cuts, dtype=object), g)).sum()) if cuts else 0.0


def pocket_filled(V, tt, inb, B, p, spec):
    """D1 POCKET-FILLED: a material neither the substrate nor the vacuum crossing the plane P's slice (POCKET_SLICE_UM
    inside its substrate, off the node levels of the box's tetrahedra) inside the box B: B6 reads vacuum tetrahedra only.
    Returns (the slice's z, the materials, their area there in um2)."""
    f = 1.0 if p["facing"] == "up" else -1.0
    zs = off_node_levels(np.unique(V[inb][:, :, 2]), p["z"] - f * POCKET_SLICE_UM, -f)
    other = inb & ~np.isin(tt, list(spec.get("vacuum", [])) + list(spec.get("substrate", [])))
    other &= (V[:, :, 2].min(1) < zs) & (V[:, :, 2].max(1) > zs)
    return zs, sorted(set(tt[other].tolist())), (slice_area(V[other], zs, B) if other.any() else 0.0)


def pockets(dev, X, B, planes, spec):
    """BUILDER RULE B6 (E6; fix round: read at a SLICE): etched pockets read from the device's VOLUMES. The footprint is
    the union of the cross-sections of the device's vacuum tetrahedra with the plane POCKET_SLICE_UM below an up-facing
    plane's surface (inside the window); the depth is the plane's z minus the lowest z of the vacuum tetrahedra that reach
    below the plane in the window (within 100 um). Round 1 took the vacuum tetrahedra lying wholly below the plane: where
    the pocket's vacuum runs on above the plane (no surface there: the DESIGN-C pocket cut), it missed the pocket. A
    designers' pocket need not carry a tagged face (DESIGN-B2's walls and floor are untagged). The thick and the thin
    meshes model the pocket as this footprint's VERTICAL prism: a sloped device wall differs from it by its slope's run."""
    out = {}
    vac = spec.get("vacuum", [])
    T, tt = dev["tet"], dev["tett"]
    if not len(T) or not vac:
        return out
    V = X[T]
    zmin, zmax = V[:, :, 2].min(1), V[:, :, 2].max(1)
    x0, y0, x1, y1 = B.bounds
    inb = (V[:, :, 0].max(1) >= x0) & (V[:, :, 0].min(1) <= x1) & (V[:, :, 1].max(1) >= y0) & (V[:, :, 1].min(1) <= y1)
    for p in planes:
        if p["facing"] != "up":
            continue
        vb = np.isin(tt, vac) & inb
        zs = off_node_levels(np.unique(V[vb][:, :, 2]), p["z"] - POCKET_SLICE_UM, -1)   # P10BC-R121 MINOR-4: as B13's slice
        s = vb & (zmin < zs) & (zmax > zs)
        if not s.any():
            continue
        cuts = []
        for v in V[s]:
            pts = plane_crossings(v, zs)
            if len(pts) >= 3:
                g = shapely.convex_hull(shapely.MultiPoint(pts))
                if g.area > 0:
                    cuts.append(g)
        if not cuts:
            continue
        # seal the seams between the cross-sections (1e-5 um) and drop holes under 1e-4 um^2 (slice artifacts, not
        # pillars of the device)
        u = tiling_union(cuts, "POCKET slice z %.6g" % zs).buffer(1e-5, join_style="mitre").buffer(-1e-5, join_style="mitre")
        fp = shapely.simplify(u.intersection(B), 1e-9)
        polys = [Polygon(q.exterior, [h for h in q.interiors if Polygon(h).area >= 1e-4])
                 for q in polys_of(fp) if q.area > 1e-6]
        deep = np.isin(tt, vac) & inb & (zmin < p["z"] - 1e-6) & (zmin > p["z"] - POCKET_SEARCH_UM)
        if polys:
            out[p["z"]] = (float(p["z"] - zmin[deep].min()), polys)
    return out


def pocket_floors(T, V, tt, inb, p, vac, polys):
    """D1 (BF-R24 (2); BF-R27 (2)): the floors of the pieces of POLYS (pockets()' footprint of the up-facing plane P) AS SEEN
    INSIDE THE BOX (what B6's prism holds: a refusal is safe, a silent wrong model is not): a piece's floor is the deepest
    node of the box's vacuum tetrahedra below pockets()' slice (within POCKET_SEARCH_UM of the plane) face-connected, inside
    the box, to the box's tetrahedra crossing the slice inside the piece (a crossing's hull meeting it over more than 1e-12
    um2: basis NONE, numerical). SKIPPED: a piece with no such crossing, and a piece narrower than gate G6's POCKET_WALL_TOL
    (where G6 accepts the prism's deviation). Returns the floors of the pieces read. NAMED LIMIT: a second pocket's tilted
    wall clipped by the box into a strip wider than POCKET_WALL_TOL reads its clipped floor: refused (false, and safe)."""
    zmin, zmax, vb = V[:, :, 2].min(1), V[:, :, 2].max(1), np.isin(tt, vac) & inb
    zs = off_node_levels(np.unique(V[vb][:, :, 2]), p["z"] - POCKET_SLICE_UM, -1)   # pockets()' own slice
    sel = np.flatnonzero(vb & (zmin < zs) & (zmin > p["z"] - POCKET_SEARCH_UM))
    if not len(sel):
        return []
    f = np.sort(T[sel][:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]], axis=2).reshape(-1, 3)
    _, fid = np.unique(f, axis=0, return_inverse=True)
    n, m = len(sel), int(fid.max()) + 1 if len(fid) else 0
    g = coo_matrix((np.ones(4 * n), (np.repeat(np.arange(n), 4), n + fid.ravel())), shape=(n + m, n + m))
    lab = connected_components(g, directed=False)[1][:n]
    cross = [(i, shapely.convex_hull(shapely.MultiPoint(plane_crossings(V[sel[i]], zs))))
             for i in np.flatnonzero(zmax[sel] > zs)]
    floors = []
    for q in polys:
        hit = {lab[i] for i, c in cross if c.intersection(q).area > 1e-12}
        if hit and not q.buffer(-0.5 * gates.POCKET_WALL_TOL).is_empty:   # G6's constant, read there (not pinned here)
            floors.append(float((zmin[sel][np.isin(lab, list(hit))]).min()))
    return floors


def pocket_refusals(dev, X, B, planes, spec, pk):
    """D1 (BF-R19 (3); BF-R24 (1), (2)): the cases B6's model (one vertical prism of vacuum of the deepest depth a plane,
    under an up-facing plane only, in one substrate) does not hold, read ONCE on the window's FINAL box B after pockets()
    (PK, its pure reading): POCKET-FILLED, another material at a plane's slice (a filled pocket or a layer; POCKET_SLICE_UM:
    B6's slice; the area bar 1e-6 um2: B6's piece bar, basis NONE); POCKET-DEPTHS, two pieces of an up-facing plane whose
    floors in the box (pocket_floors, read for 2 or more pieces) differ by more than POCKET_SLICE_UM (its use as a depth
    tolerance: basis NONE)."""
    T, tt = dev["tet"], dev["tett"]
    if not len(T) or not spec.get("vacuum"):
        return
    V = X[T]
    x0, y0, x1, y1 = B.bounds
    inb = (V[:, :, 0].max(1) >= x0) & (V[:, :, 0].min(1) <= x1) & (V[:, :, 1].max(1) >= y0) & (V[:, :, 1].min(1) <= y1)
    for p in planes:
        zf, other, a = pocket_filled(V, tt, inb, B, p, spec)   # every plane, both facings
        if a > 1e-6:
            raise PocketError("POCKET-FILLED: plane z %.6g: another material at the slice (a filled pocket or a layer): "
                              "materials %s at z %.6g, %.6g um2 in the box" % (p["z"], other, zf, a))
        polys = pk[p["z"]][1] if p["facing"] == "up" and p["z"] in pk else []
        fl = pocket_floors(T, V, tt, inb, p, spec["vacuum"], polys) if len(polys) > 1 else []
        if fl and max(fl) - min(fl) > POCKET_SLICE_UM:
            raise PocketError("POCKET-DEPTHS: plane z %.6g: %d pieces whose pockets' floors differ by %.6g um (deepest %.6g, "
                              "shallowest %.6g)" % (p["z"], len(fl), max(fl) - min(fl), min(fl), max(fl)))


class DieError(RuntimeError):
    """NOT-BUILT with the word of B13 (P10b-3 fix (i)): DIE-SLOPE, DIE-METAL, DIE-THIN or DIE-ABSENT."""


class FreeMetalError(RuntimeError):
    """NOT-BUILT with the word FREE-METAL: metal of a free-standing plane (devcut.device's free_planes_json: a level of flat
    metal that no substrate touches, an air bridge's top, with the metal that is not horizontal joining it: its legs) meets
    the window's box. A model holds metal on its planes only: it would lack that metal."""


def free_metal_refusal(dev, X, B, zlo, zhi, zkeep_r):
    """FREE-METAL, read once on the window's final box B at the depth rung ZKEEP_R (its z range (ZLO, ZHI), open): the
    pieces, by shared edges, of the local device's flat metal on a free plane and of its metal that is not horizontal that
    hold a free-plane triangle (a bridge's top and its legs); one of their triangles whose plan meets B's interior and whose
    z range meets (ZLO, ZHI) refuses, the rung named (a bridge above the box at one rung is inside it at a deeper one).
    Nothing is read on a device without a free plane."""
    if "free_planes_json" not in dev:
        return
    from .device import components
    zf = np.array([p["z"] for p in json.loads(str(dev["free_planes_json"]))])
    mt = dev["metal_tri"]
    tz = X[mt][:, :, 2]
    flat = np.ptp(tz, axis=1) < 1e-9
    on = flat & np.any(np.abs(tz[:, :1] - zf[None, :]) < 1e-6, axis=1)
    if not on.any():
        return
    cand = np.flatnonzero(on | ~flat)
    lab = components(mt[cand])
    piece = cand[np.isin(lab, lab[on[cand]])]
    meets = lambda g: g.intersects(B) and not g.touches(B)  # noqa: E731  (the plan meets B's interior)
    hit = [k for k in piece if tz[k].min() < zhi and tz[k].max() > zlo and
           meets(shapely.convex_hull(shapely.multipoints(X[mt[k]][:, :2])))]
    if hit:
        raise FreeMetalError("FREE-METAL: %d triangles of free-standing metal (free planes z %s, with the metal joining "
                             "them) inside the box (z %.6g .. %.6g) at the depth rung %g R" % (
                                 len(hit), zf.tolist(), zlo, zhi, zkeep_r))


def off_node_levels(lv, zs, deeper):
    """THE SLICE OFF THE NODE LEVELS (B13's, and B6's since P10BC-R121 MINOR-4): a zs within SNAP_UM of a level of LV (the
    distinct node z of the tetrahedra read, sorted) moves to the midpoint between it and the next distinct level DEEPER in
    the substrate (deeper = -1 or +1 in z; the shallower one only at the last level): a plane through nodes cuts the
    tetrahedra touching it in fewer than 3 points, and their union (a die's or a pocket's footprint) gets a hole."""
    j = int(np.argmin(np.abs(lv - zs))) if len(lv) else 0
    if len(lv) > 1 and abs(lv[j] - zs) <= SNAP_UM:
        k = j + (1 if deeper > 0 else -1)
        zs = 0.5 * (lv[j] + lv[k if 0 <= k < len(lv) else 2 * j - k])
    return zs


def die_slice(V, zs, B, deeper):
    """B13's slice: the union inside the box B of the cross-sections at z = zs of the tetrahedra V (n x 4 x 3), each cut
    clipped to B, united on the UNION_GRID_UM grid (the plain union left seam artifacts: DESIGN-K m0's die in two parts, DESIGN-K
    m2's with a zero-width spike) and read by B14; B6's seal is not used (it dropped 2-44 um2 pieces of whole-box
    slices). zs off the node levels (off_node_levels; deeper stays off the trench and every pocket). Returns (the
    footprint, the move in um)."""
    z0 = zs
    zs = off_node_levels(np.unique(V[:, :, 2]), zs, deeper)
    cuts = []
    for v in V[(V[:, :, 2].min(1) < zs) & (V[:, :, 2].max(1) > zs)]:
        pts = plane_crossings(v, zs)
        g = shapely.convex_hull(shapely.MultiPoint(pts)).intersection(B) if len(pts) >= 3 else None
        if g is not None and g.area > 0:
            cuts.append(g)
    total = float(sum(c.area for c in cuts))
    u = shapely.union_all(cuts, grid_size=UNION_GRID_UM) if cuts else Polygon()
    if cuts and not (abs(total - u.area) <= UNION_REL_TOL * total or union_holds(u, cuts, total)):
        raise UnionError("UNION: die slice z %.6g: %.9g um2 of its pieces' %.9g" % (zs, u.area, total))
    return shapely.simplify(u, 1e-9), float(zs - z0)


DIE_SLICE_UM = 0.5   # B13 reads the die this far inside the kept substrate's end (and its side this far under the plane)
DIE_AREA_TOL = 1e-6  # relative: a die within this of the box area covers the box (B13 writes nothing)
DIE_SLOPE_UM = 1e-3  # a vertical die side: the near slice beyond the far one, per um of its outline, at most this
DIE_SNAP_UM = 2.0 * SNAP_UM  # two F1-rounded readings of one edge lie within sqrt 2 SNAP_UM (measured 1.0e-6 um)


def pocket_down(dev, X, B, out_planes, spec):
    """D1 POCKET-DOWN (BF-R19 (3)): B6 reads pockets under up-facing planes only, so a pocket etched into the die ABOVE a
    down-facing plane would be modelled as that die's substrate. Vacuum POCKET_SLICE_UM above the plane where the plane's
    substrate is at B13's far slice (DIE_SLICE_UM inside the kept substrate's end, SubstrateThickness as B13 reads it: the
    die is there) is such a pocket; a piece counts above DIE_SLOPE_UM per um of its outline off the box walls (B13's
    allowance of a vertical die side). A trench through the far slice is a die end: B13's (die_footprints). A vertical or
    outward die side is not refused; an UNDERCUT side (the die narrower at the plane than above it) beyond DIE_SLOPE_UM per
    um IS refused POCKET-DOWN with no pocket present (review 3 MINOR-2: B13's DIE-SLOPE reads the other lean only)."""
    x0, y0, x1, y1 = B.bounds
    W = X[dev["tet"]]
    inb = (W[:, :, 0].max(1) >= x0) & (W[:, :, 0].min(1) <= x1) & (W[:, :, 1].max(1) >= y0) & (W[:, :, 1].min(1) <= y1)
    W, tt = W[inb], dev["tett"][inb]
    lv = np.unique(W[:, :, 2])
    for q in out_planes:
        if q["Facing"] != "down":
            continue
        z, keep = q["SurfaceZ"], float(q["SubstrateThickness"])
        near, _ = die_slice(W[np.isin(tt, spec.get("vacuum", []))], off_node_levels(lv, z + POCKET_SLICE_UM, 1), B, 1)
        if near.is_empty:
            continue
        far, _ = die_slice(W[np.isin(tt, spec.get("substrate", []))], off_node_levels(lv, z + keep - DIE_SLICE_UM, 1), B, 1)
        hit = [g for g in polys_of(near.intersection(far))
               if g.area > DIE_SLOPE_UM * g.boundary.difference(B.exterior.buffer(SNAP_UM)).length]
        if hit:
            raise PocketError("POCKET-DOWN: plane %s: %d pieces of vacuum above it, %.6g um2, where its die is at the far "
                              "slice" % (q["Name"], len(hit), sum(g.area for g in hit)))


def die_footprints(dev, X, B, out_planes, spec, metal_union):
    """BUILDER RULE B13 (P10b-3 fix (i)): inside the box every material is the device's, so a plane's substrate exists
    only where the device has that plane's die. At DIE_SLICE_UM inside the END of the plane's kept substrate
    (SubstrateThickness: below every pocket, which B6 keeps 3 R above the end) the die ends where the device has ANOTHER
    material: F = the box less (the device's die_slice there less its SUBSTRATE's). Where the substrate is wherever the
    device is (within DIE_AREA_TOL of the box; also where the device itself ends inside the box: the cut that leaves the
    device is not this rule's), nothing is written (today's model). Else NOT-BUILT (DieError) when the kept substrate is at
    most 2 DIE_SLICE_UM (DIE-THIN), F is empty (DIE-ABSENT), the substrate DIE_SLICE_UM under the plane passes F by more
    than DIE_SLOPE_UM per um of F's outline (DIE-SLOPE) or the plane's metal leaves F (DIE-METAL); F's outline is first
    simplified within DIE_SNAP_UM and snapped onto the plane's metal outline within it (P10b-3 fix (i-b): the film often
    runs to the die's edge, one edge read twice; the mesher's exact partition made slivers of the two). Returns the
    DieFootprint entries {Plane, Polygons, Source}."""
    x0, y0, x1, y1 = B.bounds
    W = X[dev["tet"]]
    inb = (W[:, :, 0].max(1) >= x0) & (W[:, :, 0].min(1) <= x1) & (W[:, :, 1].max(1) >= y0) & (W[:, :, 1].min(1) <= y1)
    W, V = W[inb], W[inb & np.isin(dev["tett"], spec.get("substrate", []))]
    out = []
    for q, m in zip(out_planes, metal_union):
        f, keep, name = (1.0 if q["Facing"] == "up" else -1.0), float(q["SubstrateThickness"]), q["Name"]
        device, moved = die_slice(W, q["SurfaceZ"] - f * (keep - DIE_SLICE_UM), B, -f)  # every material at that depth
        die, _ = die_slice(V, q["SurfaceZ"] - f * (keep - DIE_SLICE_UM) + moved, B, -f)
        if device.difference(die).area <= DIE_AREA_TOL * B.area:  # the die is wherever the device is (where the device
            continue  # itself ends inside the box, the cut leaves the device: not this rule's)
        far = shapely.simplify(B.difference(device.difference(die)), 1e-9)  # off the die = where the device has another
        if keep <= 2.0 * DIE_SLICE_UM or far.is_empty:
            raise DieError("%s: plane %s: kept substrate %.6g um, die %.6g um2 of the box's %.6g" % (
                "DIE-THIN" if keep <= 2.0 * DIE_SLICE_UM else "DIE-ABSENT", name, keep, far.area, B.area))
        near, _ = die_slice(V, q["SurfaceZ"] - f * DIE_SLICE_UM, B, -f)
        if not m.is_empty:  # (i-b): one edge written once: the die outline on the metal's where they are two readings of it
            far = shapely.snap(shapely.simplify(far, DIE_SNAP_UM), m.boundary, DIE_SNAP_UM)
        edge = far.boundary.difference(B.exterior.buffer(SNAP_UM)).length  # the outline off the box wall
        slope = near.difference(far).area / max(edge, 1e-12)
        off = m.difference(far).area
        if slope > DIE_SLOPE_UM or off > DIE_AREA_TOL * B.area:
            raise DieError("%s: plane %s: substrate %.3g um beyond the die's outline, metal %.6g um2 off the die" % (
                "DIE-SLOPE" if slope > DIE_SLOPE_UM else "DIE-METAL", name, slope, off))
        polys = [{"Outer": canonical_ring(ring(g.exterior.coords)), "Holes": sorted(canonical_ring(ring(h.coords))
                  for h in g.interiors)} for g in (orient(p, 1.0) for p in polys_of(far))]
        out.append({"Plane": name, "Polygons": sorted(polys, key=lambda p: (p["Outer"], p["Holes"])), "Source": {  # F1's 1e-6
            "rule": "B13", **{k: round(float(v), 6) for k, v in (("box_um2", B.area), ("die_um2", far.area), ("edge_um", edge),
                                ("slope_um", slope), ("far_depth_um", keep - DIE_SLICE_UM), ("moved_um", moved))}}})
    return out


def plane_tris(X, tris, z, tol=1e-6):
    tz = X[tris][:, :, 2]
    return np.all(np.abs(tz - z) < tol, axis=1)


def in_box(X, tris, B, margin=0.0):
    x0, y0, x1, y1 = B.bounds
    P = X[tris][:, :, :2]
    lo, hi = P.min(1), P.max(1)
    return (hi[:, 0] >= x0 - margin) & (lo[:, 0] <= x1 + margin) & (hi[:, 1] >= y0 - margin) & (lo[:, 1] <= y1 + margin)


def window_planes(planes_dev, zc, R, pad, zkeep_r):
    """B1 / B1': the planes within D + S = 3 R of the claim's plane zc, and the depth each keeps on its two sides."""
    return [p for p in planes_dev if abs(p["z"] - zc) <= 3.0 * R + pad], max(3.0 * R, zkeep_r * R) + pad


def retry_pocket_rings(dev, X, planes_dev, zc, R, pad, zkeep_r, spec, first_row):
    """BF-R22 (1): the pocket rings wall_severity reads in the wall-row retry: a function of the box giving B6's own
    footprints (pockets()) on the planes window.main keeps (window_planes); None when FIRST_ROW is None (today's walls)."""
    if first_row is None:
        return None
    pl = window_planes(planes_dev, zc, R, pad, zkeep_r)[0]
    return lambda B: [q for _, ps in pockets(dev, X, B, pl, spec).values() for q in ps]


def widest_z(planes_dev, zc, R, pad, zlo_dev, zhi_dev):
    """the widest z range that main's B1 / B1' can keep for a claim on the plane zc, whatever its box and its rung of the
    depth ladder (the top rung); below, the deepest
    pocket that pockets() can find (POCKET_SEARCH_UM); devcut.shells' crop rests on it (P10BC-R22, the final box)."""
    planes, zkeep = window_planes(planes_dev, zc, R, pad, recipe.DEPTH_LADDER_R[-1])
    zlo = max(zlo_dev, min(p["z"] for p in planes) - max(zkeep, POCKET_SEARCH_UM + 3.0 * R))
    return zlo, min(zhi_dev, max(p["z"] for p in planes) + zkeep)


def main(dev_path, win_path, wid, outdir, pad, R, zkeep_r=recipe.DEPTH_LADDER_R[0], first_row=None):
    """FIRST_ROW (BF-R19 (1), the wall-row retry): B2r's walls also move off a metal edge crossing a wall whose vertex off
    the wall lies closer to it than FIRST_ROW (um; wall_conflicts); None: today's walls."""
    dev = np.load(dev_path) if isinstance(dev_path, str) else dev_path  # a path, or the device read once (gates.DeviceIndex)
    X = dev["X"]
    planes_dev = json.loads(str(dev["planes_json"]))
    names = json.loads(str(dev["names_json"]))
    spec = json.loads(str(dev["spec_json"]))
    with open(win_path) as f:
        W = json.load(f)
    w = [v for v in W["windows"] if v["id"] == wid][0]
    lo, hi = dev["lo"], dev["hi"]
    g = 3.0 * R + 0.5 * w["station_max"] + pad
    cb = w["claim_bbox"]
    x0, x1 = max(lo[0], cb[0] - g), min(hi[0], cb[1] + g)
    y0, y1 = max(lo[1], cb[2] - g), min(hi[1], cb[3] + g)
    B = sbox(x0, y0, x1, y1)
    zc = w["z"]
    shifts = {"x0": 0, "x1": 0, "y0": 0, "y1": 0}
    mt0, mc0 = dev["metal_tri"], dev["metal_comp"]
    rings = retry_pocket_rings(dev, X, planes_dev, zc, R, pad, zkeep_r, spec, first_row)   # BF-R22 (1): the retry only
    (x0, x1, y0, y1), shifts, left = place_walls(lambda B: wall_severity(X, mt0, mc0, planes_dev, B, first_row, rings),
                                                 x0, x1, y0, y1, lo, hi)
    B = sbox(x0, y0, x1, y1)
    if left is not None:
        w["wall_conflicts_left"] = left
    w["wall_shifts"] = shifts
    if first_row is not None:   # BF-R19 (1): the record names the retry and the moved walls
        w["wall_row_retry"] = {"first_row_um": first_row, "wall_shifts": dict(shifts)}
    # BUILDER RULE B1 (E6): the planes within D + S = 3 R of the claim's plane are in the window, and EVERY plane in it
    # keeps 3 R of its own substrate and of the space on its metal side (its edges need the same context as the claim's;
    # a 0.9-um slab of the other substrate is refused by the graded sweep, which needs beta h_(K-1) ~ 1.9 um beyond a step)
    # B1': the depth kept is max(3 R, Z_KEEP R) (ZKEEP_R: the build's rung of the depth ladder, P10BC-R85 (1)): the graded
    # sweep rounds every band row's z range outward to its
    # coarser z levels (0.1 ... 5, 10, 20 um) and refuses a range that reaches the box face (5.7 um is too shallow for 8 rows)
    planes, zkeep = window_planes(planes_dev, zc, R, pad, zkeep_r)
    w["z_keep_R"] = zkeep_r   # the rung, into facts.json (devcut.build.window_at reads it)
    pk = pockets(dev, X, B, planes, spec)
    pocket_refusals(dev, X, B, planes, spec, pk)   # D1 (BF-R24 (1)): once, on this window's final box, after the reading
    zlo = max(lo[2], min(p["z"] - max(zkeep, pk[p["z"]][0] + 3.0 * R if p["z"] in pk else 0.0) for p in planes))
    zhi = min(hi[2], max(p["z"] for p in planes) + zkeep)
    free_metal_refusal(dev, X, B, zlo, zhi, zkeep_r)   # FREE-METAL: once, on this window's final box at its rung
    mt, ma, mc = dev["metal_tri"], dev["metal_attr"], dev["metal_comp"]
    sel = in_box(X, mt, B)
    mt, ma, mc = mt[sel], ma[sel], mc[sel]
    ground = int(dev["ground_comp"])
    label_of = {}
    out_planes, metal_union, facts_planes = [], [], []
    for k, p in enumerate(planes):
        name = "L%d" % (k + 1) if len(planes) == 2 else "L1"
        name = "L%d" % (planes_dev.index(p) + 1)
        on = plane_tris(X, mt, p["z"])
        polys = []
        for c in sorted(set(mc[on].tolist())):
            u = union_tris(X, mt[on & (mc == c)], "METAL %s conductor %d" % (name, c)).intersection(B)
            u = shapely.simplify(u, 1e-9)
            u, b7 = clean_slivers(u, B)
            if b7["slits"] or b7["slivers"]:
                w.setdefault("B7", []).append(dict(b7, plane=name, component=int(c)))
            for q in polys_of(u):
                if q.area < 1e-8:
                    continue
                if c not in label_of:
                    att = int(np.bincount(ma[mc == c]).argmax())
                    label_of[c] = "ground" if c == ground else "c%d_%s" % (c, names.get(str(att), str(att)))
                q = orient(q, 1.0)
                outer, holes = ring(q.exterior.coords), [ring(h.coords) for h in q.interiors]
                outer, n10 = unstep(outer, B)
                for k, h in enumerate(holes):
                    holes[k], m10 = unstep(h, B)
                    n10 += m10
                if n10:
                    w.setdefault("B10", []).append({"plane": name, "component": int(c), "steps": n10})
                if len(outer) < 3:
                    continue
                polys.append({"Conductor": label_of[c], "Outer": outer, "Holes": [h for h in holes if len(h) >= 3]})
        canonical_polygons({"Planes": [{"Polygons": polys}]})   # bld-cut rule F1: before the union and the gap rays
        thick = p["z"] - zlo if p["facing"] == "up" else zhi - p["z"]
        out_planes.append({"Name": name, "SurfaceZ": p["z"], "Facing": p["facing"],
                           "SubstrateThickness": round(float(min(thick, p["substrate_thickness"])), 6),
                           "Polygons": polys})
        metal_union.append(shapely.union_all([Polygon(q["Outer"], q["Holes"]) for q in polys]) if polys else Polygon())
    pset = {"Version": 1, "Name": "w%04d" % wid, "Box": {"X": [round(x0, 6), round(x1, 6)], "Y": [round(y0, 6), round(y1, 6)]},
            "Process": {"MetalThickness": FILM, "Overetch": OVERETCH}, "Planes": out_planes,
            "Vacuum": {"Below": 0.0, "Above": 0.0}, "MatchingRadius": R}
    if len(planes) == 1:
        p = planes[0]
        pset["Vacuum"] = {"Below": 0.0, "Above": round(float(zhi - p["z"]), 6)} if p["facing"] == "up" else \
            {"Below": round(float(p["z"] - zlo), 6), "Above": 0.0}
    pset["_pockets"] = pk
    pocket_down(dev, X, B, out_planes, spec)   # D1 (BF-R19 (3)): before B13, which reads the same far slice
    die = die_footprints(dev, X, B, out_planes, spec, metal_union)  # B13 (P10b-3 fix (i)): only where a die ends in the box
    if die:
        pset["DieFootprint"] = die
    return finish(dev, X, w, wid, B, planes, out_planes, metal_union, label_of, pset, spec, names, outdir, zlo, zhi)


def finish(dev, X, w, wid, B, planes, out_planes, metal_union, label_of, pset, spec, names, outdir, zlo, zhi):
    notes = []
    pname = {p["z"]: q["Name"] for p, q in zip(planes, out_planes)}
    # bumps: components of the bump triangles; the footprint on the lower plane; only with two planes in the window
    bumps = []
    bt = dev["bump_tri"]
    if len(planes) == 2 and len(bt):
        sel = in_box(X, bt, B)
        bt = bt[sel]
        if len(bt):
            from .device import components
            bc = components(bt)
            zl = min(p["z"] for p in planes)
            for c in range(bc.max() + 1):
                tri = bt[bc == c]
                foot = union_tris(X, tri[plane_tris(X, tri, zl)], "BUMP %d" % c)
                fp = polys_of(shapely.simplify(foot.intersection(B), 1e-9))
                if not fp:
                    continue
                if foot.difference(B).area > 1e-8:
                    notes.append("BUMP-CUT: a bump footprint crosses the window wall (kept clipped)")
                # its conductor: the metal piece on the lower plane under its centroid
                lab = None
                for q in out_planes[0]["Polygons"]:
                    if Polygon(q["Outer"], q["Holes"]).contains(fp[0].representative_point()):
                        lab = q["Conductor"]
                for q in fp:
                    bumps.append({"Conductor": lab or "ground", "Footprint": ring(orient(q, 1.0).exterior.coords)})
    if bumps:
        pset["Bumps"] = bumps
    # P10BC-R41 (decision 2493): the builders read no port: no lumped-port square enters the cut, its facts or a record
    # bld-cut RULE F2: the model draws no port (no thick Ports, no thin port sheet; check_no_port)
    # etched pockets (B6: from the device's volumes)
    cav = []
    pk = pset.pop("_pockets", {})
    for p, q in zip(planes, out_planes):
        if p["z"] in pk:
            depth, fp = pk[p["z"]]
            cav.append({"Plane": q["Name"], "Depth": round(depth, 6),
                        "Polygons": [{"Outer": ring(orient(f, 1.0).exterior.coords),
                                      "Holes": [r for r in (ring(h.coords) for h in orient(f, 1.0).interiors) if len(r) >= 3]}
                                     for f in fp if len(ring(orient(f, 1.0).exterior.coords)) >= 3]})
    if cav:
        pset["Cavities"] = cav
        notes.append("POCKET: the window holds an etched pocket (thick: cavity, vertical walls; thin: pocket, fix 3)")
    # BUILDER RULE B5 (E6): mesher-v4 needs a conductor named ground in every window; a window that holds no piece of the
    # device's ground names its largest conductor (by metal area in the window) ground; the device's label is kept in
    # facts["ground_alias"] (labels are attribute names only: the drive keeps the device's conductor identity)
    labs = {q["Conductor"] for pl in out_planes for q in pl["Polygons"]}
    if labs and "ground" not in labs:
        area = {}
        for pl in out_planes:
            for q in pl["Polygons"]:
                area[q["Conductor"]] = area.get(q["Conductor"], 0.0) + Polygon(q["Outer"], q["Holes"]).area
        alias = max(sorted(area), key=lambda k: area[k])
        for pl in out_planes:
            for q in pl["Polygons"]:
                if q["Conductor"] == alias:
                    q["Conductor"] = "ground"
        for b in pset.get("Bumps", []):
            b["Conductor"] = "ground" if b["Conductor"] == alias else b["Conductor"]
        notes.append("GROUND-ALIAS: no device ground in the window; %s is named ground" % alias)
        pset["GroundAlias"] = alias
    terms = sorted({q["Conductor"] for pl in out_planes for q in pl["Polygons"]} - {"ground"})
    pset["Terminals"] = terms
    return write(dev, X, w, wid, B, planes, out_planes, metal_union, pset, notes, spec, outdir, zlo, zhi)


def write(dev, X, w, wid, B, planes, out_planes, metal_union, pset, notes, spec, outdir, zlo, zhi):
    os.makedirs(outdir, exist_ok=True)
    canonical_polygons(pset)   # bld-cut rule F1: rings from their smallest vertex, polygons sorted (order-free)
    check_valid(pset)          # P10BC-R121 MINOR-3: an invalid polygon that raised nowhere is named, not written
    # the thin polygon set: the same geometry, no pocket
    thin = json.loads(json.dumps(pset))
    thin.pop("Ports", None)  # the thin mesher of the round cuts the pockets (fix 3): Cavities stay
    chip = {"Planes": [{"Name": q["Name"], "Attributes": [100 + k], "Gap": [200 + k]} for k, q in enumerate(out_planes)],
            "Bump": [300], "Exterior": [400], "Volumes": {"Substrate": [1 + k for k in range(len(out_planes))],
                                                         "Vacuum": 1 + len(out_planes)},
            "TerminalAttributeBase": 1000}
    # expected conductor pieces: polygons, joined by bumps (footprint on metal of both planes)
    polys = [(k, Polygon(q["Outer"], q["Holes"]), q["Conductor"]) for k, pl in enumerate(out_planes) for q in pl["Polygons"]]
    parent = list(range(len(polys)))

    def f(i):
        while parent[i] != i:
            i = parent[i]
        return i
    for b in pset.get("Bumps", []):
        c = Polygon(b["Footprint"]).representative_point()
        hit = [i for i, (k, p, lab) in enumerate(polys) if p.contains(c)]
        for i in hit[1:]:
            parent[f(i)] = f(hit[0])
    pieces = len({f(i) for i in range(len(polys))})
    gaps = narrowest(metal_union, B, pset["MatchingRadius"])
    # B8 (round 3): the port-local sizes of every plane, in the thick and the thin polygon set
    local = [{"Plane": q["Name"], "Box": b, "Size": z["size"], "Margin": z["margin"], "Gap": z["gap"]}
             for q, g in zip(out_planes, gaps) if g for z in g.get("local_zones", []) for b in z["boxes"]]
    if local:
        pset["LocalSizes"] = local
        thin["LocalSizes"] = local
    claim = np.array(w["claim_pts"])
    facts = {"id": wid, "box": list(B.bounds), "z": [zlo, zhi], "z_keep_R": w["z_keep_R"], "claim_z": w["z"], "planes": [
        {"name": q["Name"], "z": q["SurfaceZ"], "facing": q["Facing"], "substrate": q["SubstrateThickness"],
         "polygons": len(q["Polygons"]), "metal_area": float(m.area), "narrowest": gaps[k]}
        for k, (q, m) in enumerate(zip(out_planes, metal_union))],
        "pieces_expected": pieces, "conductors": sorted({lab for _, _, lab in polys}), "bumps": len(pset.get("Bumps", [])),
        "cavities": len(pset.get("Cavities", [])),
        "notes": notes, "ground_alias": pset.get("GroundAlias"), "claim_len": w["claim_len"], "claim_diam": w["claim_diam"], "content": w["content"],
        "side_x": B.bounds[2] - B.bounds[0], "side_y": B.bounds[3] - B.bounds[1],
        "claim_pts": claim[:, :3].tolist(), "class": w.get("class"), "wall_shifts": w.get("wall_shifts")}
    if w.get("B10"):  # B10 (round 3): the ring steps removed
        facts["B10"] = w["B10"]
    if w.get("wall_conflicts_left"):  # B2r (round 3): the conflicts a wall keeps after its moves, with their angles
        facts["wall_conflicts_left"] = w["wall_conflicts_left"]
    if w.get("wall_row_retry"):  # BF-R19 (1): the walls of the wall-row retry (absent: today's walls)
        facts["wall_row_retry"] = w["wall_row_retry"]
    e_in = 0.0
    for m in metal_union:
        if not m.is_empty:
            e_in += m.boundary.difference(B.exterior.buffer(1e-7)).length
    facts["edge_in_um"] = e_in
    facts["B7"] = w.get("B7", [])
    check_no_port(pset, thin)
    write_json(os.path.join(outdir, "pset-thick.json"), pset, indent=1)
    for name, d in split_planes.plane_sets(pset):  # fix 1: one plan mesh per plane
        write_json(os.path.join(outdir, "pset-plane-%s.json" % name), d, indent=1)
    write_json(os.path.join(outdir, "pset-thin.json"), thin, indent=1)
    write_json(os.path.join(outdir, "chip.json"), chip, indent=1)
    write_json(os.path.join(outdir, "facts.json"), facts, indent=1)
    return facts



def content_check(facts, R, e_cap_R):
    """THE CONTENT CAP X6 (S1.30; note 3.4), measured on the cut before meshing: E_in = the length of the metal edges inside
    the box (facts['edge_in_um']; the box's own walls are not edges), in R. Returns (the reason word CONTENT or None, E_in
    in R). E_cap is the caller's (P5's; no default here); the re-cut at L_cap,win / 2 is P5's."""
    e_in_R = float(facts["edge_in_um"]) / float(R)
    return ("CONTENT" if e_in_R > float(e_cap_R) else None), e_in_R


def check_no_port(*psets):
    """RULE F2 (P10BC-R5): NO LUMPED PORT IS DRAWN in a library model: no Ports in a polygon set and no port sheet (the
    junction-gap windows included; the squares stay as records in the facts)."""
    for s in psets:
        sheets = [q["Conductor"] for pl in s["Planes"] for q in pl["Polygons"] if q["Conductor"].startswith("port_")]
        if s.get("Ports") or sheets:
            raise ValueError("F2: a lumped port is drawn in %s (%d ports, sheets %s)" % (s.get("Name"), len(s.get("Ports", [])), sheets))


def place_walls(severity, x0, x1, y0, y1, lo, hi, rule="B2r"):
    """B2 / B2r: the walls of the box (x0, x1, y0, y1) moved outward in B2_STEP moves (never past the device's own wall
    lo / hi) until no wall conflicts; severity(box) -> {wall: the smallest angle of its conflicts}.
    rule "B2r" (round 3): every wall has its own B2_STEPS moves, the box after the last move is checked, and a wall that
    still conflicts goes back to the position it tried whose conflicts are the least shallow (the largest smallest angle;
    a near touch counts 0 deg), the smaller move first. rule "round2": round 2's loop (B2_STEPS checks of all walls
    together, the box after the last move unchecked), kept for the tests. Returns ((x0, x1, y0, y1), shifts, the
    conflicts left or None)."""
    shifts = {"x0": 0, "x1": 0, "y0": 0, "y1": 0}
    X0, X1, Y0, Y1 = x0, x1, y0, y1
    at_device = lambda b: ((b == "x0" and x0 <= lo[0]) or (b == "x1" and x1 >= hi[0]) or  # noqa: E731
                           (b == "y0" and y0 <= lo[1]) or (b == "y1" and y1 >= hi[1]))
    tried = {b: [] for b in shifts}
    it = 0
    while rule == "B2r" or it < B2_STEPS:
        it += 1
        sev = {b: a for b, a in severity(sbox(x0, y0, x1, y1)).items() if not at_device(b)}
        for b, a in sev.items():
            tried[b].append((a, shifts[b]))
        bad = {b for b in sev if shifts[b] < B2_STEPS} if rule == "B2r" else set(sev)
        if not bad:
            break
        for b in bad:
            shifts[b] += 1
        x0 = max(lo[0], x0 - B2_STEP * ("x0" in bad)); x1 = min(hi[0], x1 + B2_STEP * ("x1" in bad))
        y0 = max(lo[1], y0 - B2_STEP * ("y0" in bad)); y1 = min(hi[1], y1 + B2_STEP * ("y1" in bad))
    if rule != "B2r" or not sev:
        return (x0, x1, y0, y1), shifts, None
    for b in sev:
        shifts[b] = max(tried[b], key=lambda t: (t[0], -t[1]))[1]
    x0, x1, y0, y1 = X0, X1, Y0, Y1
    for _ in range(shifts["x0"]):
        x0 = max(lo[0], x0 - B2_STEP)
    for _ in range(shifts["x1"]):
        x1 = min(hi[0], x1 + B2_STEP)
    for _ in range(shifts["y0"]):
        y0 = max(lo[1], y0 - B2_STEP)
    for _ in range(shifts["y1"]):
        y1 = min(hi[1], y1 + B2_STEP)
    return (x0, x1, y0, y1), shifts, severity(sbox(x0, y0, x1, y1))


def wall_severity(X, mt0, mc0, planes_dev, B, first_row=None, pocket_rings=None):
    """B2 / B2r: {wall: the smallest angle (deg) of its conflicts} over every conductor of every plane in the box B
    (FIRST_ROW: wall_conflicts' row conflict too, on the metal after B7 (clean_slivers, BF-R22 (3)): main applies B7 after
    the walls are placed, so today's reading never sees a vertex B7 makes; POCKET_RINGS (BF-R22 (1), the wall-row retry
    only): a function of the box
    giving the pockets' footprints, B6's own (pockets()), whose rings are read for the row conflict alone: the walls are
    placed on the metal and the pockets read after, in the placed box, so today's rule never sees a pocket ring)."""
    sel0 = in_box(X, mt0, B, 1.0)
    sev = {}
    for p in planes_dev:
        on0 = plane_tris(X, mt0[sel0], p["z"])
        for c in set(mc0[sel0][on0].tolist()):
            u = shapely.simplify(union_tris(X, mt0[sel0][on0 & (mc0[sel0] == c)]).intersection(B), 1e-9)
            if first_row is not None:   # BF-R22 (3): the retry reads the metal as main writes it, after B7's sliver cut
                u = clean_slivers(u, B)[0]
            for b, a in wall_conflicts(polys_of(u), B, angles=True, first_row=first_row).items():
                sev[b] = min(sev.get(b, 90.0), a)
    if pocket_rings is not None:
        for b, a in wall_conflicts(pocket_rings(B), B, angles=True, first_row=first_row, row_only=True).items():
            sev[b] = min(sev.get(b, 90.0), a)
    return sev


def first_row_nodes(a, v, b, r):
    """BF-R22 (2): THE WINDOW MESHER'S OWN ROW-1 NODES at a chain node V between A and B, both sides of the curve
    (structured_band.jl chain_columns: the band on the left of each walking direction, turn the signed angle t1 -> t2): up to
    the fan threshold the two left normals' bisector scaled by 1 / cos(turn / 2) (the mitre: r from both edge lines); an
    outward turn beyond it, mesh.MESHER_FAN_COLUMNS columns of length r rotated from the first normal to the second."""
    rot = lambda u, g: np.array([u[0] * np.cos(g) - u[1] * np.sin(g), u[0] * np.sin(g) + u[1] * np.cos(g)])  # noqa: E731
    a, v, b, out = np.asarray(a, float), np.asarray(v, float), np.asarray(b, float), []
    for p, q in ((a, b), (b, a)):
        e1, e2 = v - p, q - v
        if min(np.linalg.norm(e1), np.linalg.norm(e2)) < 1e-12:
            continue
        t1, t2 = e1 / np.linalg.norm(e1), e2 / np.linalg.norm(e2)
        n1, n2 = np.array([-t1[1], t1[0]]), np.array([-t2[1], t2[0]])
        turn = np.arctan2(t1[0] * t2[1] - t1[1] * t2[0], t1 @ t2)
        if turn < -np.radians(mesh.MESHER_FAN_TURN_DEG + mesh.MESHER_FAN_TURN_TOLERANCE_DEG):
            out += [v + r * rot(n1, turn * j / (mesh.MESHER_FAN_COLUMNS - 1)) for j in range(mesh.MESHER_FAN_COLUMNS)]
        else:
            out.append(v + r / np.cos(0.5 * turn) * (n1 + n2) / np.linalg.norm(n1 + n2))
    return out


def row_conflict(c, i, ax, v, high, r):
    """the wall-row retry's conflict of the ring C's edge i -> i + 1 that crosses the wall (axis AX at V; HIGH: the box lies
    below it, x1 / y1): its vertex off the wall closer to it than one first row R (BF-R19 (1)), or a row-1 node of the
    mesher's own column at that vertex (first_row_nodes, BF-R22 (2)) beyond the wall."""
    n = len(c)
    k = (i + 1) % n if abs(c[i][ax] - v) < 1e-7 else i
    if 1e-7 <= abs(c[k][ax] - v) < r:
        return True
    return any((p[ax] - v if high else v - p[ax]) > 0.0 for p in first_row_nodes(c[k - 1], c[k], c[(k + 1) % n], r))


def wall_conflicts(polys, B, delta=0.1, max_deg=30.0, angles=False, first_row=None, row_only=False):
    """BUILDER RULE B2 (E6): the walls that a metal boundary runs along (closer than delta, at less than max_deg), touches
    at a lone vertex, or nearly touches (a vertex closer than delta), which the thick mesher cannot band
    (first row r never dropped; a gap partition touching itself); FIRST_ROW given (BF-R19 (1)): also a metal edge that
    crosses the wall with its vertex off the wall closer to it than FIRST_ROW (the band's first column leaves the box).
    Returns the set of walls: 'x0', 'x1', 'y0', 'y1'
    (angles=True, round 3: {wall: the smallest angle in degrees of its conflicts; 0 for a touch or a short run}).
    ROW_ONLY (BF-R22 (1), with FIRST_ROW): the row conflict alone (the pocket rings in the wall-row retry)."""
    x0, y0, x1, y1 = B.bounds
    walls = {"x0": (0, x0), "x1": (0, x1), "y0": (1, y0), "y1": (1, y1)}
    bad, worst = set(), {}

    def hit(name, a):
        bad.add(name)
        worst[name] = min(worst.get(name, 90.0), a)
    for q in polys:
        for r in [q.exterior] + list(q.interiors):
            c = np.asarray(r.coords)[:-1]
            n = len(c)
            for name, (ax, v) in walls.items():
                on = np.abs(c[:, ax] - v) < 1e-7
                for i in range(n):
                    a, b = c[i], c[(i + 1) % n]
                    if on[i] and on[(i + 1) % n]:
                        if 1e-12 < np.linalg.norm(b - a) < delta and not row_only:
                            hit(name, 0.0)  # a wall run shorter than delta between two metal edges (fix round)
                        continue  # a run along the wall: not a metal edge
                    da, db = abs(a[ax] - v), abs(b[ax] - v)
                    if row_only:   # BF-R22 (1): the row conflict alone
                        if on[i] != on[(i + 1) % n] and row_conflict(c, i, ax, v, name[1] == "1", first_row):
                            hit(name, 0.0)
                        continue
                    seg = b - a
                    ln = np.linalg.norm(seg)
                    if ln < 1e-12:
                        continue
                    ang = np.degrees(np.arcsin(min(1.0, abs(seg[ax]) / ln)))
                    if ang < max_deg and min(da, db) < delta and max(da, db) > 1e-7:
                        hit(name, float(ang))
                    if first_row is not None and on[i] != on[(i + 1) % n] and row_conflict(c, i, ax, v, name[1] == "1",
                                                                                          first_row):
                        hit(name, 0.0)  # BF-R19 (1): the crossing edge's vertex off the wall within one first row
                    if 1e-7 <= da < delta and not on[(i - 1) % n]:
                        hit(name, 0.0)  # a corner that nearly touches the wall
                    if on[i] and not on[(i - 1) % n] and not on[(i + 1) % n]:
                        hit(name, 0.0)  # a lone vertex on the wall
    return worst if angles else bad
