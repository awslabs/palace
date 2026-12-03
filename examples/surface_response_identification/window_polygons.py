#!/usr/bin/env python3

# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""Plan-view metal polygons of a validation window FROM THE CHIP MESH (lane W of decision 184, task 3).

    python3 -m surface_response_identification.window_polygons --triangles designb-tris.npz --chip designb.json \\
        --extract extracts/designb-S1p.json --e0 e0/designb-S1p.json --window S1p 290 765 -200 80 \\
        --output polygons/designb-S1p.json [--verification polygons/designb-S1p-verification.json]

Input: the window's mesh triangles (``mesh_census.py --extract ... --nodes``: node tags, float64 xyz, attribute, for
every surface attribute meeting the window grown by the halo), the chip description (``--chip``: planes with their
metal-sheet attributes, gap / bump attributes, process, substrate thicknesses), the window extract (``window_extract.py``:
the chip's perimeter loops, bodies and bump-joined conductors) and the window's E0 result (``window_query.py`` on the
extract: the Excitation = the quoted terminal under the rule of decision 180).

Per plane the metal = the triangles of the plane's metal-sheet attributes plus the bump faces lying in the plane
(horizontal faces of the bump attribute: the footprints). Connected components (shared mesh edges) are identified with
the chip's conductors by matching their boundary edges to the extract's segment table (segment -> loop -> body ->
chip conductor). Termination rule (decision 180 / plan n2): every triangle is clipped to the window box; the terminal
conductor of an ``OpenTerminatedTrace`` excitation is clipped to the box shrunk by ``Excitation.OpenSetback`` (the metal
stops 3 R + margin inside the wall); every other NON-ground conductor touching a wall is shorted to ground there by an
explicit metal bridge: the gap (dielectric) triangles in the strip of ``--bridge-width`` along that wall between the
conductor and its neighbouring metal become metal (the strip lines split every triangle so shared edges stay exact).
The union of the metal pieces is taken by edge counting (an edge of exactly one piece is a boundary), the boundary
edges are chained into loops (outer loops counter-clockwise, holes clockwise -> holes are emitted with the OUTER
orientation as lane F's mesher expects), and the result is written in the fabricated-window mesher's polygon-set
schema (``examples/cpw3d_surface/window_validation/README.md``, Version 1): ``ground`` for every grounded /
bridged / non-excited conductor, one label for the terminal, ``Bumps`` = the footprints with their conductor,
``Terminals``. ``WindowPolygons`` holds the extra bookkeeping (chip conductor per polygon, bridges, setback, heights).

Verification (``--verification``): every metal boundary edge not on a wall and outside the bridge strips (and, for the
TERMINAL conductor's edges only, outside the setback strips) must lie on a segment of the chip manifest (the extract) on the
same plane within ``--tolerance``; every extract segment entirely inside the box (uncut) must be covered by boundary edges over
its whole length (the terminal's own segments over their length outside the setback band). The ground geometry in the setback
band is exported unclipped and verified like everywhere else. Unmatched length, uncovered segments and conductor conflicts are
reported; ``Passed`` iff all three are zero. Decision 190: (b) two polygons of one
plane closer than 0.025 R (gap or overlap) are refused by the fabricated mesher -> reported as violations (``Passed`` False); a
clearance with no other polygon within the 10-um search radius is reported as "> 10 um";
(c) cross-plane nominally coincident edge runs (the L1 and L2 ground edges drawn by two mesh surfaces with different samplings)
are recorded with their length and maximum offset (``CrossPlaneCoincidence``); the fabricated mesher snaps them itself.

Coordinates: a chip mesh node is emitted with its ORIGINAL float64 coordinates (identity by node; the npz carries the node
tags and doubles; only the triangles of the plane being exported are registered, so a node of another plane within the key
quantum can never shadow an in-plane node); only clipping-introduced intersections (walls, setback box, bridge strip lines) are
computed, in double and unrounded. The 1e-6-um rounded key is used for vertex identity only and is never emitted: the
identification's signature quantisation (6 decimals, no hysteresis) flips hashes on 1e-6-um coordinate changes (review of
decision 195, M1). ``MatchingRadius`` = the chip manifest's identification radius (the process library's R), as the schema asks.
"""

import argparse
import collections
import json
import math
import sys

import numpy as np

from . import window_query as WQ

DECIMALS = 6  # vertex IDENTITY key quantum: 1e-6 um (matching only; emitted coordinates are never rounded)


def key(p):
    """Identity key of a vertex (rounded); used to recognise one vertex drawn twice, never as a coordinate."""
    return (round(float(p[0]), DECIMALS), round(float(p[1]), DECIMALS))


class VertexIdentity:
    """Vertex identity for the union by edge counting: a chip mesh node keeps its original float64 coordinates (one
    vertex per node, registered first), a clipping-introduced intersection within the key quantum of a registered vertex IS
    that vertex (a node 1e-9 um off a wall is not duplicated by a 1e-9-um sliver), any other intersection is registered with
    the double computed. The rounded key is only ever looked up; the coordinates emitted are the registered doubles."""

    def __init__(self):
        self.canonical = {}

    def register(self, p):
        p = (float(p[0]), float(p[1]))
        return self.canonical.setdefault(key(p), p)


def clip_half_plane(polygon, axis, value, keep_greater, identity=None):
    """Sutherland-Hodgman against x (axis 0) or y (axis 1) = value, keeping the side >= value (or <= value).
    Intersections are computed in double from the lexicographically smaller endpoint so shared edges clip identically."""
    out = []
    n = len(polygon)
    for i in range(n):
        a, b = polygon[i], polygon[(i + 1) % n]
        da, db = a[axis] - value, b[axis] - value
        ina = da >= -1e-12 if keep_greater else da <= 1e-12
        inb = db >= -1e-12 if keep_greater else db <= 1e-12
        if ina:
            out.append(a)
        if ina != inb and abs(da) > 1e-12 and abs(db) > 1e-12:
            out.append(intersection(a, b, axis, value))
        elif ina != inb and (abs(da) <= 1e-12 or abs(db) <= 1e-12):
            pass  # the crossing point is an endpoint already emitted (a) or to be emitted (b on the next step)
    return dedupe(out, identity)


def intersection(a, b, axis, value):
    lo, hi = (a, b) if a < b else (b, a)
    t = (value - lo[axis]) / (hi[axis] - lo[axis])
    p = [lo[0] + t * (hi[0] - lo[0]), lo[1] + t * (hi[1] - lo[1])]
    p[axis] = value
    return (p[0], p[1])


def dedupe(polygon, identity=None):
    """Consecutive duplicates removed; with a ``VertexIdentity`` every point is replaced by its registered vertex."""
    out = []
    for p in polygon:
        p = identity.register(p) if identity is not None else (float(p[0]), float(p[1]))
        if not out or out[-1] != p:
            out.append(p)
    if len(out) > 1 and out[0] == out[-1]:
        out.pop()
    return out


def split_by_line(polygon, axis, value, identity=None):
    """Both sides of the line (pieces with < 3 vertices dropped)."""
    pieces = []
    for keep_greater in (True, False):
        part = clip_half_plane(polygon, axis, value, keep_greater, identity)
        if len(part) >= 3 and abs(signed_area(part)) > 1e-14:
            pieces.append(part)
    return pieces


def signed_area(polygon):
    a = 0.0
    n = len(polygon)
    for i in range(n):
        x0, y0 = polygon[i]
        x1, y1 = polygon[(i + 1) % n]
        a += x0 * y1 - x1 * y0
    return 0.5 * a


def centroid(polygon):
    xs = [p[0] for p in polygon]
    ys = [p[1] for p in polygon]
    return sum(xs) / len(xs), sum(ys) / len(ys)


def point_in_polygon(x, y, polygon):
    return WQ._point_in_polygon(x, y, polygon)


class UnionFind:
    def __init__(self, n):
        self.parent = list(range(n))

    def find(self, a):
        while self.parent[a] != a:
            self.parent[a] = self.parent[self.parent[a]]
            a = self.parent[a]
        return a

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[max(ra, rb)] = min(ra, rb)


def components(nodes):
    """Connected components of triangles (node tag triples) sharing an edge."""
    uf = UnionFind(len(nodes))
    owner = {}
    for t, tri in enumerate(nodes):
        for i in range(3):
            e = (int(min(tri[i], tri[(i + 1) % 3])), int(max(tri[i], tri[(i + 1) % 3])))
            if e in owner:
                uf.union(owner[e], t)
            else:
                owner[e] = t
    return [uf.find(t) for t in range(len(nodes))]


def boundary_edges(nodes, xy):
    """Directed boundary edges (a, b) of the unclipped triangle set (edges of exactly one triangle), as point pairs."""
    count = collections.Counter()
    for tri in nodes:
        for i in range(3):
            count[(int(min(tri[i], tri[(i + 1) % 3])), int(max(tri[i], tri[(i + 1) % 3])))] += 1
    edges = []
    for t, tri in enumerate(nodes):
        for i in range(3):
            a, b = int(tri[i]), int(tri[(i + 1) % 3])
            if count[(min(a, b), max(a, b))] == 1:
                edges.append((t, tuple(xy[t][i]), tuple(xy[t][(i + 1) % 3])))
    return edges


class SegmentIndex:
    """Extract segments of one plane in a grid for point -> segment lookup."""

    def __init__(self, segments, indices, cell=10.0):
        self.segments = segments
        self.cell = cell
        self.grid = collections.defaultdict(list)
        for i in indices:
            (x0, y0, _), (x1, y1, _) = segments[i]["Key"]
            for gx in range(int(math.floor(min(x0, x1) / cell)), int(math.floor(max(x0, x1) / cell)) + 1):
                for gy in range(int(math.floor(min(y0, y1) / cell)), int(math.floor(max(y0, y1) / cell)) + 1):
                    self.grid[(gx, gy)].append(i)

    def on_segment(self, a, b, tolerance):
        """Index of a segment containing both a and b (collinear, within its extent), else None."""
        mx, my = 0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])
        gx, gy = int(math.floor(mx / self.cell)), int(math.floor(my / self.cell))
        best = None
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for i in self.grid.get((gx + dx, gy + dy), []):
                    (x0, y0, _), (x1, y1, _) = self.segments[i]["Key"]
                    if WQ._segment_distance(a[0], a[1], (x0, y0), (x1, y1)) <= tolerance and \
                            WQ._segment_distance(b[0], b[1], (x0, y0), (x1, y1)) <= tolerance:
                        return i
        return best


def on_wall(a, b, box, tol=1e-9):
    for axis, value in ((0, box[0]), (0, box[1]), (1, box[2]), (1, box[3])):
        if abs(a[axis] - value) <= tol and abs(b[axis] - value) <= tol:
            return (axis, value)
    return None


def chain_loops(edges):
    """Closed loops from directed edges (a -> b); a vertex with several outgoing edges takes any unused one (a
    pinch point makes one loop of two touching loops: reported by the caller through the self-touch count)."""
    outgoing = collections.defaultdict(list)
    for a, b in edges:
        outgoing[a].append(b)
    used = collections.Counter()
    loops, open_chains = [], 0
    for a, b in edges:
        if used[(a, b)]:
            continue
        loop = [a]
        current = a
        nxt = b
        used[(a, b)] += 1
        while nxt != a:
            loop.append(nxt)
            candidates = [c for c in outgoing[nxt] if not used[(nxt, c)]]
            if not candidates:
                open_chains += 1
                break
            current, nxt = nxt, candidates[0]
            used[(current, nxt)] += 1
        else:
            loops.append(loop)
    return loops, open_chains


def polygons_with_holes(loops):
    """Outer loops (positive area) with their holes (negative area, inside the smallest enclosing outer loop)."""
    outers = [(signed_area(l), l) for l in loops if signed_area(l) > 0]
    holes = [(signed_area(l), l) for l in loops if signed_area(l) < 0]
    outers.sort(key=lambda t: t[0])  # smallest first
    result = [{"Outer": l, "Holes": [], "Area": a} for a, l in outers]
    unplaced = []
    for a, h in holes:
        x, y = h[0]
        # a hole vertex lies on the hole itself: test an interior point (the midpoint of a tiny inward offset is
        # fragile), so test all vertices by majority against each outer
        placed = False
        for rec in result:
            inside = sum(1 for p in h if point_in_polygon(p[0], p[1], rec["Outer"]) or any(k == p for k in rec["Outer"]))
            if inside >= max(1, (len(h) + 1) // 2):
                rec["Holes"].append(h)
                rec["Area"] += a
                placed = True
                break
        if not placed:
            unplaced.append(h)
    return result, unplaced


def wall_intervals(pieces, box, tol=1e-9):
    """Per wall: [(lo, hi, conductor root)] metal coverage from the piece edges lying on the wall."""
    intervals = collections.defaultdict(list)
    for piece, conductor in pieces:
        n = len(piece)
        for i in range(n):
            a, b = piece[i], piece[(i + 1) % n]
            w = on_wall(a, b, box, tol)
            if w is None:
                continue
            axis = 1 - w[0]
            intervals[w].append((min(a[axis], b[axis]), max(a[axis], b[axis]), conductor))
    merged = {}
    for w, items in intervals.items():
        items.sort()
        out = []
        for lo, hi, c in items:
            if out and lo <= out[-1][1] + tol and out[-1][2] == c:
                out[-1] = (out[-1][0], max(out[-1][1], hi), c)
            else:
                out.append((lo, hi, c))
        merged[w] = out
    return merged


def bridge_rectangles(intervals, box, width, grounded, terminal, warnings):
    """Bridge rectangles [x0, x1, y0, y1] in the gaps next to every non-ground non-terminal wall interval."""
    rectangles = []
    for (axis, value), items in intervals.items():
        lo_wall, hi_wall = (box[2], box[3]) if axis == 0 else (box[0], box[1])
        for k, (lo, hi, c) in enumerate(items):
            if c in grounded or c == terminal or c is None:
                continue
            for side in (-1, 1):
                # the bridge runs ``width`` INTO the conductor's wall interval, over the gap and ``width`` INTO the neighbour's,
                # so both contacts are runs of metal and not single wall vertices (either edge may leave the wall obliquely)
                if side < 0:
                    neighbour = items[k - 1] if k > 0 else None
                    g0, g1 = (max(neighbour[0], neighbour[1] - width) if neighbour else lo_wall), min(hi, lo + width)
                else:
                    neighbour = items[k + 1] if k + 1 < len(items) else None
                    g0, g1 = max(lo, hi - width), (min(neighbour[1], neighbour[0] + width) if neighbour else hi_wall)
                if neighbour is not None and neighbour[2] == terminal:
                    warnings.append(f"conductor {c} is adjacent to the terminal along wall {axis}={value}: not bridged on that side")
                    continue
                if neighbour is None:
                    warnings.append(f"conductor {c} has no metal neighbour towards the box corner along wall {axis}={value}: "
                                    "no bridge on that side (a 'ground' label holds it at 0 V regardless)")
                    continue
                if g1 - g0 <= 1e-9:
                    continue
                inner = value + width if value == (box[0] if axis == 0 else box[2]) else value - width
                if axis == 0:
                    rectangles.append([min(value, inner), max(value, inner), g0, g1, c])
                else:
                    rectangles.append([g0, g1, min(value, inner), max(value, inner), c])
    return rectangles


def inside_rectangle(p, r, tol=1e-9):
    return r[0] - tol <= p[0] <= r[1] + tol and r[2] - tol <= p[1] <= r[3] + tol


def bump_columns(footprints, warnings, pairing=0.5):
    """One bump object per column: the per-plane footprints (the bump faces drawn in each plane) paired by centroid
    within ``pairing`` um; the first plane's footprint is emitted, ``Planes`` lists the planes it was seen in and the
    conductors must agree (lane F's mesher needs the footprint on metal of the same conductor on both planes)."""
    columns = []
    for b in footprints:
        cx, cy = centroid(b["Footprint"])
        for col in columns:
            if math.dist((cx, cy), col["Centroid"]) <= pairing and b["Plane"] not in col["Planes"]:
                col["Planes"].append(b["Plane"])
                if b["Conductor"] != col["Conductor"]:
                    warnings.append(f"bump at ({cx:.2f}, {cy:.2f}) lands on {col['Conductor']} in {col['Planes'][0]} and on "
                                    f"{b['Conductor']} in {b['Plane']}")
                    col["ConductorConflict"] = True
                break
        else:
            columns.append({"Conductor": b["Conductor"], "Footprint": b["Footprint"], "Planes": [b["Plane"]], "Centroid": [cx, cy],
                            "ChipConductor": b["ChipConductor"], "Clipped": b["Clipped"], "Vertices": len(b["Footprint"])})
    return columns


def fraction_in_strips(p0, p1, strips):
    """Fraction of the segment p0 -> p1 lying inside the union of the strip rectangles (exact interval arithmetic)."""
    intervals = []
    for r in strips:
        t = WQ.clip_interval(p0, p1, (r[0] - 1e-6, r[1] + 1e-6, r[2] - 1e-6, r[3] + 1e-6))  # edges ON a strip line are inside
        if t is not None and t[1] > t[0]:
            intervals.append(t)
    intervals.sort()
    covered, cursor = 0.0, 0.0
    for t0, t1 in intervals:
        t0 = max(t0, cursor)
        if t1 > t0:
            covered += t1 - t0
            cursor = t1
    return covered


def plane_edges(polygons, box):
    """Off-wall edges (a, b) of a plane's polygons (outer loops and holes), with the polygon index."""
    edges = []
    for k, poly in enumerate(polygons):
        for loop in [poly["Outer"]] + poly["Holes"]:
            n = len(loop)
            for i in range(n):
                a, b = tuple(loop[i]), tuple(loop[(i + 1) % n])
                if on_wall(a, b, box) is None:
                    edges.append((a, b, k))
    return edges


CLEARANCE_SEARCH_RADIUS = 10.0  # um: the grid cell; a vertex sees every edge of another polygon within this distance


def intra_plane_clearance(polygons, box, threshold, cell=CLEARANCE_SEARCH_RADIUS):
    """Decision 190 (b): the mesher refuses two polygons of one plane closer than ``threshold`` (gap or overlap < 0.025 R).
    Returns (min distance between a vertex of one polygon and an edge of another, [violations]); the minimum is None when no
    vertex of any polygon has an edge of another polygon within the search radius ``cell`` (the 3 x 3 grid neighbourhood
    covers every point within ``cell`` of the vertex): the clearance is then "> cell", also for a plane with one polygon."""
    edges = plane_edges(polygons, box)
    grid = collections.defaultdict(list)
    for a, b, k in edges:
        for gx in range(int(math.floor(min(a[0], b[0]) / cell)), int(math.floor(max(a[0], b[0]) / cell)) + 1):
            for gy in range(int(math.floor(min(a[1], b[1]) / cell)), int(math.floor(max(a[1], b[1]) / cell)) + 1):
                grid[(gx, gy)].append((a, b, k))
    best, violations, seen = math.inf, [], set()
    for k, poly in enumerate(polygons):
        for loop in [poly["Outer"]] + poly["Holes"]:
            for p in loop:
                gx, gy = int(math.floor(p[0] / cell)), int(math.floor(p[1] / cell))
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for a, b, k2 in grid.get((gx + dx, gy + dy), []):
                            if k2 == k or (k, tuple(p), a, b) in seen:
                                continue
                            seen.add((k, tuple(p), a, b))
                            d = WQ._segment_distance(p[0], p[1], a, b)
                            best = min(best, d)
                            if d < threshold:
                                violations.append({"Polygon": k, "Vertex": list(p), "Other": k2, "Distance": d})
    return (None if math.isinf(best) else best), violations  # None: nothing within the search radius (JSON has no infinity)


def clearance_label(best, radius=CLEARANCE_SEARCH_RADIUS):
    """The clearance as reported: the number, or "> radius um" when no other polygon lies within the search radius."""
    return f"> {radius:g} um" if best is None else best


def cross_plane_coincidence(polygons_by_plane, box, offset, cell=10.0):
    """Decision 190 (c): runs where an edge of one plane is nominally coincident in plan with an edge of the other plane
    (both endpoints of the shorter edge within ``offset`` of the other edge's line, overlapping in extent): total overlapping
    length, the maximum perpendicular offset and the per-run list (the geometry-fidelity budget between the thin mesh,
    which keeps the chip's two samplings, and the fabricated reference, whose mesher snaps them within 0.025 R)."""
    names = list(polygons_by_plane)
    if len(names) < 2:
        return {"Planes": names, "Length": 0.0, "MaxOffset": 0.0, "Runs": 0, "Pairs": []}
    first, second = [plane_edges(polygons_by_plane[n], box) for n in names[:2]]
    grid = collections.defaultdict(list)
    for a, b, k in second:
        for gx in range(int(math.floor(min(a[0], b[0]) / cell)), int(math.floor(max(a[0], b[0]) / cell)) + 1):
            for gy in range(int(math.floor(min(a[1], b[1]) / cell)), int(math.floor(max(a[1], b[1]) / cell)) + 1):
                grid[(gx, gy)].append((a, b))
    total, worst, pairs = 0.0, 0.0, []
    for a, b, _ in first:
        gx, gy = int(math.floor(0.5 * (a[0] + b[0]) / cell)), int(math.floor(0.5 * (a[1] + b[1]) / cell))
        seen = set()
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for c, d in grid.get((gx + dx, gy + dy), []):
                    if (c, d) in seen:
                        continue
                    seen.add((c, d))
                    da, db = WQ._segment_distance(a[0], a[1], c, d), WQ._segment_distance(b[0], b[1], c, d)
                    dc, dd = WQ._segment_distance(c[0], c[1], a, b), WQ._segment_distance(d[0], d[1], a, b)
                    # the overlap of the two edges: endpoints of either edge within offset of the other edge
                    close = [p for p, dist in ((a, da), (b, db), (c, dc), (d, dd)) if dist <= offset]
                    if len(close) < 2:
                        continue
                    ux, uy = b[0] - a[0], b[1] - a[1]
                    norm = math.hypot(ux, uy)
                    if norm <= 0.0:
                        continue
                    ts = sorted(((p[0] - a[0]) * ux + (p[1] - a[1]) * uy) / norm for p in close)
                    length = ts[-1] - ts[0]
                    if length <= 1e-9:
                        continue
                    run_offset = max(dist for p, dist in ((a, da), (b, db), (c, dc), (d, dd)) if dist <= offset)
                    total += length
                    worst = max(worst, run_offset)
                    if len(pairs) < 200:
                        pairs.append({"Edge": [list(a), list(b)], "Other": [list(c), list(d)], "Length": length, "Offset": run_offset})
    return {"Planes": names[:2], "Length": total, "MaxOffset": worst, "Runs": len(pairs), "Pairs": pairs}


def export(args):
    data = np.load(args.triangles, allow_pickle=False)
    nodes, xyz, attribute = data["nodes"], data["xyz"], data["attribute"]
    chip = json.load(open(args.chip))
    extract = json.load(open(args.extract))
    e0 = json.load(open(args.e0))["Windows"][args.window[0]]
    box = tuple(float(v) for v in args.window[1:])
    grown = (box[0] - args.halo, box[1] + args.halo, box[2] - args.halo, box[3] + args.halo)
    meets = (xyz[:, :, 0].max(1) >= grown[0]) & (xyz[:, :, 0].min(1) <= grown[1]) & \
            (xyz[:, :, 1].max(1) >= grown[2]) & (xyz[:, :, 1].min(1) <= grown[3])
    nodes, xyz, attribute = nodes[meets], xyz[meets], attribute[meets]
    loops_model = WQ.PerimeterLoops.from_extract(extract)
    bodies = loops_model.bodies
    segments = extract["Identification"]["Segments"]
    radius = float(extract["Identification"]["MatchingRadius"])
    excitation = e0["Excitation"]
    terminal = excitation["Conductor"]
    setback = float(excitation.get("OpenSetback") or 0.0) if excitation["Kind"] == "OpenTerminatedTrace" else 0.0
    bridge_width = args.bridge_width if args.bridge_width is not None else 3.0 * radius
    tolerance = args.tolerance
    warnings = []

    def conductor_of_body(body):
        rec = bodies.get(body)
        if rec is None:
            return None, True
        return rec["Conductor"], rec["ConductorGround"] or rec["Kind"] == "Ground"

    planes_out, bookkeeping, verification = [], [], {"Planes": {}, "Passed": True}
    bump_attrs = set(chip.get("Bump", []))
    bumps_out, bridges_out = [], []
    terminal_label = None
    for plane in chip["Planes"]:
        z = float(plane["SurfaceZ"])
        metal_attrs = set(plane["Attributes"])
        in_plane = np.all(np.abs(xyz[:, :, 2] - z) < 1e-6, axis=1)
        is_metal = in_plane & (np.isin(attribute, list(metal_attrs)) | np.isin(attribute, list(bump_attrs)))
        is_gap = in_plane & ~is_metal & ~np.isin(attribute, list(chip.get("Exterior", [])))
        is_bump_face = in_plane & np.isin(attribute, list(bump_attrs))
        metal_index = np.nonzero(is_metal)[0]
        xy_all = xyz[:, :, :2]
        # every IN-PLANE triangle with its nodes' ORIGINAL float64 coordinates (one vertex per node: a node's doubles are
        # identical in every triangle of the mesh), oriented counter-clockwise so the union boundary is oriented; the identity
        # registers the nodes first so a clipping intersection within the key quantum of a node resolves to the node. Only this
        # plane's triangles are registered (review of decision 201, r3): a node of ANOTHER plane within the key quantum of an
        # in-plane node, but not bitwise equal to it, must never be the double emitted for this plane
        identity = VertexIdentity()
        tri_xy = [None] * len(nodes)
        for t in np.nonzero(in_plane)[0]:
            poly = [identity.register(p) for p in xy_all[t]]
            tri_xy[t] = poly if signed_area(poly) > 0 else poly[::-1]
        # components of the metal, identified with the chip's conductors through their boundary edges
        comp_of = components(nodes[metal_index])
        seg_plane = [i for i, s in enumerate(segments) if abs(float(s["Key"][0][2]) - z) < 1e-6]
        index = SegmentIndex(segments, seg_plane)
        comp_votes = collections.defaultdict(collections.Counter)
        for t_local, a, b in boundary_edges(nodes[metal_index], xy_all[metal_index]):
            i = index.on_segment(a, b, tolerance)
            if i is None:
                continue
            loop_index = loops_model.segment_loop.get(i)
            if loop_index is None:
                continue
            body = loops_model.loops[loop_index]["Body"]
            comp_votes[comp_of[t_local]][body] += 1
        comp_conductor, comp_ground = {}, {}
        for c in set(comp_of):
            votes = comp_votes.get(c)
            if not votes:
                comp_conductor[c], comp_ground[c] = None, True
                warnings.append(f"plane {plane['Name']}: metal component {c} has no boundary edge on a chip segment: treated as ground")
                continue
            conductors = collections.Counter()
            grounded = {}
            for body, n in votes.items():
                root, g = conductor_of_body(body)
                conductors[root] += n
                grounded[root] = g
            if len(conductors) > 1:
                warnings.append(f"plane {plane['Name']}: metal component {c} matches several conductors {dict(conductors)}: majority taken")
            root = conductors.most_common(1)[0][0]
            comp_conductor[c], comp_ground[c] = root, grounded[root]
        # clip: the box (the setback box for the terminal trace), then the bridge splitting lines
        full = [(tri_xy[t], comp_conductor[comp_of[k]]) for k, t in enumerate(metal_index)]
        clipped_full = []
        for poly, c in full:
            p = poly
            for axis, value, greater in ((0, box[0], True), (0, box[1], False), (1, box[2], True), (1, box[3], False)):
                p = clip_half_plane(p, axis, value, greater, identity)
                if len(p) < 3:
                    break
            if len(p) >= 3 and abs(signed_area(p)) > 1e-14:
                clipped_full.append((p, c))
        intervals = wall_intervals(clipped_full, box)
        grounded_roots = {comp_conductor[k] for k, g in comp_ground.items() if g and comp_conductor[k] is not None}
        rectangles = bridge_rectangles(intervals, box, bridge_width, grounded_roots, terminal, warnings) if args.bridges else []
        setback_box = (box[0] + setback, box[1] - setback, box[2] + setback, box[3] - setback)
        pieces = []  # (polygon, conductor, metal?)
        pool = [(tri_xy[t], comp_conductor[comp_of[k]], True) for k, t in enumerate(metal_index)]
        pool += [(tri_xy[t], None, False) for t in np.nonzero(is_gap)[0]]
        for poly, c, metal in pool:
            b = setback_box if (metal and c == terminal and setback > 0.0) else box
            p = poly
            for axis, value, greater in ((0, b[0], True), (0, b[1], False), (1, b[2], True), (1, b[3], False)):
                p = clip_half_plane(p, axis, value, greater, identity)
                if len(p) < 3:
                    break
            if len(p) < 3 or abs(signed_area(p)) <= 1e-14:
                continue
            parts = [p]
            for r in rectangles:
                for axis, value in ((0, r[0]), (0, r[1]), (1, r[2]), (1, r[3])):
                    parts = [q for part in parts for q in split_by_line(part, axis, value, identity)]
            for q in parts:
                if metal:
                    pieces.append((q, c, True))
                else:
                    cx, cy = centroid(q)
                    hit = [r for r in rectangles if inside_rectangle((cx, cy), r)]
                    if hit:
                        pieces.append((q, hit[0][4], True))  # bridged gap: metal of the bridged conductor (-> ground)
        # union boundary of the metal pieces
        count = collections.Counter()
        directed = []
        piece_conductor = {}
        for q, c, metal in pieces:
            n = len(q)
            for i in range(n):
                a, b = q[i], q[(i + 1) % n]
                count[(min(a, b), max(a, b))] += 1
                directed.append((a, b, c))
        boundary = [(a, b, c) for a, b, c in directed if count[(min(a, b), max(a, b))] == 1]
        loops, open_chains = chain_loops([(a, b) for a, b, c in boundary])
        if open_chains:
            warnings.append(f"plane {plane['Name']}: {open_chains} boundary chains did not close")
        edge_conductor = {(a, b): c for a, b, c in boundary}
        polys, unplaced = polygons_with_holes(loops)
        if unplaced:
            warnings.append(f"plane {plane['Name']}: {len(unplaced)} hole loops without an enclosing outer loop")
        pinched = sum(1 for l in loops if len(set(l)) < len(l))
        if pinched:  # a loop visiting a vertex twice is self-touching: the schema wants simple loops (a bridge ending on a vertex)
            warnings.append(f"plane {plane['Name']}: {pinched} self-touching loops (pinch vertex)")
            verification["Passed"] = False
        plane_polygons = []
        for rec in polys:
            votes = collections.Counter(edge_conductor.get((rec["Outer"][i], rec["Outer"][(i + 1) % len(rec["Outer"])]))
                                        for i in range(len(rec["Outer"])))
            root = votes.most_common(1)[0][0]
            is_terminal = terminal is not None and root == terminal
            label = "ground"
            if is_terminal:
                label = f"{'island' if excitation['Kind'] == 'Island' else 'trace'}_{'_'.join(str(b) for b in excitation['Bodies'])}"
                terminal_label = label
            plane_polygons.append({"Conductor": label, "Outer": [list(p) for p in rec["Outer"]],
                                   "Holes": [[list(p) for p in h[::-1]] for h in rec["Holes"]]})  # holes oriented like the outer
            bookkeeping.append({"Plane": plane["Name"], "ChipConductor": root, "Label": label, "Area": rec["Area"],
                                "Vertices": len(rec["Outer"]), "Holes": len(rec["Holes"]),
                                "OnWall": any(on_wall(rec["Outer"][i], rec["Outer"][(i + 1) % len(rec["Outer"])], box) for i in range(len(rec["Outer"])))})
        planes_out.append({"Name": plane["Name"], "SurfaceZ": z, "Facing": plane["Facing"],
                           "SubstrateThickness": plane["SubstrateThickness"], "Polygons": plane_polygons})
        bridges_out += [{"Plane": plane["Name"], "Rectangle": r[:4], "ChipConductor": r[4]} for r in rectangles]
        # bump footprints in this plane: union boundary of the bump faces clipped to the box
        bump_pieces = []
        for t in np.nonzero(is_bump_face)[0]:
            p = tri_xy[t]
            for axis, value, greater in ((0, box[0], True), (0, box[1], False), (1, box[2], True), (1, box[3], False)):
                p = clip_half_plane(p, axis, value, greater, identity)
                if len(p) < 3:
                    break
            if len(p) >= 3 and abs(signed_area(p)) > 1e-14:
                bump_pieces.append(p)
        bcount = collections.Counter()
        bdirected = []
        for q in bump_pieces:
            for i in range(len(q)):
                a, b = q[i], q[(i + 1) % len(q)]
                bcount[(min(a, b), max(a, b))] += 1
                bdirected.append((a, b))
        bloops, _ = chain_loops([(a, b) for a, b in bdirected if bcount[(min(a, b), max(a, b))] == 1])
        for l in bloops:
            if signed_area(l) <= 0:
                continue
            cx, cy = centroid(l)
            root = None
            for q, c, metal in pieces:
                if metal and c is not None and point_in_polygon(cx, cy, q):
                    root = c
                    break
            label = "ground" if root is None or root != terminal else terminal_label
            bumps_out.append({"Conductor": label, "Footprint": [list(p) for p in l], "Plane": plane["Name"], "ChipConductor": root,
                              "Clipped": any(on_wall(l[i], l[(i + 1) % len(l)], box) for i in range(len(l)))})
        # verification against the chip manifest (the extract): boundary edges off the walls and outside the bridge strips
        # vs the segments; uncut segments covered. The setback strips are excluded for the TERMINAL conductor's edges only
        # (its metal is the only metal clipped to the setback box): the ground geometry in the band is verified like
        # everywhere else.
        bridge_strips = [r[:4] for r in rectangles]
        setback_strips = []
        if setback > 0.0:
            setback_strips = [[box[0], box[0] + setback, box[2], box[3]], [box[1] - setback, box[1], box[2], box[3]],
                              [box[0], box[1], box[2], box[2] + setback], [box[0], box[1], box[3] - setback, box[3]]]

        def strips_of(conductor):
            return bridge_strips + (setback_strips if conductor == terminal and terminal is not None else [])

        covered = collections.defaultdict(float)
        unmatched_length, matched_length, excluded_length, unmatched_examples = 0.0, 0.0, 0.0, []
        for a, b, c in boundary:
            length = math.dist(a, b)
            if on_wall(a, b, box):
                continue
            # only the part of the edge outside the strips is a chip metal edge (a chord may straddle a strip boundary: the
            # strip lines split the pieces but not the setback-box clip)
            outside = length * (1.0 - fraction_in_strips(a, b, strips_of(c)))
            excluded_length += length - outside
            if outside <= 1e-9:
                continue
            i = index.on_segment(a, b, tolerance)
            if i is None:
                unmatched_length += outside
                if len(unmatched_examples) < 20:
                    unmatched_examples.append([list(a), list(b)])
            else:
                matched_length += outside
                covered[i] += outside
        uncovered = []
        uncut = 0
        for i in seg_plane:
            s = segments[i]
            p0, p1 = s["Key"][0], s["Key"][1]
            if not (box[0] <= min(p0[0], p1[0]) and max(p0[0], p1[0]) <= box[1] and box[2] <= min(p0[1], p1[1]) and max(p0[1], p1[1]) <= box[3]):
                continue
            if s.get("Exclusion", {}).get("Class") in ("NonManifold", "NonPlanar"):
                continue  # bump outlines / airbridge feet are not metal-dielectric edges
            # the expected coverage = the segment's length outside the bridge strips (and the setback strips for the terminal's
            # own edges: segment -> loop -> body -> chip conductor)
            loop_index = loops_model.segment_loop.get(i)
            segment_conductor = conductor_of_body(loops_model.loops[loop_index]["Body"])[0] if loop_index is not None else None
            length = float(s["Length"])
            expected = length * (1.0 - fraction_in_strips(p0, p1, strips_of(segment_conductor)))
            if expected <= 1e-6:
                continue
            uncut += 1
            if covered.get(i, 0.0) < expected - tolerance:  # covered lengths are sums of chord lengths: compare at the match tolerance
                uncovered.append({"Segment": i, "Length": length, "Expected": expected, "Covered": covered.get(i, 0.0), "Key": s["Key"],
                                  "Exclusion": s.get("Exclusion", {}).get("Class")})
        verification["Planes"][plane["Name"]] = {
            "MetalTriangles": int(len(metal_index)), "GapTriangles": int(is_gap.sum()), "Components": len(set(comp_of)),
            "Polygons": len(plane_polygons), "BoundaryEdges": len(boundary), "MatchedLength": matched_length,
            "UnmatchedLength": unmatched_length, "UnmatchedExamples": unmatched_examples,
            "ExcludedLength (bridges / terminal setback)": excluded_length, "UncutSegments": uncut, "UncoveredSegments": uncovered,
            "Bridges": rectangles, "Setback": setback, "SetbackExclusionScope": "terminal conductor edges only"}
        if unmatched_length > 1e-6 or uncovered:
            verification["Passed"] = False
    if terminal is not None and terminal_label is None:
        warnings.append(f"terminal conductor {terminal} of the E0 excitation produced no polygon")
        verification["Passed"] = False
    columns = bump_columns(bumps_out, warnings)
    # decision 190: (b) polygons of one plane closer than 0.025 R are refused by the fabricated mesher -> the writer must
    # resolve them (none expected: the union of the chip's triangles leaves no sliver gap); (c) cross-plane coincident runs are
    # recorded (the mesher snaps them within 0.025 R; the thin mesh keeps the chip's samplings)
    clearance_threshold = 0.025 * radius
    for p in planes_out:
        best, violations = intra_plane_clearance(p["Polygons"], box, clearance_threshold)
        verification["Planes"][p["Name"]]["IntraPlaneClearance"] = {
            "Threshold": clearance_threshold, "Min": best, "SearchRadius": CLEARANCE_SEARCH_RADIUS,
            "Label": clearance_label(best), "Violations": violations[:50]}
        if violations:
            warnings.append(f"plane {p['Name']}: {len(violations)} polygon vertices within {clearance_threshold:g} um of another "
                            "polygon (decision 190 (b): refused by the mesher; unresolved)")
            verification["Passed"] = False
    verification["CrossPlaneCoincidence"] = cross_plane_coincidence({p["Name"]: p["Polygons"] for p in planes_out}, box,
                                                                     args.coincidence_offset)
    # MatchingRadius (SCHEMA): the identification's R of the chip manifest the extract was cut from (the process library's
    # radius, not a literal); the fabricated mesher derives its cross-plane snap distance 0.05 R from it
    out = {"Version": 1, "Name": args.window[0], "Box": {"X": [box[0], box[1]], "Y": [box[2], box[3]]},
           "MatchingRadius": radius,
           "Process": chip.get("Process", {"MetalThickness": 0.1, "Overetch": 0.05}),
           "Planes": [{k: v for k, v in p.items()} for p in planes_out],
           "Bumps": [{"Conductor": b["Conductor"], "Footprint": b["Footprint"]} for b in columns],
           "Vacuum": chip.get("Vacuum", {"Below": 0.0, "Above": 0.0}),
           "Terminals": [terminal_label] if terminal_label else [],
           "WindowPolygons": {"Chip": chip.get("Name"), "Mesh": str(data["mesh"]) if "mesh" in data else None,
                              "Extract": args.extract, "E0": args.e0, "Excitation": excitation, "TerminalChipConductor": terminal,
                              "OpenSetback": setback, "BridgeWidth": bridge_width, "Polygons": bookkeeping, "Bridges": bridges_out,
                              "CrossPlaneCoincidence": {k: v for k, v in verification["CrossPlaneCoincidence"].items() if k != "Pairs"},
                              "IntraPlaneClearanceMin": {p: verification["Planes"][p]["IntraPlaneClearance"]["Label"] for p in verification["Planes"]},
                              "IntraPlaneClearanceSearchRadius": CLEARANCE_SEARCH_RADIUS,
                              "BumpFootprints": [{k: v for k, v in b.items() if k != "Footprint"} for b in columns],
                              "BumpHeight": chip.get("BumpHeight"), "Warnings": warnings}}
    verification["Warnings"] = warnings
    verification["Passed"] = verification["Passed"] and not any("did not close" in w or "several conductors" in w or "lands on" in w
                                                               for w in warnings)
    return out, verification


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--triangles", required=True, help="npz of mesh_census.py --extract ... --nodes")
    parser.add_argument("--chip", required=True, help="chip description JSON (Planes, Bump, Exterior, Process, Vacuum)")
    parser.add_argument("--extract", required=True, help="window extract of window_extract.py")
    parser.add_argument("--e0", required=True, help="window_query result on the extract (Excitation)")
    parser.add_argument("--window", nargs=5, required=True, metavar=("NAME", "X0", "X1", "Y0", "Y1"))
    parser.add_argument("--bridge-width", type=float, default=None, help="metal bridge width along the wall (default 3 R)")
    parser.add_argument("--no-bridges", dest="bridges", action="store_false")
    parser.add_argument("--tolerance", type=float, default=1e-4, help="segment match tolerance (um)")
    parser.add_argument("--halo", type=float, default=60.0, help="triangles meeting the box grown by this halo are considered (um)")
    parser.add_argument("--coincidence-offset", type=float, default=0.5,
                        help="edges of the two planes within this plan offset are a cross-plane coincident run (um; decision 190 (c))")
    parser.add_argument("--output", required=True)
    parser.add_argument("--verification", default=None)
    args = parser.parse_args(argv)
    out, verification = export(args)
    with open(args.output, "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    if args.verification:
        with open(args.verification, "w") as fh:
            json.dump(verification, fh, indent=1)
    summary = {p: {k: v for k, v in rec.items() if k in ("MetalTriangles", "Components", "Polygons", "MatchedLength", "UnmatchedLength",
                                                          "UncutSegments", "Setback")} | {"Uncovered": len(rec["UncoveredSegments"]), "Bridges": len(rec["Bridges"])}
               for p, rec in verification["Planes"].items()}
    coincidence = {k: v for k, v in verification["CrossPlaneCoincidence"].items() if k != "Pairs"}
    print(json.dumps({"Window": args.window[0], "Passed": verification["Passed"], "Terminals": out["Terminals"], "Bumps": len(out["Bumps"]),
                      "Planes": summary, "CrossPlaneCoincidence": coincidence, "Warnings": verification["Warnings"][:10]}, indent=None))
    return 0 if verification["Passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
