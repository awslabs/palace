<!-- Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved. -->

<!-- SPDX-License-Identifier: Apache-2.0 -->

# Polygon-set input of the fabricated window mesher (`Version` 1)

The input of `mesh_polygon_window.jl` (read by `PolygonWindowMesh.read_polygon_set`): one JSON
object describing a validation window in plan view. Lane W (window extraction) writes it; the
mesher builds the fabricated three-dimensional mesh from it. Lane W owns the geometry decisions
that happen BEFORE this file (the window box, the clipping of the chip's metal at the box,
termination of cut traces, which bodies are terminals, bump halos); the mesher only refuses
inconsistent input.

## Units and coordinates

  - Micrometres everywhere (lengths, coordinates, z).
  - Plan coordinates `[x, y]` are absolute chip coordinates (the identification manifest's).
  - z is the chip normal: `SurfaceZ` of a plane is the substrate surface of that plane's chip;
    a plane facing `up` has its substrate below `SurfaceZ` and its metal in
    `[SurfaceZ, SurfaceZ + MetalThickness]`; a plane facing `down` (the flip-chip L2) has its
    substrate above `SurfaceZ` and its metal in `[SurfaceZ - MetalThickness, SurfaceZ]`.

## Top-level fields

| field            | type                                        | required                                                                | meaning                                                                                                                                                                                                                                                                      |
|:---------------- |:------------------------------------------- |:----------------------------------------------------------------------- |:---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Version`        | integer                                     | no (default 1)                                                          | schema version; only 1 is accepted                                                                                                                                                                                                                                           |
| `Name`           | string                                      | no (default `window`)                                                   | the window name (manifest, Gmsh model name)                                                                                                                                                                                                                                  |
| `Box`            | `{"X": [x0, x1], "Y": [y0, y1]}`            | yes                                                                     | the plan rectangle of the truncated box, `x0 < x1`, `y0 < y1`; every polygon must lie inside it (vertices may lie ON the wall; a polygon leaving the box is refused)                                                                                                         |
| `Process`        | `{"MetalThickness": 0.1, "Overetch": 0.05}` | no (defaults shown)                                                     | metal thickness and overetch recess of the exposed substrate, both planes                                                                                                                                                                                                    |
| `Planes`         | array of 1 or 2 plane objects               | yes                                                                     | the metal levels (below)                                                                                                                                                                                                                                                     |
| `Bumps`          | array of bump objects                       | no (default none)                                                       | excluded metal columns between the two planes (below); need two planes                                                                                                                                                                                                       |
| `Vacuum`         | `{"Below": b, "Above": a}`                  | no (default 0 / 0)                                                      | vacuum beyond the outermost substrate backsides (0 = the backside is the box wall, homogeneous Neumann; > 0 = the backside is a `substrate_backside` face against vacuum). A single `up` plane needs `Above` > the metal thickness (the transmon: `Below` 475, `Above` 1000) |
| `Terminals`      | array of strings                            | no (default: every non-ground label sorted)                             | the attribute order of the terminals; must list every non-`ground` conductor label exactly once                                                                                                                                                                              |
| `MatchingRadius` | number                                      | with two planes (unless the mesher is run with `--cross-plane-snap-um`) | the identification's matching radius R (um, e.g. 1.9); sets the cross-plane snap distance delta = 0.05 R (below)                                                                                                                                                             |

## Plane object

| field                | type                     | required           | meaning                                                                                                                                                                 |
|:-------------------- |:------------------------ |:------------------ |:----------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Name`               | string                   | yes                | e.g. `L1`, `L2` (used in the manifest's per-plane statistics)                                                                                                           |
| `SurfaceZ`           | number                   | yes                | substrate surface z                                                                                                                                                     |
| `Facing`             | `"up"` or `"down"`       | yes                | see units / coordinates; with two planes the lower one must face `up` and the upper one `down`, and their `SurfaceZ` must differ by more than twice the metal thickness |
| `SubstrateThickness` | number                   | yes                | thickness of this plane's substrate (its backside is at `SurfaceZ -/+ SubstrateThickness` for `up` / `down`)                                                            |
| `Polygons`           | array of polygon objects | yes (at least one) | the metal footprint of this plane                                                                                                                                       |

## Polygon object (a metal body of one plane)

| field       | type                   | required            | meaning                                                                                                                                                                                                                                                                                                                                           |
|:----------- |:---------------------- |:------------------- |:------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Conductor` | string                 | yes                 | conductor label: `ground` is the shared ground (every plane, every bump; attributes 4 / 5); every other label is a terminal with its own metal-air / metal-substrate attribute pair (7 / 8, 10 / 11, ...). The same label on two planes or in several polygons is ONE conductor (e.g. an L1 ground and an L2 ground, or a body that a bump joins) |
| `Outer`     | `[[x, y], ...]`        | yes (>= 3 vertices) | the outer loop, straight edges, not self-intersecting, the last vertex is NOT repeated                                                                                                                                                                                                                                                            |
| `Holes`     | `[[[x, y], ...], ...]` | no (default none)   | hole loops (>= 3 vertices each), strictly inside the outer loop, pairwise disjoint; the metal is `Outer` minus the holes                                                                                                                                                                                                                          |

Rules:

  - Loop orientation is free (either winding for `Outer` and for every hole): the mesher
    orients every loop counterclockwise itself before passing it to Gmsh OCC (which expects
    the hole wires in the OUTER wire's orientation). Do not rely on a winding convention.
  - Curved metal edges are polygonised by the writer at (or below) the tangent target t that
    the mesh will be generated with (the transmon export uses the transfinite chords at t = 5):
    every polygon edge becomes a transfinite curve of `ceil(length / t - 1e-6)` segments, so a
    chord longer than t is subdivided and a chord shorter than t stays one segment; the
    relative guard 1e-6 keeps an edge whose length is an exact multiple of t (within the
    writer's rounding) from gaining a segment by floating-point rounding (identical to
    `ceil(length / t)` on every recorded transmon edge: 7,104 perimeter edges).
  - The band cap (`PolygonWindowMesh.jl`, decision 191): at every point of a metal edge the
    boundary-layer band is at most 0.4 x the distance to the nearest facing plan curve (metal
    of any plane or bump, or the box wall) on that side of the edge; the first rows are kept
    and the outer rows dropped. Guarantee (`structured_band.jl`): every band element over a 1D
    segment lies within 0.4 d of that segment on its band side, d the segment's facing
    distance — the straight columns by the row rule, the scaled columns (mitre, inward, wall
    end) by the LENGTH cap h_k x scale <= 0.4 x the smaller facing distance of the two adjacent
    segments, fans (scale 1) by the corner's rows — so two fronts that see each other can never
    meet (0.4 + 0.4 < 1), whatever their corner geometry (two convex corners facing diagonally
    included). The exception is the first row, which is never dropped: a writer feature closer
    than 2.5 r x the column's scale to a facing edge (r = the first-layer height; 2.5 r = 0.025 um
    at r10, 0.125 um at r50 for straight columns; a scaled first row is r x scale long, so the
    collision window scales with it: up to 2.83 r for two facing right-angle mitres, 5 r at the
    120-deg mitre limit, r x 3.47 / 4.61 for the inward / wall-end columns of the production
    sets) cannot be meshed and is refused by the mesher's collision check with its location (the
    backstop checks every band edge regardless). The finely polygonised chords of a small
    convex loop (chord shorter than ~3.2 um at r10, ~3.9 um at r50) cap the band inside that
    loop, because the next-but-one chord counts as a facing front.
  - Polygons of one plane must not overlap (a shared edge between two bodies is also refused:
    two conductors must not touch). Polygons of different planes may overlap freely (that is the
    flip-chip stack).
  - Metal that reaches the window wall is represented by vertices ON the wall (a ground plane
    `Outer` equal to the box rectangle with holes is the common case). Edges lying on the wall
    are not metal edges (no boundary layer; the wall is `exterior_boundary`, attribute 3). A
    metal vertex ON the wall must carry an edge ALONG the wall: a polygon that only touches the
    wall at a vertex (a wedge whose two edges both leave the wall, gap on either side of the
    vertex along the wall) makes the gap partition touch itself at that vertex (four boundary
    curves at one point), which the mesher refuses ("Partition ... touches itself at point
    ..."). Clip such a polygon so that a wall run of positive length remains, or keep it off
    the wall.
  - Every polygon must lie inside the box (clip at the box BEFORE writing; the mesher refuses a
    polygon that leaves the plan rectangle).
  - Cross-plane reconciliation (supervisor decision on the S1p trial): edges of the two planes
    that are nominally coincident in plan (aligned ground edges, the rounded corners of both
    chips) usually arrive with different vertex samplings and produce sliver partitions. The
    mesher snaps every vertex of the UPPER plane within delta = 0.05 x `MatchingRadius`
    (0.095 um at R = 1.9, the identification's joint-noise resolution; cross-plane edges are
    separated vertically by the chip gap, so smaller plan offsets are physically irrelevant)
    onto the lower plane (vertices first, then segments; ties by
    coordinates) and inserts the cross vertices on both chains, so coincident runs become
    identical point sequences; the lower plane's geometry never moves. Within ONE plane
    nothing is snapped: two polygons closer than delta (a sub-delta slot, touching metal) are
    REFUSED — the writer must resolve them. Scope of that same-plane check: it tests every
    vertex of one polygon against the segments of every OTHER polygon of the same plane (and
    only for two-plane sets, where delta is defined); a sub-delta strip between a polygon's
    outer loop and its own hole, self-proximity within one loop, or a single-plane set are
    NOT checked here — such features reach the mesher's band construction, where fronts
    closer than 2.5 r x the column's scale collide and are refused with their location (see
    the band cap above).
    The manifest records the moved vertices, the maximum displacement, the inserted vertices
    and the coincident run length (`cross_plane_reconciliation`): the reference differs from
    the (unreconciled) thin geometry by at most delta on those runs.
  - Window-cut sliver rules (supervisor decision 306; the stage-2 C1 / C3 windows): the
    extraction cuts the chip polygons at the box walls, so chip-mesh nodes sit within delta of
    the walls and of the other plane's chains. (1) A vertex is inserted into at most ONE segment
    per loop (the nearest; never into a loop it already belongs to) — a vertex within delta of
    two consecutive segments near their shared corner would otherwise appear twice (the C3
    spike P, B, P). (2) A segment on a box wall (a window-cut line) is never bent: it takes only
    vertices lying on the wall, and a vertex on a wall snaps only along that wall (the C1 case:
    a chip node 15 nm below the wall bent the other plane's wall segment into a 2 r x 1.5 r
    notch partition). (3) Every reconciled loop is cleaned: consecutive vertices within the
    plan-node identity quantum (1e-6 um, the mesher's coordinate welding tolerance) are merged,
    spikes collapsed; a loop that still visits a point twice is refused with the point. The
    counts are recorded under `cross_plane_reconciliation.window_cut_sliver_rules`
    (`wall_constrained_snaps`, `wall_insertions_refused`, `single_segment_insertions`,
    `merged_consecutive_vertices`, `collapsed_spikes`); all zero on S1p / C2p, whose outputs
    are unchanged.

## Bump object

| field       | type            | required              | meaning                                                                                                                                                            |
|:----------- |:--------------- |:--------------------- |:------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `Conductor` | string          | no (default `ground`) | the conductor of the column (and thus of the bodies it joins on both planes)                                                                                       |
| `Footprint` | `[[x, y], ...]` | yes (>= 3 vertices)   | the plan footprint; it must lie on metal of the SAME conductor on both planes (a footprint not on metal of both planes is refused) and footprints must not overlap |

The bump is an excluded metal column from the L1 metal top (`SurfaceZ_1 + MetalThickness`) to the
L2 metal bottom (`SurfaceZ_2 - MetalThickness`); its sidewall is a metal-air face of its
conductor. The bump height is therefore implied by the two planes (no `Height` field).

## Example

```json
{"Version": 1, "Name": "S1p",
 "Box": {"X": [290.0, 765.0], "Y": [-200.0, 80.0]},
 "Process": {"MetalThickness": 0.1, "Overetch": 0.05},
 "Planes": [
   {"Name": "L1", "SurfaceZ": 0.0, "Facing": "up", "SubstrateThickness": 525.0,
    "Polygons": [{"Conductor": "ground",
                  "Outer": [[290.0, -200.0], [765.0, -200.0], [765.0, 80.0], [290.0, 80.0]],
                  "Holes": [[[300.0, -10.0], [400.0, -10.0], [400.0, 10.0], [300.0, 10.0]]]},
                 {"Conductor": "trace_l1",
                  "Outer": [[300.0, -2.0], [400.0, -2.0], [400.0, 2.0], [300.0, 2.0]]}]},
   {"Name": "L2", "SurfaceZ": 4.8, "Facing": "down", "SubstrateThickness": 300.0,
    "Polygons": [{"Conductor": "ground",
                  "Outer": [[290.0, -200.0], [765.0, -200.0], [765.0, 80.0], [290.0, 80.0]],
                  "Holes": [[[500.0, -10.0], [600.0, -10.0], [600.0, 10.0], [500.0, 10.0]]]},
                 {"Conductor": "island_331",
                  "Outer": [[500.0, -2.0], [600.0, -2.0], [600.0, 2.0], [500.0, 2.0]]}]}],
 "Bumps": [{"Conductor": "ground",
            "Footprint": [[541.5, -191.2], [561.5, -191.2], [561.5, -171.2], [541.5, -171.2]]}],
 "Vacuum": {"Below": 0.0, "Above": 0.0},
 "Terminals": ["trace_l1", "island_331"]}
```

The resulting attribute table is written to the manifest (`OUT.json`, key `attributes`): 3D 1
substrate / 2 vacuum; 2D 3 `exterior_boundary`, 4 / 5 `ground_air` / `ground_substrate`,
6 `substrate_air`, 7 / 8 `trace_l1_air` / `_substrate`, 9 `substrate_backside`, 10 / 11
`island_331_air` / `_substrate`.

## Sweep mode (not part of the input)

The same polygon set is meshed by either sweep of `mesh_polygon_window.jl`: the default tensor
sweep (every plan triangle through every z level, the recorded reference family) or the graded
cross-section sweep (`--sweep graded [--alpha A] [--beta B] [--region-grading on|off] [--region-ring on|off]`, USER decision 263; the M3 defaults of decision 275 both on), which
keeps the plan band, the z levels, the attribute table and the surface areas / volumes of the
tensor sweep and changes the volume discretisation and, with the region grading, the Gmsh
region's plan size next to the band (see the README). The manifest records the mode (`sweep`),
`band.region_grading` (`false`, or the size at the band = t, the region size, the slope and the
distance over which the size grows) and, for the graded sweep, `graded_sweep` with the
dimensionless `alpha` (default 1: row k's z spacing at least alpha x its width) and `beta`
(default 3: row k ends beta h_k beyond the faces of the fabricated step), the stacks, the gap
midpoint (two planes), `cross_sections` (one entry per set of planes a chain's edges belong to:
the plane names, the step faces, the row ranges, the capped columns' top list sizes and node
counts, chains / columns / capped columns / fan sectors, cross-section nodes / triangles per
line pair), `region_ring` and `region_ring_plan_nodes`, `region_z_grading` (`false`, or the first-cell
widths, the growth and the stack's levels; decision 276 option (ii), off by default), the cell
counts by kind (swept cells,
strip / collapse prisms, plain / hanging region prisms; `region_hanging_node_incidences` counts
a hanging node once per region prism it hangs on) and the analytic volume per material the mesh
is checked against. The sweep mode never changes what the writer has to emit.

## Step-face z-grading and vertex column grading (not part of the input)

Two recorded mesher options of the reference-quality lane (supervisor decisions 406 (1), 411 /
412; documented at the branch's merge, decision 525), both defaulting to the recorded family so
the stored S2.1 reference meshes are reproduced byte for byte:

- `--step-face-z-grading legacy|mirrored` (D1; default `legacy`): `mirrored` adds the band row
  heights r (2^k - 1) as plain z levels beyond BOTH faces of every plane's fabricated step
  (metal top plus r, 3r, 7r, ...; trench bottom minus r, 3r, 7r, ...) while they stay strictly
  inside the first fixed offset cell beyond that face, inside the plane's substrate and, with two
  planes, on the plane's own side of the gap midpoint; `legacy` leaves the first cell beyond
  each face at the fixed offset (50 nm). The graded sweep thins these levels like any level.
- `--vertex-column-grading on|off` (D3; default `off`; own structured band only) with
  `--vertex-grading-min-turn-deg A` (default 30): the band's column stations along every metal
  curve follow the row ladder s_j = r (2^j - 1) from every plan vertex of that curve (a joint
  turning by at least A degrees, or a junction of three or more metal curves, decided per plane:
  a plan crossing of one plane's edge with the other plane's is not a vertex, nor is a bump
  footprint corner) until the spacing reaches t; the first station is the first s_j >= 2 r /
  tan(phi / 2) for the vertex's smallest wedge angle phi. Not adopted for the references
  (decision 412 (1)).

The manifest (`OUT.json`) records them with three additive keys: `step_face_z_grading`
(`"legacy"` or `"mirrored"`) and `step_face_z_levels_um` (the added levels, `[]` under `legacy`)
in every manifest, and `band.vertex_column_grading` in the own structured band's record
(`false`, or `min_turn_deg`, `vertices`, `graded_curve_ends`, `ladder_stations`,
`min_wedge_angle_deg` and the `first_station_rule`).
## mesher-v3 keys (lane pocketref, decision 2359 (A), ruling 2361; both optional, absent = mesher-v2's output byte for byte)

| field      | type | meaning |
|:---------- |:---- |:------- |
| `Cavities` | array of `{"Plane": name, "Depth": d, "Polygons": [{"Outer": [[x, y], ...], "Holes": [...]}], "Source": {...}}` | etched pockets in the substrate of an `up`-facing plane (one entry per plane): vacuum for `SurfaceZ - Depth < z < SurfaceZ - Overetch` inside the polygons (`Overetch < Depth < SubstrateThickness`); polygons inside the `Box` (vertices may lie on it), never over that plane's metal, a bump, a port quad or another cavity (refused). The floor (horizontal substrate-vacuum faces at `SurfaceZ - Depth`) is attribute 11458 `pocket_floor_<plane>`, the walls (the other substrate-vacuum faces below the trench bottom, every node on the outline) 11459 `pocket_wall_<plane>`; the rest of the plane keeps 6 `substrate_air`. The outline is a band curve without a fabricated step (as a port quad's sides) with the graded cross-section of the cavity's plane; the floor level is an interface of every graded stack. The manifest's `cavities` lists the tagged floor / wall areas against the polygons' area and the outline length (off the box wall) x (Depth - Overetch) (refused beyond 1e-9 relative). Needs `--band-mode own`. |
| `Exterior` | `{"EndsAttribute": 11460}` | the two z-end faces of the box get 11460 `exterior_ends` instead of 3 `exterior_boundary` (another value is refused) |

The three numbers are fixed (ruling 2361 (3): the lowest triple unused as an attribute or an entry index in the chip lane's
and block 1's configs and in the meshes). Tests: `julia --project=. test_cavity_key.jl`.

## mesher-v4 key (lane pocketref, decision 2365 (A); optional, absent = mesher-v3's output byte for byte)

| field      | type | meaning |
|:---------- |:---- |:------- |
| `Vacuum.SlabLevels` | `{"Count": n, "FirstInterval": h1}` (n an integer >= 1, h1 > 0 um; no other sub-key) | n z levels inside EVERY vacuum slab beyond a substrate backside (the backside to the box end beyond it), at the offsets h1 (1 + r + ... + r^(k-1)), k = 1..n, from the backside (rounded to 1e-3 um), the ratio r >= 1 solved so that the n + 1 intervals fill the slab exactly; each level is an interface of every graded stack (kept in every column). Refused: a slab thinner than (n + 1) h1; a key without a slab; a slab that would hold any other level. The manifest records them (`vacuum_slab_levels`). |

Without the key a `Vacuum` slab is ONE z interval (mesher-v2 / v3). The far field's energy enters every participation's
denominator, so a thick reference with 5,000-um slabs grades them (review pocketref-tools-r2359 MAJOR-1).
Tests: `julia --project=. test_slab_levels_key.jl`.

## The union's keys and keywords (lane idv2-p10b1; every one optional, absent = the meshes before the union byte for byte)

The input keys `Ports` (a junction port's square, rendered only with `port_faces`) and `LocalSizes` (rule B8:
`{"Plane", "Box": [x0, y0, x1, y1], "Size"}` plan size boxes over the narrow gaps) are read by `read_port_faces` and
`read_local_boxes` and passed as keywords. A plane with no polygon inside the box is accepted (a bare plane; before the
union it was refused). Keywords of `mesh_polygon_window` (not part of the input):

| keyword | off | meaning |
|:------- |:--- |:------- |
| `port_faces`, `local_boxes`, `size_at_R_um` | empty, empty, NaN | the port faces; B8's boxes in the Gmsh region's size field; the region's plan size at the matching radius |
| `vertex_column_z_ratio`, `vertex_ladder_um` | NaN, NaN | rule F3 (graded_sweep.jl `chain_far_row`): rows beyond the far row span the box where a capped column's plan cell is small in both directions; the vertex ladder's first rung (NaN = the radial size) |
| `gap_stations` | false | rule B11 (structured_band.jl `gap_graded_curve_nodes`): the band's column stations follow h = min(t, min_b (s_b + d_b)) over the B8 boxes; needs `band_mode` own |

Tests: `test_keywords_absent.jl` (every keyword absent or off = the pinned meshes, `pinned_mesh_sha256.jl`),
`test_chain_far_row.jl`, `test_gap_stations.jl`, `test_bare_plane.jl`, `test_pocket_covers_window.jl`.
