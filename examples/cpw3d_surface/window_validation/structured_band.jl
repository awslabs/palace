# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Our own structured boundary-layer band (`band_mode = :own`, supervisor decisions 196 / 198;
# design: structured-band-20261002/DESIGN.md). Included by PolygonWindowMesh.jl.
#
# Gmsh's BoundaryLayer field takes one Thickness per curve set and terminates a layer only
# at a corner, so the per-point band cap of decision 191 (band <= 0.4 x the local facing
# distance, first rows unchanged) cannot be realised with it, and its extrusion fails where two
# fronts overlap (the S1p junction region). Here the band quads are built by this code and
# Gmsh only triangulates the remaining region of every partition:
#
#   * a column at every transfinite node of every metal curve of the partition's loops: nodes
#     p + h_k * scale * u, h_k = r (2^k - 1), k = 1..n (the loop is walked with the partition
#     on the LEFT: outer loops counter-clockwise, holes clockwise; u points inward);
#   * rows per 1D SEGMENT from the facing distance of that segment (the exact distance to every
#     other plan curve clipped to the half-plane on the band side; curves sharing an endpoint
#     and collinear continuations excluded; other bodies' corners count), applied to both end
#     columns of the segment; a SCALED column (mitre, inward, wall end) is further capped by
#     its LENGTH: h_k * scale <= 0.4 x the smaller facing distance of its two adjacent
#     segments (review M1: the mitre tip reaches sqrt 2 h along the diagonal, so two convex
#     corners facing each other diagonally at D would otherwise reach 1.13 D together); where
#     neighbouring columns differ in rows the excess rows of the taller column collapse to
#     triangles on the shorter column's top node (the band top is one edge per node pair, Gmsh
#     never sees the step);
#   * corners: a right turn (OUTWARD: the band wraps around a convex metal corner) up to the
#     fan threshold and every left turn (INWARD: a concave metal corner, a T / X junction of
#     the cross-plane snap) get the bisector column scaled by 1 / cos(turn / 2), so the row-k
#     node is exactly h_k from both edge lines — the recorded transmon generator listed no
#     FanPointsList and its first-layer heights (0.995-1.005 r) are consistent with this
#     column; a right turn above the threshold (compared with the angular tolerance
#     FAN_TURN_TOLERANCE_DEG, so an exact right angle and one whose 1e-9-rounded coordinates
#     turn by 90.0000000x deg are both mitred) gets a fan of FAN_COLUMNS columns; at an inward
#     corner of interior angle theta every column at arc distance s along the two adjacent
#     curves (the corner column: s = the smaller adjacent spacing) keeps h_k <= 0.5 s tan(theta
#     / 2) so neighbouring columns never cross (the HANDOFF's half-distance rule);
#   * a metal curve ending on the window wall: the end column runs ALONG the wall into the
#     partition (scale 1 / sin(theta), theta the partition's interior angle at the wall), the
#     wall as the second edge of the clearance rule;
#   * backstop: every band quad strictly convex, every band triangle positive, no two band
#     edges of the partition intersecting (grid-accelerated exact test), every band node
#     inside the box, every end column shorter than its wall curve — any failure is a
#     deterministic refusal naming the partition and the location;
#   * the remaining region (band tops + wall curves + end columns) is a fresh built-in-kernel
#     Gmsh model meshed with Algorithm 6 (transfinite 1 segment per band edge), its triangles
#     joined to the band triangles; band + region area = the partition's OCC mass within
#     REGION_AREA_TOLERANCE (relative).

const FAN_COLUMNS = 7
const DEFAULT_FAN_TURN_ANGLE_DEG = 90.0
# A turn fans only if it exceeds the threshold by more than this tolerance: right angles whose
# coordinates carry the writer's 1e-9 rounding turn by 90.0000000x deg and must stay mitres.
const FAN_TURN_TOLERANCE_DEG = 1.0e-6
# Above this turn the mitre column 1 / cos(turn / 2) would exceed 2 x the band: must be a fan.
# The limit bounds OUTWARD corners only; inward mitres (1 / cos(turn / 2)) and wall-end
# columns (1 / sin theta) scale without limit (geometrically forced), their LENGTH is capped
# by the facing distance and the maximum scale is recorded in the manifest.
const MAX_FAN_TURN_ANGLE_DEG = 120.0
# Band + region area versus the partition's OCC mass. The construction closes to ~1e-11; the
# transmon's exported box (1.5e-7 um outside its ground outline, merged by OCC) leaves 8e-11.
const REGION_AREA_TOLERANCE = 1.0e-9
const CORNER_CLEARANCE_FRACTION = 0.5
const COLLINEAR_TOLERANCE_UM = 1.0e-7
const HALF_PLANE_TOLERANCE_UM = 1.0e-9
const BAND_NODE_KEY_UM = 1.0e-7

struct PlanCurve
    tag::Int32
    a::Point2
    b::Point2
    points::NTuple{2, Int32}
    metal::Bool
end

function point_coordinates(tag::Int32)
    xyz = gmsh.model.get_value(0, tag, Float64[])
    return (xyz[1], xyz[2])
end

# Every straight curve of the fragmented plan with its end point tags and the metal flag.
function plan_curves(surfaces, metal_edge_curves)
    curves = PlanCurve[]
    for (_, tag) in unique(gmsh.model.get_boundary(surfaces, false, false, false))
        tag = abs(tag)
        gmsh.model.get_type(1, tag) == "Line" ||
            error("Plan curve $tag is not a straight line")
        points =
            [abs(p) for (_, p) in gmsh.model.get_boundary([(1, tag)], false, false, false)]
        length(points) == 2 || error("Plan curve $tag has $(length(points)) end points")
        push!(
            curves,
            PlanCurve(
                tag,
                point_coordinates(points[1]),
                point_coordinates(points[2]),
                (points[1], points[2]),
                tag in metal_edge_curves
            )
        )
    end
    sort!(curves; by=c -> c.tag)
    return curves
end

# Transfinite nodes of a metal curve, from points[1] to points[2]: m = ceil(L / t - 1e-6)
# segments (the relative guard keeps an exact multiple of t from gaining a segment by
# rounding; identical to the exporter's chord count on every recorded edge).
function curve_transfinite_nodes(curve::PlanCurve, tangential_um::Float64)
    length_um = point_distance(curve.a, curve.b)
    m = max(1, ceil(Int, length_um / tangential_um - 1.0e-6))
    return [
        (
            curve.a[1] + (curve.b[1] - curve.a[1]) * i / m,
            curve.a[2] + (curve.b[2] - curve.a[2]) * i / m
        ) for i = 0:m
    ]
end

# ---------------------------------------------------------------------------------------------
# Vertex column grading (D3 of the reference-quality lane, supervisor decision 406): the
# tangential analogue of the band rows. The vertex (corner) singularity of the MA / MS / SA
# layers is resolved by the band's t-spaced columns only, so at every PLAN VERTEX — an end
# point of a metal curve off the window wall where the incident metal curves are not one
# collinear pair (a corner of one or both planes, a T / X junction of the cross-plane snap) —
# the column stations along every incident curve follow the row ladder s_j = r (2^j - 1)
# from the vertex until the spacing reaches t, then the regular t spacing over the rest of the
# curve (both ends independently; a curve shorter than the ladders keeps half the last spacing
# on either side of its middle). The first station is the first s_j >= 2 r / tan(phi / 2),
# phi the smallest wedge angle at the vertex: on the inward side the clearance rule
# h_k <= 0.5 s tan(phi / 2) then keeps the first row at every graded column (a station closer
# to the vertex than the mitre's row-1 node, h_1 / tan(phi / 2) along the arm, would cross
# it), so a graded column at s_j carries j - 1 rows at a right angle and the band's quads stay
# convex. The stations are shared by both sides of the curve (the band is one plan). A joint
# of exactly two metal curves is a vertex only if it turns by at least `min_turn` (default
# DEFAULT_VERTEX_GRADING_MIN_TURN_DEG): the joints of a polyline arc (the device windows' CPW
# bends and loop ends turn by 3-16 deg per chord) are the curve they discretise, not corners
# (decision 121 / 122), while every corner class of the library (turns of 45-165 deg) is
# graded; a junction of three or more metal curves OF ONE PLANE always is, a plan crossing of
# the two planes' edges never (`plan_vertex_angles`).

const VERTEX_COLLINEAR_SIN = 1.0e-7
const VERTEX_WALL_TOLERANCE_UM = 1.0e-5
const DEFAULT_VERTEX_GRADING_MIN_TURN_DEG = 30.0

# Whether two outward unit directions at a point are one collinear pair (a curve split by an
# inserted point: turn 0) and, if not, the turn of their joint (pi - the wedge angle).
function joint_turn(u::Point2, v::Point2)
    cross = u[1] * v[2] - u[2] * v[1]
    dot = u[1] * v[1] + u[2] * v[2]
    abs(cross) <= VERTEX_COLLINEAR_SIN && dot < 0.0 && return 0.0
    return pi - acos(clamp(dot, -1.0, 1.0))
end

# The smallest wedge angle (rad) at every plan vertex, by point tag; a point that is no plan
# vertex is absent. A point is a vertex when, on SOME plane, the incident metal curves OF THAT
# PLANE (`planes_by_curve`: curve index -> plane indices; `nothing` = every metal curve on one
# plane) are three or more, or two turning by at least `min_turn` rad; a point on the window
# wall never is. With two planes a crossing of an L1 edge with an L2 edge in plan (four
# incident curves, two per plane, each pair collinear) is therefore NOT a vertex: the planes
# are apart in z and neither has a corner there; an L2 polygon corner snapped onto an L1 edge
# is one (L2's own two curves turn). The wedge angle is the smallest over ALL incident metal
# curves: the band's clearance rule concerns the plan's wedges, whichever plane.
function plan_vertex_angles(
    curves::Vector{PlanCurve},
    box,
    min_turn::Float64;
    planes_by_curve::Union{Nothing, Dict{Int, Vector{Int}}}=nothing
)
    directions = Dict{Int32, Vector{Point2}}()
    plane_directions = Dict{Int32, Dict{Int, Vector{Point2}}}()
    coordinates = Dict{Int32, Point2}()
    for (k, curve) in enumerate(curves)
        curve.metal || continue
        planes = planes_by_curve === nothing ? [1] : planes_by_curve[k]
        for (point, from, to) in
            ((curve.points[1], curve.a, curve.b), (curve.points[2], curve.b, curve.a))
            direction = unit((to[1] - from[1], to[2] - from[2]))
            push!(get!(directions, point, Point2[]), direction)
            by_plane = get!(plane_directions, point, Dict{Int, Vector{Point2}}())
            for plane in planes
                push!(get!(by_plane, plane, Point2[]), direction)
            end
            coordinates[point] = from
        end
    end
    on_wall(p) =
        abs(p[1] - box[1]) <= VERTEX_WALL_TOLERANCE_UM ||
        abs(p[1] - box[2]) <= VERTEX_WALL_TOLERANCE_UM ||
        abs(p[2] - box[3]) <= VERTEX_WALL_TOLERANCE_UM ||
        abs(p[2] - box[4]) <= VERTEX_WALL_TOLERANCE_UM
    angles = Dict{Int32, Float64}()
    for (point, incident) in directions
        on_wall(coordinates[point]) && continue
        length(incident) >= 2 || continue
        vertex = any(
            length(own) >= 3 ||
            (length(own) == 2 && joint_turn(own[1], own[2]) >= min_turn - 1.0e-12) for
            own in values(plane_directions[point])
        )
        vertex || continue
        bearings = sort([atan(d[2], d[1]) for d in incident])
        gaps = [bearings[i + 1] - bearings[i] for i = 1:(length(bearings) - 1)]
        push!(gaps, 2.0 * pi - (bearings[end] - bearings[1]))
        angles[point] = minimum(gaps)
    end
    return angles
end

# The planes a metal curve is a CONDUCTOR edge of: those on which the conductor differs across
# it. A bump footprint edge (bump membership differs, the conductors do not) has none: the
# bump is a metal column between the two grounds, its footprint corners are not corners of a
# plane's metal and belong to no corner class, so D3 does not grade toward them.
function metal_curve_planes(curves::Vector{PlanCurve}, class_by_surface::Dict)
    planes_by_curve = Dict{Int, Vector{Int}}()
    for (k, curve) in enumerate(curves)
        curve.metal || continue
        upward, _ = gmsh.model.get_adjacencies(1, curve.tag)
        owners = [
            class_by_surface[(Int32(2), Int32(s))] for
            s in upward if haskey(class_by_surface, (Int32(2), Int32(s)))
        ]
        length(owners) == 2 ||
            error("Metal curve $(curve.tag) bounds $(length(owners)) partitions")
        a, b = owners
        planes_by_curve[k] =
            [j for j in eachindex(a.conductors) if a.conductors[j] != b.conductors[j]]
    end
    return planes_by_curve
end

# Ladder stations (distances from the vertex) along a curve of length `length_um` toward a
# vertex of wedge angle `phi`: s_j = r (2^j - 1) from the first s_j >= 2 r / tan(phi / 2) while
# the spacing stays within t and the station leaves half its spacing to the curve's middle.
function vertex_ladder_stations(
    length_um::Float64,
    tangential_um::Float64,
    radial_um::Float64,
    phi::Float64;
    row_law::Symbol=:today
)
    stations = Float64[]
    first = 2.0 / tan(0.5 * phi)
    j = 1
    while (row_law == :nested ? 2.0^(j - 1) : 2.0^j - 1.0) < first - 1.0e-9
        j += 1
    end
    previous = 0.0
    while true
        s = row_law == :nested ? radial_um * 2.0^(j - 1) : radial_um * (2.0^j - 1.0)
        spacing = s - previous
        spacing <= tangential_um * (1.0 + 1.0e-6) || break
        s + 0.5 * spacing <= 0.5 * length_um || break
        push!(stations, s)
        previous = s
        j += 1
    end
    return stations
end

# The column stations of a metal curve with the vertex ladders at its ends (`phi_a` / `phi_b`
# the wedge angles at points[1] / points[2], NaN where the end is no plan vertex); a curve
# without a vertex end keeps the legacy transfinite nodes bit for bit.
function vertex_graded_curve_nodes(
    curve::PlanCurve,
    tangential_um::Float64,
    radial_um::Float64,
    phi_a::Float64,
    phi_b::Float64;
    row_law::Symbol=:today
)
    isnan(phi_a) && isnan(phi_b) && return curve_transfinite_nodes(curve, tangential_um), 0
    length_um = point_distance(curve.a, curve.b)
    ladder_a =
        isnan(phi_a) ? Float64[] :
        vertex_ladder_stations(length_um, tangential_um, radial_um, phi_a; row_law=row_law)
    ladder_b =
        isnan(phi_b) ? Float64[] :
        vertex_ladder_stations(length_um, tangential_um, radial_um, phi_b; row_law=row_law)
    start = isempty(ladder_a) ? 0.0 : ladder_a[end]
    stop = isempty(ladder_b) ? length_um : length_um - ladder_b[end]
    remaining = stop - start
    remaining > 0.0 || error("Vertex ladders overlap on plan curve $(curve.tag)")
    m = max(1, ceil(Int, remaining / tangential_um - 1.0e-6))
    distances = Float64[0.0]
    append!(distances, ladder_a)
    append!(distances, start + remaining * i / m for i = 1:(m - 1))
    append!(distances, length_um .- reverse(ladder_b))
    push!(distances, length_um)
    nodes = [
        (
            curve.a[1] + (curve.b[1] - curve.a[1]) * d / length_um,
            curve.a[2] + (curve.b[2] - curve.a[2]) * d / length_um
        ) for d in distances
    ]
    return nodes, length(ladder_a) + length(ladder_b)
end

# Rule B11 (lane bld-jgap, the junction-gap recipe): GAP-GRADED STATIONS. The B8 zones (`local_boxes`,
# (x0, y0, x1, y1, s) plan boxes over every gap narrower than 1 um, s = gap / 4) refine the Gmsh region
# only; B11 refines the band's column stations with them. The target spacing at a plan point p is
# h(p) = min(t, min_b (s_b + d_b(p))), d_b the distance from p to box b (0 inside; slope 1: about one
# doubling per station outside). Each station interval [P, Q] of a curve is kept, or, where the integral
# I = int_P^Q ds / h exceeds 1, split into n = ceil(I - 1e-6) parts at equal increments of I (midpoint
# rule on GAP_STATION_SAMPLES equal sub-steps: the same split read from either end). No station is
# removed; the first / last interval at a graded plan vertex is kept (its ladder rung and the clearance
# rule own it); a curve with I <= 1 on every interval keeps its nodes bit for bit.
const GAP_STATION_SAMPLES = 256

gap_box_distance(p, b::NTuple{5, Float64}) =
    hypot(max(b[1] - p[1], 0.0, p[1] - b[3]), max(b[2] - p[2], 0.0, p[2] - b[4]))

function gap_target_spacing(p, boxes, tangential_um::Float64)
    h = far_tau(p, tangential_um)   # far_law.jl: the far-mesh law's size (tangential_um where the law is off)
    for b in boxes
        h = min(h, b[5] + gap_box_distance(p, b))
    end
    return h
end

function gap_graded_curve_nodes(
    nodes::Vector,
    boxes,
    tangential_um::Float64;
    keep_first::Bool=false,
    keep_last::Bool=false
)
    m = GAP_STATION_SAMPLES
    out = [nodes[1]]
    last = length(nodes) - 1
    for i = 1:last
        P, Q = nodes[i], nodes[i + 1]
        if !((i == 1 && keep_first) || (i == last && keep_last))
            ds = point_distance(P, Q) / m
            w = [
                ds / gap_target_spacing(
                    P .+ (Q .- P) .* ((j - 0.5) / m),
                    boxes,
                    tangential_um
                ) for j = 1:m
            ]
            c = cumsum(w)
            n = max(1, ceil(Int, c[end] - 1.0e-6))
            for k = 1:(n - 1)
                target = c[end] * k / n
                j = searchsortedfirst(c, target)
                f = (j - 1 + (target - (j > 1 ? c[j - 1] : 0.0)) / w[j]) / m
                push!(out, (P[1] + (Q[1] - P[1]) * f, P[2] + (Q[2] - P[2]) * f))
            end
        end
        push!(out, Q)
    end
    return out
end

# A loop of a partition: vertex point tags and the curve (index into the plan curves) joining
# vertex i to vertex i + 1, walked with the partition's interior on the left.
struct PartitionLoop
    vertices::Vector{Int32}
    vertex_xy::Vector{Point2}
    curves::Vector{Int}
end

struct PartitionGeometry
    surface::Int32
    area::Float64
    loops::Vector{PartitionLoop} # the outer loop first
end

function partition_geometry(surface::Int32, curves::Vector{PlanCurve}, box)
    index_of = Dict(curve.tag => k for (k, curve) in enumerate(curves))
    members = [
        index_of[abs(tag)] for
        (_, tag) in unique(gmsh.model.get_boundary([(2, surface)], false, false, false))
    ]
    by_point = Dict{Int32, Vector{Int}}()
    for k in members, p in curves[k].points
        push!(get!(by_point, p, Int[]), k)
    end
    for (p, incident) in by_point
        length(incident) == 2 || error(
            "Partition $surface touches itself at point $p ($(point_coordinates(p))): " *
            "$(length(incident)) incident boundary curves"
        )
    end
    for k in members
        curves[k].metal ||
            on_box_wall(box, gmsh.model.get_bounding_box(1, curves[k].tag)) ||
            error(
                "Non-metal plan curve $(curves[k].tag) of partition $surface is off the wall"
            )
    end
    visited = Set{Int}()
    loops = PartitionLoop[]
    for start in members
        start in visited && continue
        vertices = Int32[]
        loop_curves = Int[]
        current, point = start, curves[start].points[1]
        while true
            push!(visited, current)
            push!(loop_curves, current)
            push!(vertices, point)
            c = curves[current]
            point = c.points[1] == point ? c.points[2] : c.points[1]
            next = only(filter(!=(current), by_point[point]))
            next == start && break
            current = next
        end
        push!(loops, PartitionLoop(vertices, point_coordinates.(vertices), loop_curves))
    end
    areas = [polygon_signed_area(loop.vertex_xy) for loop in loops]
    outer = argmax(abs.(areas))
    oriented = PartitionLoop[]
    for (k, loop) in enumerate(loops)
        want_ccw = k == outer
        if (areas[k] > 0.0) != want_ccw
            loop = PartitionLoop(
                reverse(loop.vertices),
                reverse(loop.vertex_xy),
                circshift(reverse(loop.curves), -1)
            )
        end
        k == outer ? pushfirst!(oriented, loop) : push!(oriented, loop)
    end
    return PartitionGeometry(surface, gmsh.model.occ.get_mass(2, surface), oriented)
end

# ---------------------------------------------------------------------------------------------
# Facing distance per 1D segment and side (review M1 / M2, per side m8).

function orient(a::Point2, b::Point2, c::Point2)
    return (b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1])
end

function segments_cross(a::Point2, b::Point2, c::Point2, d::Point2)
    d1, d2 = orient(c, d, a), orient(c, d, b)
    d3, d4 = orient(a, b, c), orient(a, b, d)
    return d1 * d2 < 0.0 && d3 * d4 < 0.0
end

function segment_segment_distance(a::Point2, b::Point2, c::Point2, d::Point2)
    segments_cross(a, b, c, d) && return 0.0
    return min(
        segment_projection(a, c, d)[1],
        segment_projection(b, c, d)[1],
        segment_projection(c, a, b)[1],
        segment_projection(d, a, b)[1]
    )
end

# The part of segment cd on the open side {x : (x - origin) . normal > tolerance}, or nothing.
function clip_to_half_plane(c::Point2, d::Point2, origin::Point2, normal::Point2)
    sc = (c[1] - origin[1]) * normal[1] + (c[2] - origin[2]) * normal[2]
    sd = (d[1] - origin[1]) * normal[1] + (d[2] - origin[2]) * normal[2]
    tolerance = HALF_PLANE_TOLERANCE_UM
    sc <= tolerance && sd <= tolerance && return nothing
    sc > tolerance && sd > tolerance && return (c, d)
    t = (tolerance - sc) / (sd - sc)
    x = (c[1] + t * (d[1] - c[1]), c[2] + t * (d[2] - c[2]))
    return sc > tolerance ? (c, x) : (x, d)
end

function line_distance(p::Point2, a::Point2, b::Point2)
    return abs(orient(a, b, p)) / point_distance(a, b)
end

"""
    segment_facing_distance(q1, q2, normal, curve, curves, reach) -> distance

Exact distance from the 1D segment `q1 q2` of `curve` to the nearest other plan curve (metal
of every plane and bump, or box wall) lying on the band side (the open half-plane of `normal`
through the segment). Curves sharing an end point with `curve` (corner-adjacent) and curves
collinear with it (continuations of the run) are excluded; everything else counts in full,
including other bodies' corners. Curves farther than `reach` (bounding boxes) are skipped.
"""
function segment_facing_distance(
    q1::Point2,
    q2::Point2,
    normal::Point2,
    curve::PlanCurve,
    curves::Vector{PlanCurve},
    reach::Float64
)
    best = Inf
    xmin, xmax = minmax(q1[1], q2[1])
    ymin, ymax = minmax(q1[2], q2[2])
    for other in curves
        other.tag == curve.tag && continue
        (other.points[1] in curve.points || other.points[2] in curve.points) && continue
        min(other.a[1], other.b[1]) > xmax + reach && continue
        max(other.a[1], other.b[1]) < xmin - reach && continue
        min(other.a[2], other.b[2]) > ymax + reach && continue
        max(other.a[2], other.b[2]) < ymin - reach && continue
        line_distance(other.a, curve.a, curve.b) <= COLLINEAR_TOLERANCE_UM &&
            line_distance(other.b, curve.a, curve.b) <= COLLINEAR_TOLERANCE_UM &&
            continue
        clipped = clip_to_half_plane(other.a, other.b, q1, normal)
        clipped === nothing && continue
        best = min(best, segment_segment_distance(q1, q2, clipped[1], clipped[2]))
    end
    return best
end

band_heights(radial_um::Float64, growth::Float64, rows::Int; row_law::Symbol=:today) =
    row_law == :nested ? [radial_um * growth^(k - 1) for k = 1:rows] :
    [radial_um * (growth^k - 1.0) / (growth - 1.0) for k = 1:rows]

# Largest row count whose height stays within `limit` (at least one row: the first row is
# never dropped; the caller counts the clamped columns and the backstop decides).
function rows_within(heights::Vector{Float64}, limit::Float64)
    rows = count(<=(limit), heights)
    return max(1, rows), rows == 0
end

# ---------------------------------------------------------------------------------------------
# Band construction per partition.

struct BandColumn
    base::Point2
    nodes::Vector{Point2}
end

mutable struct BandStatistics
    quads::Int
    collapse_triangles::Int
    fan_triangles::Int
    fans::Int
    mitre_corners::Int
    inward_corners::Int
    clearance_capped_columns::Int
    clearance_clamped_columns::Int
    scale_capped_columns::Int # scaled columns shortened by the length cap (M1)
    scale_clamped_columns::Int # scaled columns whose first row already exceeds the cap
    wall_end_columns::Int
    segments_below_2p5r::Int
    wall_end_extent_capped::Int # wall ends shortened by cap_wall_end_extent!
    quad_min_abs_sin::Float64
    triangle_min_angle_deg::Float64
    max_mitre_scale::Float64 # outward (mitre) corners: 1 / cos(turn / 2)
    max_inward_scale::Float64 # inward corners: 1 / cos(turn / 2)
    max_wall_end_scale::Float64 # wall ends: 1 / sin(theta)
    length_um_by_rows::Dict{Int, Float64}
end
BandStatistics() = BandStatistics(
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    1.0,
    180.0,
    1.0,
    1.0,
    1.0,
    Dict{Int, Float64}()
)

unit(v::Point2) = (h=hypot(v[1], v[2]); (v[1] / h, v[2] / h))
left_normal(t::Point2) = (-t[2], t[1])
rotate(v::Point2, angle::Float64) =
    (v[1] * cos(angle) - v[2] * sin(angle), v[1] * sin(angle) + v[2] * cos(angle))

# One metal chain of a loop: its base nodes in walking order (a closed chain repeats none),
# the curve of every segment, and the wall directions at the ends of an open chain.
struct MetalChain
    closed::Bool
    bases::Vector{Point2}
    segment_curve::Vector{Int} # curve index per segment (bases[i] -> bases[i + 1])
    corner::Vector{Bool} # base i is a joint between two curves
    wall_start::Union{Nothing, Point2} # unit direction along the wall into the partition
    wall_end::Union{Nothing, Point2}
    wall_start_vertex::Int32 # vertex tags of the chain ends (0 for a closed chain)
    wall_end_vertex::Int32
end

function loop_metal_chains(
    loop::PartitionLoop,
    curves::Vector{PlanCurve},
    nodes_by_curve::Dict{Int, Vector{Point2}}
)
    m = length(loop.curves)
    vertex_xy = loop.vertex_xy
    walked_nodes(i) = begin
        k = loop.curves[i]
        nodes = nodes_by_curve[k]
        curves[k].points[1] == loop.vertices[i] ? nodes : reverse(nodes)
    end
    is_metal = [curves[k].metal for k in loop.curves]
    chains = MetalChain[]
    if all(is_metal)
        bases = Point2[]
        segment_curve = Int[]
        corner = Bool[]
        for i = 1:m
            nodes = walked_nodes(i)
            for j = 1:(length(nodes) - 1)
                push!(bases, nodes[j])
                push!(segment_curve, loop.curves[i])
                push!(corner, j == 1)
            end
        end
        push!(
            chains,
            MetalChain(true, bases, segment_curve, corner, nothing, nothing, 0, 0)
        )
        return chains
    end
    any(is_metal) || return chains
    # Start right after a wall curve so every open chain is walked whole.
    first_wall = findfirst(!, is_metal)
    order = [mod1(first_wall + s, m) for s = 1:m]
    i = 1
    while i <= m
        if !is_metal[order[i]]
            i += 1
            continue
        end
        start = i
        while i <= m && is_metal[order[i]]
            i += 1
        end
        run = order[start:(i - 1)]
        bases = Point2[]
        segment_curve = Int[]
        corner = Bool[]
        for (r, c) in enumerate(run)
            nodes = walked_nodes(c)
            for j = 1:(length(nodes) - 1)
                push!(bases, nodes[j])
                push!(segment_curve, loop.curves[c])
                push!(corner, j == 1 && r > 1)
            end
            r == length(run) && push!(bases, nodes[end])
        end
        push!(corner, false)
        # Wall directions: at the start back along the preceding wall curve, at the end
        # forward along the following wall curve.
        start_vertex = run[1]
        previous_vertex = mod1(start_vertex - 1, m)
        end_vertex = mod1(run[end] + 1, m)
        next_vertex = mod1(end_vertex + 1, m)
        wall_start = unit((
            vertex_xy[previous_vertex][1] - vertex_xy[start_vertex][1],
            vertex_xy[previous_vertex][2] - vertex_xy[start_vertex][2]
        ))
        wall_end = unit((
            vertex_xy[next_vertex][1] - vertex_xy[end_vertex][1],
            vertex_xy[next_vertex][2] - vertex_xy[end_vertex][2]
        ))
        push!(
            chains,
            MetalChain(
                false,
                bases,
                segment_curve,
                corner,
                wall_start,
                wall_end,
                loop.vertices[start_vertex],
                loop.vertices[end_vertex]
            )
        )
    end
    return chains
end

# Rows per segment of a chain from the facing rule (both end columns of a segment), and the
# facing distance of every segment (the length cap of the scaled columns).
function chain_segment_rows(
    chain::MetalChain,
    curves::Vector{PlanCurve},
    heights::Vector{Float64},
    radial_um::Float64,
    statistics::BandStatistics;
    row_law::Symbol=:today
)
    rows_max = length(heights)
    growth = rows_max > 1 ? heights[2] / heights[1] : 2.0  # nested: the band's own growth (MINOR-3)
    reach = heights[end] / BAND_CAP_FRACTION + 1.0
    n_segments = length(chain.segment_curve)
    rows = Vector{Int}(undef, n_segments)
    distances = Vector{Float64}(undef, n_segments)
    for s = 1:n_segments
        q1 = chain.bases[s]
        q2 =
            chain.closed ? chain.bases[mod1(s + 1, length(chain.bases))] :
            chain.bases[s + 1]
        normal = left_normal(unit((q2[1] - q1[1], q2[2] - q1[2])))
        d = segment_facing_distance(
            q1,
            q2,
            normal,
            curves[chain.segment_curve[s]],
            curves,
            reach
        )
        rows[s] = band_cap_rows(d, radial_um, rows_max; row_law=row_law, growth=growth)
        distances[s] = d
        d < 2.5radial_um && (statistics.segments_below_2p5r += 1)
        statistics.length_um_by_rows[rows[s]] =
            get(statistics.length_um_by_rows, rows[s], 0.0) + point_distance(q1, q2)
    end
    return rows, distances
end

# THE WALL BOUND AT A WALL END (MINORS-OWED 162 (a)). In the graded sweep only the base line
# and the top line of a column span the box, so an end column (along the wall, scale
# 1 / sin(theta)) puts at the box's far z ONE wall cell from its base to its top, and the box's
# top and bottom faces hold the band's top edge from its top to the neighbouring column's top
# (an edge of the region triangle there). Where either, read on the points as the mesh file
# holds them (`written`: the writer's %.16g), is longer along x or y than the mesh gate
# WALL-EXTENT's own bar `bound` x (1 + WALL_EXTENT_MARGIN) (devcut.gates: the same margin), the
# gate refuses that mesh as it stands (a wall triangle holds the pair), so no mesh the gate
# passes moves; then the end column
# keeps the most rows m whose cell base..node m and whose band cell with the neighbouring
# column (base, node m, the neighbour's base and top) lie within `bound` along x and along y;
# its rows above m collapse onto its top node as a capped column's do. No such m: one row
# (the gate decides). Returns the columns capped.
const WALL_EXTENT_MARGIN = 1.0e-6  # devcut.gates.WALL_EXTENT_MARGIN (the gate's margin, one bar)

written(v::Float64) = parse(Float64, @sprintf("%.16g", v))  # as the msh2 writer prints it
written(p::Point2) = (written(p[1]), written(p[2]))

axis_extent(points) = max(
    maximum(p[1] for p in points) - minimum(p[1] for p in points),
    maximum(p[2] for p in points) - minimum(p[2] for p in points)
)

function cap_wall_end_extent!(
    columns::Vector{BandColumn},
    node_rows::Vector{Int},
    bound::Float64
)
    capped, n_columns = 0, length(columns)
    for (c, neighbour, i) in ((1, 2, 1), (n_columns, n_columns - 1, length(node_rows)))
        column, other = columns[c], columns[neighbour]
        top = written(column.nodes[end])
        far = max(
            axis_extent((written(column.base), top)),
            axis_extent((top, written(other.nodes[end])))
        )
        far > bound * (1.0 + WALL_EXTENT_MARGIN) || continue
        fits(m) =
            axis_extent((column.base, column.nodes[m])) <= bound &&
            axis_extent((column.base, column.nodes[m], other.base, other.nodes[end])) <= bound
        m = something(findlast(fits, 1:(length(column.nodes) - 1)), 1)
        m < length(column.nodes) || continue
        columns[c] = BandColumn(column.base, column.nodes[1:m])
        node_rows[i] = m
        capped += 1
    end
    return capped
end

# Columns of a chain (corners, fans, wall ends, the clearance caps, the length cap of the
# scaled columns) and the per-column rows.
function chain_columns(
    chain::MetalChain,
    segment_rows::Vector{Int},
    segment_distances::Vector{Float64},
    heights::Vector{Float64},
    fan_turn::Float64,
    statistics::BandStatistics;
    wall_end_extent_um::Float64=NaN  # cap_wall_end_extent!'s bound; NaN: off
)
    n = length(chain.bases)
    n_segments = length(chain.segment_curve)
    segment_direction(s) = begin
        q1 = chain.bases[s]
        q2 = chain.closed ? chain.bases[mod1(s + 1, n)] : chain.bases[s + 1]
        unit((q2[1] - q1[1], q2[2] - q1[2]))
    end
    spacing(s) = begin
        q1 = chain.bases[s]
        q2 = chain.closed ? chain.bases[mod1(s + 1, n)] : chain.bases[s + 1]
        point_distance(q1, q2)
    end
    # Node rows: the minimum of the adjacent segments; node facing distance likewise (the
    # length cap of a scaled column).
    node_rows = Vector{Int}(undef, n)
    node_distance = Vector{Float64}(undef, n)
    for i = 1:n
        before = chain.closed ? mod1(i - 1, n) : i - 1
        after = chain.closed ? i : (i <= n_segments ? i : 0)
        adjacent = filter(>=(1), (before, after))
        node_rows[i] = minimum(segment_rows[s] for s in adjacent)
        node_distance[i] = minimum(segment_distances[s] for s in adjacent)
    end
    # Clearance caps along the two curves adjacent to every inward corner and wall end:
    # h_k <= 0.5 s tan(theta / 2) at arc distance s from the corner.
    function apply_clearance!(
        i_corner,
        theta,
        spacing_at_corner,
        backward_curve,
        forward_curve
    )
        limit_at(s) = CORNER_CLEARANCE_FRACTION * s * tan(theta / 2)
        cap!(i, s) = begin
            rows, clamped = rows_within(heights, limit_at(s))
            if rows < node_rows[i]
                node_rows[i] = rows
                statistics.clearance_capped_columns += 1
            end
            clamped && (statistics.clearance_clamped_columns += 1)
        end
        cap!(i_corner, spacing_at_corner)
        # Backward along the preceding curve, forward along the following curve, while the
        # bound can still bind.
        for (direction, wanted) in ((-1, backward_curve), (1, forward_curve))
            wanted === nothing && continue
            s_arc, i, steps = 0.0, i_corner, 0
            while steps < n
                segment = direction == 1 ? i : (chain.closed ? mod1(i - 1, n) : i - 1)
                (1 <= segment <= n_segments) || break
                chain.segment_curve[segment] == wanted || break
                j = chain.closed ? mod1(i + direction, n) : i + direction
                (1 <= j <= n) || break
                s_arc += spacing(segment)
                limit_at(s_arc) >= heights[end] && break
                cap!(j, s_arc)
                i, steps = j, steps + 1
            end
        end
    end
    turns = zeros(n)
    for i = 1:n
        chain.corner[i] || continue
        before = chain.closed ? mod1(i - 1, n) : i - 1
        t1, t2 = segment_direction(before), segment_direction(i)
        turns[i] = atan(t1[1] * t2[2] - t1[2] * t2[1], t1[1] * t2[1] + t1[2] * t2[2])
        if turns[i] > 0.0
            statistics.inward_corners += 1
            apply_clearance!(
                i,
                pi - turns[i],
                min(spacing(before), spacing(i)),
                chain.segment_curve[before],
                chain.segment_curve[i]
            )
        end
    end
    if !chain.closed
        for (i, wall, segment) in
            ((1, chain.wall_start, 1), (n, chain.wall_end, n_segments))
            t = segment_direction(segment)
            i == 1 || (t = (-t[1], -t[2])) # the metal direction away from the wall end
            theta = acos(clamp(t[1] * wall[1] + t[2] * wall[2], -1.0, 1.0))
            apply_clearance!(
                i,
                theta,
                spacing(segment),
                i == 1 ? nothing : chain.segment_curve[segment],
                i == 1 ? chain.segment_curve[segment] : nothing
            )
            statistics.wall_end_columns += 1
        end
    end
    # Columns. A scaled column (scale > 1: mitre, inward, wall end) is capped by its LENGTH,
    # h_k * scale <= BAND_CAP_FRACTION x the node's facing distance (review M1), so the whole
    # band over a segment stays within 0.4 x that segment's facing distance.
    columns = BandColumn[]
    column_node = Int[] # chain base index of every column
    cap_scaled!(i, scale) = begin
        scale > 1.0 || return nothing
        rows, clamped =
            rows_within(heights .* scale, BAND_CAP_FRACTION * node_distance[i])
        if rows < node_rows[i]
            node_rows[i] = rows
            statistics.scale_capped_columns += 1
        end
        clamped && (statistics.scale_clamped_columns += 1)
        return nothing
    end
    push_column!(i, u, scale) = begin
        p = chain.bases[i]
        push!(
            columns,
            BandColumn(
                p,
                [
                    (p[1] + h * scale * u[1], p[2] + h * scale * u[2]) for
                    h in heights[1:node_rows[i]]
                ]
            )
        )
        push!(column_node, i)
    end
    for i = 1:n
        if !chain.closed && (i == 1 || i == n)
            segment = i == 1 ? 1 : n_segments
            wall = i == 1 ? chain.wall_start : chain.wall_end
            t = segment_direction(segment)
            i == 1 || (t = (-t[1], -t[2]))
            sin_theta = abs(t[1] * wall[2] - t[2] * wall[1])
            sin_theta > 1.0e-9 ||
                error("Metal curve at $(chain.bases[i]) runs along the window wall")
            statistics.max_wall_end_scale =
                max(statistics.max_wall_end_scale, 1.0 / sin_theta)
            cap_scaled!(i, 1.0 / sin_theta)
            push_column!(i, wall, 1.0 / sin_theta)
            continue
        end
        before = chain.closed ? mod1(i - 1, n) : i - 1
        t1, t2 = segment_direction(before), segment_direction(i)
        n1, n2 = left_normal(t1), left_normal(t2)
        turn = turns[i]
        if turn < -(fan_turn + deg2rad(FAN_TURN_TOLERANCE_DEG))
            statistics.fans += 1
            for j = 0:(FAN_COLUMNS - 1)
                push_column!(i, rotate(n1, turn * j / (FAN_COLUMNS - 1)), 1.0)
            end
        else
            scale = 1.0 / cos(turn / 2)
            if chain.corner[i] && turn < 0.0
                statistics.mitre_corners += 1
                statistics.max_mitre_scale = max(statistics.max_mitre_scale, scale)
            elseif turn > 0.0
                statistics.max_inward_scale = max(statistics.max_inward_scale, scale)
            end
            cap_scaled!(i, scale)
            push_column!(i, unit((n1[1] + n2[1], n1[2] + n2[2])), scale)
        end
    end
    if !chain.closed && !isnan(wall_end_extent_um)
        statistics.wall_end_extent_capped +=
            cap_wall_end_extent!(columns, node_rows, wall_end_extent_um)
    end
    return columns, column_node, node_rows
end

function quad_min_abs_sin(a::Point2, b::Point2, c::Point2, d::Point2)
    best = 1.0
    corners = (a, b, c, d)
    for i = 1:4
        p, q, s = corners[mod1(i - 1, 4)], corners[i], corners[mod1(i + 1, 4)]
        u = unit((p[1] - q[1], p[2] - q[2]))
        v = unit((s[1] - q[1], s[2] - q[2]))
        best = min(best, abs(u[1] * v[2] - u[2] * v[1]))
    end
    return best
end

function triangle_min_angle_deg(a::Point2, b::Point2, c::Point2)
    best = 180.0
    corners = (a, b, c)
    for i = 1:3
        p, q, s = corners[mod1(i - 1, 3)], corners[i], corners[mod1(i + 1, 3)]
        u = unit((p[1] - q[1], p[2] - q[2]))
        v = unit((s[1] - q[1], s[2] - q[2]))
        best = min(best, acosd(clamp(u[1] * v[1] + u[2] * v[2], -1.0, 1.0)))
    end
    return best
end

# Elements between two consecutive columns (CCW), with the convexity / positivity checks.
function push_band_elements!(
    triangles::Vector{NTuple{3, Point2}},
    left::BandColumn,
    right::BandColumn,
    statistics::BandStatistics,
    where::String
)
    function push_triangle!(a, b, c, kind)
        orient(a, b, c) > 0.0 ||
            error("Band $kind triangle at $a is not positive ($where); the fronts collide")
        statistics.triangle_min_angle_deg =
            min(statistics.triangle_min_angle_deg, triangle_min_angle_deg(a, b, c))
        return push!(triangles, (a, b, c))
    end
    function push_quad!(a, b, c, d)
        (
            orient(a, b, c) > 0.0 &&
            orient(b, c, d) > 0.0 &&
            orient(c, d, a) > 0.0 &&
            orient(d, a, b) > 0.0
        ) || error(
            "Band quad at $a is not strictly convex ($where); the fronts collide " *
            "(quad $a, $b, $c, $d)"
        )
        statistics.quad_min_abs_sin =
            min(statistics.quad_min_abs_sin, quad_min_abs_sin(a, b, c, d))
        statistics.quads += 1
        return push!(triangles, (a, b, c), (a, c, d))
    end
    L, R = left.nodes, right.nodes
    if left.base == right.base
        # Fan sector: row 1 is a triangle on the corner, rows >= 2 quads.
        length(L) == length(R) || error("Fan columns with different rows ($where)")
        push_triangle!(left.base, R[1], L[1], "fan")
        statistics.fan_triangles += 1
        for k = 2:length(L)
            push_quad!(L[k - 1], R[k - 1], R[k], L[k])
        end
        return nothing
    end
    m = min(length(L), length(R))
    push_quad!(left.base, right.base, R[1], L[1])
    for k = 2:m
        push_quad!(L[k - 1], R[k - 1], R[k], L[k])
    end
    for k = (m + 1):length(L)
        push_triangle!(L[k - 1], R[m], L[k], "collapse")
        statistics.collapse_triangles += 1
    end
    for k = (m + 1):length(R)
        push_triangle!(R[k - 1], R[k], L[m], "collapse")
        statistics.collapse_triangles += 1
    end
    return nothing
end

# Exact segment intersection incl. touching (an end point on the other segment's interior).
# `collinear_roundoff` (P10b-3 rule BAND-ROUNDOFF; default false = the signs alone, as
# recorded): two edges cross only if each one's end points lie off the other's line by more
# than the on-segment bound below (the round-off of `orient`); a pair collinear to that
# bound is judged by the on-segment test alone (a disjoint collinear pair is no collision).
function segments_touch(
    a::Point2,
    b::Point2,
    c::Point2,
    d::Point2;
    collinear_roundoff::Bool=false
)
    scale = max(point_distance(a, b), point_distance(c, d))
    tolerance = 1.0e-9 * scale
    off(p, u, v) = abs(orient(u, v, p)) > tolerance * point_distance(u, v)
    segments_cross(a, b, c, d) &&
        (
            !collinear_roundoff ||
            (off(a, c, d) && off(b, c, d) && off(c, a, b) && off(d, a, b))
        ) &&
        return true
    on(p, u, v) = begin
        abs(orient(u, v, p)) <= tolerance * point_distance(u, v) || return false
        t =
            ((p[1] - u[1]) * (v[1] - u[1]) + (p[2] - u[2]) * (v[2] - u[2])) /
            point_distance(u, v)^2
        return -1.0e-9 < t < 1.0 + 1.0e-9
    end
    return on(a, c, d) || on(b, c, d) || on(c, a, b) || on(d, a, b)
end

# Backstop: no two band edges of the partition (not sharing a node) intersect or touch.
function check_band_collisions(
    triangles::Vector{NTuple{3, Point2}},
    cell::Float64,
    where::String;
    collinear_roundoff::Bool=false
)
    index_of = Dict{NTuple{2, Int64}, Int}()
    xy = Point2[]
    key(p) = (round(Int64, p[1] / BAND_NODE_KEY_UM), round(Int64, p[2] / BAND_NODE_KEY_UM))
    node(p) = get!(index_of, key(p)) do
        push!(xy, p)
        return length(xy)
    end
    edges = Set{Tuple{Int, Int}}()
    for (a, b, c) in triangles
        i, j, k = node(a), node(b), node(c)
        push!(edges, minmax(i, j), minmax(j, k), minmax(k, i))
    end
    edge_list = collect(edges)
    grid = Dict{Tuple{Int64, Int64}, Vector{Int}}()
    for (e, (i, j)) in enumerate(edge_list)
        p, q = xy[i], xy[j]
        for cx = floor(Int64, min(p[1], q[1]) / cell):floor(Int64, max(p[1], q[1]) / cell),
            cy = floor(Int64, min(p[2], q[2]) / cell):floor(Int64, max(p[2], q[2]) / cell)

            push!(get!(grid, (cx, cy), Int[]), e)
        end
    end
    for members in values(grid)
        for u = 1:length(members), v = (u + 1):length(members)
            e, f = members[u], members[v]
            i, j = edge_list[e]
            k, l = edge_list[f]
            (i == k || i == l || j == k || j == l) && continue
            segments_touch(
                xy[i],
                xy[j],
                xy[k],
                xy[l];
                collinear_roundoff=collinear_roundoff
            ) && error(
                "Band collision in $where: edge $(xy[i]) - $(xy[j]) meets edge " *
                "$(xy[k]) - $(xy[l])"
            )
        end
    end
    return length(edge_list)
end

# ---------------------------------------------------------------------------------------------
# The remaining region of a partition: band tops, end columns and wall curves, meshed by Gmsh.

struct RegionEdge
    a::Point2
    b::Point2
    transfinite::Bool # a band edge (1 segment) or a wall curve (Gmsh's size)
end

function region_loop_edges(
    loop::PartitionLoop,
    chains::Vector{MetalChain},
    chain_tops::Vector{Vector{Point2}},
    curves::Vector{PlanCurve}
)
    m = length(loop.curves)
    vertex_xy = loop.vertex_xy
    is_metal = [curves[k].metal for k in loop.curves]
    edges = RegionEdge[]
    if all(is_metal)
        length(chains) == 1 || error("A closed metal loop must carry one chain")
        top = chain_tops[1]
        for i in eachindex(top)
            push!(edges, RegionEdge(top[i], top[mod1(i + 1, length(top))], true))
        end
        return edges
    end
    # Replacement of a metal end vertex by its end column's top (on the wall).
    end_top = Dict{Int32, Point2}()
    for (chain, top) in zip(chains, chain_tops)
        end_top[chain.wall_start_vertex] = top[1]
        end_top[chain.wall_end_vertex] = top[end]
    end
    chain_by_start = Dict(chain.wall_start_vertex => c for (c, chain) in enumerate(chains))
    first_wall = findfirst(!, is_metal)
    order = [mod1(first_wall + s, m) for s = 1:m]
    k = 1
    while k <= m
        i = order[k]
        v, w = loop.vertices[i], loop.vertices[mod1(i + 1, m)]
        if is_metal[i]
            c = get(chain_by_start, v, 0)
            c > 0 || error("Metal chain start not found at vertex $v")
            top = chain_tops[c]
            for j = 1:(length(top) - 1)
                push!(edges, RegionEdge(top[j], top[j + 1], true))
            end
            # Skip the chain's remaining curves.
            while k <= m && is_metal[order[k]]
                k += 1
            end
            continue
        end
        # A straight wall run: consecutive collinear wall curves (the wall is fragmented by
        # the other plane's wall vertices, which carry no metal) between two metal ends or box
        # corners become ONE region edge, so an end column may span several fragments.
        run_start = i
        direction = unit((
            vertex_xy[mod1(i + 1, m)][1] - vertex_xy[i][1],
            vertex_xy[mod1(i + 1, m)][2] - vertex_xy[i][2]
        ))
        while k < m
            next_index = order[k + 1]
            is_metal[next_index] && break
            haskey(end_top, loop.vertices[next_index]) && break
            next_direction = unit((
                vertex_xy[mod1(next_index + 1, m)][1] - vertex_xy[next_index][1],
                vertex_xy[mod1(next_index + 1, m)][2] - vertex_xy[next_index][2]
            ))
            abs(direction[1] * next_direction[2] - direction[2] * next_direction[1]) <=
            1.0e-9 || break
            k += 1
            i = next_index
        end
        w = loop.vertices[mod1(i + 1, m)]
        p = get(end_top, v, vertex_xy[run_start])
        q = get(end_top, w, vertex_xy[mod1(i + 1, m)])
        remaining = (q[1] - p[1]) * direction[1] + (q[2] - p[2]) * direction[2]
        remaining > 1.0e-9 || error(
            "Band end columns overlap along the wall run $(vertex_xy[run_start]) - " *
            "$(vertex_xy[mod1(i + 1, m)]) (remaining $remaining um)"
        )
        push!(edges, RegionEdge(p, q, false))
        k += 1
    end
    return edges
end

# mesher-v6 (E6 round 3): the plan size field of a partition's Gmsh region (beyond the band).
#   grading_size_um: the size on the band tops (the station size t; 0 = no grading, the tensor
#     sweep); it grows with the distance to the band tops at REGION_GRADING_SLOPE (record);
#   size_at_R_um (the h-twin; NaN = the grading of record): the size grows linearly from
#     grading_size_um on the band tops to size_at_R_um at band_to_R_um from them (the matching
#     radius R from the metal edge of an uncapped band) and on at REGION_GRADING_SLOPE beyond;
#     the band (r, t) is unchanged;
#   local_boxes (rule B8, the port-local refinement): (x0, y0, x1, y1, size) plan boxes in which
#     the size is at most `size`, growing at REGION_GRADING_SLOPE outside them (a Gmsh Box field
#     each, the minimum with the grading);
#   size_max_um (P10BC-R100): the largest size of the field (REGION_MESH_SIZE_MAX_UM, or the
#     builder's cap of the wall's in-plane extent below it).
struct RegionSizing
    grading_size_um::Float64
    size_at_R_um::Float64
    band_to_R_um::Float64
    local_boxes::Vector{NTuple{5, Float64}}
    size_max_um::Float64
end
RegionSizing(grading_size_um::Float64) =
    RegionSizing(grading_size_um, NaN, NaN, NTuple{5, Float64}[], REGION_MESH_SIZE_MAX_UM)

function region_size_field!(
    transfinite::Vector{Int32},
    sizing::RegionSizing;
    far_bins::Dict{Int, Vector{Int32}}=Dict{Int, Vector{Int32}}()   # far_law.jl far_bin: the band-top edges by bin
)
    field = gmsh.model.mesh.field
    graded = 0
    if sizing.grading_size_um > 0.0 && !isempty(transfinite)
        distance = field.add("Distance")
        field.set_numbers(distance, "CurvesList", transfinite)
        field.set_number(distance, "Sampling", REGION_GRADING_DISTANCE_SAMPLING)
        threshold = field.add("Threshold")
        field.set_number(threshold, "InField", distance)
        if isnan(sizing.size_at_R_um)
            field.set_number(threshold, "SizeMin", sizing.grading_size_um)
            field.set_number(threshold, "SizeMax", sizing.size_max_um)
            field.set_number(threshold, "DistMin", 0.0)
            field.set_number(
                threshold,
                "DistMax",
                (sizing.size_max_um - sizing.grading_size_um) / REGION_GRADING_SLOPE
            )
            graded = threshold
            if any(j -> j > 0, keys(far_bins))   # the far-mesh law: a band-top edge starts the region at its own size
                bin_fields = Float64[]
                for j in sort(collect(keys(far_bins)))
                    size_j = j == 0 ? sizing.grading_size_um :
                             far_bin_size(j, sizing.grading_size_um, sizing.size_max_um)
                    distance_j = field.add("Distance")
                    field.set_numbers(distance_j, "CurvesList", far_bins[j])
                    field.set_number(distance_j, "Sampling", REGION_GRADING_DISTANCE_SAMPLING)
                    threshold_j = field.add("Threshold")
                    field.set_number(threshold_j, "InField", distance_j)
                    field.set_number(threshold_j, "SizeMin", size_j)
                    field.set_number(threshold_j, "SizeMax", sizing.size_max_um)
                    field.set_number(threshold_j, "DistMin", 0.0)
                    field.set_number(
                        threshold_j,
                        "DistMax",
                        max((sizing.size_max_um - size_j) / REGION_GRADING_SLOPE, 1.0e-6)
                    )
                    push!(bin_fields, Float64(threshold_j))
                end
                graded = field.add("Min")
                field.set_numbers(graded, "FieldsList", bin_fields)
            end
        else
            h, d = sizing.size_at_R_um, sizing.band_to_R_um
            d > 0.0 && h > 0.0 ||
                error("size_at_R needs a band thinner than R and a size > 0")
            field.set_number(threshold, "SizeMin", sizing.grading_size_um)
            field.set_number(threshold, "SizeMax", h)
            field.set_number(threshold, "DistMin", 0.0)
            field.set_number(threshold, "DistMax", d)
            beyond = field.add("Threshold")
            field.set_number(beyond, "InField", distance)
            field.set_number(beyond, "SizeMin", h)
            field.set_number(beyond, "SizeMax", sizing.size_max_um)
            field.set_number(beyond, "DistMin", d)
            field.set_number(
                beyond,
                "DistMax",
                d + (sizing.size_max_um - h) / REGION_GRADING_SLOPE
            )
            graded = field.add("MathEval")
            field.set_string(graded, "F", "F$(threshold) + F$(beyond) - $(repr(h))")
        end
    end
    if isempty(sizing.local_boxes)
        graded > 0 && field.set_as_background_mesh(graded)
        return nothing
    end
    fields = graded > 0 ? [Float64(graded)] : Float64[]
    for (x0, y0, x1, y1, s) in sizing.local_boxes
        box = field.add("Box")
        field.set_number(box, "VIn", s)
        field.set_number(box, "VOut", sizing.size_max_um)
        field.set_number(box, "XMin", x0)
        field.set_number(box, "XMax", x1)
        field.set_number(box, "YMin", y0)
        field.set_number(box, "YMax", y1)
        field.set_number(box, "ZMin", -1.0)
        field.set_number(box, "ZMax", 1.0)
        field.set_number(
            box,
            "Thickness",
            (sizing.size_max_um - s) / REGION_GRADING_SLOPE
        )
        push!(fields, Float64(box))
    end
    minimum_field = field.add("Min")
    field.set_numbers(minimum_field, "FieldsList", fields)
    field.set_as_background_mesh(minimum_field)
    return nothing
end

function mesh_region(
    partition::PartitionGeometry,
    loops_edges::Vector{Vector{RegionEdge}},
    class::Int,
    raw_triangles::Vector{Tuple{NTuple{3, Point2}, Int}},
    plan_model::String,
    sizing::RegionSizing
)
    gmsh.model.add("region_$(partition.surface)")
    geo = gmsh.model.geo
    point_tag = Dict{NTuple{2, Int64}, Int32}()
    key(p) = (round(Int64, p[1] / BAND_NODE_KEY_UM), round(Int64, p[2] / BAND_NODE_KEY_UM))
    point(p) = get!(point_tag, key(p)) do
        return geo.add_point(p[1], p[2], 0.0)
    end
    transfinite = Int32[]
    far_bins = Dict{Int, Vector{Int32}}()   # far_law.jl: the band-top edges by size bin (the law only)
    loop_tags = Int32[]
    region_area = 0.0
    for edges in loops_edges
        lines = Int32[]
        for edge in edges
            a, b = point(edge.a), point(edge.b)
            a != b || error(
                "Degenerate region edge at $(edge.a) of partition $(partition.surface)"
            )
            line = geo.add_line(a, b)
            push!(lines, line)
            edge.transfinite && push!(transfinite, line)
            edge.transfinite && far_law_on() &&
                push!(get!(far_bins, far_bin(edge.a, edge.b, sizing.grading_size_um), Int32[]), line)
            region_area += 0.5 * (edge.a[1] * edge.b[2] - edge.b[1] * edge.a[2])
        end
        push!(loop_tags, geo.add_curve_loop(lines))
    end
    region_area > 0.0 || error(
        "Partition $(partition.surface): the band leaves no region (signed area $region_area)"
    )
    surface = geo.add_plane_surface(loop_tags)
    geo.synchronize()
    for line in transfinite
        gmsh.model.mesh.set_transfinite_curve(line, 2)
    end
    # Region size grading (the graded sweep's plan, supervisor decision 275): the region's mesh
    # size is `sizing.grading_size_um` on the band tops and grows with the distance to them at
    # the slope REGION_GRADING_SLOPE up to the region size, so the plan triangles next to the
    # band are the band's own station size instead of the region size (a Gmsh Threshold field
    # on the distance to the transfinite band-top lines). Off (0) in the tensor sweep: its plan
    # is the recorded family's. mesher-v6 (E6 round 3): `sizing.size_at_R_um` (the h-twin) and
    # `sizing.local_boxes` (rule B8) change the field; with neither the field is the one above.
    region_size_field!(transfinite, sizing; far_bins=far_bins)
    gmsh.model.mesh.generate(2)
    node_tags, node_coordinates, _ = gmsh.model.mesh.get_nodes()
    coordinate_by_tag = Dict{UInt64, Point2}()
    for (index, tag) in enumerate(node_tags)
        coordinate_by_tag[tag] =
            (node_coordinates[3index - 2], node_coordinates[3index - 1])
    end
    area = 0.0
    element_types, _, nodes_by_type = gmsh.model.mesh.get_elements(2, surface)
    for (element_type, element_nodes) in zip(element_types, nodes_by_type)
        _, dimension, _, node_count, _, primary =
            gmsh.model.mesh.get_element_properties(element_type)
        dimension == 2 || continue
        primary in (3, 4) || error("Expected triangular or quadrilateral region elements")
        for offset = 0:node_count:(length(element_nodes) - node_count)
            corners = [coordinate_by_tag[element_nodes[offset + i]] for i = 1:primary]
            split =
                primary == 3 ? ((corners[1], corners[2], corners[3]),) :
                ((corners[1], corners[2], corners[3]), (corners[1], corners[3], corners[4]))
            for triangle in split
                area += triangle_area(triangle...)
                push!(raw_triangles, (triangle, class))
            end
        end
    end
    gmsh.model.remove()
    gmsh.model.set_current(plan_model)
    return area, region_area
end

"""
    mesh_partition_band(partition, curves, nodes_by_curve, heights, radial_um, fan_turn,
                        box, class, raw_triangles, statistics, plan_model, collision_cell_um,
                        chains_out, sizing) -> (band area, region area, minimum rows, band triangles)

Build the structured band of one partition (its own elements), refuse collisions, mesh the
remaining region with Gmsh (graded from `sizing.grading_size_um` at the band tops when > 0),
append every triangle (band and region) to `raw_triangles` with
the partition's class, record every chain's columns in `chains_out` (closed flag, class,
columns; the graded sweep's input), and check band + region = the OCC area.
"""
function mesh_partition_band(
    partition::PartitionGeometry,
    curves::Vector{PlanCurve},
    nodes_by_curve::Dict{Int, Vector{Point2}},
    heights::Vector{Float64},
    radial_um::Float64,
    fan_turn::Float64,
    box,
    class::Int,
    raw_triangles::Vector{Tuple{NTuple{3, Point2}, Int}},
    statistics::BandStatistics,
    plan_model::String,
    collision_cell_um::Float64,
    chains_out::Vector{Tuple{Bool, Int, Vector{BandColumn}}},
    sizing::RegionSizing;
    collinear_roundoff::Bool=false,
    row_law::Symbol=:today,
    wall_end_extent_um::Float64=NaN  # chain_columns' wall-end bound; NaN: off
)
    where = "partition $(partition.surface)"
    band = NTuple{3, Point2}[]
    loops_edges = Vector{RegionEdge}[]
    minimum_rows = length(heights)
    for loop in partition.loops
        chains = loop_metal_chains(loop, curves, nodes_by_curve)
        tops = Vector{Point2}[]
        for chain in chains
            segment_rows, segment_distances =
                chain_segment_rows(chain, curves, heights, radial_um, statistics; row_law=row_law)
            columns, _, node_rows = chain_columns(
                chain,
                segment_rows,
                segment_distances,
                heights,
                fan_turn,
                statistics;
                wall_end_extent_um=wall_end_extent_um
            )
            minimum_rows = min(minimum_rows, minimum(node_rows))
            for c = 1:(length(columns) - 1)
                push_band_elements!(band, columns[c], columns[c + 1], statistics, where)
            end
            chain.closed &&
                push_band_elements!(band, columns[end], columns[1], statistics, where)
            push!(tops, [column.nodes[end] for column in columns])
            push!(chains_out, (chain.closed, class, columns))
        end
        push!(loops_edges, region_loop_edges(loop, chains, tops, curves))
    end
    for (a, b, c) in band, p in (a, b, c)
        (
            box[1] - 1.0e-9 <= p[1] <= box[2] + 1.0e-9 &&
            box[3] - 1.0e-9 <= p[2] <= box[4] + 1.0e-9
        ) || error("Band node $p of $where lies outside the box")
    end
    isempty(band) || check_band_collisions(
        band,
        collision_cell_um,
        where;
        collinear_roundoff=collinear_roundoff
    )
    band_area = sum(triangle_area(t...) for t in band; init=0.0)
    for triangle in band
        push!(raw_triangles, (triangle, class))
    end
    region_mesh_area, region_polygon_area =
        mesh_region(partition, loops_edges, class, raw_triangles, plan_model, sizing)
    total = band_area + region_mesh_area
    abs(total - partition.area) <= REGION_AREA_TOLERANCE * max(1.0, partition.area) ||
        error(
            "$where: band $band_area + region $region_mesh_area (polygon $region_polygon_area) " *
            "= $total differs from the OCC area $(partition.area)"
        )
    return band_area, region_mesh_area, minimum_rows, length(band)
end
include("far_law.jl")   # the far recipe's stations along a metal curve (none of it acts in today's recipe)
