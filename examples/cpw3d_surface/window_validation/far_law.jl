# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
#
# THE FAR RECIPE'S STATIONS ALONG A METAL CURVE (the surface-response library's far recipe; included at the
# end of structured_band.jl). Today's recipe never reaches this file: with no cure ends and no law every curve takes
# vertex_graded_curve_nodes' stations, bit for bit.
#
# THE CUT'S CURE. Palace gives each quadrature point of an interface element to its nearest ownership segment: where an
# owned stretch of a model ends inside a metal curve at a place that is no station, one column of the band is split by its
# quadrature points and the stored response depends on where the stations fall. THE CURE: every end of an owned stretch
# that lies inside a metal curve of the own plane (within CURE_TOL_UM, the bound of the readings' rounding below) is a
# station. In the curve's
# middle part (between its vertex ladders) each end is a break and each piece takes today's rule (ceil(length / t) equal
# intervals); inside a vertex ladder an end is one more rung unless a station lies within CURE_TOL_UM; an end at the
# curve's end point is a node already; an end so near an end point that its station would fold the band's first row
# there makes none (THE CURE AT A JOINT, below). CURE_ENDS[] = the plan points of the ends for the plan mesh in hand (empty:
# today's stations); CURE_RECORD[] counts the stations made and the shortest interval the cure made, beside a rung it
# inserted or in the middle part (devcut/mesher.jl sets and reads both around each mesh).
const CURE_ENDS = Ref{Vector{Tuple{Float64, Float64}}}(Tuple{Float64, Float64}[])
# THE CURE'S TOLERANCE, DERIVED FROM THE ROUNDINGS: an end and the vertices of the plane's metal edges are readings of the
# device mapped into the cut's frame and rounded to the snap's quantum q = PLAN_SNAP_UM, each coordinate at most q / 2 off.
# An end lies at most q / sqrt 2 off its true point; an edge between two snapped vertices at most q / sqrt 2 off its true
# line anywhere between them; a vertex the window makes on that outline (the box's clip, a crossing of the union) and
# rounds to q (devcut/window.py ring) adds at most q / sqrt 2. So an end lies within 3 q / sqrt 2 of its own edge, where no
# rule moved that edge (B10's ramp of a small step, B7's cleaning, the cross-plane reconciliation): such an end is
# unmatched, makes no station and is listed in build.json's far.cure. The window's simplify (1e-9 um) and the ownership
# file's 9 decimals stay three orders below q.
const PLAN_SNAP_UM = 1.0e-6   # devcut/localdev.py SNAP_UM
const CURE_TOL_UM = 3.0 * PLAN_SNAP_UM / sqrt(2.0)
const CURE_ZERO = (cuts=0, in_ladder=0, shortest_um=Inf, folds=())
const CURE_RECORD = Ref{Any}(CURE_ZERO)
# THE CURE AT A JOINT (the fold form). At a joint J of two metal curves the band's chain turns by tau on the side of the
# partition between them (wedge w = pi - tau); its column at J runs along the normals' bisector scaled 1 / cos(tau / 2)
# (chain_columns: every joint of a chain is a corner), so the top of its first row (height r, never dropped: rows_within)
# lies r tan(tau / 2) = r / tan(w / 2) along the curve from J. A station at s from J tops its column at s: the first-row
# quad between the two columns is strictly convex only if s > r / tan(w / 2) (push_band_elements! refuses it otherwise:
# 'not strictly convex; the fronts collide'). The vertex ladder keeps its first rung at s_1 >= 2 r / tan(phi / 2) with
# phi <= w (vertex_ladder_stations), twice the bound or more: only the cure can put a station inside it. So an end at
# s <= r / tan(w / 2) from an end point of its curve makes NO station: it is recorded unmatched with that end point and its
# distance (CURE_RECORD[].folds). w is the smaller of the curve's two side wedges at J whose neighbouring curve is metal
# (a side ending at a non-metal curve, a wall end, takes no bound); r is the first row of the attempt the mesh's level is
# made from (the model's base or its retry: CURE_FOLD_R_UM, the job's 19th token, where it is not the ladder's r, as at a
# finer level of a class whose ladder is not held): ONE ANSWER AN END AT EVERY LEVEL OF A MODEL, by the base's bound.
# A FURTHER STATED LIMIT (no form of its own): at a curve's end on the window wall the column runs along the wall scaled
# 1 / sin(theta) (structured_band.jl, an open chain's end; theta the wall's angle to the curve on the band's side), its
# first-row top r / tan(theta) along the curve: an end at s <= r / tan(theta) from an oblique wall end (theta < 90
# degrees) folds the band's first row too. The cure takes no bound there: the end makes a station and the band mesher
# refuses the model by its own words (NO-MESH). A two-chip plan of 2,125 models holds no such end.
const CURE_SIDE_WEDGES = Ref(Dict{Tuple{Int32, Int32}, Float64}())   # (curve tag, end point tag) => w (rad), w < pi
const CURE_FOLD_R_UM = Ref(NaN)   # the attempt's r for the fold (devcut/mesher.jl sets it each job); NaN: the ladder's r
cure_fold_um(curve, k::Int, radial_um::Float64) =
    (w = get(CURE_SIDE_WEDGES[], (curve.tag, curve.points[k]), NaN);
     isnan(w) ? -Inf : (isnan(CURE_FOLD_R_UM[]) ? radial_um : CURE_FOLD_R_UM[]) / tan(0.5 * w))
# CURE_SIDE_WEDGES of a plan's curves (every curve, metal or not, by its end point tags): around each point the curves'
# bearings in order; for a metal curve the gap to its neighbour on each side whose neighbour is metal; the smaller kept
function cure_side_wedges(curves)
    around = Dict{Int32, Vector{Tuple{Float64, Int}}}()
    for (k, c) in enumerate(curves), (point, from, to) in ((c.points[1], c.a, c.b), (c.points[2], c.b, c.a))
        push!(get!(around, point, Tuple{Float64, Int}[]), (atan(to[2] - from[2], to[1] - from[1]), k))
    end
    wedges = Dict{Tuple{Int32, Int32}, Float64}()
    for (point, incident) in around
        n = length(incident)
        n >= 2 || continue
        sort!(incident)
        for i = 1:n
            k = incident[i][2]
            curves[k].metal || continue
            w = Inf
            for (j, gap) in ((mod1(i + 1, n), mod(incident[mod1(i + 1, n)][1] - incident[i][1], 2pi)),
                             (mod1(i - 1, n), mod(incident[i][1] - incident[mod1(i - 1, n)][1], 2pi)))
                curves[incident[j][2]].metal && gap > 0.0 && (w = min(w, gap))
            end
            w < pi && (wedges[(curves[k].tag, point)] = w)
        end
    end
    return wedges
end
# the cure's ends inside a metal curve: their distances from its point a, sorted (an end within CURE_TOL_UM of the curve's
# line, more than CURE_TOL_UM from both end points: an end at an end point is a node already), and the ends that lie
# within the fold bound of an end point (cure_fold_um), for which no station is made: (x, y, the end point's x, y, the
# end's distance from it, the bound)
function cure_cuts(curve, length_um::Float64, radial_um::Float64)
    ux, uy = (curve.b[1] - curve.a[1]) / length_um, (curve.b[2] - curve.a[2]) / length_um
    fold_a, fold_b = cure_fold_um(curve, 1, radial_um), cure_fold_um(curve, 2, radial_um)
    cuts = Float64[]
    folded = NTuple{6, Float64}[]
    for p in CURE_ENDS[]
        dx, dy = p[1] - curve.a[1], p[2] - curve.a[2]
        s = dx * ux + dy * uy
        (abs(dx * uy - dy * ux) <= CURE_TOL_UM && CURE_TOL_UM < s < length_um - CURE_TOL_UM) || continue
        if s <= fold_a || length_um - s <= fold_b
            at_a = s <= fold_a && (length_um - s > fold_b || s <= length_um - s)   # the nearer end point whose bound holds
            v, d, f = at_a ? (curve.a, s, fold_a) : (curve.b, length_um - s, fold_b)
            push!(folded, (p[1], p[2], v[1], v[2], d, f))
        else
            push!(cuts, s)
        end
    end
    return sort!(cuts), folded
end
function cure_curve_nodes(curve, tangential_um::Float64, radial_um::Float64, phi_a::Float64, phi_b::Float64;
                          row_law::Symbol=:today)
    nodes, nl = vertex_graded_curve_nodes(curve, tangential_um, radial_um, phi_a, phi_b; row_law=row_law)
    isempty(CURE_ENDS[]) && return nodes, nl
    length_um = point_distance(curve.a, curve.b)
    cuts, folded = cure_cuts(curve, length_um, radial_um)
    isempty(folded) || (CURE_RECORD[] = merge(CURE_RECORD[], (folds=(CURE_RECORD[].folds..., folded...),)))
    isempty(cuts) && return nodes, nl
    ladder_a = isnan(phi_a) ? Float64[] : vertex_ladder_stations(length_um, tangential_um, radial_um, phi_a; row_law=row_law)
    ladder_b = isnan(phi_b) ? Float64[] : vertex_ladder_stations(length_um, tangential_um, radial_um, phi_b; row_law=row_law)
    start = isempty(ladder_a) ? 0.0 : ladder_a[end]
    stop = isempty(ladder_b) ? length_um : length_um - ladder_b[end]
    head = vcat(0.0, ladder_a)
    tail = vcat(length_um .- reverse(ladder_b), length_um)
    breaks = Float64[start]
    in_ladder = 0
    shortest = Inf   # the shortest interval the cure made: beside a rung it inserted and in the middle part
    for s in cuts
        if s <= start + CURE_TOL_UM || s >= stop - CURE_TOL_UM
            side = s <= start + CURE_TOL_UM ? head : tail   # inside a ladder: one more rung, unless a station already
            if all(abs(s - x) > CURE_TOL_UM for x in side)
                push!(side, s)
                sort!(side)
                in_ladder += 1
                i = searchsortedfirst(side, s)
                shortest = min(shortest, i > 1 ? s - side[i - 1] : Inf, i < length(side) ? side[i + 1] - s : Inf)
            end
        elseif s - breaks[end] > CURE_TOL_UM
            push!(breaks, s)
        end
    end
    push!(breaks, stop)
    middle = Float64[]
    for i = 1:(length(breaks) - 1)
        a, b = breaks[i], breaks[i + 1]
        m = max(1, ceil(Int, (b - a) / tangential_um - 1.0e-6))
        append!(middle, a + (b - a) * k / m for k = 1:(m - 1))
        i < length(breaks) - 1 && push!(middle, b)
        shortest = min(shortest, (b - a) / m)
    end
    CURE_RECORD[] = (cuts=CURE_RECORD[].cuts + length(breaks) - 2 + in_ladder,
                        in_ladder=CURE_RECORD[].in_ladder + in_ladder,
                        shortest_um=min(CURE_RECORD[].shortest_um, shortest), folds=CURE_RECORD[].folds)
    out = [
        (curve.a[1] + (curve.b[1] - curve.a[1]) * x / length_um, curve.a[2] + (curve.b[2] - curve.a[2]) * x / length_um)
        for x in vcat(head, middle, tail)
    ]
    return out, nl
end

# THE STATIONS OF ONE METAL CURVE in a thick mesh (PolygonWindowMesh's band): the law's where it acts (FAR_LAW[]: a
# subset of the cure's stations), else the cure's (today's where no end lies on it).
far_curve_nodes(curve, curves, t::Float64, radial::Float64, phi_a::Float64, phi_b::Float64; row_law::Symbol=:today) =
    far_law_on() ? law_curve_nodes(curve, curves, t, radial, phi_a, phi_b; row_law=row_law) :
    cure_curve_nodes(curve, t, radial, phi_a, phi_b; row_law=row_law)

# THE CURE'S ENDS AGAINST THE PLANE'S METAL CURVES: an end within CURE_TOL_UM of a metal curve (inside it: a station of
# cure_curve_nodes; at its end point: a node already) is MATCHED; any other end makes no station and is UNMATCHED, listed
# with its distance (um) from the nearest metal curve: (matched, [(x, y, distance)], [the fold form's records]); an end
# inside a curve within the fold bound of its end point (CURE_RECORD[].folds) is UNMATCHED too, with that end point.
function cure_point_curve_um(p, c)
    ux, uy = c.b[1] - c.a[1], c.b[2] - c.a[2]
    s = clamp(((p[1] - c.a[1]) * ux + (p[2] - c.a[2]) * uy) / (ux * ux + uy * uy), 0.0, 1.0)
    return hypot(p[1] - c.a[1] - s * ux, p[2] - c.a[2] - s * uy)
end
function cure_ends_matched(curves)
    folds = Dict((f[1], f[2]) => f for f in CURE_RECORD[].folds)
    unmatched = Tuple{Float64, Float64, Float64}[]
    folded = NTuple{6, Float64}[]
    for p in CURE_ENDS[]
        haskey(folds, p) && (push!(folded, folds[p]); continue)
        d = minimum((cure_point_curve_um(p, c) for c in curves if c.metal); init=Inf)
        d <= CURE_TOL_UM || push!(unmatched, (p[1], p[2], d))
    end
    return length(CURE_ENDS[]) - length(unmatched) - length(folded), unmatched, folded
end
# THE THICK MESH'S CURE RECORD (band.cure; devcut/build.py cure_record sums it into build.json far.cure): the ends given,
# matched and unmatched; each unmatched end with its distance (um) from the nearest metal curve, or, for an end of the
# fold form, from the end point it lies beside ('vertex') with the bound; the stations the cure made, those inside a
# ladder, the shortest interval it made; STATIONS = the mesh's stations along its metal curves. Without a folded end the
# record is today's, pair for pair.
function cure_band_record(curves, stations::Int)
    cure_matched, cure_unmatched, cure_folded = cure_ends_matched(curves)
    unmatched_ends = [Dict("x" => u[1], "y" => u[2], "distance_um" => u[3]) for u in cure_unmatched]
    isempty(cure_folded) || (unmatched_ends = vcat(unmatched_ends, [
        Dict("x" => f[1], "y" => f[2], "distance_um" => f[5], "vertex" => [f[3], f[4]], "fold_bound_um" => f[6])
        for f in cure_folded]))
    return Dict(
        "ends" => length(CURE_ENDS[]), "matched" => cure_matched,
        "unmatched" => length(cure_unmatched) + length(cure_folded), "unmatched_ends" => unmatched_ends,
        "cut_stations" => CURE_RECORD[].cuts, "in_ladder" => CURE_RECORD[].in_ladder,
        "shortest_interval_um" => isfinite(CURE_RECORD[].shortest_um) ? CURE_RECORD[].shortest_um : nothing,
        "stations" => stations)
end

# THE FAR-MESH LAW (the far recipe's form "law": devcut/mesher.jl far_plane_sizes sets FAR_LAW[] for each plan mesh
# of a cut of that form; nothing: every hook below is inert). Along a metal curve the station spacing at a
# plan point p may grow with g(p), the distance from the served neighbourhood (the radius R about the owned stretch, the
# plane lying dz above or below it) or, if nearer, from the cut's lateral wall:
#     tau(p) = min(max(t, cap), max(t, t0 + FAR_SLOPE g(p))),   g(p) = min(max(0, sqrt(d(p)^2 + dz^2) - R), wall(p))
# t = the sheet's base size, t0 = today's size t, cap = the recipe's own cap (devcut/mesher.jl). Inside the neighbourhood
# and at the wall g = 0: tau is the base size there.
const FAR_LAW = Ref{Any}(nothing)   # nothing or (claim = the owned stretch's plan points, dz, R, box, cap, t0)
const FAR_SLOPE = 0.5   # the law's slope: MEASURED (12 models at three slopes; half the largest that held)
const B8_DIVISOR = 4.0   # rule B8's divisor (devcut/window.py B8_DIVISOR): tau <= a quarter of the facing distance
const FAR_SUB_STEP_UM = 0.05   # AN IMPLEMENTATION NUMBER, NOT VARIED: the law's largest sub-step along a curve
far_law_on() = FAR_LAW[] !== nothing
function far_g(p)
    law = FAR_LAW[]
    d2 = Inf
    for q in law.claim
        d2 = min(d2, (p[1] - q[1])^2 + (p[2] - q[2])^2)
    end
    wall = min(p[1] - law.box[1], law.box[3] - p[1], p[2] - law.box[2], law.box[4] - p[2])
    return min(max(0.0, sqrt(d2 + law.dz^2) - law.R), max(0.0, wall))
end
# the law at a plan point (t = THE SHEET'S BASE SIZE: today's t on the own sheet, t 2^k on a sheet whose first row is
# r 2^k: the law's sentence (3)); today's t where the law is off
far_tau(p, t::Float64) =
    far_law_on() ? min(max(t, FAR_LAW[].cap), max(t, FAR_LAW[].t0 + FAR_SLOPE * far_g(p))) : t
# the facing distance at a point of a curve, on either side (segment_facing_distance, out to B8_DIVISOR cap)
function far_facing(p, curve, curves)
    ux, uy = curve.b[1] - curve.a[1], curve.b[2] - curve.a[2]
    n = hypot(ux, uy)
    reach = B8_DIVISOR * FAR_LAW[].cap
    q = (Float64(p[1]), Float64(p[2]))
    return min(
        segment_facing_distance(q, q, (-uy / n, ux / n), curve, curves, reach),
        segment_facing_distance(q, q, (uy / n, -ux / n), curve, curves, reach)
    )
end
# the law on a curve: never above a quarter of the facing distance, never below the base size by it
far_tau_curve(p, t::Float64, curve, curves) =
    min(far_tau(p, t), max(t, far_facing(p, curve, curves) / B8_DIVISOR))

# THE LAW'S STATIONS OF A METAL CURVE ARE A SUBSET OF THE CURE'S (taken from the cured stations; an end's station is
# never dropped; inside the neighbourhood and at the wall the columns along the edges are today's, except at the
# neighbourhood's edge, where a curve astride it can lose a station that lies just inside: its run's integral reads the
# larger size beyond the edge): today's stations at the sheet's base size with the owned stretches' ends
# (cure_curve_nodes), the vertex ladders kept whole; in the middle part a run of those stations becomes one interval
# while the integral of ds / A along it, by the trapezoid rule on the stations, is at most one part, and no end lies
# inside it; A = the law's tau at each station (the base size where a ladder ends), smoothed at slope 1 both ways.
function law_subset_nodes(curve, curves, tangential_um::Float64, radial_um::Float64, phi_a::Float64, phi_b::Float64;
                          row_law::Symbol=:today)
    nodes, nl = cure_curve_nodes(curve, tangential_um, radial_um, phi_a, phi_b; row_law=row_law)   # today's and the ends
    length_um = point_distance(curve.a, curve.b)
    ladder_a = isnan(phi_a) ? Float64[] : vertex_ladder_stations(length_um, tangential_um, radial_um, phi_a; row_law=row_law)
    ladder_b = isnan(phi_b) ? Float64[] : vertex_ladder_stations(length_um, tangential_um, radial_um, phi_b; row_law=row_law)
    start = isempty(ladder_a) ? 0.0 : ladder_a[end]
    stop = isempty(ladder_b) ? length_um : length_um - ladder_b[end]
    along = [point_distance(curve.a, p) for p in nodes]
    first = findlast(x -> x <= start + CURE_TOL_UM, along)   # the middle part: from a's last rung (or a) to b's (or b)
    last = findfirst(x -> x >= stop - CURE_TOL_UM, along)
    last - first >= 2 || return nodes, nl
    d = along[first:last]
    cuts, _ = cure_cuts(curve, length_um, radial_um)
    pinned = [any(abs(x - s) <= CURE_TOL_UM for s in cuts) for x in d]   # the cure: an end's station is never dropped
    A = [far_tau_curve(nodes[i], tangential_um, curve, curves) for i = first:last]
    isempty(ladder_a) || (A[1] = tangential_um)
    isempty(ladder_b) || (A[end] = tangential_um)
    for i = 2:length(A)
        A[i] = min(A[i], A[i - 1] + (d[i] - d[i - 1]))
    end
    for i = (length(A) - 1):-1:1
        A[i] = min(A[i], A[i + 1] + (d[i + 1] - d[i]))
    end
    keep = Int[1]
    i = 1
    while i < length(A)
        j = i + 1
        part = 0.5 * (d[j] - d[i]) * (1.0 / A[i] + 1.0 / A[j])
        while j < length(A) && !pinned[j] &&
              part + 0.5 * (d[j + 1] - d[j]) * (1.0 / A[j] + 1.0 / A[j + 1]) <= 1.0 + 1.0e-9
            part += 0.5 * (d[j + 1] - d[j]) * (1.0 / A[j] + 1.0 / A[j + 1])
            j += 1
        end
        push!(keep, j)
        i = j
    end
    return vcat(nodes[1:(first - 1)], [nodes[first + k - 1] for k in keep], nodes[(last + 1):end]), nl
end

# the law's stations of one metal curve: the cure's (today's and the ends) where tau is the base size at every sub-step's
# middle point (the sub-steps: FAR_SUB_STEP_UM at most), else law_subset_nodes
function law_curve_nodes(curve, curves, t::Float64, radial::Float64, phi_a::Float64, phi_b::Float64; row_law::Symbol=:today)
    length_um = point_distance(curve.a, curve.b)
    m = max(1, ceil(Int, length_um / FAR_SUB_STEP_UM))
    at(s) = (curve.a[1] + (curve.b[1] - curve.a[1]) * s / length_um, curve.a[2] + (curve.b[2] - curve.a[2]) * s / length_um)
    all(far_tau_curve(at(length_um * (i - 0.5) / m), t, curve, curves) <= t * (1.0 + 1.0e-12) for i = 1:m) &&
        return cure_curve_nodes(curve, t, radial, phi_a, phi_b; row_law=row_law)
    return law_subset_nodes(curve, curves, t, radial, phi_a, phi_b; row_law=row_law)
end

# THE REGION'S SIZE ON THE BAND TOPS under the law (structured_band.jl region_size_field!): a band-top edge starts the
# region at its own length (the local station spacing), in bins of ratio sqrt 2 (AN IMPLEMENTATION NUMBER, NOT VARIED):
# bin j holds the edges of length >= t 2^(j / 2) and starts at that size; bin 0 (every shorter edge) starts at t as today.
far_bin(a, b, t::Float64) =
    far_law_on() && t > 0.0 ? max(0, floor(Int, 2.0 * log2(max(hypot(b[1] - a[1], b[2] - a[2]), t) / t) + 1.0e-9)) : 0
far_bin_size(j::Int, t::Float64, size_max::Float64) = min(size_max, t * 2.0^(j / 2))

# THE TANGENT CHECK OF A METAL EDGE under the law (PolygonWindowMesh edge_metrics): the integral of ds / tau along it (the
# law without the facing cap: a bound of the spacing its stations were given) and whether it lies inside the neighbourhood
# or at the wall (g = 0 at both ends and its middle: today's bound holds there).
function far_edge_check(a, b, t::Float64)
    len = hypot(b[1] - a[1], b[2] - a[2])
    m = max(1, ceil(Int, len / FAR_SUB_STEP_UM))
    integral = sum(
        (len / m) / far_tau((a[1] + (b[1] - a[1]) * (i - 0.5) / m, a[2] + (b[2] - a[2]) * (i - 0.5) / m), t) for i = 1:m
    )
    near = far_g(a) == 0.0 && far_g(b) == 0.0 && far_g((0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2]))) == 0.0
    return integral, near
end
# the tangent check's record of one plan mesh (devcut/mesher.jl resets it before each mesh)
const FAR_TANGENT_ZERO = (parts_maximum=0.0, near_maximum_um=0.0, near_edges=0, far_maximum_um=0.0)
const FAR_TANGENT = Ref{Any}(FAR_TANGENT_ZERO)

# SENTENCE (3) OF THE LAW: THE FACTORS OF ONE SHEET'S MESH (devcut/mesher.jl far_plane_sizes reads the numbers). 2^k is the
# largest power of two with (a) 2^k <= tau(max(0, dz - R)) / t (the sheet's distance from the neighbourhood were one of its
# edges right over the stretch), (b) two whole rows through the film and the over-etch (2 r 2^k <= each of STEPS), (c)
# r 2^k <= every gap box's size of the sheet in this mesh (BOX_SIZES; gate GAP-BAND), and in the form "law" (d) t 2^k <=
# a quarter of the sheet's narrowest gap GAP_UM (rule B8's divisor). The form "faced-sheet" keeps (a) to (c) for the rows
# and the ladder and caps the COLUMN size alone by (d), as a real number never below t. A gap narrower than B8_GAP_UM is
# left out of (d) where rule B11 grades the stations to its gap box (B11). The own sheet has dz = 0: k = 0.
# Returns (the row factor 2^k, the column factor, the factors before clauses (c) and (d), the ratio of (a)).
const B8_GAP_UM = 1.0   # devcut/window.py B8_GAP: a gap narrower than it takes rule B8's gap boxes
function far_sheet_factors(form, dz, R, r, t, cap, steps, box_sizes, gap_um, b11)
    ratio = min(max(t, cap), t + FAR_SLOPE * max(0.0, dz - R)) / t
    k = max(0, floor(Int, log2(ratio) + 1.0e-9))
    while k > 0 && 2.0 * r * 2.0^k > minimum(steps) * (1.0 + 1.0e-9)
        k -= 1
    end
    k_film = k
    while k > 0 && !isempty(box_sizes) && r * 2.0^k > minimum(box_sizes) * (1.0 + 1.0e-9)
        k -= 1
    end
    k_band = k
    clause_d = gap_um !== nothing && !(b11 && gap_um < B8_GAP_UM)
    form == "faced-sheet" && return 2.0^k, (clause_d ? min(2.0^k, max(1.0, gap_um / (B8_DIVISOR * t))) : 2.0^k),
                                    2.0^k_film, 2.0^k_band, ratio
    form == "law" || error("the far form $(form) has no sheet factors (law or faced-sheet)")
    while clause_d && k > 0 && t * 2.0^k > max(t, gap_um / B8_DIVISOR) * (1.0 + 1.0e-9)   # (d) cuts the whole factor
        k -= 1
    end
    return 2.0^k, 2.0^k, 2.0^k_film, 2.0^k_band, ratio
end
