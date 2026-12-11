# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
#
# THE FAR RECIPE'S STATIONS ALONG A METAL CURVE (the surface-response library's far recipe, decision 2606; included at the
# end of structured_band.jl). Today's recipe never reaches this file: with no cure ends and no law every curve takes
# vertex_graded_curve_nodes' stations, bit for bit.
#
# THE CUT'S CURE. Palace gives each quadrature point of an interface element to its nearest ownership segment: where an
# owned stretch of a model ends inside a metal curve at a place that is no station, one column of the band is split by its
# quadrature points and the stored response depends on where the stations fall. THE CURE: every end of an owned stretch
# that lies inside a metal curve of the own plane (within CURE_TOL_UM, the mesher's snap) is a station. In the curve's
# middle part (between its vertex ladders) each end is a break and each piece takes today's rule (ceil(length / t) equal
# intervals); inside a vertex ladder an end is one more rung unless a station lies within CURE_TOL_UM; an end at the
# curve's end point is a node already. CURE_ENDS[] = the plan points of the ends for the plan mesh in hand (empty:
# today's stations); CURE_RECORD[] counts the stations made (devcut/mesher.jl sets and reads both around each mesh).
const CURE_ENDS = Ref{Vector{Tuple{Float64, Float64}}}(Tuple{Float64, Float64}[])
const CURE_TOL_UM = 1.0e-6
const CURE_ZERO = (cuts=0, in_ladder=0, shortest_um=Inf)
const CURE_RECORD = Ref{Any}(CURE_ZERO)
function cure_curve_nodes(curve, tangential_um::Float64, radial_um::Float64, phi_a::Float64, phi_b::Float64;
                          row_law::Symbol=:today)
    nodes, nl = vertex_graded_curve_nodes(curve, tangential_um, radial_um, phi_a, phi_b; row_law=row_law)
    isempty(CURE_ENDS[]) && return nodes, nl
    length_um = point_distance(curve.a, curve.b)
    ux, uy = (curve.b[1] - curve.a[1]) / length_um, (curve.b[2] - curve.a[2]) / length_um
    cuts = Float64[]
    for p in CURE_ENDS[]
        dx, dy = p[1] - curve.a[1], p[2] - curve.a[2]
        s = dx * ux + dy * uy
        abs(dx * uy - dy * ux) <= CURE_TOL_UM && CURE_TOL_UM < s < length_um - CURE_TOL_UM && push!(cuts, s)
    end
    isempty(cuts) && return nodes, nl
    sort!(cuts)
    ladder_a = isnan(phi_a) ? Float64[] : vertex_ladder_stations(length_um, tangential_um, radial_um, phi_a; row_law=row_law)
    ladder_b = isnan(phi_b) ? Float64[] : vertex_ladder_stations(length_um, tangential_um, radial_um, phi_b; row_law=row_law)
    start = isempty(ladder_a) ? 0.0 : ladder_a[end]
    stop = isempty(ladder_b) ? length_um : length_um - ladder_b[end]
    head = vcat(0.0, ladder_a)
    tail = vcat(length_um .- reverse(ladder_b), length_um)
    breaks = Float64[start]
    in_ladder = 0
    for s in cuts
        if s <= start + CURE_TOL_UM || s >= stop - CURE_TOL_UM
            side = s <= start + CURE_TOL_UM ? head : tail   # inside a ladder: one more rung, unless a station already
            if all(abs(s - x) > CURE_TOL_UM for x in side)
                push!(side, s)
                sort!(side)
                in_ladder += 1
            end
        elseif s - breaks[end] > CURE_TOL_UM
            push!(breaks, s)
        end
    end
    push!(breaks, stop)
    middle = Float64[]
    shortest = Inf
    for i = 1:(length(breaks) - 1)
        a, b = breaks[i], breaks[i + 1]
        m = max(1, ceil(Int, (b - a) / tangential_um - 1.0e-6))
        append!(middle, a + (b - a) * k / m for k = 1:(m - 1))
        i < length(breaks) - 1 && push!(middle, b)
        shortest = min(shortest, (b - a) / m)
    end
    CURE_RECORD[] = (cuts=CURE_RECORD[].cuts + length(breaks) - 2 + in_ladder,
                        in_ladder=CURE_RECORD[].in_ladder + in_ladder,
                        shortest_um=min(CURE_RECORD[].shortest_um, shortest))
    out = [
        (curve.a[1] + (curve.b[1] - curve.a[1]) * x / length_um, curve.a[2] + (curve.b[2] - curve.a[2]) * x / length_um)
        for x in vcat(head, middle, tail)
    ]
    return out, nl
end

# THE STATIONS OF ONE METAL CURVE in a thick mesh (PolygonWindowMesh's band): the cure's (today's where no end lies on it).
far_curve_nodes(curve, curves, t::Float64, radial::Float64, phi_a::Float64, phi_b::Float64; row_law::Symbol=:today) =
    cure_curve_nodes(curve, t, radial, phi_a, phi_b; row_law=row_law)

# THE CURE'S ENDS AGAINST THE PLANE'S METAL CURVES: an end within CURE_TOL_UM of a metal curve (inside it: a station of
# cure_curve_nodes; at its end point: a node already) is MATCHED; any other end makes no station and is UNMATCHED, listed
# with its distance (um) from the nearest metal curve: (matched, [(x, y, distance)]).
function cure_point_curve_um(p, c)
    ux, uy = c.b[1] - c.a[1], c.b[2] - c.a[2]
    s = clamp(((p[1] - c.a[1]) * ux + (p[2] - c.a[2]) * uy) / (ux * ux + uy * uy), 0.0, 1.0)
    return hypot(p[1] - c.a[1] - s * ux, p[2] - c.a[2] - s * uy)
end
function cure_ends_matched(curves)
    unmatched = Tuple{Float64, Float64, Float64}[]
    for p in CURE_ENDS[]
        d = minimum((cure_point_curve_um(p, c) for c in curves if c.metal); init=Inf)
        d <= CURE_TOL_UM || push!(unmatched, (p[1], p[2], d))
    end
    return length(CURE_ENDS[]) - length(unmatched), unmatched
end
