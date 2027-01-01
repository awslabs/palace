# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# THE CURE AT A JOINT (far_law.jl, the fold form): an owned stretch's end so near an end point of its metal curve that
# its station would fold the band's first row there makes no station and is recorded unmatched with that end point.
#   julia --project=. test_cure_fold.jl
using Test
include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
const P = PolygonWindowMesh
const T, RAD = 0.25, 0.01   # the recipe's t and r (um)
const NO_WEDGES = Dict{Tuple{Int32, Int32}, Float64}()
curve(tag, a, b, pa, pb; metal=true) = P.PlanCurve(Int32(tag), a, b, (Int32(pa), Int32(pb)), metal)
function cured(c, ends, wedges; phi_a=NaN, phi_b=NaN)
    P.CURE_ENDS[], P.CURE_SIDE_WEDGES[], P.CURE_RECORD[] = ends, wedges, P.CURE_ZERO
    try
        return first(P.cure_curve_nodes(c, T, RAD, phi_a, phi_b)), P.CURE_RECORD[]
    finally
        P.CURE_ENDS[], P.CURE_SIDE_WEDGES[] = Tuple{Float64, Float64}[], NO_WEDGES
    end
end
at(n, x) = any(p -> abs(p[1] - x) < 1.0e-12 && p[2] == 0.0, n)   # a station at x on the x axis (to round-off)
bound(w) = RAD / tan(0.5 * w)
# THE BAND'S OWN REFUSAL: a closed chain round a convex quadrilateral (0,0), (2,0), (2,2), (cos w, sin w) walked
# counter-clockwise (its band inside: every joint an inward corner), the wedge w at (0,0), one more base at (s, 0)
function band_refuses(w, s)
    bases = [(0.0, 0.0), (s, 0.0), (2.0, 0.0), (2.0, 2.0), (cos(w), sin(w))]
    chain = P.MetalChain(true, bases, [1, 1, 2, 3, 4], [true, false, true, true, true], nothing, nothing, Int32(0), Int32(0))
    stats = P.BandStatistics()
    columns, _, _ = P.chain_columns(chain, fill(1, 5), fill(10.0, 5), [RAD], deg2rad(90.0), stats)
    band = NTuple{3, P.Point2}[]
    try
        for c in eachindex(columns)
            P.push_band_elements!(band, columns[c], columns[mod1(c + 1, length(columns))], stats, "a test chain")
        end
        return false
    catch e
        occursin("not strictly convex", sprint(showerror, e)) && return true
        rethrow()
    end
end
const WEDGES = (0.5pi, deg2rad(60.0), deg2rad(150.0), deg2rad(174.25))   # 90 degrees, two bends, a 5.75-degree joint
@testset "the fold bound is the band's own: refused just inside, built just outside" begin
    for w in WEDGES
        @test band_refuses(w, bound(w) * (1.0 - 1.0e-6)) && !band_refuses(w, bound(w) * (1.0 + 1.0e-6))
    end
    @test bound(0.5pi) ≈ RAD && bound(deg2rad(174.25)) ≈ RAD * tan(deg2rad(2.875))
end
@testset "a station made just outside the bound, none just inside (cure_curve_nodes)" begin
    for w in WEDGES
        e = curve(1, (0.0, 0.0), (10.0, 0.0), 10, 11)
        wedges = Dict((Int32(1), Int32(10)) => w)
        out, inside = bound(w) * (1.0 + 1.0e-6), bound(w) * (1.0 - 1.0e-6)
        n, rec = cured(e, [(out, 0.0)], wedges; phi_a=w)
        @test at(n, out) && rec.cuts == 1 && isempty(rec.folds)
        n, rec = cured(e, [(inside, 0.0)], wedges; phi_a=w)
        @test n == cured(e, Tuple{Float64, Float64}[], wedges; phi_a=w)[1] && rec.cuts == 0 && length(rec.folds) == 1
        @test rec.folds[1] == (inside, 0.0, 0.0, 0.0, inside, bound(w))
        n, rec = cured(e, [(10.0 - inside, 0.0)], Dict((Int32(1), Int32(11)) => w); phi_b=w)   # the far end point
        @test rec.cuts == 0 && rec.folds[1][3:4] == (10.0, 0.0) && rec.folds[1][5] ≈ inside
    end
end
# AT THE BOUND EXACTLY the station's first-row top is the joint's (orient(P, P + r n, J_top) = r (s - r cot(w / 2)) = 0):
# the quad is a triangle; the band's strict sign test then goes by round-off (it refuses at 90, 60 and 174.25 degrees
# and passes 150 degrees with an edge of round-off length), so the cure's own comparison s <= bound decides
function first_row_tops(w, s)
    bases = [(0.0, 0.0), (s, 0.0), (2.0, 0.0), (2.0, 2.0), (cos(w), sin(w))]
    chain = P.MetalChain(true, bases, [1, 1, 2, 3, 4], [true, false, true, true, true], nothing, nothing, Int32(0), Int32(0))
    columns, _, _ = P.chain_columns(chain, fill(1, 5), fill(10.0, 5), [RAD], deg2rad(90.0), P.BandStatistics())
    return [only(c.nodes[1] for c in columns if c.base == b) for b in bases[1:2]]
end
@testset "an end at the bound exactly: no station, one fold record; the band's quad there a triangle" begin
    for w in WEDGES
        e = curve(1, (0.0, 0.0), (10.0, 0.0), 10, 11)
        n, rec = cured(e, [(bound(w), 0.0)], Dict((Int32(1), Int32(10)) => w); phi_a=w)
        @test !at(n, bound(w)) && rec.cuts == 0 && length(rec.folds) == 1
        @test rec.folds[1] == (bound(w), 0.0, 0.0, 0.0, bound(w), bound(w))
        j, p = first_row_tops(w, bound(w))
        @test hypot(j[1] - p[1], j[2] - p[2]) <= 1.0e-15
    end
end
# a star at the point 10 = (0, 0): curve 1 east, curve 2 at 45 degrees, curve 3 from the west into it; point 20 = (5, 5):
# curve 4 (metal) north to (5, 6), curve 5 (no metal: a wall) east to (6, 5)
const STAR = [curve(1, (0.0, 0.0), (1.0, 0.0), 10, 11), curve(2, (0.0, 0.0), (sqrt(0.5), sqrt(0.5)), 10, 12),
              curve(3, (-1.0, 0.0), (0.0, 0.0), 13, 10), curve(4, (5.0, 5.0), (5.0, 6.0), 20, 21),
              curve(5, (5.0, 5.0), (6.0, 5.0), 20, 22; metal=false)]
@testset "the side wedges: each curve's own sides, a metal neighbour only" begin
    w = P.cure_side_wedges(STAR)
    @test w[(Int32(1), Int32(10))] ≈ 0.25pi && w[(Int32(2), Int32(10))] ≈ 0.25pi && w[(Int32(3), Int32(10))] ≈ 0.75pi
    @test !haskey(w, (Int32(4), Int32(20))) && !haskey(w, (Int32(1), Int32(11)))   # a wall end; a free end point
    n, rec = cured(STAR[3], [(-RAD, 0.0)], w; phi_b=0.25pi)   # r from the star on curve 3: its sides are 135 and 180
    @test at(n, -RAD) && isempty(rec.folds)                     # degrees: bound 0.41 r (phi's 45 degrees would give 2.4 r)
    n, rec = cured(STAR[1], [(RAD, 0.0)], w; phi_a=0.25pi)    # curve 1's side is 45 degrees: bound 2.4 r
    @test !at(n, RAD) && length(rec.folds) == 1
end
@testset "an end at the vertex, two ends near one vertex, the record's fields" begin
    e, w = STAR[1], Dict((Int32(1), Int32(10)) => 0.5pi)   # bound r at the point 10
    for p in ((0.0, 0.0), (5.0e-7, 0.0))                       # at the vertex itself: a node already, matched
        n, rec = cured(e, [p], w; phi_a=0.5pi)
        @test n == cured(e, Tuple{Float64, Float64}[], w; phi_a=0.5pi)[1] && rec.cuts == 0 && isempty(rec.folds)
    end
    n, rec = cured(e, [(0.004, 0.0), (0.007, 0.0)], w; phi_a=0.5pi)   # both inside: no station, two records
    @test !at(n, 0.004) && !at(n, 0.007) && rec.cuts == 0 && [f[5] for f in rec.folds] == [0.004, 0.007]
    n, rec = cured(e, [(0.004, 0.0), (0.015, 0.0)], w; phi_a=0.5pi)   # one inside, one outside: one more rung
    @test !at(n, 0.004) && at(n, 0.015) && rec.cuts == 1 && rec.in_ladder == 1 && length(rec.folds) == 1
    ends = [(0.004, 0.0), (0.004, 0.0), (0.5, 0.0), (0.5, 2.0e-5)]   # a shared end twice, a station, an end off metal
    P.CURE_ENDS[], P.CURE_SIDE_WEDGES[], P.CURE_RECORD[] = ends, w, P.CURE_ZERO
    P.cure_curve_nodes(e, T, RAD, 0.5pi, NaN)
    m, un, fo = P.cure_ends_matched([e])
    P.CURE_ENDS[], P.CURE_SIDE_WEDGES[] = Tuple{Float64, Float64}[], NO_WEDGES
    @test m == 1 && length(un) == 1 && un[1][1:2] == (0.5, 2.0e-5) && length(fo) == 2
    @test fo[1][1:5] == (0.004, 0.0, 0.0, 0.0, 0.004) && fo[1][6] ≈ RAD && fo[2] == fo[1]
end
@testset "no end near a joint: the cure's stations bit for bit as without the bound" begin
    for (e, ends, wb) in ((STAR[1], [(0.05, 0.0), (0.5, 0.0)], 0.25pi), (STAR[1], [(0.031, 0.0)], 0.5pi))
        w = Dict((Int32(1), Int32(10)) => wb)
        @test cured(e, ends, w; phi_a=wb) == cured(e, ends, NO_WEDGES; phi_a=wb)
    end
end
@testset "the thick mesh's cure record: today's pair for pair without a fold; the fold form's fields with one" begin
    e, w = STAR[1], Dict((Int32(1), Int32(10)) => 0.5pi)
    P.CURE_ENDS[], P.CURE_SIDE_WEDGES[], P.CURE_RECORD[] = [(0.5, 0.0), (0.5, 2.0e-5)], w, P.CURE_ZERO
    P.cure_curve_nodes(e, T, RAD, 0.5pi, NaN)
    m, un = P.cure_ends_matched([e])   # the record as the mesher wrote it before the fold form, pair for pair
    old = Dict("ends" => length(P.CURE_ENDS[]), "matched" => m, "unmatched" => length(un),
               "unmatched_ends" => [Dict("x" => u[1], "y" => u[2], "distance_um" => u[3]) for u in un],
               "cut_stations" => P.CURE_RECORD[].cuts, "in_ladder" => P.CURE_RECORD[].in_ladder,
               "shortest_interval_um" => isfinite(P.CURE_RECORD[].shortest_um) ? P.CURE_RECORD[].shortest_um : nothing,
               "stations" => 7)
    @test P.JSON.json(P.cure_band_record([e], 7), 2) == P.JSON.json(old, 2)
    P.CURE_ENDS[], P.CURE_RECORD[] = [(0.004, 0.0), (0.5, 0.0), (0.5, 2.0e-5)], P.CURE_ZERO
    P.cure_curve_nodes(e, T, RAD, 0.5pi, NaN)
    rec = P.cure_band_record([e], 7)
    P.CURE_ENDS[], P.CURE_SIDE_WEDGES[] = Tuple{Float64, Float64}[], NO_WEDGES
    @test rec["ends"] == 3 && rec["matched"] == 1 && rec["unmatched"] == 2 && rec["cut_stations"] == 1
    u = rec["unmatched_ends"]
    @test length(u) == 2 && u[1]["y"] == 2.0e-5 && !haskey(u[1], "vertex")
    @test u[2]["x"] == 0.004 && u[2]["vertex"] == [0.0, 0.0] && u[2]["distance_um"] == 0.004 && u[2]["fold_bound_um"] ≈ RAD
end
@testset "one answer an end at every level of a model: a finer level decides by its attempt's r (CURE_FOLD_R_UM)" begin
    e, w, half = STAR[1], Dict((Int32(1), Int32(10)) => 0.5pi), 0.5 * RAD   # a 90-degree joint; the finer level's r
    function at_level(fold_r)
        P.CURE_ENDS[], P.CURE_SIDE_WEDGES[], P.CURE_RECORD[], P.CURE_FOLD_R_UM[] = [(0.007, 0.0)], w, P.CURE_ZERO, fold_r
        try
            return first(P.cure_curve_nodes(e, T, half, 0.5pi, NaN)), P.CURE_RECORD[]
        finally
            P.CURE_ENDS[], P.CURE_SIDE_WEDGES[], P.CURE_FOLD_R_UM[] = Tuple{Float64, Float64}[], NO_WEDGES, NaN
        end
    end
    n, rec = at_level(NaN)   # the level's own r (bound 5 nm): its quad is convex at 7 nm, a station
    @test at(n, 0.007) && isempty(rec.folds)
    n, rec = at_level(RAD)   # the base's r (bound 10 nm): no station at this level either, the base's bound recorded
    @test !at(n, 0.007) && length(rec.folds) == 1 && rec.folds[1][6] ≈ RAD
end
