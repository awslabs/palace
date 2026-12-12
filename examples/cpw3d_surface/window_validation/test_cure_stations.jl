# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# THE FAR RECIPE'S CURE (far_law.jl): the stations of one metal curve with owned-stretch ends on it, on synthetic curves.
#   julia --project=. test_cure_stations.jl
using Test
include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
const P = PolygonWindowMesh
const T, RAD = 0.25, 0.01   # the recipe's t and r (um)
edge(a, b) = P.PlanCurve(Int32(1), a, b, (Int32(1), Int32(2)), true)
function cured(c, ends; phi_a=NaN, phi_b=NaN)
    P.CURE_ENDS[] = ends
    P.CURE_RECORD[] = P.CURE_ZERO
    try
        return first(P.cure_curve_nodes(c, T, RAD, phi_a, phi_b)), P.CURE_RECORD[]
    finally
        P.CURE_ENDS[] = Tuple{Float64, Float64}[]
    end
end
today(c; phi_a=NaN, phi_b=NaN) = first(P.vertex_graded_curve_nodes(c, T, RAD, phi_a, phi_b))
xs(nodes) = [p[1] for p in nodes]
at(n, x) = any(p -> abs(p[1] - x) < 1.0e-12 && p[2] == 0.0, n)   # a station at x (to round-off)
const E10 = edge((0.0, 0.0), (10.0, 0.0))   # a 10-um straight edge along x: today 40 intervals of t
@testset "the cure's stations along one straight edge" begin
    @test cured(E10, Tuple{Float64, Float64}[])[1] == today(E10)                      # no end: today's, bit for bit
    n, rec = cured(E10, [(4.0, 3.0)])                                                   # C1: an end 3 um off the edge
    @test n == today(E10) && rec.cuts == 0
    n, rec = cured(E10, [(3.37, 0.0)])                                                  # C2: an end inside the middle
    @test at(n, 3.37) && length(n) == 1 + 14 + 27 && rec.cuts == 1                 # ceil(3.37 / t), ceil(6.63 / t)
    @test maximum(diff(xs(n))) <= T + 1.0e-12
    n, rec = cured(E10, [(3.0, 0.0)])                                                   # C3: an end on today's station
    @test length(n) == 41 && rec.cuts == 1 && maximum(abs.(xs(n) .- xs(today(E10)))) < 1.0e-12
    n, rec = cured(E10, [(0.0, 0.0), (10.0, 0.0)])                                      # C4: ends at the end points
    @test n == today(E10) && rec.cuts == 0
    n, rec = cured(E10, [(5.0, 0.0), (5.1, 0.0)])                                       # C8: two ends 0.10 um apart
    @test at(n, 5.0) && at(n, 5.1) && rec.cuts == 2 && abs(rec.shortest_um - 0.1) < 1.0e-12
    @test count(x -> 5.0 < x < 5.1, xs(n)) == 0                                         # the piece between: one interval
    n, rec = cured(E10, [(5.0, 0.0), (5.0 + 5.0e-7, 0.0)])                              # C9: closer than CURE_TOL_UM: one break
    @test rec.cuts == 1 && at(n, 5.0)
end
@testset "the cure inside a vertex ladder, on a polyline, and its matched ends" begin
    q = 0.5pi   # a right-angle vertex at x = 0: today's ladder 0.03 0.07 0.15 0.31 um (rows r (2^j - 1))
    base = today(E10; phi_a=q)
    @test xs(base)[2:5] ≈ [0.03, 0.07, 0.15, 0.31]
    n, rec = cured(E10, [(0.10, 0.0)]; phi_a=q)                                         # C5: between two rungs
    @test at(n, 0.10) && length(n) == length(base) + 1 && rec.in_ladder == 1 && rec.cuts == 1
    @test abs(rec.shortest_um - 0.03) < 1.0e-12                                         # its rung's interval recorded
    n, rec = cured(E10, [(0.0703, 0.0)]; phi_a=q)                                       # C5b: 3e-4 um beside a rung
    @test at(n, 0.0703) && rec.in_ladder == 1 && abs(rec.shortest_um - 3.0e-4) < 1.0e-12
    n, rec = cured(E10, [(9.90, 0.0)]; phi_b=q)                                         # C5c: the far end's ladder
    @test at(n, 9.90) && rec.in_ladder == 1 && abs(rec.shortest_um - 0.03) < 1.0e-12
    n, rec = cured(E10, [(0.07 + 5.0e-7, 0.0)]; phi_a=q)                                # C6: within CURE_TOL_UM of a rung
    @test n == base && rec.cuts == 0
    n, rec = cured(E10, [(0.31, 0.0)]; phi_a=q)                                         # C7: at the ladder's last rung
    @test n == base && rec.cuts == 0
    a, b = edge((0.0, 0.0), (3.0, 1.0)), edge((3.0, 1.0), (6.0, 1.5))                   # C11: two chords of a curve
    @test cured(a, [(3.0, 1.0)])[1] == today(a) && cured(b, [(3.0, 1.0)])[1] == today(b)   # at the joint: a node
    n, rec = cured(b, [(4.5, 1.25)])                                                    # inside the second chord
    @test rec.cuts == 1 && cured(a, [(4.5, 1.25)])[1] == today(a)
    P.CURE_ENDS[] = [(5.0, 0.0), (10.0, 0.0), (5.0, 1.0e-5)]                            # C10: matched and unmatched ends
    m, un = P.cure_ends_matched([E10])
    P.CURE_ENDS[] = Tuple{Float64, Float64}[]
    @test m == 2 && length(un) == 1 && un[1][1:2] == (5.0, 1.0e-5) && abs(un[1][3] - 1.0e-5) < 1.0e-15
end
@testset "the cure's tolerance: three readings rounded to the snap's quantum" begin
    q = P.PLAN_SNAP_UM
    @test P.CURE_TOL_UM == 3.0 * q / sqrt(2.0)
    n, rec = cured(E10, [(5.0, 1.061e-6)])                                              # C12: two readings and an end's
    @test rec.cuts == 1                                                                  # (1.061 q off the edge): matched
    d = 0.49q   # C13: a 45-degree line y = x read at q, each coordinate 0.49 q off: the end (+d, -d) off its point, the
    c = edge((1.0 - d, 1.0 + d), (8.0 - 2d, 8.0 + 2d))   # vertex a (-d, +d), the made vertex b (-d, +d) + its rounding
    n, rec = cured(c, [(7.9 + d, 7.9 - d)])                                             # 2.98 x 0.98 q / sqrt 2 off
    @test rec.cuts == 1
    P.CURE_ENDS[] = [(5.0, 1.01 * P.CURE_TOL_UM)]                                        # C14: just past the bound
    m, un = P.cure_ends_matched([E10])
    P.CURE_ENDS[] = Tuple{Float64, Float64}[]
    @test m == 0 && length(un) == 1 && cured(E10, [(5.0, 1.01 * P.CURE_TOL_UM)])[2].cuts == 0
end
