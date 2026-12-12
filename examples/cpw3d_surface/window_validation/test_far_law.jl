# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# THE FAR-MESH LAW (far_law.jl, the far recipe's form "law"): the stations of a metal curve under the law and the factors
# of a sheet's mesh (sentence (3)), on synthetic curves and numbers.
#   julia --project=. test_far_law.jl
using Test
include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
const P = PolygonWindowMesh
const T, RAD, R = 0.25, 0.01, 1.9   # the recipe's t and r, the matching radius (um)
const CAP = 2.0^(-0.5) * R   # the cap ladder's first rung (um)
edge(tag, a, b) = P.PlanCurve(Int32(tag), a, b, (Int32(2tag - 1), Int32(2tag)), true)
const STRETCH = [(x, 0.0) for x = 0.0:0.05:6.0]   # a 6-um owned stretch along y = 0
function with_law(f; dz=0.0, box=(-100.0, -100.0, 100.0, 100.0))
    P.FAR_LAW[] = (claim=STRETCH, dz=dz, R=R, box=box, cap=CAP, t0=T)
    try
        return f()
    finally
        P.FAR_LAW[] = nothing
    end
end
today(c; phi_a=NaN, phi_b=NaN) = first(P.vertex_graded_curve_nodes(c, T, RAD, phi_a, phi_b))
law(c, curves; phi_a=NaN, phi_b=NaN, kw...) =
    with_law(() -> first(P.law_curve_nodes(c, curves, T, RAD, phi_a, phi_b)); kw...)
xs(nodes) = [p[1] for p in nodes]
const E30 = edge(1, (0.0, 0.0), (30.0, 0.0))   # 30 um along the stretch and beyond it: today 120 intervals of t
@testset "the law's stations along one straight edge (sentence (1), the cap, the wall)" begin
    n, t30 = law(E30, [E30]), today(E30)
    @test all(p -> p in t30, n)                                                     # L1: a subset of today's, exactly
    @test all(p -> p in n, filter(p -> p[1] <= 6.0 + R, t30))                       # every station where g = 0 kept
    @test maximum(diff(xs(n))) > T && length(n) < length(t30)                      # coarser away from the stretch
    @test maximum(diff(xs(n))) <= CAP + 1.0e-12 && maximum(diff(xs(n))) ≈ 5T       # L4: never above the cap
    w = law(E30, [E30]; box=(-100.0, -100.0, 30.0, 100.0))                          # the wall at the edge's far end
    @test diff(xs(w))[end] ≈ T && all(p -> p in t30, w)                             # at the wall: today's spacing
    @test P.FAR_LAW[] === nothing && P.far_tau((20.0, 0.0), T) == T                 # the law off: today's size
end
@testset "a curve inside the neighbourhood, a vertex ladder, the facing cap" begin
    inside = edge(1, (1.0, 0.5), (5.0, 0.5))
    @test law(inside, [inside]) == today(inside)                                    # L2: today's, bit for bit
    n = law(E30, [E30]; phi_b=pi / 2)
    rungs = [30.0 - s for s in P.vertex_ladder_stations(30.0, T, RAD, pi / 2)]
    @test !isempty(rungs) && all(x -> any(p -> abs(p[1] - x) < 1.0e-12, n), rungs)  # L3: the far ladder kept whole
    a, b = edge(1, (40.0, 0.0), (70.0, 0.0)), edge(2, (40.0, 2.0), (70.0, 2.0))     # L5: two edges 2 um apart, far
    @test maximum(diff(xs(law(a, [a])))) ≈ 5T                                       # alone: the cap's 1.25 um
    @test maximum(diff(xs(law(a, [a, b])))) <= 0.5 + 1.0e-12                        # facing: at most 2 / 4 um
end
# sentence (3): far_sheet_factors(form, dz, R, r, t, cap, steps, box_sizes, gap_um, b11) -> (row, column, before (c),
# before (d), the ratio of (a)); a film of 0.1 um without over-etch unless named
factors(form; dz=4.8, steps=[0.1], boxes=Float64[], gap=nothing, b11=false) =
    P.far_sheet_factors(form, dz, R, RAD, T, CAP, steps, boxes, gap, b11)
@testset "sentence (3): a sheet's factors, clauses (a) to (c)" begin
    f = factors("law")                                                              # L7 (a): min(1.34, 1.70) / t = 5.37
    @test f[1:4] == (4.0, 4.0, 4.0, 4.0) && f[5] ≈ CAP / T
    f = factors("law"; dz=2.4)                                                      # (a): (t + 0.5 / 2) / t = 2
    @test f[1] == 2.0 && f[5] ≈ 2.0
    @test factors("law"; steps=[0.1, 0.05])[1:3] == (2.0, 2.0, 2.0)                 # L8 (b): 2 r 2^k <= 0.05: k = 1
    @test factors("law"; steps=[0.06])[1] == 2.0 && factors("law"; steps=[0.2])[1] == 4.0
    @test factors("law"; boxes=[0.015])[1:4] == (1.0, 1.0, 4.0, 1.0)                # L9 (c): r 2^k <= 0.015: k = 0
    @test factors("law"; dz=0.0)[1:2] == (1.0, 1.0) && factors("faced-sheet"; dz=0.0, gap=3.0)[1:2] == (1.0, 1.0)  # L10
    @test_throws ErrorException factors("today")
end
@testset "clause (d): faced-sheet's real cap on the columns, the law's power of two, the 1-um exemption" begin
    @test factors("faced-sheet"; gap=0.8, b11=true)[1:2] == (4.0, 4.0)              # R2a: under 1 um with B11: exempt
    @test factors("faced-sheet"; gap=0.8)[1:2] == (4.0, 1.0)                        # without B11: max(1, 0.8 / 1)
    @test factors("faced-sheet"; gap=1.0, b11=true)[1:2] == (4.0, 1.0)              # R2b: exactly 1 um: not exempt
    @test factors("faced-sheet"; gap=1.6)[1:2] == (4.0, 1.6)                        # R2c: a real factor, rows kept
    @test factors("faced-sheet")[1:2] == (4.0, 4.0)                                 # R2d: no gap on the sheet
    @test factors("law"; gap=0.8)[1:2] == (1.0, 1.0)                                # R3a: t 2^k <= max(t, 0.2): k = 0
    @test factors("law"; gap=1.6)[1:2] == (1.0, 1.0)                                # R3b: 0.5 > 0.4: k = 0
    @test factors("law"; gap=2.0)[1:2] == (2.0, 2.0)                                # R3c: 0.5 <= 0.5 kept: k = 1
    @test factors("law"; gap=0.8, b11=true)[1:2] == (4.0, 4.0)                      # the exemption is the same rule
    @test factors("law"; gap=2.0)[3:4] == (4.0, 4.0)                                # (d) after (b) and (c)
end
# THE LAW WITH THE CURE: the law's stations are a subset of the cured stations; no end is dropped
function with_ends(f, ends)
    P.CURE_ENDS[] = ends
    P.CURE_RECORD[] = P.CURE_ZERO
    try
        return f()
    finally
        P.CURE_ENDS[] = Tuple{Float64, Float64}[]
    end
end
cured(c, ends; phi_b=NaN) = with_ends(() -> first(P.cure_curve_nodes(c, T, RAD, NaN, phi_b)), ends)
at(n, x) = any(p -> abs(p[1] - x) < 1.0e-12 && p[2] == 0.0, n)
@testset "the law with the cure's ends (L6)" begin
    for ends in ([(12.3, 0.0)], [(12.3, 0.0), (12.4, 0.0)], [(4.07, 0.0), (21.13, 0.0)])
        n = with_ends(() -> law(E30, [E30]), ends)
        @test all(e -> at(n, e[1]), ends)                                           # every end a station
        @test all(p -> p in cured(E30, ends), n)                                    # a subset of the cured stations
        @test length(n) < length(cured(E30, ends)) && maximum(diff(xs(n))) <= CAP + 1.0e-12
    end
    n = with_ends(() -> law(E30, [E30]; phi_b=pi / 2), [(29.99, 0.0)])               # an end inside the far ladder
    @test at(n, 29.99) && all(p -> p in cured(E30, [(29.99, 0.0)]; phi_b=pi / 2), n)
    inside = edge(1, (1.0, 0.0), (5.0, 0.0))                                        # all of it where g = 0
    @test with_ends(() -> law(inside, [inside]), [(3.37, 0.0)]) == cured(inside, [(3.37, 0.0)])
end
@testset "the band-top bins (far_bin, far_bin_size): steps of sqrt 2 from t, capped at the region's size max" begin
    bins(lens) = [P.far_bin((0.0, 0.0), (x * T, 0.0), T) for x in lens]
    lens = (0.5, 1.0, 1.41, 1.42, 2.0, 2.9, 4.0)                                    # edge lengths over t
    @test with_law(() -> bins(lens)) == [0, 0, 0, 1, 2, 3, 4]                       # bin j: length >= t 2^(j / 2)
    @test [P.far_bin_size(j, T, 100.0) for j = 0:4] ≈ [T, sqrt(2) * T, 2T, 2sqrt(2) * T, 4T]   # bin j starts at its floor
    @test P.far_bin_size(0, T, 100.0) == T && P.far_bin_size(9, T, 1.0) == 1.0     # bin 0 at t as today; the cap
    @test bins(lens) == zeros(Int, length(lens))                                    # the law off: every edge in bin 0
end
