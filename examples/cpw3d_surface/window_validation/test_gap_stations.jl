# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# bld-jgap: unit tests of rule B11 (gap_graded_curve_nodes in structured_band.jl).
#     julia --project=tools/mesher-v7 tools/mesher-v7/test_gap_stations.jl
include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
using Test
const G = PolygonWindowMesh

line(a, b, m) = [(a[1] + (b[1] - a[1]) * i / m, a[2] + (b[2] - a[2]) * i / m) for i = 0:m]
lens(n) = [hypot((n[i + 1] .- n[i])...) for i = 1:(length(n) - 1)]
near(u, v; tol=1e-10) =
    length(u) == length(v) && all(hypot((a .- b)...) < tol for (a, b) in zip(u, v))
mapbox(f, b) = (
    lo=f((b[1], b[2]));
    hi=f((b[3], b[4]));
    (min(lo[1], hi[1]), min(lo[2], hi[2]), max(lo[1], hi[1]), max(lo[2], hi[2]), b[5])
)
const T = 0.25
const BOX = (0.9, -0.3, 1.5, 0.3, 0.03)          # a B8 zone across the curve, size s = 0.03
const NODES = line((0.0, 0.0), (3.0, 0.0), 12)   # legacy stations at t = 0.25
const E = NTuple{5, Float64}[]

@testset "B11 gap-graded stations" begin
    @test G.gap_graded_curve_nodes(NODES, E, T) == NODES                                # no zone: bit for bit
    @test G.gap_graded_curve_nodes(NODES, [(5.0, 5.0, 6.0, 6.0, 0.03)], T) == NODES     # a far zone: bit for bit
    out = G.gap_graded_curve_nodes(NODES, [BOX], T)
    @test all(p in out for p in NODES)                                                  # no station removed
    @test issorted([p[1] for p in out])
    L = lens(out)
    inside = [i for i in eachindex(L) if out[i][1] >= 0.9 && out[i + 1][1] <= 1.5]
    @test !isempty(inside) && maximum(L[inside]) <= 0.03 * (1 + 1e-6)                  # the zone's size inside
    h(p) = G.gap_target_spacing(p, [BOX], T)
    @test all(L[i] <= max(h(out[i]), h(out[i + 1])) * (1 + 1e-6) for i in eachindex(L))  # the law everywhere
    @test maximum(max(L[i] / L[i + 1], L[i + 1] / L[i]) for i = 1:(length(L) - 1)) <= 3.0   # graded
    rev = G.gap_graded_curve_nodes(reverse(NODES), [BOX], T)
    @test near(reverse(rev), out)                                                       # direction-free
    for f in (
        p -> (p[1] + 12.3, p[2] - 4.5),
        p -> (-p[1], p[2]),
        p -> (p[1], -p[2]),
        p -> (-p[2], p[1])
    )
        @test near(
            G.gap_graded_curve_nodes(map(f, NODES), [mapbox(f, BOX)], T),
            map(f, out)
        )  # moved, mirrored, turned
    end
    two = [BOX, (2.0, -0.2, 2.2, 0.2, 0.05)]
    @test near(
        G.gap_graded_curve_nodes(NODES, two, T),
        G.gap_graded_curve_nodes(NODES, reverse(two), T)
    )  # zone order
    start = [(-0.1, -0.1, 0.3, 0.1, 0.03)]
    k = G.gap_graded_curve_nodes(NODES, start, T; keep_first=true)
    @test k[2] == NODES[2] && length(G.gap_graded_curve_nodes(NODES, start, T)) > length(k)  # a vertex interval kept
end
