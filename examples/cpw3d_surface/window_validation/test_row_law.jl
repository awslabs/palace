# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# lane nested-levels (nested-levels-review.md MINOR-3): unit tests of the row law (row_law :today | :nested).
#     julia --project=. test_row_law.jl
include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
using Test
const G = PolygonWindowMesh
const R = 0.01

@testset "row law" begin
    # today's row ends r (2^k - 1), bit for bit; nested r 2^(k - 1): level r/2 = level r plus one row at the edge
    @test G.band_heights(R, 2.0, 3) == [R * (2.0^k - 1.0) for k = 1:3]
    hr, h2 = G.band_heights(R, 2.0, 8; row_law=:nested), G.band_heights(R / 2, 2.0, 9; row_law=:nested)
    @test hr == [R * 2.0^(k - 1) for k = 1:8]
    @test h2[2:end] == hr
    # the capped rows: halving r adds exactly one row below the same top (no clamp at rows_max here)
    for d in (0.03, 0.2, 0.75, 3.0)
        @test G.nested_cap_rows(d, R / 2, 9) == G.nested_cap_rows(d, R, 8) + 1
        @test G.band_cap_rows(d, R, 8; row_law=:nested) == G.nested_cap_rows(d, R, 8)
    end
    @test G.nested_cap_rows(3.0, R, 8; growth=2.0) == G.nested_cap_rows(3.0, R, 8)
    # the vertex ladder's stations: every station at r is a station at r/2, to the bit
    for phi in (pi / 2, pi / 3, 3pi / 4)
        s1 = G.vertex_ladder_stations(20.0, 0.25, R, phi; row_law=:nested)
        s2 = G.vertex_ladder_stations(20.0, 0.25, R / 2, phi; row_law=:nested)
        @test !isempty(s1) && all(a in s2 for a in s1) && length(s2) == length(s1) + 1
    end
end
