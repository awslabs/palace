# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# Rule F3 (the vertex-column z rule; lane bld-cut ADDENDUM 3): chain_far_row on synthetic chains.
#   julia --project=. test_chain_far_row.jl
using Test
include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
const P = PolygonWindowMesh
r = 0.005;
K = 8;
heights = [r * (2.0^k - 1.0) for k = 1:K]
# a chain along x: columns at the given stations, n rows each, rows along +y; optional turn and shift of the whole plan
function chain(stations, n; turn=0.0, shift=(0.0, 0.0))
    xy, rows = P.Point2[], Vector{Int}[]
    c, s = cos(turn), sin(turn)
    put(x, y) =
        (push!(xy, (c * x - s * y + shift[1], s * x + c * y + shift[2])); length(xy))
    for (i, x) in enumerate(stations)
        push!(rows, [put(x, 0.0); [put(x, heights[k]) for k = 1:n[i]]])
    end
    return P.GradedChain(false, 1, rows),
    P.PlanMesh(xy, NTuple{3, Int}[], Int[], P.PartitionClass[], falses(0), P.GradedChain[])
end
straight = collect(0.0:0.25:2.0);
ladder = [0.0, r, 3r, 7r, 15r, 31r, 0.25, 0.5]
@testset "chain_far_row" begin
    @test P.chain_far_row(chain(ladder, fill(1, 8))..., heights, NaN) == K          # off: the recorded meshes
    @test P.chain_far_row(chain(straight, fill(1, 9))..., heights, 16.0) == K       # straight capped run: a = t
    @test P.chain_far_row(chain(ladder, fill(1, 8))..., heights, 16.0) == 5         # vertex ladder: a = r, w_5 = 16 r
    @test P.chain_far_row(chain(ladder, fill(K, 8))..., heights, 16.0) == K         # full columns: not capped
    @test P.chain_far_row(chain(ladder, [K, K, 2, 2, K, K, K, K])..., heights, 16.0) == 7  # pair (3r, 7r): a = 4 r, w_7 = 64 r
    for turn in (0.3, 2.1, -1.2), shift in ((5.0, -3.0), (-0.7, 11.0))              # turned and moved: the same
        @test P.chain_far_row(
            chain(ladder, fill(1, 8); turn=turn, shift=shift)...,
            heights,
            16.0
        ) == 5
    end
end
