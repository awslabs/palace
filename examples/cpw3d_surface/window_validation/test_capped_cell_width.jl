# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# P10b-3 rule CAPPED-CELL-WIDTH (fix vii; lane idv2-p10b3 FIX-NOTE s.10b): rule F3's capped pair
# measured by its row height h_n alone (the (0, K) cell's width in the (n, z) cross-section).
#   julia --project=. test_capped_cell_width.jl
using Test
using SHA
include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
const P = PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))
r = 0.005;
K = 8;
heights = [r * (2.0^k - 1.0) for k = 1:K]
# a chain along x: columns at the given stations, n rows each, rows along +y (test_chain_far_row.jl)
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
far(c, n; on=true, kw...) =
    P.chain_far_row(chain(c, n; kw...)..., heights, 16.0; capped_cell_width=on)
straight = collect(0.0:0.25:2.0);
ladder = [0.0, r, 3r, 7r, 15r, 31r, 0.25, 0.5]
@testset "chain_far_row with capped_cell_width" begin
    @test far(straight, fill(1, 9); on=false) == K   # today: a = t, 16 t >= every width
    @test far(straight, fill(1, 9)) == 5             # m8145's needle: a = h_1, w_5 = 16 r
    @test far(straight, fill(2, 9)) == 6             # a = h_2 = 3 r: w_6 = 32 r <= 48 r < w_7
    @test far(straight, fill(3, 9)) == 7             # a = h_3 = 7 r: w_7 = 64 r <= 112 r
    @test far(straight, fill(4, 9)) == K             # a = h_4 = 15 r: 240 r >= w_K
    @test far(straight, fill(K, 9)) == K             # full columns: not capped
    @test far(ladder, fill(1, 8)) == 5 == far(ladder, fill(1, 8); on=false)  # the vertex ladder: as F3
    @test P.chain_far_row(
        chain(straight, fill(1, 9))...,
        heights,
        NaN;
        capped_cell_width=true
    ) == K
    for turn in (0.3, 2.1, -1.2), shift in ((5.0, -3.0), (-0.7, 11.0))  # turned and moved: the same
        @test far(straight, fill(1, 9); turn=turn, shift=shift) == 5
    end
end
# m8145's case planted (FIX-NOTE s.10b): a 12 x 8 um two-plane window whose L2 (down, 4.8 um) is one
# ground over the box (no metal edge: no band of its own) and whose L1 holds a 0.04-um strip from
# wall to wall (no vertex, no ladder; its band columns capped at n = 1 by clearance: h_1 = r = 0.01
# <= 0.02 < h_2): at L2's surface every L1 row is out of range, the strip's column tops carry Z_K
# and its bases Z_0, fine there: the far cell of the capped columns is the needle
directory = mktempdir()
file_sha(path) = bytes2hex(open(sha256, path))
rect(x0, x1, y0, y1) = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
plane(name, z, facing, polygons) = Dict(
    "Name" => name,
    "SurfaceZ" => z,
    "Facing" => facing,
    "SubstrateThickness" => 20.0,
    "Polygons" =>
        [Dict("Conductor" => c, "Outer" => o, "Holes" => []) for (c, o) in polygons]
)
spec = P.read_polygon_set(
    Dict(
        "Version" => 1,
        "Name" => "capped-strip",
        "MatchingRadius" => 1.9,
        "Box" => Dict("X" => [0.0, 12.0], "Y" => [0.0, 8.0]),
        "Process" => Dict("MetalThickness" => 0.1, "Overetch" => 0.05),
        "Planes" => [
            plane(
                "L1",
                0.0,
                "up",
                [
                    ("ground", rect(0.0, 12.0, 0.0, 2.0)),
                    ("strip", rect(0.0, 12.0, 4.0, 4.04))
                ]
            ),
            plane("L2", 4.8, "down", [("ground", rect(0.0, 12.0, 0.0, 8.0))])
        ],
        "Vacuum" => Dict("Below" => 0.0, "Above" => 0.0),
        "Terminals" => ["strip"]
    )
)
const F3_RECORD = (;
    sweep=:graded,
    alpha=1.0,
    beta=3.0,
    region_grading=true,
    step_face_z_grading=:mirrored,
    vertex_column_grading=true,
    vertex_column_z_ratio=16.0
)
mesh(name; kw...) = P.mesh_polygon_window(
    spec,
    0.01,
    0.25,
    joinpath(directory, name);
    verbose=false,
    F3_RECORD...,
    kw...
)
far_rows(m) = m["graded_sweep"]["vertex_column_z_ratio"]["far_row_by_cross_section"]
@testset "a capped strip: absent = false byte for byte; on: its far row moves in, sound, recorded" begin
    m_absent, m_off = mesh("absent.msh2"), mesh("off.msh2"; capped_cell_width=false)
    m_on = mesh("on.msh2"; capped_cell_width=true)
    @test file_sha(joinpath(directory, "absent.msh2")) ==
          file_sha(joinpath(directory, "off.msh2"))
    @test !haskey(m_absent["graded_sweep"]["vertex_column_z_ratio"], "capped_cell_width")
    @test m_on["graded_sweep"]["vertex_column_z_ratio"]["capped_cell_width"] == true
    @test minimum(far_rows(m_on)) == 5 < minimum(far_rows(m_off))   # the strip's chains: a = h_1
    @test m_on["tetrahedra"] > m_off["tetrahedra"]
    @test m_on["nonpositive"] == 0
end
