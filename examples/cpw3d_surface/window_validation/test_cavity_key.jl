# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Tests of the cavity and ends keys (mesher-v3 of the lineage: lane pocketref, decision 2359 (A),
# ruling 2361) on invented windows with known answers:
#   julia --project=. test_cavity_key.jl
#   (1) no key: the mesh before the union rules BYTE FOR BYTE on the synthetic two-level window
#       (pinned_mesh_sha256.jl, compared on the platform it was recorded on);
#   (2) one rectangular pocket in the L1 gap under the L2 trace (its outline crosses two L2 metal
#       edges): floor = a b, walls = 2 (a + b) (Depth - Overetch), the SA lost = the opening a b,
#       the volume moved from substrate to vacuum = a b (Depth - Overetch), attributes 11458 / 11459;
#   (3) a pocket reaching the box wall (the wall edge is no pocket wall);
#   (4) a pocket whose edge lies ON an L1 metal edge (the wall stands on the metal edge);
#   (5) Exterior.EndsAttribute: the two z-end faces = 2 x the box area as 11460, removed from 3;
#   (6) refusals: pocket over L1 metal, on the down-facing plane, too deep, a wrong ends value.

using Test
using JSON
using SHA

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))
include(joinpath(@__DIR__, "pinned_mesh_sha256.jl"))
const PWM = PolygonWindowMesh

const OPTS = (
    verbose=false,
    sweep=:graded,
    step_face_z_grading=:mirrored,
    vertex_column_grading=true
)
const R, T = 0.05, 5.0
directory = mktempdir()
rect(x0, x1, y0, y1) = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
function variant(base; cavity=nothing, ends=false)
    data = deepcopy(base)
    cavity === nothing || (
        data["Cavities"] = [
            Dict("Plane" => "L1", "Depth" => 5.0, "Polygons" => [Dict("Outer" => cavity)])
        ]
    )
    ends && (data["Exterior"] = Dict("EndsAttribute" => 11460))
    return data
end
run(data, name) = mesh_polygon_window(
    read_polygon_set(data),
    R,
    T,
    joinpath(directory, name * ".msh2");
    OPTS...
)
area(m, a) = get(m["surface_area_um2"], string(a), 0.0)
volume(m, a) = m["graded_sweep"]["expected_volume_um3"][string(a)]
filesha(name) = bytes2hex(open(sha256, joinpath(directory, name * ".msh2")))
const H = 5.0 - 0.05

base = synthetic_two_level_window()

@testset "(1) no key = the mesh before the union byte for byte" begin
    m3 = run(base, "none-v3")
    if pinned_mesh_platform()
        @test filesha("none-v3") == PINNED_MESH_SHA256[("synthetic", "record", R, T)]
    end
    @test !haskey(m3, "cavities")
end

m0 = run(base, "none")
@testset "(2) one rectangular pocket under the L2 trace" begin
    a, b = 3.0, 13.0
    m = run(variant(base; cavity=rect(41.5, 44.5, 23.5, 36.5)), "pocket")
    @test isapprox(area(m, 11458), a * b; rtol=1e-9)
    @test isapprox(area(m, 11459), 2 * (a + b) * H; rtol=1e-9)
    @test isapprox(area(m0, 6) - area(m, 6), a * b; rtol=1e-9)
    @test isapprox(volume(m, 2) - volume(m0, 2), a * b * H; rtol=1e-9)
    @test isapprox(volume(m0, 1) - volume(m, 1), a * b * H; rtol=1e-9)
    @test m["cavities"][1]["floor_z_um"] == -5.0
    for k in ("3", "4", "5", "7", "8", "10", "11")
        @test isapprox(area(m, k), area(m0, k); rtol=1e-10)
    end
end

@testset "(3) a pocket reaching the box wall" begin
    data = deepcopy(base)
    # L1 ground with a notch [20, 40] x [52, 60] open to the wall y = 60 (outer loop, CCW).
    ground = data["Planes"][1]["Polygons"][1]
    ground["Outer"] = [
        [0.0, 0.0],
        [80.0, 0.0],
        [80.0, 60.0],
        [40.0, 60.0],
        [40.0, 52.0],
        [20.0, 52.0],
        [20.0, 60.0],
        [0.0, 60.0]
    ]
    a, b = 12.0, 5.0
    m = run(variant(data; cavity=rect(24.0, 36.0, 55.0, 60.0)), "wallpocket")
    mw = run(data, "wallnone")
    @test isapprox(area(m, 11458), a * b; rtol=1e-9)
    @test isapprox(area(m, 11459), (a + 2b) * H; rtol=1e-9)
    @test isapprox(area(m, 3), area(mw, 3); rtol=1e-10)  # the pocket's end on the wall stays exterior
    @test isapprox(area(mw, 6) - area(m, 6), a * b; rtol=1e-9)
end

@testset "(4) a pocket edge on an L1 metal edge" begin
    a, b = 4.5, 13.0  # x [41.5, 46]: the L1 hole's edge x = 46 is ground metal
    m = run(variant(base; cavity=rect(41.5, 46.0, 23.5, 36.5)), "metalpocket")
    @test isapprox(area(m, 11458), a * b; rtol=1e-9)
    @test isapprox(area(m, 11459), 2 * (a + b) * H; rtol=1e-9)
    @test isapprox(area(m0, 6) - area(m, 6), a * b; rtol=1e-9)
end

@testset "(5) Exterior.EndsAttribute" begin
    m = run(variant(base; ends=true), "ends")
    @test isapprox(area(m, 11460), 2 * 80.0 * 60.0; rtol=1e-9)
    @test isapprox(area(m0, 3) - area(m, 3), 2 * 80.0 * 60.0; rtol=1e-9)
    @test m["exterior_ends_attribute"] == 11460
end

@testset "(6) refusals" begin
    @test_throws ErrorException run(
        variant(base; cavity=rect(30.0, 44.5, 23.5, 36.5)),
        "over-metal"
    )
    down = variant(base; cavity=rect(41.5, 44.5, 23.5, 36.5))
    down["Cavities"][1]["Plane"] = "L2"
    @test_throws ErrorException read_polygon_set(down)
    deep = variant(base; cavity=rect(41.5, 44.5, 23.5, 36.5))
    deep["Cavities"][1]["Depth"] = 20.0
    @test_throws ErrorException read_polygon_set(deep)
    wrong = variant(base; ends=true)
    wrong["Exterior"]["EndsAttribute"] = 143
    @test_throws ErrorException read_polygon_set(wrong)
end
