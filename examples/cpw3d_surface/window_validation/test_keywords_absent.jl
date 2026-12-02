# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Every union keyword absent, or given at its off value, writes the mesh this mesher wrote before
# the union rules were merged, byte for byte (pinned_mesh_sha256.jl; lane idv2-p10b1, mutation M12):
# the synthetic two-level window under the repository's option sets "default" and "record" (the
# graded sweep with the mirrored step-face z grading and the vertex column grading); under
# "gmshband" (Gmsh's own band, not reproducible run to run) the counts only.
# Off values: port_faces empty, size_at_R_um NaN, local_boxes empty, vertex_ladder_um NaN,
# vertex_column_z_ratio NaN (F3 off), gap_stations false (B11 off).
#   julia --project=. test_keywords_absent.jl

using Test
using SHA

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))
include(joinpath(@__DIR__, "pinned_mesh_sha256.jl"))

const OPTION_SETS = Dict(
    "default" => (;),
    "gmshband" => (; band_mode=:gmsh),
    "record" => (;
        sweep=:graded,
        alpha=1.0,
        beta=3.0,
        region_grading=true,
        step_face_z_grading=:mirrored,
        vertex_column_grading=true
    )
)
const UNION_KEYWORDS_OFF = (;
    port_faces=PolygonWindowMesh.PortFace[],
    size_at_R_um=NaN,
    local_boxes=NTuple{5, Float64}[],
    vertex_ladder_um=NaN,
    vertex_column_z_ratio=NaN,
    gap_stations=false
)

directory = mktempdir()
file_sha(path) = bytes2hex(open(sha256, path))

@testset "union keywords absent = the meshes before the union" begin
    for ((input, set, r, t), pinned) in sort!(collect(PINNED_MESH_SHA256); by=first)
        input == "synthetic" || continue
        spec = read_polygon_set(synthetic_two_level_window())
        name = "$(set)-$(r)-$(t)"
        absent = joinpath(directory, "$name-absent.msh2")
        off = joinpath(directory, "$name-off.msh2")
        m_absent =
            mesh_polygon_window(spec, r, t, absent; verbose=false, OPTION_SETS[set]...)
        m_off = mesh_polygon_window(
            spec,
            r,
            t,
            off;
            verbose=false,
            OPTION_SETS[set]...,
            UNION_KEYWORDS_OFF...
        )
        @test file_sha(absent) == file_sha(off)
        @test m_absent["tetrahedra"] == m_off["tetrahedra"] &&
              m_absent["nodes"] == m_off["nodes"]
        if pinned_mesh_platform()
            @test file_sha(absent) == pinned
        end
    end
end

@testset "union keywords off under Gmsh's band: the same counts" begin
    spec = read_polygon_set(synthetic_two_level_window())
    run(name, keywords) = mesh_polygon_window(
        spec,
        0.2,
        5.0,
        joinpath(directory, name);
        verbose=false,
        OPTION_SETS["gmshband"]...,
        keywords...
    )
    m_absent, m_off = run("gmsh-absent.msh2", (;)), run("gmsh-off.msh2", UNION_KEYWORDS_OFF)
    for key in ("nodes", "tetrahedra", "surface_triangles", "volume_attribute_counts")
        @test m_absent[key] == m_off[key]
    end
end
