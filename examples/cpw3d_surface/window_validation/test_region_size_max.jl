# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Tests of the cap ladder's keyword `region_size_max_um` (ruling P10BC-R100: the region's plan
# size max of a thick mesh is min(REGION_MESH_SIZE_MAX_UM, it): Gmsh's Mesh.MeshSizeMax, the
# region size field's largest size, the graded sweep's plan size) on the synthetic two-level window:
#   julia --project=. test_region_size_max.jl
#   (1) off (NaN, the default) and at REGION_MESH_SIZE_MAX_UM itself: the mesh of the keyword
#       absent, byte for byte (the absent mesh is test_keywords_absent.jl's pinned one); no record
#       when off;
#   (2) on below it (plan only): the value recorded in the manifest and in the band's region
#       grading, more plan triangles (also with no region grading, where Gmsh's MeshSizeMax alone
#       caps the region); a value above REGION_MESH_SIZE_MAX_UM records the mesher's own size;
#   (3) zero or below is refused.

using Test
using SHA

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))

const RECORD = (
    verbose=false,
    sweep=:graded,
    alpha=1.0,
    beta=3.0,
    region_grading=true,
    step_face_z_grading=:mirrored,
    vertex_column_grading=true
)
const SIZE_MAX = PolygonWindowMesh.REGION_MESH_SIZE_MAX_UM
directory = mktempdir()
file_sha(path) = bytes2hex(open(sha256, path))
window(name, r, t; kw...) = mesh_polygon_window(
    read_polygon_set(synthetic_two_level_window()),
    r,
    t,
    joinpath(directory, name * ".msh2");
    RECORD...,
    kw...
)

@testset "region_size_max_um off: the mesh of the keyword absent" begin
    m_absent = window("absent", 0.2, 5.0)
    m_off = window("off", 0.2, 5.0; region_size_max_um=NaN)
    m_at = window("at", 0.2, 5.0; region_size_max_um=SIZE_MAX)
    absent = file_sha(joinpath(directory, "absent.msh2"))
    @test file_sha(joinpath(directory, "off.msh2")) == absent
    @test file_sha(joinpath(directory, "at.msh2")) == absent
    @test !haskey(m_absent, "region_size_max_um") && !haskey(m_off, "region_size_max_um")
    @test m_at["region_size_max_um"] == SIZE_MAX
    @test m_at["tetrahedra"] == m_absent["tetrahedra"]
    @test m_at["graded_sweep"]["region_size_max_um"] == SIZE_MAX
end

@testset "region_size_max_um on: recorded where it acts" begin
    m0 = window("plan-off", 0.2, 5.0; plan_only=true)
    cap = 2.0
    m1 = window("plan-on", 0.2, 5.0; plan_only=true, region_size_max_um=cap)
    @test m1["region_size_max_um"] == cap
    @test m1["band"]["region_grading"]["size_max_um"] == cap
    @test m0["band"]["region_grading"]["size_max_um"] == SIZE_MAX
    @test m1["plan_triangles"] > m0["plan_triangles"]
    m2 = window("plan-above", 0.2, 5.0; plan_only=true, region_size_max_um=1.0e6)
    @test m2["region_size_max_um"] == SIZE_MAX
    @test m2["plan_triangles"] == m0["plan_triangles"]
    # without the region grading no size field holds the region: Gmsh's Mesh.MeshSizeMax alone caps it
    flat(name; kw...) = mesh_polygon_window(
        read_polygon_set(synthetic_two_level_window()),
        0.2,
        5.0,
        joinpath(directory, name * ".msh2");
        merge(RECORD, (region_grading=false, plan_only=true))...,
        kw...
    )
    m3 = flat("plan-flat-off")
    m4 = flat("plan-flat-on"; region_size_max_um=cap)
    @test m4["plan_triangles"] > m3["plan_triangles"]
    for (name, bad) in (("zero", 0.0), ("negative", -1.0))
        refused = (plan_only=true, region_size_max_um=bad)
        @test_throws ErrorException window(name, 0.2, 5.0; refused...)
    end
end
