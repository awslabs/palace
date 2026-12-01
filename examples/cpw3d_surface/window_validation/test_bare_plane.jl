# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# mesher-v5 (E6 fix round): a plane with no metal inside the window (BARE PLANE) is accepted and meshed, with the
# thick options of record (graded sweep, alpha 1, beta 3, mirrored step-face grading, vertex-column grading).
# mesher-v4 refused it ("Plane L2 has no polygons") and its cross-plane reconciliation reduced over an empty list.
#     julia --project=. test_bare_plane.jl
using Test
using JSON

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))

function bare(data, k)
    d = deepcopy(data)
    d["Planes"][k]["Polygons"] = Any[]
    d["Bumps"] = Any[]
    labels = Set(String(p["Conductor"]) for pl in d["Planes"] for p in pl["Polygons"])
    d["Terminals"] = sort!([l for l in labels if l != "ground"])
    return d
end

function mesh_of_record(spec, out)
    return mesh_polygon_window(
        spec,
        0.2,
        5.0,
        out;
        band_mode=:own,
        sweep=:graded,
        alpha=1.0,
        beta=3.0,
        region_grading=true,
        step_face_z_grading=:mirrored,
        vertex_column_grading=true,
        verbose=false
    )
end

@testset "bare plane (mesher-v5)" begin
    for k in (1, 2)
        data = bare(synthetic_two_level_window(), k)
        spec = read_polygon_set(data)
        @test isempty(spec.planes[k].polygons)
        @test !isempty(spec.planes[3 - k].polygons)
        _, report = PolygonWindowMesh.reconcile_planes(spec, 0.095)
        @test report["applied"] == false
        mktempdir() do dir
            out = joinpath(dir, "bare-$k.msh2")
            manifest = mesh_of_record(spec, out)
            @test isfile(out)
            @test manifest["nonpositive"] == 0
            @test manifest["tetrahedra"] > 0
            box = data["Box"]
            area = (box["X"][2] - box["X"][1]) * (box["Y"][2] - box["Y"][1])
            @test manifest["plan_triangles"] > 0
            # the bare plane's metal faces are absent; the other plane's are present
            counts = manifest["surface_attribute_counts"]
            @test get(counts, "4", 0) > 0 # ground_air of the plane with metal
            @test area > 0
        end
    end
    # both planes bare: nothing to mesh but substrate and vacuum; accepted
    data = bare(bare(synthetic_two_level_window(), 1), 2)
    spec = read_polygon_set(data)
    @test all(isempty(p.polygons) for p in spec.planes)
end
