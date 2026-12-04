# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# mesher-v5 (E6 fix round): a POCKET THAT COVERS THE WHOLE WINDOW (the DESIGN-C pocket cut's windows over its 20-um etched
# region) has a floor and no wall inside the box: meshed, with an empty wall group (mesher-v4 refused: "Physical surface
# pocket_wall_L1 (attribute 11459) is empty"); a pocket inside the window keeps its wall.
#     julia --project=. test_pocket_covers_window.jl
using Test
using JSON
include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))

rect(x0, x1, y0, y1) = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
opts = (
    verbose=false,
    band_mode=:own,
    sweep=:graded,
    alpha=1.0,
    beta=3.0,
    region_grading=true,
    step_face_z_grading=:mirrored,
    vertex_column_grading=true
)

@testset "pocket covering the window (mesher-v5)" begin
    mktempdir() do dir
        # a pocket may not lie under metal (the mesher refuses it): "covers" leaves L1 bare, "inside" sits in L1's gap
        for (name, outer, wall) in
            (("covers", rect(0, 80, 0, 60), false), ("inside", rect(10, 20, 23, 27), true))
            data = synthetic_two_level_window()
            if name == "covers"
                data["Planes"][1]["Polygons"] = Any[]
                data["Terminals"] = ["trace_l2"]
            end
            data["Cavities"] = [
                Dict(
                    "Plane" => "L1",
                    "Depth" => 5.0,
                    "Polygons" => [Dict("Outer" => outer)]
                )
            ]
            data["Bumps"] = Any[]  # a pocket may not hold a bump (the mesher refuses it: fail closed)
            m = mesh_polygon_window(
                read_polygon_set(data),
                0.2,
                5.0,
                joinpath(dir, name * ".msh2");
                opts...
            )
            counts = m["surface_attribute_counts"]
            @test get(counts, "11458", 0) > 0  # the floor
            @test (get(counts, "11459", 0) > 0) == wall
            @test m["nonpositive"] == 0
        end
    end
end
