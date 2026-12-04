# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Tests of the DieFootprint key (P10b-3 fix (i): the top chip's die ending inside a cut) on
# the synthetic two-level window with L2's die cut at y = 50 (L2 ground ends at y = 46):
#   julia --project=. test_die_footprint.jl
#   (1) no key: the pinned mesh byte for byte;
#   (2) thick: the die wall (11462) = 80 x (20 - 0.05) um^2, the substrate lost = the
#       off-die strip 80 x 10 x (20 - 0.05) um^3, the SA lost = its trench floor 800 um^2;
#   (3) thick and thin agree on the material at probes on both sides of the die edge at
#       every depth of L2's substrate, and the thin wall is 11462 too;
#   (4) refusals: L2 metal or a bump off the die (DIE-METAL).

using Test
using JSON
using SHA
import Gmsh: gmsh

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))
include(joinpath(@__DIR__, "pinned_mesh_sha256.jl"))
const THIN = joinpath(@__DIR__, "..", "..", "surface_response_identification")
include(joinpath(THIN, "mesh_thin_window.jl"))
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
run_thick(data, name) = mesh_polygon_window(
    read_polygon_set(data),
    R,
    T,
    joinpath(directory, name * ".msh2");
    OPTS...
)
area(m, a) = get(m["surface_area_um2"], string(a), 0.0)
volume(m, a) = m["graded_sweep"]["expected_volume_um3"][string(a)]
filesha(name) = bytes2hex(open(sha256, joinpath(directory, name * ".msh2")))
const WALL = 20.0 - 0.05 # L2's substrate below its trench (um)

# L2 ground ends at y = 46 (a dicing lane), L2's die at y = 50; the box is 80 x 60 um.
function cut_die(base; footprint=true, ground_top=46.0)
    data = deepcopy(base)
    ground = data["Planes"][2]["Polygons"][1]
    ground["Outer"] = rect(0.0, 80.0, 0.0, ground_top)
    footprint && (
        data["DieFootprint"] = [
            Dict("Plane" => "L2", "Polygons" => [Dict("Outer" => rect(0, 80.0, 0, 50.0))])
        ]
    )
    return data
end

# The thin mesher's chip description (its own attribute numbers; volumes 2 / 1 / 3).
const CHIP = Dict(
    "Name" => "synthetic",
    "Bump" => [131],
    "Exterior" => [132],
    "Planes" => [
        Dict("Name" => "L1", "Attributes" => [95], "Gap" => [124]),
        Dict("Name" => "L2", "Attributes" => [106], "Gap" => [26])
    ],
    "Volumes" => Dict("Substrate" => [2, 1], "Vacuum" => 3),
    "TerminalAttributeBase" => 1000
)
function run_thin(data, name)
    w, c = joinpath(directory, name * "-thin.json"), joinpath(directory, "chip.json")
    open(io -> JSON.print(io, data), w, "w")
    open(io -> JSON.print(io, CHIP), c, "w")
    out = joinpath(directory, name * "-thin.msh2")
    return mesh_thin_window(w, c, out, 4.0, 40.0), out
end

# The physical volume of the element holding each point, and a surface group's area.
function read_mesh(path, points, surface)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(path)
    vols = map(points) do p
        tag = gmsh.model.mesh.getElementByCoordinates(p[1], p[2], p[3], 3)[1]
        entity = gmsh.model.mesh.getElement(tag)[4]
        return only(gmsh.model.getPhysicalGroupsForEntity(3, entity))
    end
    total = 0.0
    groups = gmsh.model.getPhysicalGroups(2)
    present = (2, surface) in groups
    for entity in (present ? gmsh.model.getEntitiesForPhysicalGroup(2, surface) : [])
        _, _, nodes = gmsh.model.mesh.getElements(2, entity)
        for t in Iterators.partition(vcat(nodes...), 3)
            a, b, c = (gmsh.model.mesh.getNode(n)[1] for n in t)
            u, v = b .- a, c .- a
            total +=
                0.5 * hypot(
                    u[2] * v[3] - u[3] * v[2],
                    u[3] * v[1] - u[1] * v[3],
                    u[1] * v[2] - u[2] * v[1]
                )
        end
    end
    gmsh.finalize()
    return vols, total
end

base = synthetic_two_level_window()
# Probes 2 um on each side of the die edge (y = 50) at x = 20, at L2's G6 depths into its
# substrate (z = 4.8 + d) and in L1's substrate (z = -d) for contrast.
const DEPTHS = [0.5, 2.0, 5.0, 10.0, 19.5]
const PROBES = [[20.0, y, z] for y in (48.0, 52.0) for z in vcat(4.8 .+ DEPTHS, -DEPTHS)]

@testset "(1) no key = the pinned mesh byte for byte" begin
    m = run_thick(base, "none")
    if pinned_mesh_platform()
        @test filesha("none") == PINNED_MESH_SHA256[("synthetic", "record", R, T)]
    end
    @test !haskey(m, "die_footprints")
end

m0 = run_thick(cut_die(base; footprint=false), "lane")
m = run_thick(cut_die(base), "die")
@testset "(2) thick: the die wall, the substrate and the SA lost off the die" begin
    @test isapprox(area(m, 11462), 80.0 * WALL; rtol=1e-9)
    @test area(m, 11461) == 0.0
    @test isapprox(volume(m0, 1) - volume(m, 1), 80.0 * 10.0 * WALL; rtol=1e-9)
    @test isapprox(volume(m, 2) - volume(m0, 2), 80.0 * 10.0 * WALL; rtol=1e-9)
    @test isapprox(area(m0, 6) - area(m, 6), 80.0 * 10.0; rtol=1e-9)
    for k in ("3", "4", "5", "7", "8", "10", "11")
        @test isapprox(area(m, k), area(m0, k); rtol=1e-10)
    end
    @test m["die_footprints"][1]["plane"] == "L2"
    @test isapprox(m["die_footprints"][1]["outline_um"], 80.0; rtol=1e-12)
end

@testset "(3) thick and thin agree with the die at every depth, on both sides" begin
    expected = [y < 50.0 || z < 0.0 ? :substrate : :vacuum for (_, y, z) in PROBES]
    thick, thick_wall = read_mesh(joinpath(directory, "die.msh2"), PROBES, 11462)
    @test [a == 1 ? :substrate : :vacuum for a in thick] == expected
    @test all(a -> a in (1, 2), thick)
    thin_record, thin_path = run_thin(cut_die(base), "die")
    thin, thin_wall = read_mesh(thin_path, PROBES, 11462)
    @test [a == 3 ? :vacuum : :substrate for a in thin] == expected
    @test all(a -> a in (1, 2, 3), thin)
    @test isapprox(thick_wall, 80.0 * WALL; rtol=1e-9)
    @test isapprox(thin_wall, 80.0 * 20.0; rtol=1e-9) # the thin set has no trench
    @test thin_record["DieFootprint"]["Planes"] == ["L2"]
    _, lane_path = run_thin(cut_die(base; footprint=false), "lane")
    lane, lane_wall = read_mesh(lane_path, PROBES, 11462)
    @test all(a -> a != 3, lane) && lane_wall == 0.0
end

@testset "(4) refusals: metal or a bump off the die" begin
    @test_throws r"DIE-METAL" run_thick(cut_die(base; ground_top=55.0), "metal-off")
    data = cut_die(base)
    bump = data["Bumps"][1]
    bump["Footprint"] = [[p[1], p[2] + 47.0] for p in bump["Footprint"]]
    @test_throws r"DIE-METAL" run_thick(data, "bump-off")
end

# P10b-3 fix (i-a): the ground film runs to the die's edge (DESIGN-K corner single vertex m0's
# shape: L1 all ground, L2's metal = its die): no plane has bare substrate on its die, so
# substrate_air is empty.
metal(y1) = [Dict("Conductor" => "ground", "Outer" => rect(0, 80.0, 0, y1), "Holes" => [])]
@testset "(5) a plane all metal on its die: no substrate_air; the rule's predicate" begin
    data = cut_die(base; ground_top=50.0)
    data["Planes"][1]["Polygons"], data["Planes"][2]["Polygons"] = metal(60.0), metal(50.0)
    data["Terminals"] = String[]
    full = run_thick(data, "full-metal")
    @test area(full, 6) == 0.0
    @test isapprox(area(full, 11462), 80.0 * 20.0; rtol=1e-9) # substrate + the film step
    spec, class = read_polygon_set(base), PWM.PartitionClass
    @test PWM.has_bare_substrate(spec, [class(["ground", ""], 0, 0, 0, 0)])
    @test !PWM.has_bare_substrate(spec, [class(["ground", "ground"], 0, 0, 0, 0)])
    @test !PWM.has_bare_substrate(spec, [class(["ground", ""], 0, 0, 0, 2)]) # L2 off die
end
