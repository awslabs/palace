# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Tests of the wall bound IN THE WALL COLUMNS (ruling P10BC-R91; ME-R41 (2): no wall triangle edge
# along z above the bound): `z_interval_max_um` also caps the z list of every region node on the
# box wall (graded_sweep.jl `cap_wall_lists!`, `bounded_superset`); interior nodes keep theirs.
#   julia --project=. test_wall_columns.jl
#   (1) bounded_superset: the base kept, every interval within the bound, the farthest level taken;
#       refused where two adjacent levels are farther apart than the bound;
#   (2) cap_wall_lists!: a wall region node takes the coarsest list of its ladder within the bound
#       (else ONE bounded superset of Z_K), a band node and an interior node keep theirs;
#   (3) the synthetic TWO-PLANE window meshed (graded sweep): without the keyword its wall holds
#       z edges above the bound; with it every wall edge along z is within the bound and the record
#       names the nodes it moved.

using Test
import Gmsh: gmsh

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))
const PWM = PolygonWindowMesh

const OPTS = (
    verbose=false,
    sweep=:graded,
    step_face_z_grading=:mirrored,
    vertex_column_grading=true
)
const R, T = 0.05, 5.0
directory = mktempdir()
thick(name; kw...) = mesh_polygon_window(
    read_polygon_set(synthetic_two_level_window()),
    R,
    T,
    joinpath(directory, name * ".msh2");
    OPTS...,
    kw...
)

# The longest edge along z (|e_z| >= 0.9 |e|) of the wall triangles (exterior_boundary) of a mesh.
function longest_wall_z_edge(name)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(joinpath(directory, name * ".msh2"))
    longest = 0.0
    for (dim, tag) in gmsh.model.getPhysicalGroups(2)
        gmsh.model.getPhysicalName(dim, tag) == "exterior_boundary" || continue
        for entity in gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
            _, _, nodes = gmsh.model.mesh.getElements(2, entity)
            for t in Iterators.partition(vcat(nodes...), 3)
                x = [gmsh.model.mesh.getNode(n)[1] for n in t]
                for (a, b) in ((1, 2), (2, 3), (3, 1))
                    e = x[b] .- x[a]
                    L = hypot(e...)
                    abs(e[3]) >= 0.9 * L && (longest = max(longest, L))
                end
            end
        end
    end
    gmsh.finalize()
    return longest
end

@testset "(1) bounded_superset" begin
    zs = [0.0, 0.5, 1.0, 1.5, 2.0, 3.5, 4.0, 5.0, 6.0]
    @test PWM.bounded_superset(zs, [1, 5, 9], 1.6) == [1, 4, 5, 6, 8, 9]
    @test PWM.bounded_superset(zs, [1, 5, 9], 10.0) == [1, 5, 9]   # nothing added within the bound
    @test_throws ErrorException PWM.bounded_superset([0.0, 3.0], [1, 2], 1.0)
end

@testset "(2) cap_wall_lists!: the wall region nodes only" begin
    zs = collect(0.0:0.5:6.0)
    base_lists() = [collect(1:13), collect(1:2:13), collect(1:4:13), [1, 13]]
    # rows = 1: list 2 = Z_K, 3 and 4 the ladder; node 1 a band node, nodes 2-6 region nodes
    node_row = [0, -1, -1, -1, -1, -1]
    edges = Dict((1, 2) => [1], (2, 3) => [1], (3, 4) => [1, 2], (4, 5) => [2, 3], (5, 6) => [3])
    lists, node_list = base_lists(), [1, 4, 4, 3, 4, 2]
    @test PWM.cap_wall_lists!(node_list, lists, zs, 1, node_row, edges, 1.0) == 3
    @test node_list == [1, 2, 2, 3, 2, 2] && length(lists) == 4   # node 4 (interior) keeps 3
    lists, node_list = base_lists(), [1, 4, 4, 3, 4, 2]
    @test PWM.cap_wall_lists!(node_list, lists, zs, 1, node_row, edges, 0.7) == 4
    @test node_list == [1, 5, 5, 3, 5, 5] && length(lists) == 5 && lists[5] == collect(1:13)
    lists, node_list = base_lists(), [1, 4, 4, 3, 4, 2]   # the COARSEST list within the bound
    @test PWM.cap_wall_lists!(node_list, lists, zs, 1, node_row, edges, 2.0) == 3
    @test node_list == [1, 3, 3, 3, 3, 2] && length(lists) == 4
end

@testset "(3) a two-plane window: no wall edge along z above the bound" begin
    thick("off")
    off = longest_wall_z_edge("off")
    bound = 0.5 * off
    m = thick("on"; z_interval_max_um=bound)
    on = longest_wall_z_edge("on")
    @test off > bound
    @test on <= bound * (1.0 + 1.0e-9)
    @test m["graded_sweep"]["wall_z_capped_plan_nodes"] > 0
    @test !haskey(thick("off2")["graded_sweep"], "wall_z_capped_plan_nodes")   # off: no record
end
