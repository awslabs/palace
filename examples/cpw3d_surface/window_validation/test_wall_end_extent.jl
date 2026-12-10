# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Tests of the wall bound at a wall end (structured_band.jl `cap_wall_end_extent!`; MINORS-OWED 162 (a)): in the graded
# sweep an end column's far wall cell runs from its base to its top, h_K / sin(theta) along the wall.
#   julia --project=. test_wall_end_extent.jl
#   (1) chain_columns at a shallow wall end (15 deg, 1 / sin = 3.86): off (NaN, the default) the columns as before; on
#       (1.9 um) the end column keeps the rows whose far cell and band cell lie within the bound (0.32 x 3.86 um), the
#       other end (1 / sin = 1.04) and every inner column unchanged, every band triangle positive, the count recorded;
#   (2) the trigger is the gate's own bar, bound x (1 + 1e-6) (devcut.gates.WALL_EXTENT_MARGIN), on the points as
#       written (%.16g): a top edge of bound x (1 + 0.5e-6) stays (the gate passes it), one of bound x (1 + 1.5e-6) is
#       capped; a neighbour whose top lies beyond the bound leaves one row; the band's top edge
#       to the neighbour's top (the region triangle's edge on the box's top / bottom face) triggers alone; a bound whose
#       trigger lies between the far reading unwritten and written (one ulp apart, at 17 deg) caps (MINOR-2);
#   (3) a hand-made one-plane window whose metal edge leaves the box wall at 15 deg, meshed with the builders' thick
#       options (graded sweep, z_interval_max_um 1.9, region_size_max_um 0.672): without the wall-end bound (the
#       builders' first walk, BF-R11, R14) nothing is capped and a wall triangle exceeds 1.9 um; with it (the retry)
#       every wall triangle within 1.9 um along x and along y, the record names the capped column; the same a quarter
#       turn on (an x = const wall, MINOR-1); the synthetic two-level window with the bound carries no such record.

using Test
import Gmsh: gmsh

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))
const PWM = PolygonWindowMesh

const THETA = deg2rad(15.0)
const BOUND = 1.9
near(p, q; atol=1.0e-12) = hypot(p[1] - q[1], p[2] - q[2]) <= atol

# An open chain leaving the wall y = 0 at (0, 0) at 15 deg, bases 0.25 um apart, ending on a wall x = const; the
# partition above the chain: the start column runs along y = 0 towards -x, the end column up the far wall.
shallow_chain(t=THETA) = PWM.MetalChain(false, [(0.25k * cos(t), 0.25k * sin(t)) for k = 0:8], fill(1, 8), fill(false, 9),
                                         (-1.0, 0.0), (0.0, 1.0), 1, 2)

function band(chain, heights; kw...)
    statistics = PWM.BandStatistics()
    n = length(chain.bases) - 1
    columns, _, node_rows = PWM.chain_columns(chain, fill(length(heights), n), fill(Inf, n), heights,
                                              deg2rad(90.0), statistics; kw...)
    triangles = NTuple{3, PWM.Point2}[]
    for c = 1:(length(columns) - 1)
        PWM.push_band_elements!(triangles, columns[c], columns[c + 1], statistics, "test")
    end
    return columns, node_rows, triangles, statistics
end

const HEIGHTS = PWM.band_heights(0.01, 2.0, 8; row_law=:nested)

@testset "cap_wall_end_extent!: a shallow wall end" begin
    @test HEIGHTS ≈ [0.01 * 2.0^(k - 1) for k = 1:8]
    off_columns, off_rows, _, off = band(shallow_chain(), HEIGHTS)
    nan_columns, nan_rows, _, _ = band(shallow_chain(), HEIGHTS; wall_end_extent_um=NaN)
    @test nan_rows == off_rows && all(c -> c[1].nodes == c[2].nodes, zip(nan_columns, off_columns))
    @test off.max_wall_end_scale ≈ 1 / sin(THETA) && off.wall_end_extent_capped == 0
    # the clearance leaves the start column 7 rows: its far cell 0.64 / sin 15 deg = 2.47 um, beyond the bound
    @test off_rows[1] == 7 && near(off_columns[1].nodes[end], (-0.64 / sin(THETA), 0.0))
    columns, rows, triangles, on = band(shallow_chain(), HEIGHTS; wall_end_extent_um=BOUND)
    @test rows[1] == 6 && near(columns[1].nodes[end], (-0.32 / sin(THETA), 0.0))
    @test columns[1].nodes == off_columns[1].nodes[1:6]
    @test rows[2:end] == off_rows[2:end] && all(c -> c[1].nodes == c[2].nodes, zip(columns[2:end], off_columns[2:end]))
    @test on.wall_end_extent_capped == 1 && on.collapse_triangles > off.collapse_triangles
    @test all(t -> PWM.orient(t...) > 0.0, triangles)
    # the end cell (base, top, the neighbour's base and top) within the bound along x and y
    @test PWM.axis_extent((columns[1].base, columns[1].nodes[end], columns[2].base, columns[2].nodes[end])) <= BOUND
    # the mirror image walked the other way: the shallow end is the chain's LAST column, its neighbour the one before
    mirror = PWM.MetalChain(false, [(-p[1], p[2]) for p in reverse(shallow_chain().bases)], fill(1, 8), fill(false, 9),
                            (0.0, 1.0), (1.0, 0.0), 1, 2)
    m_columns, m_rows, m_triangles, m_on = band(mirror, HEIGHTS; wall_end_extent_um=BOUND)
    @test m_rows == reverse(rows) && near(m_columns[end].nodes[end], (0.32 / sin(THETA), 0.0))
    @test m_on.wall_end_extent_capped == 1 && all(t -> PWM.orient(t...) > 0.0, m_triangles)
end

@testset "cap_wall_end_extent!: the trigger is the gate's refusal" begin
    # the clearance leaves the neighbour 7 rows too: its top leans away from the wall end, so the band's top edge to it
    # (2.55 um) is longer than the far wall cell (2.47 um)
    off, rows, _, _ = band(shallow_chain(), HEIGHTS)
    far = 0.64 / sin(THETA)
    edge = PWM.axis_extent((off[1].nodes[end], off[2].nodes[end]))
    @test rows[1:2] == [7, 7] && edge > far + 0.05
    @test PWM.WALL_EXTENT_MARGIN == 1.0e-6 && PWM.written(0.1 + 0.2) == 0.3 && PWM.written(1 / 3) == 0.3333333333333333
    _, kept, _, k = band(shallow_chain(), HEIGHTS; wall_end_extent_um=edge / (1.0 + 0.5e-6))
    @test kept[1] == 7 && k.wall_end_extent_capped == 0
    _, capped, _, c = band(shallow_chain(), HEIGHTS; wall_end_extent_um=edge / (1.0 + 1.5e-6))
    @test capped[1] == 6 && c.wall_end_extent_capped == 1
    # a bound between the far cell and the top edge: the top edge alone triggers
    _, by_edge, _, e = band(shallow_chain(), HEIGHTS; wall_end_extent_um=2.5)
    @test far < 2.5 < edge && by_edge[1] == 6 && e.wall_end_extent_capped == 1
    # no row fits beside a neighbour 0.68 um tall: one row (the mesh gate decides)
    columns, one, triangles, _ = band(shallow_chain(), HEIGHTS; wall_end_extent_um=0.2)
    @test one[1] == 1 && length(columns[1].nodes) == 1
    @test all(t -> PWM.orient(t...) > 0.0, triangles)
end

@testset "cap_wall_end_extent!: the trigger reads the points as written (MINOR-2)" begin
    # at 17 deg the start column's far reading as written (%.16g) is one ulp longer than unwritten; a bound whose
    # trigger lies between the two: the written reading (the gate's) refuses, so the column is capped
    chain = shallow_chain(deg2rad(17.0))
    off, rows, _, _ = band(chain, HEIGHTS)
    far(p) = max(PWM.axis_extent((p(off[1].base), p(off[1].nodes[end]))),
                 PWM.axis_extent((p(off[1].nodes[end]), p(off[2].nodes[end]))))
    unwritten, as_written = far(identity), far(PWM.written)
    @test rows[1] == 7 && as_written == nextfloat(unwritten)
    trigger(b) = b * (1.0 + PWM.WALL_EXTENT_MARGIN)  # the mesher's own reading of the bound
    b0 = unwritten / (1.0 + PWM.WALL_EXTENT_MARGIN)
    bound = first(b for b in (prevfloat(b0, 2), prevfloat(b0), b0, nextfloat(b0), nextfloat(b0, 2))
                  if unwritten <= trigger(b) < as_written)
    @test unwritten <= trigger(bound) < as_written
    _, capped, triangles, c = band(chain, HEIGHTS; wall_end_extent_um=bound)
    @test capped[1] == 6 && c.wall_end_extent_capped == 1 && all(t -> PWM.orient(t...) > 0.0, triangles)
end

# a hand-made one-plane window (no chip's data): ground over the box but for a corner wedge whose edge leaves the wall
# y = -4 at (2, -4) at 15 deg (the partition on the metal side sees 165 deg, the end column runs along the wall to -x)
shallow_window() = Dict(
    "Version" => 1,
    "Name" => "shallow-wall-end",
    "MatchingRadius" => BOUND,
    "Box" => Dict("X" => [-6.0, 6.0], "Y" => [-4.0, 4.0]),
    "Process" => Dict("MetalThickness" => 0.1, "Overetch" => 0.05),
    "Planes" => [Dict("Name" => "L1", "SurfaceZ" => 0.0, "Facing" => "up", "SubstrateThickness" => 8.0,
                      "Polygons" => [Dict("Conductor" => "ground", "Holes" => [],
                                          "Outer" => [[-6.0, -4.0], [2.0, -4.0], [6.0, -4.0 + 4.0 * tan(THETA)],
                                                      [6.0, 4.0], [-6.0, 4.0]])])],
    "Vacuum" => Dict("Below" => 0.0, "Above" => 8.0)
)
# the window a quarter turn on about the box's centre, (x, y) -> (-y, x): the box's walls x = const become y = const
function quarter_turned(window)
    turned = deepcopy(window)
    turned["Box"] = Dict("X" => -reverse(window["Box"]["Y"]), "Y" => window["Box"]["X"])
    for polygon in turned["Planes"][1]["Polygons"]
        polygon["Outer"] = [[-p[2], p[1]] for p in polygon["Outer"]]
    end
    return turned
end
const BUILDERS = (verbose=false, band_mode=:own, sweep=:graded, alpha=1.0, beta=3.0, region_grading=true,
                  step_face_z_grading=:mirrored, vertex_column_grading=true, row_law=:nested,
                  z_interval_max_um=BOUND, region_size_max_um=BOUND / sqrt(2.0)^3)
directory = mktempdir()

# the largest extent along x or along y of the wall triangles (the mesh gate WALL-EXTENT's in-plane reading)
function wall_axis_extent(path)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(path)
    largest = 0.0
    for (dim, tag) in gmsh.model.getPhysicalGroups(2)
        gmsh.model.getPhysicalName(dim, tag) in ("exterior_boundary", "substrate_backside") || continue
        for entity in gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
            _, _, nodes = gmsh.model.mesh.getElements(2, entity)
            for t in Iterators.partition(vcat(nodes...), 3)
                x = [gmsh.model.mesh.getNode(n)[1] for n in t]
                largest = max(largest, PWM.axis_extent([(p[1], p[2]) for p in x]))
            end
        end
    end
    gmsh.finalize()
    return largest
end

@testset "a window whose metal edge leaves the wall at 15 deg (the builders' thick options)" begin
    # BF-R11, R14: as the builders mesh it first (no wall-end bound): nothing capped, the gate's reading beyond the bound
    first = joinpath(directory, "first.msh2")
    today = mesh_polygon_window(read_polygon_set(shallow_window()), 0.02, 0.25, first; BUILDERS...)
    @test !haskey(today["band"], "wall_end_extent") && wall_axis_extent(first) > BOUND
    # the builder's retry: the wall-end bound given
    path = joinpath(directory, "shallow.msh2")
    manifest = mesh_polygon_window(read_polygon_set(shallow_window()), 0.02, 0.25, path; BUILDERS...,
                                   wall_end_extent_um=BOUND)
    record = manifest["band"]["wall_end_extent"]
    @test record["bound_um"] == BOUND && record["capped_columns"] >= 1
    @test record["trigger_margin"] == PWM.WALL_EXTENT_MARGIN
    @test manifest["band"]["max_wall_end_scale"] ≈ 1 / sin(THETA)
    @test wall_axis_extent(path) <= BOUND
    # MINOR-1: the same window a quarter turn on (the edge leaves the wall x = 4: the reading along y)
    turned = joinpath(directory, "turned.msh2")
    t = mesh_polygon_window(read_polygon_set(quarter_turned(shallow_window())), 0.02, 0.25, turned; BUILDERS...,
                            wall_end_extent_um=BOUND)
    @test t["band"]["wall_end_extent"]["capped_columns"] >= 1 && wall_axis_extent(turned) <= BOUND
    plain = mesh_polygon_window(read_polygon_set(synthetic_two_level_window()), 0.2, 5.0,
                                joinpath(directory, "plain.msh2"); BUILDERS..., wall_end_extent_um=BOUND)
    @test !haskey(plain["band"], "wall_end_extent")
end
