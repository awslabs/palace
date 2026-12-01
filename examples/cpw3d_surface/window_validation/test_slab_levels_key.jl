# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Tests of the vacuum slab levels key (mesher-v4 of the lineage: lane pocketref, decision 2365 (A))
# on invented windows with known answers:
#   julia --project=. test_slab_levels_key.jl
#   (1) no key: the mesh before the union rules BYTE FOR BYTE (pinned_mesh_sha256.jl, compared on
#       the platform it was recorded on) on the synthetic two-level window: (a) as written (no
#       vacuum), (b) with Vacuum 200 / 200; (c) (b) + a pocket + Exterior.EndsAttribute has no
#       such mesh (its keys are the union's): its no-key mesh is the base of (3);
#   (2) Vacuum.SlabLevels {Count 3, FirstInterval 10} on (b): the levels = an independent Newton
#       solve of h1 (1 + r + r^2 + r^3) = 200 (to the 1e-3-um rounding), first interval 10;
#       everything between the two backsides IDENTICAL to the no-key mesh (every tetrahedron
#       and triangle as coordinates + attribute); each slab = 4 copies of the no-key slab's layer
#       (tetrahedra x 4, each spanning ONE graded interval); every area and volume unchanged;
#   (3) the same on (c) (pocket and ends areas unchanged);
#   (4) one plane (facing up; Vacuum Below 100, Above 50): levels in the slab below only;
#   (5) refusals: Count 0 / 2.5 / true, FirstInterval 0, an unknown sub-key, a slab too thin for
#       (n + 1) h1, the key without any slab.

using Test
using JSON
using SHA

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))
include(joinpath(@__DIR__, "pinned_mesh_sha256.jl"))

const OPTS = (
    verbose=false,
    sweep=:graded,
    step_face_z_grading=:mirrored,
    vertex_column_grading=true
)
const R, T = 0.05, 5.0
directory = mktempdir()
rect(x0, x1, y0, y1) = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
path(name) = joinpath(directory, name * ".msh2")
run4(data, name) = mesh_polygon_window(read_polygon_set(data), R, T, path(name); OPTS...)
filesha(name) = bytes2hex(open(sha256, path(name)))
area(m, a) = get(m["surface_area_um2"], string(a), 0.0)
function variant(base; slab=nothing, vacuum=(200.0, 200.0), pocket=false)
    data = deepcopy(base)
    data["Vacuum"] = Dict{String, Any}("Below" => vacuum[1], "Above" => vacuum[2])
    slab === nothing || (data["Vacuum"]["SlabLevels"] = slab)
    pocket && (
        data["Cavities"] = [
            Dict(
                "Plane" => "L1",
                "Depth" => 5.0,
                "Polygons" => [Dict("Outer" => rect(41.5, 44.5, 23.5, 36.5))]
            )
        ]
    )
    pocket && (data["Exterior"] = Dict("EndsAttribute" => 11460))
    return data
end
# Every tetrahedron / triangle of an ASCII MSH 2.2 file as (attribute, sorted node coordinates).
function elements(name)
    lines = readlines(path(name))
    i = findfirst(==("\$Nodes"), lines)
    xyz = Dict{Int, NTuple{3, Float64}}()
    for line in lines[(i + 2):(i + 1 + parse(Int, lines[i + 1]))]
        f = split(line)
        xyz[parse(Int, f[1])] =
            (parse(Float64, f[2]), parse(Float64, f[3]), parse(Float64, f[4]))
    end
    j = findfirst(==("\$Elements"), lines)
    tets, tris = Tuple{Int, Tuple}[], Tuple{Int, Tuple}[]
    for line in lines[(j + 2):(j + 1 + parse(Int, lines[j + 1]))]
        f = parse.(Int, split(line))
        corners = Tuple(sort([xyz[k] for k in f[(4 + f[3]):end]]))
        f[2] == 4 ? push!(tets, (f[4], corners)) : f[2] == 2 && push!(tris, (f[4], corners))
    end
    return tets, tris
end
zs_of(e) = [p[3] for p in e[2]]
between(es, lo, hi) = Set(e for e in es if all(lo - 1e-9 .<= zs_of(e) .<= hi + 1e-9))
below(es, z) = [e for e in es if all(zs_of(e) .<= z + 1e-9)]
above(es, z) = [e for e in es if all(zs_of(e) .>= z - 1e-9)]
# The expected offsets by an independent Newton solve of h1 (1 + r + ... + r^n) = slab.
function expected_offsets(n, h1, slab)
    r = 2.0
    for _ = 1:100
        r -= (h1 * sum(r^j for j = 0:n) - slab) / (h1 * sum(j * r^(j - 1) for j = 1:n))
    end
    return [h1 * sum(r^j for j = 0:(k - 1)) for k = 1:n], r
end

base = synthetic_two_level_window()
const SLAB = Dict("Count" => 3, "FirstInterval" => 10.0)
const LOW, HIGH = -20.0, 24.8  # the two backsides of the synthetic window

@testset "(1) no key = the mesh before the union byte for byte" begin
    pinned = Dict(
        "a" => ("synthetic", "record", R, T),
        "b" => ("synthetic vacuum 200 / 200", "record", R, T)
    )
    for (name, data) in
        (("a", base), ("b", variant(base)), ("c", variant(base; pocket=true)))
        m4 = run4(data, "nokey-$name-v4")
        if haskey(pinned, name) && pinned_mesh_platform()
            @test filesha("nokey-$name-v4") == PINNED_MESH_SHA256[pinned[name]]
        end
        @test !haskey(m4, "vacuum_slab_levels")
    end
end

function check_slabbed(name0, name1, m0, m1)
    offsets, r = expected_offsets(3, 10.0, 200.0)
    record = m1["vacuum_slab_levels"]
    @test record["count"] == 3 && record["first_interval_um"] == 10.0
    @test length(record["slabs"]) == 2
    for s in record["slabs"]
        b, e = s["backside_z_um"], s["end_z_um"]
        got = abs.(Float64.(s["levels_z_um"]) .- b)
        @test length(got) == 3
        @test maximum(abs.(sort(got) .- offsets)) <= 5.0e-4 + 1e-9
        @test isapprox(sort(got)[1], 10.0; atol=1e-9)
        @test isapprox(abs(e - b), 200.0; atol=1e-9)
    end
    @test length(m1["z_levels"]) == length(m0["z_levels"]) + 6
    for (k, v) in m0["surface_area_um2"]
        @test isapprox(area(m1, k), v; rtol=1e-10)
    end
    @test Set(keys(m1["surface_area_um2"])) == Set(keys(m0["surface_area_um2"]))
    tets0, tris0 = elements(name0)
    tets1, tris1 = elements(name1)
    @test between(tets0, LOW, HIGH) == between(tets1, LOW, HIGH)
    @test between(tris0, LOW, HIGH) == between(tris1, LOW, HIGH)
    for (slab0, slab1, edge) in (
        (below(tets0, LOW), below(tets1, LOW), LOW - 200.0),
        (above(tets0, HIGH), above(tets1, HIGH), HIGH + 200.0)
    )
        @test length(slab0) > 0 && length(slab1) == 4 * length(slab0)
        @test length(between(tets0, LOW, HIGH)) +
              length(below(tets0, LOW)) +
              length(above(tets0, HIGH)) == length(tets0)
        @test all(e -> length(unique(zs_of(e))) == 2, slab1)  # each spans one interval
        dz = [maximum(zs_of(e)) - minimum(zs_of(e)) for e in slab1]
        @test isapprox(maximum(dz), 200.0 - offsets[3]; atol=1.1e-3)  # the last interval
        @test isapprox(minimum(dz), 10.0; atol=1e-9)  # the first
    end
    return nothing
end

@testset "(2) SlabLevels on the two 200-um slabs" begin
    m0 = run4(variant(base), "b0")
    m1 = run4(variant(base; slab=SLAB), "b1")
    check_slabbed("b0", "b1", m0, m1)
end

@testset "(3) SlabLevels with a pocket and the ends attribute" begin
    m0 = run4(variant(base; pocket=true), "c0")
    m1 = run4(variant(base; slab=SLAB, pocket=true), "c1")
    check_slabbed("c0", "c1", m0, m1)
    @test isapprox(area(m1, 11458), 3.0 * 13.0; rtol=1e-9)
    @test isapprox(area(m1, 11460), 2 * 80.0 * 60.0; rtol=1e-9)
end

@testset "(4) one plane facing up: levels in the slab below only" begin
    one = deepcopy(base)
    one["Planes"] = [one["Planes"][1]]
    delete!(one, "Bumps")
    one["Terminals"] = ["trace_l1"]
    m0 = run4(variant(one; vacuum=(100.0, 50.0)), "one0")
    m1 = run4(
        variant(
            one;
            vacuum=(100.0, 50.0),
            slab=Dict("Count" => 2, "FirstInterval" => 10.0)
        ),
        "one1"
    )
    record = m1["vacuum_slab_levels"]
    @test length(record["slabs"]) == 1 && record["slabs"][1]["backside_z_um"] == -20.0
    offsets, _ = expected_offsets(2, 10.0, 100.0)
    @test maximum(
        abs.(
            sort(-20.0 .- Float64.(record["slabs"][1]["levels_z_um"]); rev=false) .-
            offsets
        )
    ) <= 5.0e-4 + 1e-9
    @test length(m1["z_levels"]) == length(m0["z_levels"]) + 2
    @test filter(z -> z > -20.0, m1["z_levels"]) == filter(z -> z > -20.0, m0["z_levels"])
    tets0, _ = elements("one0")
    tets1, _ = elements("one1")
    @test above(tets0, -20.0) |> Set == above(tets1, -20.0) |> Set
    @test length(below(tets1, -20.0)) == 3 * length(below(tets0, -20.0))
    for (k, v) in m0["surface_area_um2"]
        @test isapprox(area(m1, k), v; rtol=1e-10)
    end
end

@testset "(5) refusals" begin
    for bad in (
        Dict("Count" => 0, "FirstInterval" => 10.0),
        Dict("Count" => 2.5, "FirstInterval" => 10.0),
        Dict("Count" => true, "FirstInterval" => 10.0),
        Dict("Count" => 3, "FirstInterval" => 0.0),
        Dict("Count" => 3, "FirstInterval" => 10.0, "Ratio" => 1.5),
        Dict("Count" => 3)
    )
        @test_throws ErrorException read_polygon_set(variant(base; slab=bad))
    end
    # 4 intervals of at least 60 um do not fit in a 200-um slab; no slab at all (Vacuum 0 / 0).
    @test_throws ErrorException run4(
        variant(base; slab=Dict("Count" => 3, "FirstInterval" => 60.0)),
        "thin"
    )
    @test_throws ErrorException run4(variant(base; vacuum=(0.0, 0.0), slab=SLAB), "noslab")
    # Uniform at the limit (n + 1) h1 = slab: offsets 50, 100, 150.
    m = run4(variant(base; slab=Dict("Count" => 3, "FirstInterval" => 50.0)), "uniform")
    @test sort(
        abs.(Float64.(m["vacuum_slab_levels"]["slabs"][1]["levels_z_um"]) .+ 20.0)
    ) == [50.0, 100.0, 150.0]
end
