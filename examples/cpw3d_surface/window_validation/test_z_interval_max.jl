# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Tests of the wall bound `z_interval_max_um` (ruling P10BC-R85 (2); ME-R41 (2): the model-error lane's
# study form, every master z interval longer than the bound cut into ceil(length / bound) equal parts)
# on the synthetic two-level window (plan only: the z stack the mesh would take):
#   julia --project=. test_z_interval_max.jl
#   (1) off (NaN, the default): no record of it in the manifest (the mesh before it, byte for byte, is
#       test_keywords_absent.jl's);
#   (2) on: every level of the stack without the bound kept bit for bit, no interval above the bound,
#       the added levels exactly a + (b - a) k / n of their interval (n = ceil((b - a) / bound)), the bound
#       recorded; a bound above every interval changes nothing;
#   (3) a bound of zero or below is refused.

using Test

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(joinpath(@__DIR__, "synthetic_two_level_window.jl"))

const OPTS = (
    verbose=false,
    sweep=:graded,
    step_face_z_grading=:mirrored,
    vertex_column_grading=true,
    plan_only=true
)
const R, T = 0.05, 5.0
directory = mktempdir()
plan(name; kw...) = mesh_polygon_window(
    read_polygon_set(synthetic_two_level_window()),
    R,
    T,
    joinpath(directory, name * ".msh2");
    OPTS...,
    kw...
)

@testset "the wall bound z_interval_max_um" begin
    m0 = plan("off")
    z0 = Float64.(m0["z_levels"])
    @test !haskey(m0, "z_interval_max_um")
    bound = 1.9
    @test maximum(diff(z0)) > bound  # the synthetic window has intervals the bound cuts
    m1 = plan("on"; z_interval_max_um=bound)
    z1 = Float64.(m1["z_levels"])
    @test m1["z_interval_max_um"] == bound
    @test all(z -> any(w -> w === z, z1), z0)  # every level kept, bit for bit
    @test maximum(diff(z1)) <= bound
    cuts = Float64[]
    for (a, b) in zip(z0[1:(end - 1)], z0[2:end])
        n = ceil(Int, (b - a) / bound)
        append!(cuts, [a + (b - a) * k / n for k = 1:(n - 1)])
    end
    @test z1 == sort(vcat(z0, cuts))
    @test length(z1) > length(z0)
    @test Float64.(plan("wide"; z_interval_max_um=2.0 * maximum(diff(z0)))["z_levels"]) == z0
    @test_throws ErrorException plan("zero"; z_interval_max_um=0.0)
    @test_throws ErrorException plan("negative"; z_interval_max_um=-1.0)
end
