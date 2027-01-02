# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
#
# THE MESH WORKER'S COMPILED IMAGE (src/DevcutMeshWorker.jl) STARTS AS A FRESH WORKER DOES AND MESHES THE SAME BYTES: every
# mutable global of the image's modules (after its precompile workload) equals the same global of the sources included
# afresh into another module, and the builder's jobs on the workload's synthetic cut (two planes at two levels, and one plane)
# write the same .msh2 bytes from the image as from the fresh include.
#     julia --project=. test_devcut_mesh_worker_image.jl

using Test
using SHA
using DevcutMeshWorker

module Fresh
include(joinpath(@__DIR__, "..", "..", "surface_response_library", "devcut", "mesher.jl"))
end

canonical(x::AbstractDict) = sort([canonical(k) * " => " * canonical(v) for (k, v) in x])
canonical(x::AbstractSet) = sort([canonical(v) for v in x])
canonical(x::Base.RefValue) = (c = canonical(x[]); "Ref(" * (c isa AbstractVector ? join(c, ", ") : c) * ")")
canonical(x) = repr(x)

ismutablestate(x) = x isa Base.RefValue || x isa AbstractDict || x isa AbstractSet || (x isa AbstractArray)

"""{module path . name => its canonical content} of every constant mutable container of MOD and its own submodules."""
function state(mod, path="")
    out = Dict{String, Any}()
    for n in names(mod; all=true)
        s = string(n)
        (startswith(s, "#") || !isdefined(mod, n) || !isconst(mod, n)) && continue
        v = getfield(mod, n)
        if v isa Module
            v !== mod && parentmodule(v) === mod && merge!(out, state(v, path * s * "."))
        elseif ismutablestate(v)
            out[path * s] = canonical(v)
        end
    end
    return out
end

@testset "the image starts as a fresh worker" begin
    image, fresh = state(DevcutMeshWorker), state(Fresh)
    @test !isempty(fresh)
    @test haskey(fresh, "PolygonWindowMesh.CURE_SIDE_WEDGES") && haskey(fresh, "FAR_TANGENTS")
    for (k, v) in fresh
        @test get(image, k, "ABSENT") == v
    end
    @test sort(collect(keys(image))) == sort(collect(keys(fresh)))
end

@testset "the image and a fresh include write the same meshes" begin
    src = joinpath(@__DIR__, "testdata", "devcut-workload")
    tail = "16.0 1 0 0 nested NaN NaN 1.9 NaN NaN"
    mktempdir() do root
        digests = Dict{String, Vector{Pair{String, String}}}()
        for (name, run) in (("image", DevcutMeshWorker.run_job), ("fresh", Fresh.run_job))
            two, one = joinpath(root, name, "two"), joinpath(root, name, "one")
            mkpath(joinpath(root, name))
            cp(src, two)
            cp(src, one)
            rm.(joinpath.(one, ["pset-plane-L1.json", "pset-plane-L2.json"]))
            redirect_stdout(devnull) do
                run("$(two) base 0.01 0.25 0.25 0.5 $(tail) law -")
                run("$(two) cr2 0.005 0.125 0.125 0.5 $(tail) faced-sheet -")
                return run("$(one) base 0.01 0.25 0.25 0.5 $(tail) law -")
            end
            digests[name] = [
                joinpath(d, f) => bytes2hex(open(sha256, joinpath(root, name, d, f))) for
                d in ("two", "one") for f in sort(readdir(joinpath(root, name, d))) if endswith(f, ".msh2")
            ]
        end
        @test length(digests["fresh"]) >= 5
        @test digests["image"] == digests["fresh"]
    end
end
