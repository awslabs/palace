# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""
THE MESH WORKER OF THE DEVICE-CUT BUILDER, COMPILED ONCE: the builder's worker (devcut/mesher.jl with the window mesher and
the thin window mesher it includes) as this project's package, with a workload run while Julia precompiles it, so that each
model's fresh worker process loads the compiled native code instead of compiling the mesher again (the same sources, Julia,
Gmsh and target; nothing is carried from one model to the next). Started by devcut/mesher_image.jl.

THE STAMP: IMAGE_FILES holds the sha256 of every source file, of Project.toml and of the Manifest.toml as they were when the
image was compiled, IMAGE_JULIA the Julia version; the worker prints them (`image_line`) and devcut.mesh refuses a worker whose
files differ from the ones on disk (MESHER-IMAGE-STALE, the file named). Julia itself recompiles the image when any of them
changes (each is an include dependency), so the refusal guards a copied or hand-made cache.
"""
module DevcutMeshWorker

import SHA

const EXAMPLES = normpath(joinpath(@__DIR__, "..", "..", ".."))
const IMAGE_SOURCES = (
    "surface_response_library/devcut/mesher.jl",
    "cpw3d_surface/window_validation/PolygonWindowMesh.jl",
    "cpw3d_surface/window_validation/structured_band.jl",
    "cpw3d_surface/window_validation/far_law.jl",
    "cpw3d_surface/window_validation/graded_sweep.jl",
    "surface_response_identification/mesh_thin_window.jl",
    "cpw3d_surface/window_validation/src/DevcutMeshWorker.jl",
    "cpw3d_surface/window_validation/Project.toml",
    "cpw3d_surface/window_validation/Manifest.toml"
)
const WORKLOAD = joinpath(@__DIR__, "..", "testdata", "devcut-workload")

include(joinpath(EXAMPLES, IMAGE_SOURCES[1]))
for f in IMAGE_SOURCES[8:9]
    include_dependency(joinpath(EXAMPLES, f))
end

const IMAGE_FILES = Tuple((f, bytes2hex(open(SHA.sha256, joinpath(EXAMPLES, f)))) for f in IMAGE_SOURCES)
const IMAGE_JULIA = string(VERSION)

"""the worker's MESHER_IMAGE line: the Julia version of the image and of this process, each file and its sha256."""
image_line() =
    join(["MESHER_IMAGE", "julia=$(IMAGE_JULIA)", "now=$(VERSION)", ("$f=$h" for (f, h) in IMAGE_FILES)...], " ")

"""the state a fresh worker starts with: the window mesher's per-job records and the worker's far tangents (the workload
leaves them as a fresh include of the sources has them)."""
function reset_state()
    PolygonWindowMesh.CURE_ENDS[] = Tuple{Float64, Float64}[]
    PolygonWindowMesh.CURE_RECORD[] = PolygonWindowMesh.CURE_ZERO
    PolygonWindowMesh.CURE_SIDE_WEDGES[] = Dict{Tuple{Int32, Int32}, Float64}()
    PolygonWindowMesh.CURE_FOLD_R_UM[] = NaN
    PolygonWindowMesh.FAR_LAW[] = nothing
    PolygonWindowMesh.FAR_TANGENT[] = PolygonWindowMesh.FAR_TANGENT_ZERO
    empty!(FAR_TANGENTS)
    return nothing
end

"""THE WORKLOAD: the synthetic two-plane cut of testdata/devcut-workload meshed as the builder's jobs are (the far law and
the faced-sheet form at two levels, the job of eight tokens, and the same cut as one plane), thick and thin."""
function workload()
    mktempdir() do root
        two, one = joinpath(root, "two"), joinpath(root, "one")
        cp(WORKLOAD, two)
        cp(WORKLOAD, one)
        rm.(joinpath.(one, ["pset-plane-L1.json", "pset-plane-L2.json"]))
        tail = "16.0 1 0 0 nested NaN NaN 1.9 NaN NaN"
        redirect_stdout(devnull) do
            run_job("$(two) base 0.01 0.25 0.25 0.5 $(tail) law -")
            run_job("$(two) cr2 0.005 0.125 0.125 0.5 $(tail) faced-sheet -")
            run_job("$(two) plain 0.01 0.25 0.25 0.5 16.0 0")
            return run_job("$(one) base 0.01 0.25 0.25 0.5 $(tail) law -")
        end
    end
    return nothing
end

if ccall(:jl_generating_output, Cint, ()) == 1
    ccall(:jl_tag_newly_inferred_enable, Cvoid, ())
    try
        workload()
    catch e  # a job of the workload that fails leaves less compiled code, never another mesh
        @error "the mesh worker's precompile workload stopped" exception = (e, catch_backtrace())
    finally
        ccall(:jl_tag_newly_inferred_disable, Cvoid, ())
        reset_state()
    end
end

end
