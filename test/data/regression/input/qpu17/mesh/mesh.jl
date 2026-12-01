# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#=
# README

This Julia script generates the meshes and the configuration files of the qpu17 regression
cases from the DemoQPU17 example of DeviceLayout.jl: a 17-transmon processor on a
15 mm x 15 mm sapphire chip, with 42 readout, drive, and flux lines terminated by 50 Ω
lumped ports, and the 34 Josephson junctions of the SQUIDs of its transmons as lumped ports
with an inductance and a capacitance. The example's `solidmodel.jl` renders the processor,
and its `driven_configfile` and `eigenmode_configfile` write the Palace configurations which
this script adapts.

The mesh of the regression cases, `mesh/qpu17.msh2.gz`, is coarser than the example's
default (`mesh_scale = 2.5` and a grading of 1, with the HXT volume mesher and
straight-sided elements), so that the cases run in minutes on a single node: 1.1M
tetrahedra, and 7.1M unknowns at Order 2. With a larger `mesh_scale`, the surface mesh of
the ground plane misses some of its boundary edges, where the edges along the 6 μm gaps of
the lines get too long for them. The meshes were generated with Julia 1.12.5,
DeviceLayout 1.22.0, and gmsh 4.15.4 (gmsh_jll) on a Graviton3 (aarch64) node, where two
runs of the script gave the same files.

## Prerequisites

Julia 1.12 and DeviceLayout.jl v1.22.0, with FileIO, JSON, and Unitful, the dependencies of
its DemoQPU17 example, and gmsh_jll v4.15.4, the gmsh which made the meshes. For example, in
a new environment:

```bash
julia --project=$HOME/.julia/environments/qpu17 -e 'using Pkg; Pkg.add([PackageSpec(name="DeviceLayout", version="1.22.0"), PackageSpec(name="gmsh_jll", version="4.15.4"), PackageSpec(name="FileIO"), PackageSpec(name="JSON"), PackageSpec(name="Unitful")])'
```

## How to run

From test/data/regression/input/qpu17:

```bash
julia --project=$HOME/.julia/environments/qpu17 -e 'include("mesh/mesh.jl"); generate_qpu17()'
```

or `generate_qpu17(fine=true)` for the refined mesh too (see below). Rendering the processor
takes about 35 minutes, meshing it about 11, and the refined mesh 85 more, on a Graviton3
node, with about 5 GB of memory.

## The refined mesh

With `fine = true`, the script also writes the refined mesh `mesh/qpu17_fine.msh2`
(`mesh_scale = 0.5` and a grading of 0.6: 12.9M tetrahedra, and 82M unknowns at Order 2,
with 15M on the coarse level), with the configuration files `qpu17_fine_*.json` of the same
simulations on it, and `qpu17_fine_*_gpu.json` to run them on GPUs. The modes of the
transmons move with the refinement, so the adaptive sweep and the eigenmode simulation on it
are around the mode nearest 3.766 GHz on that mesh, at 3.795 GHz. The mesh is too large for
the repository (630 MB): git ignores it, but the installation of the tests copies it with
the test data, so `dir` can write the files elsewhere instead. With the versions above, on
an aarch64 node, its MD5 checksum is 0236fa8a35f5fb5e8ee10d816e07a006.

`ref/qpu17/fine_driven_uniform`, `fine_driven_synth`, and `fine_eigenmode` hold the outputs
of the CPU configurations, with the `palace.json` of each run for its times and memory, to
compare other runs with, on GPUs for example. They were computed with Palace
v0.20.0-170-ga26a75b68 on 4 Graviton4 nodes of 192 cores and 384 GB (768 processes), where
the driven simulation at three frequencies takes 10 minutes, the adaptive sweep 18 (with 6
samples), and the eigenmode simulation 16, with a peak memory of 1.0 to 1.2 TB, of which
470 GB for STRUMPACK, the sparse direct solver of the coarse level of the multigrid. Another
mesh, from other versions or maybe another architecture, gives other results: compare with a
run of the CPU configuration on it instead.

To run the simulations on GPUs, build Palace with CUDA (`PALACE_WITH_CUDA`, or
`+cuda cuda_arch=<arch>` with Spack), and run a configuration from
test/data/regression/input/qpu17 with one MPI process per GPU:

```bash
palace -np <number of GPUs> qpu17_fine_eigenmode_gpu.json
```

which writes its outputs to `postpro/fine_eigenmode_gpu`. The configurations leave
`Solver.Linear.Type` at its default, the sparse direct solver of the build (STRUMPACK, else
SuperLU_DIST, else MUMPS) on the coarse level of the multigrid: set it to select another
one, such as `"cuDSS"` in builds with `PALACE_WITH_CUDSS`. AMS, which needs none, does not
converge in 500 GMRES iterations at 8 GHz on the mesh of the regression cases, nor at the
first samples of the adaptive sweep. The regression cases `qpu17_driven_uniform` and
`qpu17_eigenmode` also run on a GPU, for example with the installed tests:

```bash
PALACE_TEST_DEVICE=cuda PALACE_TEST_NUMPROC=1 ctest --test-dir <prefix>/share/palace/test -L "^long$" -R qpu17
```
=#

using DeviceLayout, JSON

# Defines qpu17_solidmodel_setup, qpu17_solidmodel, verify_port_connectivity,
# driven_configfile, and eigenmode_configfile.
include(joinpath(pkgdir(DeviceLayout), "examples", "DemoQPU17", "solidmodel.jl"))

"""
    generate_qpu17(; mesh_scale=2.5, mesh_grading=1.0, fine=false, dir=dirname(@__DIR__))

Render the DemoQPU17 processor, mesh it to `mesh/qpu17.msh2.gz`, and write the
configuration files of the regression cases (see [`qpu17_configs`](@ref)) in `dir`. With
`fine`, also mesh it to `mesh/qpu17_fine.msh2`, and write the configuration files
`qpu17_fine_*.json` of the same simulations on that mesh, and `qpu17_fine_*_gpu.json` to run
them on GPUs.
"""
function generate_qpu17(;
    mesh_scale=2.5,
    mesh_grading=1.0,
    fine=false,
    dir=dirname(@__DIR__)
)
    schematic, _, target = qpu17_solidmodel_setup(savegds=false, dir=mktempdir())
    sm = qpu17_solidmodel(schematic, target)
    verify_port_connectivity(sm, schematic)

    # Store the coarse mesh gzip-compressed (without a name or time stamp, so that the same
    # mesh gives the same file): MFEM decompresses it when it is built with zlib.
    mesh_file = qpu17_mesh(sm, dir, "qpu17.msh2"; mesh_scale, mesh_grading)
    run(`gzip -9 -n -f $(joinpath(dir, mesh_file))`)
    mesh_file *= ".gz"
    write_configs(qpu17_configs(sm, schematic; mesh_file), dir, "qpu17")

    if fine
        mesh_file = qpu17_mesh(sm, dir, "qpu17_fine.msh2"; mesh_scale=0.5, mesh_grading=0.6)
        # The modes of the transmons move with the refinement (that of junctions 61 and 62
        # by more than 80 MHz): the one nearest 3.766 GHz on the refined mesh is that of
        # junctions 75 and 76, at 3.795 GHz (the next is at 3.817 GHz).
        configs = qpu17_configs(
            sm,
            schematic;
            mesh_file,
            mode_frequency=3.795,
            synth_band=(3.775, 3.8),
            output_prefix="fine_"
        )
        # The same simulations on GPUs.
        for (name, config) in collect(configs)
            gpu = deepcopy(config)
            gpu["Solver"]["Device"] = "GPU"
            gpu["Problem"]["Output"] *= "_gpu"
            configs[name * "_gpu"] = gpu
        end
        write_configs(configs, dir, "qpu17_fine")
    end
    return nothing
end

"""
    qpu17_mesh(sm, dir, file; mesh_scale, mesh_grading) -> String

Mesh the rendered solid model `sm` and save the mesh to `mesh/file` in `dir`, with
straight-sided elements, the size growing away from the features with the grading
`mesh_grading`, and the HXT volume mesher, which gives fewer elements than the default
Delaunay mesher. Returns the path of the mesh relative to `dir`.
"""
function qpu17_mesh(sm, dir, file; mesh_scale, mesh_grading)
    SolidModels.mesh_order(1)
    SolidModels.mesh_grading_default(mesh_grading)
    SolidModels.mesh_scale(mesh_scale)
    SolidModels.gmsh.option.set_number("Mesh.Algorithm3D", 10)
    SolidModels.gmsh.model.mesh.clear()
    @time "Generating $file" SolidModels.gmsh.model.mesh.generate(3)
    mesh_file = joinpath("mesh", file)
    save(joinpath(dir, mesh_file), sm)
    return mesh_file
end

function write_configs(configs, dir, prefix)
    for (name, config) in configs
        open(joinpath(dir, "$(prefix)_$(name).json"), "w") do f
            JSON.print(f, config, 2)
            return println(f)
        end
    end
end

"""
    qpu17_configs(sm, schematic; mesh_file, mode_frequency=3.766, synth_band=(3.745, 3.77),
                  output_prefix="") -> Dict{String, Dict}

Configurations of the regression cases, from the example's `driven_configfile` and
`eigenmode_configfile`:

  - `driven_uniform`: the readout input of the first feedline (port 38) driven at 4, 6, and
    8 GHz: below, between, and in the band of the readout resonators and their Purcell
    filters.
  - `driven_synth`: a junction of the first transmon of that feedline (port 43) driven with
    an adaptive sweep over `synth_band` (GHz), around the mode of a transmon at
    `mode_frequency` (on the regression mesh, that of junctions 61 and 62), with circuit
    synthesis of the 34 junctions. The 50 Ω lines terminate the model but are left out of
    the synthesized circuit.
  - `eigenmode`: the mode nearest `mode_frequency` (GHz), with a subspace of 6 vectors.
"""
function qpu17_configs(
    sm,
    schematic;
    mesh_file,
    mode_frequency=3.766,
    synth_band=(3.745, 3.77),
    output_prefix=""
)
    configs = Dict{String, Dict}()

    uniform = driven_configfile(sm, schematic; excitation_port=38, mesh_file)
    uniform["Solver"] = Dict(
        "Order" => 2,
        "Driven" =>
            Dict("Samples" => [Dict("Type" => "Point", "Freq" => [4.0, 6.0, 8.0])]),
        "Linear" => Dict("Type" => "Default", "Tol" => 1.0e-8, "MaxIts" => 500)
    )
    configs["driven_uniform"] = uniform

    synth = driven_configfile(sm, schematic; excitation_port=0, mesh_file)
    for port in synth["Boundaries"]["LumpedPort"]
        if port["Index"] == 43
            port["Excitation"] = true
        elseif haskey(port, "R")
            port["IncludeInSynthesis"] = false
        end
    end
    synth["Solver"] = Dict(
        "Order" => 2,
        "Driven" => Dict(
            "Samples" => [
                Dict(
                    "Type" => "Linear",
                    "MinFreq" => synth_band[1],
                    "MaxFreq" => synth_band[2],
                    "FreqStep" => 0.001
                )
            ],
            "AdaptiveTol" => 1.0e-4,
            "AdaptiveMaxSamples" => 20,
            "AdaptiveCircuitSynthesis" => true
        ),
        "Linear" => Dict("Type" => "Default", "Tol" => 1.0e-8, "MaxIts" => 500)
    )
    configs["driven_synth"] = synth

    eigenmode = eigenmode_configfile(sm, schematic; mesh_file)
    eigenmode["Solver"] = Dict(
        "Order" => 2,
        "Eigenmode" => Dict(
            "Target" => mode_frequency,
            "N" => 1,
            "MaxSize" => 6,
            "Tol" => 1.0e-6,
            "Save" => 0
        ),
        "Linear" => Dict("Type" => "Default", "Tol" => 1.0e-7, "MaxIts" => 500)
    )
    configs["eigenmode"] = eigenmode

    for (name, config) in configs
        config["Problem"]["Output"] = joinpath("postpro", output_prefix * name)
        # Only the excited port needs "Excitation".
        for port in config["Boundaries"]["LumpedPort"]
            get(port, "Excitation", true) == false && delete!(port, "Excitation")
        end
    end
    return configs
end
