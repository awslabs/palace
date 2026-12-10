# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#=
# README

This Julia script generates the mesh and the configuration files of the qpu17 regression
cases from the DemoQPU17 example of DeviceLayout.jl: a 17-transmon processor on a 15 mm x 15
mm sapphire chip, with 42 readout, drive, and flux lines terminated by 50 Ω lumped ports, and
the 34 Josephson junctions of the SQUIDs of its transmons as lumped ports with an inductance
and a capacitance. The example's `solidmodel.jl` renders the processor, and its
`driven_configfile` and `eigenmode_configfile` write the Palace configurations which this
script adapts.

The mesh is coarser than the example's default (`mesh_scale = 2.5` and a grading of 1, with
the HXT volume mesher and straight-sided elements), so that the cases run in minutes on a
single node: 1.1M tetrahedra, and 7.1M unknowns at Order 2. With a larger `mesh_scale`,
the surface mesh of the ground plane misses some of its boundary edges, where the edges along
the 6 μm gaps of the lines get too long for them. The mesh was generated with Julia 1.12.5
and gmsh 4.15.4 (gmsh_jll), and two runs of the script on the same node gave the same file.

## Prerequisites

Julia 1.12 and DeviceLayout.jl v1.22.0, with FileIO, JSON, and Unitful, the dependencies of
its DemoQPU17 example, and gmsh_jll v4.15.4, the gmsh which made the mesh. For example, in a
new environment:

```bash
julia --project=$HOME/.julia/environments/qpu17 -e 'using Pkg; Pkg.add([PackageSpec(name="DeviceLayout", version="1.22.0"), PackageSpec(name="gmsh_jll", version="4.15.4"), PackageSpec(name="FileIO"), PackageSpec(name="JSON"), PackageSpec(name="Unitful")])'
```

## How to run

From test/data/regression/input/qpu17:

```bash
julia --project=$HOME/.julia/environments/qpu17 -e 'include("mesh/mesh.jl"); generate_qpu17()'
```

Rendering the processor takes about 35 minutes, and meshing it about 11, on a Graviton3
node.
=#

using DeviceLayout, JSON

# Defines qpu17_solidmodel_setup, qpu17_solidmodel, verify_port_connectivity,
# driven_configfile, and eigenmode_configfile.
include(joinpath(pkgdir(DeviceLayout), "examples", "DemoQPU17", "solidmodel.jl"))

"""
    generate_qpu17(; mesh_scale=2.5, mesh_grading=1.0, dir=dirname(@__DIR__))

Render the DemoQPU17 processor, mesh it to `mesh/qpu17.msh2.gz`, and write the
configuration files of the regression cases (see [`qpu17_configs`](@ref)) in `dir`.
"""
function generate_qpu17(; mesh_scale=2.5, mesh_grading=1.0, dir=dirname(@__DIR__))
    schematic, _, target = qpu17_solidmodel_setup(savegds=false, dir=mktempdir())
    sm = qpu17_solidmodel(schematic, target)
    verify_port_connectivity(sm, schematic)

    # Straight-sided elements, with the size growing linearly away from the features and
    # the HXT volume mesher, which gives fewer elements than the default Delaunay mesher.
    SolidModels.mesh_order(1)
    SolidModels.mesh_grading_default(mesh_grading)
    SolidModels.mesh_scale(mesh_scale)
    SolidModels.gmsh.option.set_number("Mesh.Algorithm3D", 10)
    SolidModels.gmsh.model.mesh.clear()
    @time "Generating the mesh" SolidModels.gmsh.model.mesh.generate(3)
    # Store the mesh gzip-compressed (without a name or time stamp, so that the same mesh
    # gives the same file): MFEM decompresses it when it is built with zlib.
    mesh_file = joinpath("mesh", "qpu17.msh2")
    save(joinpath(dir, mesh_file), sm)
    run(`gzip -9 -n -f $(joinpath(dir, mesh_file))`)
    mesh_file *= ".gz"

    for (name, config) in qpu17_configs(sm, schematic; mesh_file)
        open(joinpath(dir, "qpu17_$(name).json"), "w") do f
            JSON.print(f, config, 2)
            return println(f)
        end
    end
    return nothing
end

"""
    qpu17_configs(sm, schematic; mesh_file) -> Dict{String, Dict}

Configurations of the regression cases, from the example's `driven_configfile` and
`eigenmode_configfile`:

  - `driven_uniform`: the readout input of the first feedline (port 38) driven at 4, 6, and
    8 GHz: below, between, and in the band of the readout resonators and their Purcell
    filters.
  - `driven_synth`: a junction of the first transmon of that feedline (port 43) driven with
    an adaptive sweep from 3.745 to 3.77 GHz, around the mode of the transmon of junctions
    61 and 62 at 3.766 GHz, with circuit synthesis of the 34 junctions. The 50 Ω lines
    terminate the model but are left out of the synthesized circuit.
  - `eigenmode`: the mode nearest 3.766 GHz, with a subspace of 6 vectors.
"""
function qpu17_configs(sm, schematic; mesh_file)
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
                    "MinFreq" => 3.745,
                    "MaxFreq" => 3.77,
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
            "Target" => 3.766,
            "N" => 1,
            "MaxSize" => 6,
            "Tol" => 1.0e-6,
            "Save" => 0
        ),
        "Linear" => Dict("Type" => "Default", "Tol" => 1.0e-7, "MaxIts" => 500)
    )
    configs["eigenmode"] = eigenmode

    for (name, config) in configs
        config["Problem"]["Output"] = joinpath("postpro", name)
        # Only the excited port needs "Excitation".
        for port in config["Boundaries"]["LumpedPort"]
            get(port, "Excitation", true) == false && delete!(port, "Excitation")
        end
    end
    return configs
end
