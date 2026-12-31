```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

```@setup include_example
function include_example_file(example_path, filename)
    print(read(joinpath(@__DIR__, "..", "..", "..", "test", "data", "regression", "ref", example_path, filename), String))
end
```

# Capacitance Matrix for Two Spheres

!!! note

    The files for this example can be found in the
    [`examples/spheres/`](https://github.com/awslabs/palace/blob/main/examples/spheres)
    directory of the *Palace* source code.

In this example, we consider two conducting spheres of radii ``a`` and ``b``, with centers
separated by a distance ``c > a + b``. The surrounding medium is vacuum. An analytic
solution for the capacitance matrix of this configuration exists and is given in
[[1]](#References). The Maxwell capacitance matrix entries are given by the infinite series

```math
\begin{aligned}
C_{aa} &= 4\pi\varepsilon_0 ab \sinh{u}\sum_{n=0}^{\infty} \frac{1}{a\sinh{nu}+b\sinh{(n+1)u}} \\
C_{bb} &= 4\pi\varepsilon_0 ab \sinh{u}\sum_{n=0}^{\infty} \frac{1}{b\sinh{nu}+a\sinh{(n+1)u}} \\
C_{ab} &= -4\pi\varepsilon_0 \frac{ab}{c} \sinh{u}\sum_{n=1}^{\infty} \frac{1}{\sinh{nu}}
\end{aligned}
```

where the subscript ``a`` refers to the sphere with radius ``a`` and likewise for ``b``. The
parameter ``u`` is given by

```math
\cosh{u} = \frac{c^2-a^2-b^2}{2ab} \,.
```

Here we take the values ``a = 1\text{ cm}``, ``b = 2\text{ cm}``, and ``c = 5\text{ cm}``. A
mesh is generated with Gmsh using the `mesh.jl` Julia script found in the
[`mesh/`](https://github.com/awslabs/palace/blob/main/examples/spheres/mesh) directory,
which writes the mesh to
[`mesh/spheres.msh`](https://github.com/awslabs/palace/blob/main/examples/spheres/mesh/spheres.msh).
The resulting high-order mesh uses cubically-curved tetrahedral elements, and is pictured
below.

```@raw html
<br/><p align="center">
  <img src="../../assets/examples/spheres-1.png" width="45%" />
  <img src="../../assets/examples/spheres-2.png" width="45%" />
</p><br/>
```

The configuration file for the *Palace* simulation is found in
[`spheres.json`](https://github.com/awslabs/palace/blob/main/examples/spheres/spheres.json).
We set the simulation `"Type"` to `"Electrostatic"`, and add `"Terminal"` entries for the
surface boundary of each sphere, corresponding to the entries of the capacitance matrix we
wish to compute. The outer boundary of the computational domain, which is sufficiently far
from the spheres, is prescribed a `"Ground"` boundary condition. We set the `"Order"` of
the finite element approximation to ``3``.

The resulting extracted Maxwell capacitance matrix is saved to disk in the CSV file
`postpro/terminal-C.csv`:

```@example include_example
include_example_file("spheres", "terminal-C.csv") # hide
```

In this case, the analytic solution yields

```math
\begin{aligned}
C_{aa} &= +1.230518\text{ pF} \\
C_{bb} &= +2.431543\text{ pF} \\
C_{ab} &= -0.4945668\text{ pF}
\end{aligned}
```

which is computed using the first ``n=12`` terms in the series after which convergence to a
relative tolerance of ``10^{-12}`` is reached. Thus, the errors in the capacitance
coefficients by *Palace* are ``0.57\%``, ``1.9\%``, and ``3.5\%``, respectively.

The mutual capacitance matrix can be computed from its Maxwell counterpart, and is saved in
`postpro/terminal-Cm.csv`:

```@example include_example
include_example_file("spheres", "terminal-Cm.csv") # hide
```

Additionally, while the typical approach used by *Palace* for lumped parameter extraction
uses the computed field energies, the capacitance can also be calculated by directly
integrating the charge on a boundary surface and dividing by the excitation voltage. The
configuration file for this example contains this information under
[`config["Boundaries"]["Postprocessing"]["SurfaceFlux"]`](../config/reference.md#config-boundaries-postprocessing-surfaceflux).
The resulting charges are written to `postpro/surface-F.csv`:

```@example include_example
include_example_file("spheres", "surface-F.csv") # hide
```

These are the charges at the excitation voltage of each terminal, about 19.41 V (see
[Electrostatic problems](../guide/problem.md#Electrostatic-problems)), which is written to
`postpro/terminal-V.csv`:

```@example include_example
include_example_file("spheres", "terminal-V.csv") # hide
```

Dividing the charges by this voltage gives the capacitance matrix

```@example
using DelimitedFiles: readdlm #hide
using Printf #hide
path = joinpath(@__DIR__, "..", "..", "..", "test", "data", "regression", "ref", "spheres") #hide
surface_F = readdlm(joinpath(path, "surface-F.csv"), ',', Float64, skipstart=1) #hide
terminal_V = readdlm(joinpath(path, "terminal-V.csv"), ',', Float64, skipstart=1) #hide
C = surface_F[:, 2:3] ./ terminal_V[:, 2] #hide
println("        i,                C[i][1] (F),                C[i][2] (F)") #hide
for i = 1:size(C, 1) #hide
    @printf(" %.2e,        %+.12e,        %+.12e\n", surface_F[i, 1], C[i, 1], C[i, 2]) #hide
end #hide
```

which is within about 2% of the matrix computed from the field energies above.

The configuration file also postprocesses the participation of a thin metal-air interface
layer on each sphere, under
[`config["Boundaries"]["Postprocessing"]["Dielectric"]`](../config/reference.md#config-boundaries-postprocessing-dielectric).
The participation ratios written to `postpro/surface-Q.csv` are those of each terminal
excitation, with one sphere at a unit voltage and the other grounded:

```@example include_example
include_example_file("spheres", "surface-Q.csv") # hide
```

The participation-weighted capacitance matrices of the interfaces over the terminals,
normalized like the Maxwell capacitance matrix, are written to `postpro/surface-Cp.csv`:

```@example include_example
include_example_file("spheres", "surface-Cp.csv") # hide
```

For any sphere voltages ``\bm{V}``, the participation ratio of interface ``k`` is
``p_k = \bm{V}^T\bm{C}_{p,k}\bm{V} / \bm{V}^T\bm{C}\bm{V}``, for example for opposite
voltages ``\bm{V} = (1, -1)^T``, or for opposite charges
``\bm{V} = \bm{C}^{-1}(1, -1)^T`` as in the oscillation of the two spheres connected by an
inductor. The matrix of the domain energy postprocessing, written to
`postpro/domain-Cp.csv`, equals the Maxwell capacitance matrix in this example since the
domain is the entire computational domain.

Finally, the `postpro/paraview` directory contains files for visualizing the computed field
solutions with ParaView. Below we present the electrostatic potential fields for each
terminal solution.

```@raw html
<br/><p align="center">
  <img src="../../assets/examples/spheres-3.png" width="45%" />
  <img src="../../assets/examples/spheres-4.png" width="45%" />
</p>
```

The configuration file
[`spheres_sensitivity.json`](https://github.com/awslabs/palace/blob/main/examples/spheres/spheres_sensitivity.json)
also computes the derivatives of the capacitances with respect to the geometry and the
permittivity (see [Shape and Material Sensitivities](../features/sensitivity.md)). The
derivatives with respect to the radius of sphere A agree with those of the series to the
discretization error, and the derivatives with respect to the permittivity equal the
capacitances, as they scale with it.

## References

[1] J. Lekner, Capacitance coefficients of two spheres, _Journal of Electrostatics_ 69
(2011) 11-14.
