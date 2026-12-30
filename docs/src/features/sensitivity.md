```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Shape and Material Sensitivities

*Palace* can compute the derivatives of these quantities, for these
[problem types](../guide/problem.md), with respect to design parameters of the geometry,
material properties and lumped port properties:

| Problem type    | Quantities                                    |
|:--------------- |:--------------------------------------------- |
| `Electrostatic` | the Maxwell capacitance matrix                |
| `Magnetostatic` | the inductance matrix                         |
| `Eigenmode`     | the frequency and quality factor of each mode |

A design parameter ``p`` moves the nodes of the input mesh with velocities
``\mathbf{V}_a``, given in a table, for example as computed by the layout tool which makes
the mesh. These define the velocity field ``\mathbf{V}`` as the nodal interpolant on the
input mesh, which *Palace* carries with the mesh as it does the nodes, through its
preparation, partitioning, refinement and rebalancing: the nodes ``\mathbf{x}_k`` of the
mesh it solves on move with ``\mathbf{V}(\mathbf{x}_k)`` when the input mesh is morphed.
A quantity ``J`` then changes by

```math
\frac{dJ}{dp} = \sum_k \mathbf{g}_k \cdot \mathbf{V}(\mathbf{x}_k)
```

where ``\mathbf{g}_k`` is its gradient with respect to the position of node ``k``. The
derivatives are those of the discrete quantities *Palace* computes on morphed input meshes,
so they agree with finite differences of simulations on them, and none needs an adjoint
solve. Their cost is the reading of the table with the mesh, and a few operator
applications per quantity and parameter.

  - The capacitances are ``C_{ij} = V_j^T K V_i`` for the terminal potentials ``V_i``. As
    each ``V_i`` minimizes the field energy for its terminal voltages, the derivative is
    that of the stiffness form at fixed potentials.
  - The inductances are ``M_{ij} = A_j^T K A_i / (I_i I_j)`` for the vector potentials
    ``A_i`` of the surface current sources, which solve ``K A_i = b_i``, so
    ``dM_{ij} = (b_i'(A_j) + b_j'(A_i) - K'(A_i, A_j)) / (I_i I_j)``.
  - An eigenmode solves ``T(\lambda) x = 0`` with ``\lambda = i\omega``, where ``T`` sums
    the stiffness, damping, mass and frequency-dependent terms,
    ``T(\lambda) = K + \lambda C + \lambda^2 M + A_2(\lambda)``. As ``T`` is complex
    symmetric, a simple eigenvalue changes by
    ``d\lambda = -x^T dT\, x / x^T T'(\lambda) x``, which gives the derivatives of
    ``f = \mathrm{Re}\{\omega\} / 2\pi`` and ``Q = |\omega| / 2|\mathrm{Im}\{\omega\}|``.
    The `"MattisBardeen"` and `"TabulatedConductivity"` terms of a conductivity boundary,
    as for a superconducting film, are continued from real frequencies to first order, so
    that ``A_2`` is not holomorphic: ``d\lambda`` then solves the two real equations
    ``x^T dT\, x + d_r\, d\mathrm{Re}\{\lambda\} + d_i\, d\mathrm{Im}\{\lambda\} = 0``,
    with ``d_r`` and ``d_i`` the derivatives of ``x^T T(\lambda) x`` along the real and
    imaginary axes.

The resistance, inductance and capacitance of the lumped ports, and the currents of the
surface current sources, are fixed. The impedances per square of the elements of a port
scale with their width-to-length ratio, and the current density of an element of a source
with the inverse of its width, both of which *Palace* differentiates. For example, a
dilation by ``1 + t`` scales the inductances by ``1 + t``.

## Configuration

The [`config["Sensitivity"]`](../config/reference.md#config-sensitivity) section requests
the derivatives with respect to the material and lumped port properties, and to the design
parameters of an optional table of velocities:

```json
"Sensitivity":
{
  "Velocities": "velocities.csv"
}
```

The table has the columns `x`, `y` and `z` of the coordinates of nodes of the input mesh,
in its length units, then the columns `<name>.x`, `<name>.y` and `<name>.z` of the velocity
of each parameter, in mesh length units per unit of the parameter:

```
x, y, z, gap.x, gap.y, gap.z, radius.x, radius.y, radius.z
0.5, 0.25, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0
...
```

Its rows must be nodes of the mesh file, with the full precision of their coordinates,
including the high-order nodes of a curved mesh. The velocity is zero at the nodes it does
not list, and the table may be compressed with gzip. With
[`config["Model"]["RemoveCurvature"]`](../config/reference.md#config-model),
the mesh moves with its vertices, so the velocities of the other nodes are ignored. The
table is read with the mesh, when the simulation starts, and a nonconforming mesh saved
by *Palace* is then read whole rather than in parallel.

The derivatives with respect to the properties of each material are those with respect to
relative changes, such as ``\varepsilon \, \partial J / \partial \varepsilon``, of its
`"Permittivity"` (electrostatic and eigenmode simulations), its `"Permeability"` and
`"LondonDepth"` (magnetostatic and eigenmode simulations), and its `"LossTan"` and
`"Conductivity"` (eigenmode simulations), where nonzero. Eigenmode simulations also give
those with respect to relative changes of the `"R"`, `"L"` and `"C"` of each lumped port,
and of the width of each of its elements through its per-square values. Magnetostatic
simulations give those with respect to relative changes of the width of each element of
each surface current source, through its current density at a fixed current, except for
coaxial elements, whose current density depends on no width.

With `"Gradient": true`, *Palace* also writes the gradient of each output with respect to
the positions of the mesh nodes (see below), and the derivative along any velocity is its
dot product with the velocity at the nodes. A table costs memory and time in proportion to
the number of parameters, and the gradients in proportion to the number of outputs, so
they suit many parameters, such as the control points of splines.

## Output

The values and derivatives are written to `sensitivity.json` in
[`config["Problem"]["Output"]`](../config/reference.md#config-problem-output), with the
derivatives of each quantity keyed by the name of the parameter, or the material or lumped
port property:

```json
{
  "Capacitance":
  {
    "Unit": "F",
    "Terminals": [1, 2],
    "Value": [[1.2e-12, -3.4e-13], [-3.4e-13, 1.1e-12]],
    "Derivatives":
    {
      "gap": [[-2.1e-14, 5.6e-15], [5.6e-15, -1.9e-14]],
      "Materials[1].Permittivity": [[1.1e-12, -3.2e-13], [-3.2e-13, 1.0e-12]]
    }
  }
}
```

  - Electrostatic simulations write the `"Capacitance"` matrix and magnetostatic ones the
    `"Inductance"` matrix, in F and H, with the indices of their `"Terminals"` or
    `"SurfaceCurrent"` boundaries.
  - Eigenmode simulations write the `"Frequency"`, in GHz, and the `"QualityFactor"` of each
    of the `"Modes"` of `eig.csv`, with the energy balance of each eigenvector as there. The
    quality factor of a mode without losses, and the derivatives of a degenerate mode, are
    `null`.

The derivatives with respect to a parameter are in the unit of the quantity per unit of
the parameter, and those with respect to a property per relative change of it.

With `"Gradient": true`, the entry `"Gradient"` describes the file of the gradients:

```json
"Gradient":
{
  "File": "sensitivity-gradient.bin",
  "Nodes": 77188,
  "Outputs": [{"Quantity": "Capacitance", "Terminals": [1, 1]}, ...]
}
```

  - **Layout.** The file holds `"Nodes"` × 3 double-precision values, in native byte order,
    of the positions of the nodes in mesh length units. Then come as many values for the
    gradient of each of the `"Outputs"`, in its unit per mesh length unit. Eigenmode outputs
    give their `"Mode"` instead of `"Terminals"`.
  - **Contraction.** The derivative of an output along a velocity ``V`` is
    ``\sum_k g_k \cdot V(x_k)`` over the nodes ``x_k``.
  - **Refined nodes.** The nodes are those of the mesh after *Palace* refines it. Where it
    refines the mesh, or moves the nodes of a Gmsh mesh of third order or higher, the
    derivative is that of moving its nodes along ``V``. It differs from the derivative along
    a table by the interpolation error of ``V``.
  - **Ports and sources.** The gradients leave out how the per-square values of lumped ports
    and the current densities of sources change with their shape. For each of their
    elements, add the derivative with respect to its width, such as
    `"LumpedPorts[1].Elements[1].Width"`, times the relative change along ``V`` of the ratio
    of its width to its length (lumped ports) or of its width (sources). The width of an
    element is the measure of its cross-section normal to its direction half way along it,
    and its length is its area divided by its width.

```julia
using JSON
gradient = JSON.parsefile("postpro/sensitivity.json")["Gradient"]
data = reinterpret(Float64, read(joinpath("postpro", gradient["File"])))
X = reshape(data, 3, gradient["Nodes"], :)  # positions, then the gradient of each output
dJ(o, V) = sum(X[:, k, 1 + o]' * V(X[:, k, 1]) for k = 1:size(X, 2))
```

The configurations
[`spheres_sensitivity.json`](https://github.com/awslabs/palace/blob/main/examples/spheres/spheres_sensitivity.json),
[`rings_sensitivity.json`](https://github.com/awslabs/palace/blob/main/examples/rings/rings_sensitivity.json)
and
[`cavity_sensitivity.json`](https://github.com/awslabs/palace/blob/main/examples/cylinder/cavity_sensitivity.json)
of the examples read a table `velocities.csv`. For example, for the
[spheres](../examples/spheres.md), the derivatives with respect to the radius of sphere A,
of radius 1 cm and centered at ``\mathbf{c}``, follow from a radial velocity which vanishes
1 cm away from it:

```julia
using Gmsh: gmsh
using LinearAlgebra
gmsh.initialize()
gmsh.open("mesh/spheres.msh")
_, x, _ = gmsh.model.mesh.getNodes(3, -1, true)  # The nodes of the volume elements
c = [-2.5, 0.0, 0.0]
open("velocities.csv", "w") do io
    println(io, "x, y, z, radius.x, radius.y, radius.z")
    for xk in eachcol(reshape(x, 3, :))
        r = norm(xk - c)
        v = clamp(2.0 - r, 0.0, 1.0) * (xk - c) / r  # cm per cm
        println(io, join(repr.([xk; v]), ", "))
    end
end
gmsh.finalize()
```

## Limitations

  - Velocities and the gradient are not available with periodic boundaries or coaxial
    surface current sources, eigenmode sensitivities not with wave ports, Floquet ports, a
    Floquet wave vector, PML regions or frequency-dependent permittivities, nor for a
    nonlinear problem without the refinement of its eigenpairs
    ([`config["Solver"]["Eigenmode"]["RefineNonlinear"]`](../config/reference.md#config-solver-eigenmode-refinenonlinear)),
    and magnetostatic ones not with flux loops, superconductors or shorted inactive ports.
  - The derivatives of an eigenvalue are defined only if it is simple: for a degenerate
    mode, *Palace* warns and writes `null`.
  - In 2D, the capacitances and inductances depend on the characteristic length
    [`config["Model"]["Lc"]`](../config/reference.md#config-model), which by default is
    the largest extent of the mesh, and so moves with it. The derivatives hold it fixed:
    set it for them to be those of simulations on morphed meshes. *Palace* warns when it
    is not set.
  - A velocity must keep each lumped port and surface current source planar, and a source
    with its edges off conductors along its current, for its excitation to remain
    compatible.
