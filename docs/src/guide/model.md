```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Simulation Models

## Supported mesh formats

The [`config["Model"]`](../config/reference.md#config-model) object is used to
specify the mesh for the discretized computational domain. In general, inputs are expected
to be dimensional nondimensionalized internally. A length scale, specified under
[`config["Model"]["L0"]`](../config/reference.md#config-model), describes the length
units of the mesh relative to 1 meter (i.e. `config["Model"]["L0"]: 1.0e-6` if the mesh
coordinates are in ``\mu``m, this is the default value). All other entries in the
configuration file which have units of length should be specified in units of
`config["Model"]["L0"]` m.

A 2D mesh is the cross-section of a slab whose depth in the third direction is the
characteristic length [`config["Model"]["Lc"]`](../config/reference.md#config-model-lc),
which by default is the largest dimension of the mesh, and so changes with its extent (the
log prints it in meters). The terminals, current sources, and ports of the configuration
span this depth, and the results are those of the slab: divide the capacitances, energies,
powers, and fluxes by the depth in meters for their values per unit length. A source
current spans the depth too, so the inductances and magnetic energies of a 2D magnetostatic
model vary inversely with it: multiply the inductances by the depth for values that do not
depend on it (in H·m). The `"R"`, `"L"`, and `"C"` of a lumped port are those of the port
over the whole depth, so the same values give different results for another depth: a port
with `"R": 50` in a slab 0.25 m deep gives the same S-parameters and energies as one with
`"R": 12.5` in a slab 1 m deep. The surface values `"Rs"`, `"Ls"`, and `"Cs"` of a port do
not depend on the depth.

In a [`"BoundaryMode"`](problem.md#Mode-analysis-problems) simulation, the mesh is the
cross-section of a line: the effective indices, impedances, voltages, and the
per-unit-length inductances and capacitances of `mode-Z.csv` do not depend on the depth,
while the energies in `domain-E.csv` and the fluxes in `surface-F.csv` are still those of
the slab.

MFEM supports a [wide variety](https://mfem.org/mesh-formats/) of mesh formats. In
addition, *Palace* has built-in support for
[Nastran (`.nas`, `.bdf`)](https://docs.plm.automation.siemens.com/tdoc/scnastran/2020_1/help/#uid:index_element)
and
[COMSOL (`.mphtxt`, `.mphbin`)](https://doc.comsol.com/6.0/doc/com.comsol.help.comsol/COMSOL_ProgrammingReferenceManual.pdf)
format mesh files, for both linear and high-order curved elements.

Geometric attributes for domains and boundaries in the mesh are used to define material
properties and boundary conditions on the desired model regions and surfaces (see
[`config["Domains"]`](../config/reference.md#config-domains) and
[`config["Boundaries"]`](../config/reference.md#config-boundaries)). These attribute integers correspond to
tags for the domain and boundary elements in the mesh, and should be non-negative and start
at 1. They do not need to be contiguous in the mesh file. Throughout the configuration
file, the `"Attributes"` keyword is used to indicate which domain or boundary attributes
are relevant to the material properties or boundary conditions being specified.

## Mesh quality

Degenerate tetrahedra slow down the iterative linear solvers: slivers, whose four vertices
are nearly coplanar (minimum dihedral angles of a few degrees or less), and needles, which
are much longer than they are wide. The basis functions of such an element are close to
linearly dependent, the smoothers of geometric multigrid cannot correct its local modes, and
every linear solve needs more iterations. A small fraction of such elements in a large
mesh can cause a large part of the iterations of a linear solve, and even a few slivers
can matter.

After the mesh information of the initial mesh and of every refined mesh, *Palace* reports
the tetrahedra with a minimum dihedral angle below 5 degrees, if there are any, with the
numbers below 2 and 1 degrees and the smallest angle in degrees:

```
 Tetrahedra with a minimum dihedral angle below 5 degrees: 1520 (214 below 2, 37 below 1, smallest 0.412)
```

This line is informational: the simulation proceeds, and for driven and eigenmode
simulations the patch solves described below remove much of the cost of the slivers.
Removing slivers and needles in the mesh generator helps every simulation type and solver.

### Optimizing meshes generated with Gmsh

[Gmsh](https://gmsh.info) can improve the quality of tetrahedral meshes after generating
them. In the Gmsh script of a model (the options and functions are the same in the Python
and Julia APIs):

  - Keep the default optimization of tetrahedral meshes (`Mesh.Optimize`, on by default),
    and add Netgen's optimizer with `gmsh.option.setNumber("Mesh.OptimizeNetgen", 1)`
    before `gmsh.model.mesh.generate(3)`, or with `gmsh.model.mesh.optimize("Netgen")`
    after it. `Mesh.OptimizeThreshold` (default `0.3`) is the quality below which
    tetrahedra are optimized: a larger value optimizes more of them.
  - For high-order (curved) meshes, also optimize after `gmsh.model.mesh.setOrder(p)`, for
    example with `gmsh.option.setNumber("Mesh.HighOrderOptimize", 2)` (elastic smoothing
    and optimization) or `gmsh.model.mesh.optimize("HighOrder")`, which untangle invalid
    curved elements and improve distorted ones.
  - Optimization cannot remove the slivers which the geometry forces, such as in thin
    layers, between nearly coincident surfaces, or at small features next to large
    elements. Remove these in the geometry or with mesh size fields, and check the line
    above again for the new mesh.

### Sliver patch solves

For the complex-valued operators of frequency domain driven and eigenmode simulations,
geometric multigrid also solves exactly, with dense factorizations, on small patches of the
degrees of freedom around the tetrahedra with a minimum dihedral angle below
[`config["Solver"]["Linear"]["MGSliverAngle"]`](../config/reference.md#config-solver-linear-mgsliverangle)
(2 degrees by default), on every level above the coarsest. This removes most of the extra
iterations of the slivers at a small cost. The setup reports the patches of each level, for
example:

```
  Level 1 (p = 2): 152 patches with 38410 true dofs (largest 1124, 2961 on other processes) for 214 slivers
   Patch layers: 1 (patch work ratio 0.62)
```

A level gets no patch solves when they would be expensive compared with its smoothing
(see
[`config["Solver"]["Linear"]["MGSliverLayers"]`](../config/reference.md#config-solver-linear-mgsliverlayers)),
and the patch solves are off for the real-valued operators of electrostatic, magnetostatic
and transient simulations, whose iterations they do not reduce. They also do not treat
needles.

## Mesh refinement

Refinement of the input mesh file can be performed using levels of global uniform refinement
or region-based refinement, specified using the
[`config["Model"]["Refinement"]`](../config/reference.md#config-model-refinement) object.
The user can specify any combination of uniform refinement levels as well as local
refinement regions which refines the elements inside of a certain box or sphere-shaped
region. For simplex meshes, the refinement maintains a conforming mesh but meshes
containing hexahedra, prism, or pyramid elements will be nonconforming after local
refinement (this is not supported at this time).

[Adaptive mesh refinement (AMR)](https://en.wikipedia.org/wiki/Adaptive_mesh_refinement)
according to error estimates calculated from the computed solution can also be specified
using the [`config["Model"]["Refinement"]`](../config/reference.md#config-model-refinement)
object. Nonconformal refinement is supported for all mesh types, and additionally conformal
refinement is supported for simplex meshes. AMR is available for all problem types apart
from driven problems in the time domain. The error estimates account for the
discontinuity of the fields across [interior boundaries](boundaries.md#Interior-boundaries)
such as thin metal sheets, without modifying the mesh.

## Material models

Material properties are handled by the
[`config["Domains"]["Materials"]`](../config/reference.md#config-domains-materials)
object. *Palace* supports linear material models and scalar frequency-dependent
permittivity for supported frequency-domain simulations.

Materials with scalar or symmetric matrix-valued material properties are supported. For most
simulation types, each material in the model requires a specified relative permittivity and
relative permeability (for electrostatic simulations, only the permittivity is required,
while for magnetostatics, only the permeability is required). For dielectric domains, a
loss tangent may be specified. Alternatively, for normal conducting domains, an electrical
conductivity may be specified which is used to relate the current density and electric
field via Ohm's law.

Modeling of superconducting domains is performed using the current-field constitutive
relations given by the London equations. The user can specify a London penetration depth to
activate this model. It can also be used in conjunction with a material conductivity when
wishing to model both superconducting and normal currents. In magnetostatic simulations, the
supercurrent stores kinetic energy, which is included in the extracted inductance (see
[Magnetostatic problems](problem.md#Magnetostatic-problems)).

### Frequency-dependent permittivity

Scalar additive permittivity models use the object form

```json
"Permittivity": {
  "HighFrequencyLimit": 2.08,
  "Terms": [
    {"Type": "Drude", "PlasmaFrequency": 1.0, "CollisionFrequency": 0.1}
  ]
}
```

`HighFrequencyLimit` is the scalar ``\epsilon_\infty`` and `Terms` is a nonempty additive array,
so that ``\epsilon(s) = \epsilon_\infty + \sum_k \chi_k(s)`` with ``s = i\omega`` (*Palace*
uses an ``e^{i\omega t}`` time dependence). Frequency inputs are ordinary frequencies ``f`` in
GHz, converted to angular rates as ``\omega = 2\pi f``. In particular, `CollisionFrequency`
and `DampingFrequency` give ``\gamma = 2\pi f``, so a damping specified as an inverse time
``1/\tau`` corresponds to ``f = 1/(2\pi\tau)``. The available terms are:

  - `Drude`: positive `PlasmaFrequency` and `CollisionFrequency`, both in GHz, with
    ``\chi(s) = \omega_p^2/(s(s+\gamma))``.
  - `Debye`: positive `DeltaPermittivity` and `RelaxationTime` ``\tau`` in ns, with
    ``\chi(s) = \Delta\epsilon/(1+s\tau)``.
  - `Lorentz`: positive `DeltaPermittivity` and `ResonanceFrequency`, and nonnegative
    `DampingFrequency`, both frequencies in GHz, with
    ``\chi(s) = \Delta\epsilon\,\omega_0^2/(s^2+\gamma s+\omega_0^2)``. The critically
    damped case ``\gamma = 2\omega_0``, to within a relative ``10^{-6}``, is not supported.
  - `PoleResidue`: a general term ``r/(s-p)`` with `Pole` and `Residue` in SI angular rates
    (rad/s). Values are real or `[real, imag]`, with ``\operatorname{Re}p \le 0``,
    ``\operatorname{Im}p \ge 0``, and a nonzero residue; a real pole needs a real residue.
    A pole in the upper half-plane includes its conjugate term automatically. Terms with
    the same pole are one term with the sum of their residues, which must not cancel
    exactly.
  - `DjordjevicSarkar`: positive `Strength`, `LowerFrequency`, and
    `UpperFrequency` bounds in GHz, with the upper bound larger than the lower. This native
    term is ``\mathrm{Strength}\,\ln((s+\omega_\mathrm{hi})/(s+\omega_\mathrm{lo}))``, with
    the natural logarithm, so a static increment ``\Delta\epsilon`` corresponds to
    ``\mathrm{Strength} = \Delta\epsilon/\ln(\omega_\mathrm{hi}/\omega_\mathrm{lo})``.
  - `MattisBardeen`: the complex conductivity of Mattis and Bardeen of a superconductor in
    the local (dirty) limit, with positive `NormalConductivity` in S/m, nonnegative
    `Temperature` in K, and either the `Gap` ``\Delta(T)`` in eV or the
    `CriticalTemperature` in K, from which the weak-coupling BCS theory gives
    ``\Delta(T)``.
  - `TabulatedConductivity`: a complex conductivity with `Sigma1` (nonnegative) and
    `Sigma2` in S/m at strictly increasing `Frequency` points in GHz, interpolated with
    monotone cubic splines of ``\sigma_1`` and ``\omega\sigma_2`` in ``\log\omega``.

The `PoleResidue` rates are in rad/s, unlike the GHz and ns of the typed terms. For example,
the Debye term ``\Delta\epsilon/(1+s\tau)`` is ``r/(s-p)`` with ``p = -1/\tau`` and
``r = \Delta\epsilon/\tau``: with ``\Delta\epsilon = 0.5`` and ``\tau = 0.01`` ns
``= 10^{-11}`` s,

```json
{"Type": "Debye", "DeltaPermittivity": 0.5, "RelaxationTime": 0.01}
```

is the same term as

```json
{"Type": "PoleResidue", "Pole": -1.0e11, "Residue": 5.0e10}
```

The two forms give the same ``\epsilon(\omega)`` and the same field solve, but the
`PoleResidue` form specifies no stored energy (see below): `E_elec` and the outputs
normalized by it are omitted, and the error indicators are normalized differently, so that
adaptive mesh refinement can differ.

A pole and residue fit in GHz must be multiplied by ``2\pi \times 10^9`` first: the check for
gain does not depend on the scale of the rates, and does not detect a fit in other units.

Each term is the polarization of a model driven by the field: Debye is a relaxation,
`DjordjevicSarkar` a continuum of them, and Lorentz and Drude are oscillators. With the
parameter bounds above, these typed terms store nonnegative energy and dissipate
nonnegative power at every frequency. A `PoleResidue` term may describe gain, for instance
a fit that is only accurate over the frequencies of interest. It is allowed, with a
warning identifying the detected frequency intervals where the complete model, all its
terms together, has gain (a negative dissipated power), and whether they overlap the
requested band. The field solve uses the model as given. This interval search is sampled,
not an all-frequency passivity certificate.

A `PoleResidue` term specifies a susceptibility, not a model of the polarization, and so
not its stored energy: the same susceptibility has realizations with different stored
energies, and a termwise energy would depend on how the response is split into poles. For
example, ``1/(s+1) + 1/(s+2)`` stores ``0.9`` at ``\omega = 1`` as two typed Debye terms,
and other energies in other realizations. A material with a `PoleResidue` term therefore has
no stored electric energy, even for a single Debye, Drude, or Lorentz section written as
`PoleResidue` terms, which has the response of the typed term. An exact zero pole ``r/s``
with real ``r`` has zero additional stored energy, by convention, and does not remove the
stored energy of the material: its harmonic current is non-reactive, and its signed power
is dissipated (``r > 0``) or supplied (``r < 0``). It is assembled in conductivity form,
but it remains configured polarization in ``\epsilon`` and ``\mathbf{D}``; a user
`Conductivity` is separate and is added once. Use typed terms where the stored energy is
needed. *Palace* warns about each material with no stored energy when it reads the
configuration; this is not a statement that the material has gain, and it does not change
the field solve.

The conductor terms, `MattisBardeen` and `TabulatedConductivity`, describe a
superconductor or another conductor by its complex conductivity
``\sigma(\omega) = \sigma_1 - i\sigma_2``, ``\chi(s) = \sigma(\omega)/(\epsilon_0 s)``,
usually with a `HighFrequencyLimit` of 1. They are supported for driven simulations,
including wave ports, adaptive frequency sweeps, and circuit synthesis, and for
boundary-mode and eigenmode simulations. The conductivity is given at real frequencies,
which must lie within a table: the simulated frequencies, or the range from `Target` to
`TargetUpper` of an eigenmode simulation. *Palace* warns of an eigenmode which converges
outside a table, where the conductivity is held constant. At the complex frequencies of the
eigenvalue problem, ``\sigma`` is continued from the real part of the frequency to first
order,
``\sigma(\mathrm{Re}\,\omega) + i\,\mathrm{Im}\,\omega\,\sigma'(\mathrm{Re}\,\omega)``,
which is accurate to second order in ``\mathrm{Im}\,\omega/\mathrm{Re}\,\omega``, so to
``O(1/Q^2)`` for a mode of quality factor ``Q``, and less near the gap of a Mattis-Bardeen
superconductor, where the conductivity changes on the scale of the frequency. *Palace*
warns of the eigenmodes with ``Q < 10`` or above the gap frequency ``2\Delta/h`` of a
`MattisBardeen` term, where the continuation is not accurate. The stored energy of the
conductor terms is the kinetic energy of the carriers, ``\sigma_2/(\omega\epsilon_0)`` as
a susceptibility, ``-\mathrm{Re}\,\chi``, as for a `Drude` term.

The object form requires scalar permittivity and cannot be combined with `LossTan`;
ordinary `Conductivity` remains additive. The high-frequency value uses the ordinary
permittivity mass matrix. Exact zero poles use the ordinary conductivity coefficient, and
all nonlinear terms on a material share one unit vector-mass operator.

Transient problems are not supported with this material model. Electrostatic problems use
the static permittivity ``\epsilon(0)``, so they reject a pole at zero frequency (a `Drude`
or conductor term, or a `PoleResidue` term with a zero pole), and magnetostatic
problems do not use the permittivity. Numeric wave ports, boundary-mode problems, Floquet
ports, and Absorbing boundaries next to the material use ``\epsilon(i\omega)`` at each
frequency. The eigenmode divergence-free projection is disabled: its fixed
high-frequency weighting does not impose the frequency-dependent interface condition, and
longitudinal modes at permittivity zeros can be physical. With the default solver
settings, eigenmode problems whose only frequency-dependent terms are the pole terms of the
materials are solved as linear eigenvalue problems, including the modes that accumulate near the resonance of a partially
filled region. With other frequency-dependent terms the nonlinear eigensolver is used,
which does not guarantee the modes nearest the target or all the requested modes; see
[Eigenmode problems](problem.md#Eigenmode-problems).
In adaptive circuit synthesis, the pole terms of the volume permittivity are realized
exactly by auxiliary states, in the reduced-basis directions that the synthesis rank
cutoff retains. `DjordjevicSarkar` and conductor terms are fit over the frequency sweep,
and so are wave ports and `Absorbing` boundaries next to the material: the complete
complex wave-port propagation constant, and the absorbing-boundary scalars of the wave
permittivity (``\epsilon(i\omega)`` with the material `Conductivity` included). These
responses are in general not rational, and near a material resonance the fits may not
meet `AdaptiveTol`. *Palace* prints each fit residual and warns when it exceeds the
effective synthesis fit tolerance. Only the rational volume terms are realized exactly;
the material-dependent port and absorbing-boundary responses and the native
`DjordjevicSarkar` and conductor responses are fits. Their real-band fit control does not
certify complex-plane or resonance accuracy. A Mattis-Bardeen conductivity changes abruptly
at the gap frequency ``2\Delta/h``, which *Palace* warns of when it lies inside the band:
split the band there. The interpolant of a `TabulatedConductivity` is only once
continuously differentiable, which the fits represent less well than a smooth conductivity:
sample it densely, or use a `MattisBardeen` or `Drude` term where possible.

### Energy and postprocessing

The domain electric energy and the ``U_e`` visualization field include the stored energy of
the field and polarization, including an oscillator's kinetic energy. Their material
weight is the model's stored-energy weight ``W(\omega)``, not generally
``\operatorname{Re}\epsilon(i\omega)``. Eigenmode postprocessing evaluates material
properties at the real part of the mode frequency.

The participation ratios of lumped inductive ports and of interface dielectrics use the
electric-side normalization
``U = (E_\mathrm{stored} + E_{\operatorname{Re}\epsilon})/2 + E_\mathrm{cap}``, the
time-averaged electric energy of the mode, and the mode coupling rates its total stored
energy ``2U``. The domain participations `p_elec[k]` in `domain-E.csv` divide the stored
electric energy of each domain by the total stored electric energy instead.
Here ``E_{\operatorname{Re}\epsilon}`` is the field energy weighted by the real part of
the permittivity; it equals the magnetic field energy for a lossless mode. This avoids the
slower convergence of magnetic-field reconstruction and reduces to
``E_\mathrm{elec} + E_\mathrm{cap}`` for constant materials. For lossy eigenmodes it is
an approximation evaluated at the real frequency, not an exact complex-frequency energy
identity.

For a material on the mesh with no stored electric energy (see above), *Palace* does not
report a value in its place. It omits, for the whole simulation and
with a warning that lists the actual omissions: the total
electric energy ``E_\mathrm{elec}`` and the electric participations in `domain-E.csv`, the
electric energy of each postprocessing domain that contains the material, the ``U_e``
field, and the outputs normalized by ``U``: `surface-Q.csv`, `port-Q.csv`, and
`port-EPR.csv`. The field solution, S-parameters, port voltages, currents, and powers,
fluxes, boundary charges, eigenvalues and their quality factors, magnetic energies, and the
electric energy of postprocessing domains without the material are reported as usual.

Electric `SurfaceFlux` and boundary charge ``Q_s`` use the complete complex
``\epsilon(i\omega)``, including zero-pole polarization. Ordinary `Conductivity` remains
free current and is not included in displacement. Metal-substrate interface participation
uses ``|\epsilon(i\omega)|^2`` for a dispersive substrate's normal displacement; constant
substrates retain the existing real-permittivity approximation. Point probes still sample
``\mathbf{E}`` and ``\mathbf{B}``; there is no separate displacement or energy-density
probe output.

The Stratton–Chu far field retains its homogeneous, isotropic, lossless-exterior
approximation. For a dispersive exterior its wave speed uses
``\mu\operatorname{Re}\epsilon(i\operatorname{Re}\omega)`` and requires positive real
permittivity next to the observation surfaces. This does not restrict unrelated interior
materials. The wave number retains the mode's complex frequency.

### Error indicators

With frequency-dependent materials, the electric flux estimator recovers the complex
physical displacement ``\mathbf{D}=\epsilon(i\omega)\mathbf{E}`` and weights its residual by
the inverse stored-energy tensor ``W^{-1}(\omega)``. The recovery is the projection weighted
by ``\epsilon_\infty^{-1}``, the same at every frequency. It is therefore not the exact
minimizer of the residual at the interfaces of a frequency-dependent material, where
``W(\omega)`` and ``\epsilon_\infty`` differ, most of all near a resonance. For a material
whose stored electric energy *Palace* cannot report, the indicator uses ``\epsilon_\infty``
in place of ``W`` and is normalized by the energy norm of the recovered fluxes in place of
the total field energy, with a warning. These are numerical norms, which keep adaptive
refinement usable; they are not physical energies and do not validate the physics of a fit
outside its useful band.
