```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Reference

*Palace* calculates solutions of Maxwell's equation for six different "Problem Types":

  - Electrostatics: time-independent voltage sources,
  - Magnetostatics: time-independent current sources,
  - Driven: monochromatic excitations ``\bm{U}^{inc}(f)``,
  - Eigenmode: resonances of the system,
  - Transient: time-dependent excitations ``\bm{U}^{inc}(t)``,
  - Boundary mode: guided modes on a waveguide cross section.

Here, we will summarize the mathematics of each, provide a description of boundary conditions, and
specify convention choices. This should be read in conjunction with the [User
Guide](guide/guide.md) and [Configuration File](config/config.md) documentation.

## Mathematical background

The solver computes a finite element approximation to the three-dimensional, time-harmonic
Maxwell's equations in second-order form. The nondimensionalized, source-free, boundary
value problem for ``\bm{E}(\bm{x})\in\mathbb{C}^3``, ``\bm{x}\in\Omega``,
``\partial\Omega = \Gamma``, where
``\bm{\mathscr{E}}(\bm{x},t) = \text{Re}\{\bm{E}(\bm{x})e^{i\omega t}\}`` denotes the
electric field, is written as

```math
\begin{aligned}
\nabla\times\mu_r^{-1}\nabla\times\bm{E} + i\omega\sigma\bm{E}
    - \omega^2\varepsilon_r\bm{E} &= 0 \,,\; \bm{x}\in\Omega \\
\bm{n}\times\bm{E} &= 0 \,,\; \bm{x}\in\Gamma_{PEC} \\
\bm{n}\times(\mu_r^{-1}\nabla\times\bm{E}) &= 0 \,,\; \bm{x}\in\Gamma_{PMC} \\
\bm{n}\times(\mu_r^{-1}\nabla\times\bm{E})
    + \gamma\bm{n}\times(\bm{n}\times\bm{E}) &= \bm{U}^{inc} \,,\; \bm{x}\in\Gamma_{Z}
\end{aligned}
```

where the nondimensionalization has been performed with respect to a characteristic length
``L_0``, time ``L_0/c_0``, magnetic field strength ``H_0``, and electric field strength
``Z_0 H_0``. Here, ``c_0`` and ``Z_0`` are the speed of light and impedance of free space,
respectively. This nondimensionalization will be used throughout this entire reference. For
more details, see [[1]](#References) and [[2]](#References).

Given the electric field solution, the time-harmonic magnetic flux density can be calculated
as

```math
\bm{B} = -\frac{1}{i\omega}\nabla\times\bm{E} \,.
```

The flux density is related to the magnetic field, ``\bm{H}``, by the standard linear
constitutive relationship ``\bm{H} = \mu_r^{-1}\bm{B}``.

In general, the material property coefficients may be scalar- or matrix-valued. In the
matrix-valued (anisotropic) case, the material property coefficients should still always be
symmetric.

For a general isotropic lossy dielectric, the relative permittivity ``\varepsilon_r`` is a
complex-valued quantity:

```math
\varepsilon_r = \varepsilon_r' (1-i\tan{\delta})
```

where ``\varepsilon_r'`` is the real relative permittivity and ``\tan{\delta}`` is the loss
tangent. Alternatively, conductor loss is modeled by Ohm's law ``\bm{J} = \sigma\bm{E}``
with electrical conductivity ``\sigma > 0.0``. For a superconducting domain, the constitive
current-field relationship given by Ohm's law is replaced by that given by the London
equations:

```math
\frac{\partial \bm{J}}{\partial t} = \frac{1}{\mu_r\lambda_L^2}\bm{E}
```

where ``\lambda_L = \sqrt{m/\mu n_s e^2}/L_0`` is the nondimensionalized London penetration
depth. In this case, the term ``+i\omega\sigma \bm{E}`` arising for a normal conductor in
the time-harmonic Maxwell's equations becomes ``+(\mu_r \lambda_L^2)^{-1}\bm{E}``.

The domain boundary ``\Gamma = \Gamma_{PEC}\cup\Gamma_{PMC}\cup\Gamma_{Z}``, is separated
into perfect electric conductor (PEC), perfect magnetic conductor (PMC), and impedance
boundaries, respectively. The PEC boundary condition is a homogeneous Dirichlet condition,
while the PMC boundary condition is the natural boundary condition for the problem and is
satisfied at all exterior boundaries by the finite element formulation. Impedance
boundaries are modeled using a Robin boundary condition with ``\gamma = i\omega/Z_s``, in
which ``Z_s`` the surface impedance of the boundary, with units of impedance per square.

## Floquet periodic boundary conditions

When applying Floquet periodic boundary conditions, the phase delay is incorporated into
the time-harmonic Maxwell equations and exact periodic boundary conditions are applied.
The modified Maxwell equations are obtained by substituting
``\bm{E}(\bm{x}) = \bm{E}_p(\bm{x})e^{-i \bm{k}_p \cdot \bm{x}}``, where ``\bm{E}_p`` is
the periodic electric field and  ``\bm{k}_p`` is the user-specified Bloch wavevector.
The resulting equation is

```math
\begin{aligned}
\nabla\times\mu_r^{-1}\nabla\times\bm{E}_p
- i\bm{k}_p\times\mu_r^{-1}\nabla\times\bm{E}_p
- i\nabla\times(\mu_r^{-1}\bm{k}_p\times\bm{E}_p) & \\
- \bm{k}_p\times\mu_r^{-1}\bm{k}_p\times\bm{E}_p
+ i\omega\sigma\bm{E}_p
- \omega^2\varepsilon_r\bm{E}_p &= 0 \,,\; \bm{x}\in\Omega
\end{aligned}
```

and given the electric field solution, the time-harmonic magnetic flux density can be calculated
as

```math
\bm{B}_p = -\frac{1}{i\omega}\nabla\times\bm{E}_p + \frac{1}{\omega} \bm{k}_p \times \bm{E}_p \,.
```

Likewise, boundary conditions involving the curl of the electric field on the boundary, like
the [second-order absorbing boundary condition](#Other-boundary-conditions), apply to the
full field ``\bm{E}``, whose surface curl is given in terms of the periodic field by

```math
\bm{n}\cdot\nabla\times\bm{E} = e^{-i \bm{k}_p \cdot \bm{x}} \,
    \bm{n}\cdot(\nabla\times\bm{E}_p - i\bm{k}_p\times\bm{E}_p) \,.
```

For example, for a plane wave incident on a boundary of the periodic cell, the periodic
field is uniform on the boundary and the surface curl is given entirely by the second term.
The second-order absorbing boundary condition is then not passive for TE fields when the part
of ``\bm{k}_p`` tangential to the boundary exceeds ``\sqrt{2}`` times the wavenumber in the
material at the boundary (see [Other boundary conditions](#Other-boundary-conditions)).

## Time domain formulation

A time-dependent formulation is also available to compute the electric field response
``\bm{E}(\bm{x},t)`` for a given time-dependent source excitation
``\bm{U}^{inc}(\bm{x},t)``. The governing equations in this case are

```math
\nabla\times\mu_r^{-1}\nabla\times\bm{E} + \sigma\frac{\partial\bm{E}}{\partial t}
    + \varepsilon_r\frac{\partial^2\bm{E}}{\partial t^2} = 0 \,,\; \bm{x}\in\Omega
```

subject to the same boundary conditions as the frequency-dependent case except for the Robin
boundary condition which is written for a lumped resistive port boundary, for example, as

```math
\bm{n}\times(\mu_r^{-1}\nabla\times\bm{E})
    + Z_s^{-1}\bm{n}\times\left(\bm{n}\times\frac{\partial\bm{E}}{\partial t}\right)
    = \bm{U}^{inc} \,,\; \bm{x}\in\Gamma_{Z} \,.
```

The second-order electric field differential equation is transformed into a first-order
ODE system which is solved along with the equation for the magnetic flux density

```math
\left(\begin{matrix} \varepsilon_r & 0 & 0 \\ 0 & I & 0 \\ 0 & 0 & I\end{matrix}\right)
  \left(\begin{matrix} \ddot{\bm{E}} \\ \dot{\bm{E}} \\ \dot{\bm{B}}\end{matrix} \right)
  = \left(\begin{matrix} -\sigma & -\nabla\times\mu_r^{-1}\nabla\times & 0\\ I & 0 & 0 \\ 0 & -\nabla\times & 0\end{matrix}\right)
    \left(\begin{matrix}\dot{\bm{E}}\\ \bm{E} \\ \bm{B} \end{matrix}\right) \,.
```

For each lumped port ``j`` with an inductance ``L_j``, the state also holds the flux linkage
``\Phi_j(t) = \int_0^t V_j\,dt'``, with ``V_j`` the port voltage of ``\bm{E}``. Its rows,
``\dot{\Phi}_j = V_j(\bm{E})``, are lower triangular like those of ``\bm{B}``, so the block
elimination below is unchanged. ``\Phi_j`` gives the instantaneous inductor energy
``\Phi_j^2 / (2L_j)``.

The first-order ODE system formulation is chosen to take advantage of implicit adaptive
time-stepping integration schemes. The ``3 \times 3`` system can be block-eliminated to
avoid an expensive coupled block system solve. It offers the additional benefit
of sharing many similarities in the spatial discretization as the frequency domain
formulation outlined above.

## Eigenmode calculations

For eigenmode problems, the source term is zero and a quadratic eigenvalue problem for the
eigenvalues ``\omega`` is solved:

```math
(\bm{K}+i\omega\bm{C}-\omega^2\bm{M})\bm{x} = 0
```

where the matrix ``\bm{K}`` represents the discretized curl-curl operator, ``\bm{M}`` the
mass term, and ``\bm{C}`` the port impedance boundary conditions.

When wave port, surface conductivity, or second-order absorbing boundary conditions are used,
a nonlinear eigenvalue problem is solved:

```math
(\bm{K}+i\omega\bm{C}-\omega^2\bm{M}+\bm{A}_2(\omega))\bm{x} = 0
```

where the matrix ``\bm{A}_2`` represents the nonlinear frequency-dependent boundary conditions.

The damped frequency ``\omega_d`` and quality factor ``Q`` are postprocessed from each of the
resulting eigenpairs ``(\omega, \bm{x})``. For an exact eigenpair, the energy balance of the
eigenvector vanishes,

```math
\bm{x}^H(\bm{K}+i\omega\bm{C}-\omega^2\bm{M}+\bm{A}_2(\omega))\bm{x} = 0 \,,
```

where the real part balances the magnetic and electric energies of the mode, and the
imaginary part the power it dissipates against the decay of its stored energy. The
frequency is that of the eigenvalue, and the decay rate ``\gamma`` is the root of the
imaginary part of the energy balance at that frequency:

```math
\omega_d = \text{Re}\{\omega\} \,, \qquad
\text{Im}\left\{\bm{x}^H(\bm{K}+i\omega_{EB}\bm{C}-\omega_{EB}^2\bm{M}+\bm{A}_2(\omega_{EB}))\bm{x}\right\} = 0 \,, \quad
\omega_{EB} = \omega_d + i\gamma \,, \qquad
Q = \frac{|\omega_{EB}|}{2|\gamma|} \,.
```

`eig.csv` reports ``\omega_{EB}`` (`Re{f}` and `Im{f}`, divided by ``2\pi``) and ``Q``. An
error of the eigenvalue solve, for example from the inexact linear solves of the spectral
transformation, perturbs the eigenvalue ``\omega`` by an absolute error which is shared by
its real and imaginary parts: for a weakly damped mode, the relative error of the quality
factor ``|\omega|/(2|\text{Im}\{\omega\}|)`` of the eigenvalue is up to ``2Q`` times its
relative error. The decay rate ``\gamma`` depends on the eigenvector through the quadratic
forms of the operators, and an error of the eigenvector perturbs it to first order, without
this amplification. The frequency is not taken from the energy balance: its real part
involves the magnetic energy, which amplifies the error of the eigenvector at the scale of
the mesh, an error which the shift-and-invert eigenvalue solve suppresses in the eigenvalue.
*Palace* warns when the eigenvalue of a requested mode differs from ``\omega_{EB}`` by more
than ten times the tolerance of the eigenvalue solve, relative to ``|\omega_{EB}|``: the
real part of the eigenvalue is then not converged to the tolerance either. The eigenvalue is
kept, with a warning, when the energy balance cannot be used: when its imaginary part has no
real root, when the iteration with the frequency-dependent terms does not converge or they
cannot be evaluated (a wave port mode solve which does not converge), and when its real part
does not vanish at ``\omega_{EB}``, so that the eigenvector does not solve the problem at
the frequency of its eigenvalue, as for a spurious gradient field.

The eigenmodes are normalized such that they have unit norm and their mean phase is a positive real number.

## Lumped ports and wave ports

Ports have two effects. First, they impose a boundary condition that relates the electric and
magnetic fields on the surface. Second, for the driven and transient solver, they can excite the
system with an incident field.

For lumped ports, the boundary condition is an impedance condition as described above — tangential
fields satisfy ``\bm{E}_t = Z_s \bm{H}_t \times \bm{n}``. Here ``Z_s`` is the physical surface
impedance (per square) and ``\bm{n}`` the port normal. The excitation modes ``\bm{E}^{inc}`` are
analytically specified.

For wave ports, a solver performs eigenmode simulations on the boundary to find supported modes of a
transmission line with the wave-port cross section. The boundary modes will be used to relate
``\bm{E}`` and ``\bm{H}``, which will only be impedance-like for TEM, TE or TM modes. Additionally,
users can choose which of the found modes to excite.

We normalize port fields so the time-averaged incident power is ``\vert P^{inc} \vert = 1~\mathrm{W}``,
where

```math
P^{inc} = \frac{1}{2} V^{inc} [I^{inc}]^*  = \frac{1}{2} \sum_e \int_{\Gamma_e} dS_e \,  \bm{n}_e \cdot (\bm{E}_e^{inc} \times [\bm{H}_e^{inc}]^*).
```

*Palace* uses peak phasors for frequency domain fields, voltages, and currents, so the factor of
``1/2`` converts the product of the phasors to the time average over one period. The same
normalization applies to lumped ports, wave ports, and Floquet ports, so that mixed-port
S-parameters need no additional scaling. For a lumped port with reference resistance
``R = 50~\Omega``, the incident wave has ``V^{inc} = 10~\mathrm{V}`` and ``I^{inc} = 0.2~\mathrm{A}``
(peak). In the time domain, the excitation carries unit instantaneous incident power at unit
pulse amplitude. When a wave port's cross section contains lossy material, the mode power is
complex and this normalization fixes its magnitude, so the transported (real) incident power is
exact only to first order in the loss tangent. The S-parameters of such a port are not
affected: they are obtained from the unconjugated reaction with the port mode, as described
for [wave ports](#Wave-ports).

Here we have allowed for the possibility that a port can be made of disjoint surface elements ``e``,
which separately contribute to the Poynting vector.

**Comparing with other tools.** With these conventions, each excited port of a driven *Palace*
simulation carries 1 W of time-averaged incident power (``A^2`` W with an excitation amplitude
``A``). This is the default port excitation of HFSS (driven modal) and of a COMSOL port (an input
power of 1 W), and that of a COMSOL lumped port with a power source of 1 W or an incident voltage
``V_0 = \sqrt{2R \cdot 1~\mathrm{W}}`` (10 V for 50 Ω, where the default of COMSOL is 1 V).
*Palace*, HFSS, and COMSOL all use peak phasors with the time dependence
``e^{i\omega t}`` and time-averaged powers, so fields, voltages, power fluxes, and S-parameters
compare directly.

``E_{elec}`` and ``E_{mag}`` are time averages, and their sum is the time-averaged energy stored in
the fields. The HFSS field calculator recipe for the peak electric energy,
``\frac{1}{2}\int \varepsilon |\bm{E}|^2\,dV``, which equals the time-averaged stored energy of a
closed resonator at resonance, gives twice ``E_{elec}``.

Some outputs need a factor. In the time domain, a lumped port excitation of unit amplitude has
``1/\sqrt{2}`` of the frequency domain amplitude, and an
[`"ExcitationAmplitude"`](config/reference.md#config-boundaries-lumpedport) of ``\sqrt{2}`` gives
the same drive. A surface current source drives ``1/\sqrt{Z_0} \approx 51.5`` mA, which is
reported in `surface-I.csv`. Eigenmodes are normalized to unit norm, so their fields, voltages,
and energies have an arbitrary scale and only the frequencies and ratios (quality factors,
coupling rates, participation ratios) compare. COMSOL's quality factor uses
``\text{Re}\{\omega\}`` in place of ``|\omega|``, which makes it smaller by a relative
``1/(8Q^2)``.

There is an additional normalization related to voltages and currents. For AC simulations of
microwave networks, circuit ``V`` and ``I`` are not generally well defined and have to be fixed by
convention [[11, 12]](#References). This is tantamount to relating the circuit characteristic impedance

```math
Z = \frac{V^{inc}}{I^{inc}} = \frac{\vert V^{inc} \vert^2}{2[P^{inc}]^*},
```

to the physical surface (wave) impedance ``Z_s``. We discuss this for each port type below.

### Lumped Ports

Lumped ports in *Palace* can be composed of two types of elements:

 1. *Rectangular*: The incident field is ``\bm{E}^{inc} = E_0 \, \hat{\bm{l}}``. Here ``E_0`` is a
    normalization constant and ``\hat{\bm{l}}`` is the user-defined polarization direction, which
    should point between two conductors. We denote the length of the port along the polarization as
    ``l`` and the perpendicular width as ``w``. The port must be a strip along ``\hat{\bm{l}}``,
    which may be folded or bent about ``\hat{\bm{l}}``: ``w`` is the length of its cross-section
    normal to ``\hat{\bm{l}}`` (for a flat port, to its principal axis closest to ``\hat{\bm{l}}``)
    half way along it, and ``l`` is its area divided by ``w``.

 2. *Coaxial*: ``\bm{E}^{inc} = {E_0 r_0} \hat{\bm{r}} / {r}``, where ``E_0 r_0`` is a
    normalization constant, ``r`` is the distance from the port center, and ``\hat{\bm{r}}`` is the
    unit radial vector. We denote the inner and outer radii as ``a`` and ``b``.

We define the voltage across each element as averages over the area, rather than line integrals. For
an electric field ``\bm{E}``, the voltage across element ``e`` is:

 1. *Rectangular*: ``V_{e} = \int_{\Gamma_e}dS\, \bm{E} \cdot\hat{\bm{l}}_e / w_e``,

 2. *Coaxial*: ``V_{e} = \int_{\Gamma_e}dS\, \bm{E} \cdot\hat{\bm{r}}_e / (2 \pi r)``.

This is a convention choice. For electrostatics or for TEM and TM transmission lines, the voltage in
the port plane is path-independent between different conductors; in general, it is not.

The power normalization and voltage convention now fix the coefficients ``E_0, r_0`` in the port
definition and relate the physical surface impedance to the circuit impedance. For each element:

 1. *Rectangular*: ``Z = Z_s l / w``,

 2. *Coaxial*: ``Z = Z_s \ln(b/a) / (2\pi)``,

which we also write as ``Z = Z_s / \alpha``  where ``\alpha = w/l`` or ``\alpha = 2\pi / \ln(b/a)``
respectively. If ``Z`` is a combination of LRC responses, these add in parallel

```math
\frac{1}{Z} = \frac{1}{R}+\frac{1}{i\omega L}+i\omega C.
```

Specifically, ``R_s = \alpha R``, ``L_s = \alpha L``, and ``C_s = C/\alpha``.

In the configuration file, a user specifies either ``L``, ``R``, ``C``, corresponding to ``Z``, or
``L_s``, ``R_s``, ``C_s`` corresponding to ``Z_s``. For a single-element port, these will just be
converted using the single scale factor ``\alpha``. For a multi-element port, we require impedances
to add in parallel ``{1}/{Z} = \sum_e {1}/{Z_e}``, so that each element sees the same voltage.
Specifying a lumped ``Z`` in the config means that each element ``e`` can have a different physical
surface impedance depending on their shape ``\alpha_e``:

```math
Z_{s, e} = n_\mathrm{elem} \alpha_{e} Z.
```

Conversely, specifying ``Z_s`` means elements of different shape will have different ``Z_e``.

The source term ``\bm{U}^{inc}`` in a driven frequency-response problem is related to the
tangential component of the incident field at an excited port boundary by

```math
\bm{U}^{inc} = -2a\gamma_{exc}(\bm{n}\times\bm{E}^{inc})\times\bm{n} \,, \qquad
\gamma_{exc} = \frac{i\omega}{R_{ref}}
```

where ``(\bm{n}\times\bm{E}^{inc})\times\bm{n}`` is just the projection of the excitation
field onto the port surface, and ``R_{ref}`` is the real reference resistance of the
excited port: the port resistance ``R`` when ``R > 0``, or the impedance of free space
``Z_0`` for a purely reactive port with ``R = 0`` (see the discussion of reactive port
excitation below). The excitation coefficient ``\gamma_{exc}`` is in general distinct from
the termination coefficient ``\gamma = i\omega/Z_s`` appearing in the Robin boundary
condition, and the two coincide for a purely resistive port. The field ``\bm{E}^{inc}`` is
the unit-power mode normalized as described above, ``1~\mathrm{W}``, and ``a = A e^{i\varphi}``
is the complex excitation weight of the port, set by the port's
[`"ExcitationAmplitude"`](config/reference.md#config-boundaries-lumpedport) ``A`` and
`"ExcitationPhase"` ``\varphi`` (``a = 1`` by default). The weight scales the source term
``\bm{U}^{inc}`` by ``a``, so the incident power of the excited port is ``A^2`` times that of
the unit-power excitation.

In the time-domain formulation, the source term ``\bm{U}^{inc}`` appears as

```math
\bm{U}^{inc} = -2 A R_{ref}^{-1}\left(\bm{n}\times\frac{\partial\bm{E}^{inc}}{\partial t}\right)
    \times\bm{n} \,.
```

where the source is scaled by the amplitude ``A``. The time-domain excitation is real, so the
weight must be real in that case (``\varphi`` a multiple of 180 degrees); for ``\varphi = 180``
degrees, ``A`` is replaced by ``-A``.

The incident field ``\bm{E}^{inc}(\bm{x},t)`` is

```math
\bm{E}^{inc}(\bm{x},t) = p(t)\bm{E}^{inc}(\bm{x})
```

where ``\bm{E}^{inc}(\bm{x})`` has the spatial form of the frequency domain excitation with
``1/\sqrt{2}`` of its amplitude (unit instantaneous incident power at ``p = 1``), and ``p(t)``
describes the temporal shape of the excitation. Possible options for
[`config["Solver"]["Transient"]["Excitation"]`](config/reference.md#config-solver-transient-excitation)
include a sinusoidal, Gaussian, modulated Gaussian, or step excitation.

For AC simulations, a surface-current source and a resistive lumped port with the same geometry
produce right-hand-side source terms with the same spatial form, up to an overall normalization. A
surface-current source is normalized to a current of ``1/\sqrt{Z_0} \approx 51.5`` mA, the unit
of current of *Palace*'s nondimensionalization, and only drives the right-hand side: it
prescribes no boundary condition and provides no termination or dissipation. A lumped port is
normalized to the unit incident power described above and also imposes its impedance (Robin)
boundary condition, so a nonzero resistance allows energy to leave the model through the port. Thus,
surface current should be used for an ideal nondissipative drive and a lumped port when a terminating
impedance is part of the physical model.

### Wave ports

Numeric wave ports assume a field with known normal-direction dependence
``\bm{E}(\bm{x}) = \bm{e}(\bm{x}_t)e^{-ik_n x_n}`` where ``k_n`` is the propagation constant. For each operating
frequency ``\omega``, a two-dimensional eigenvalue problem is solved on the port yielding the mode
shapes ``\bm{e}_m`` and associated propagation constants ``k_{n,m}``. These are used in the full 3D
model where the Robin port boundary condition has coefficient ``\gamma = i k_{n,m}/\mu_r`` and the
computed mode is used to compute the incident field in the source term ``\bm{U}^{inc}`` at excited
ports. When the port cross-section is lossy, for example with
[`"Conductivity"`](config/reference.md#config-boundaries-conductivity) or
[`"Impedance"`](config/reference.md#config-boundaries-impedance) boundaries or lossy dielectrics on
the port boundary, the propagation constant ``k_{n,m}`` is complex, and its imaginary
part (the attenuation of the port mode) is kept in the boundary condition and in the incident field,
so that the port is matched to its own mode.

For an anisotropic permeability, the in-plane magnetic field of a mode, ``\bm{H}_t``, comes
from the in-plane part of the curl of its electric field,
``(\nabla\times\bm{E})_t = -\hat{\bm{n}}\times(\nabla_t E_n + ik_n\bm{E}_t)``, which is
``\nabla_t E_n + ik_n\bm{E}_t`` rotated by 90 degrees about the port normal ``\hat{\bm{n}}``.
The in-plane terms of the eigenvalue problem and ``\mu_r^{-1}`` in the coefficient ``\gamma``
are therefore ``[\hat{\bm{n}}\times]^T\mu_r^{-1}[\hat{\bm{n}}\times]``, the inverse
permeability rotated in the same way: for ``\mu_r = \text{diag}(\mu_x, \mu_y, \mu_z)`` and the
normal ``\hat{\bm{z}}``, the field ``E_y`` has the inverse permeability ``1/\mu_x`` of its
magnetic field ``H_x``. The same holds for the 2D eigenvalue problem of a
[boundary mode simulation](guide/problem.md#Mode-analysis-problems). This assumes that the
normal is a principal axis of ``\mu_r``. Otherwise, the terms which couple the normal and
in-plane parts of the magnetic field are odd in ``k_n`` and are left out, the in-plane terms
use the inverse of the in-plane block of ``\mu_r``, and the normal ones the normal component
of ``\mu_r^{-1}``. The propagation constant of the modes with the electric field along a
principal axis in the plane is then exact, but not their field, which lacks a phase across
the cross-section, nor the impedances and wave port S-parameters computed from it, and
*Palace* warns about such materials.

The modes of a lossy cross-section are orthogonal under the unconjugated (reciprocity) pairing
``\int_\Gamma (\bm{E}_m\times\bm{H}_k)\cdot\bm{n}\,dS``, and not under the power pairing
``\int_\Gamma (\bm{E}_m\times\bm{H}_k^*)\cdot\bm{n}\,dS`` [[11]](#References). The incident wave
of a wave port carries unit time-averaged power, ``\vert P^{inc} \vert = 1~\mathrm{W}`` as above, with the
phase of the mode chosen such that its reaction

```math
R^{inc} = \frac{1}{2}\int_\Gamma (\bm{E}^{inc}\times\bm{H}^{inc})\cdot\bm{n}\,dS
```

is real and positive. For a lossless propagating mode, ``R^{inc} = P^{inc} = 1~\mathrm{W}``. For a
lossy mode, the complex power ``P^{inc}`` has a phase, and ``R^{inc}`` is close to, but not exactly,
unity.

For more information on the implementation of numeric wave ports, see [[3]](#References).

For a general waveguide mode, the circuit quantities ``V``, ``I``, and ``Z`` are not uniquely
determined by the electromagnetic fields and must be fixed by convention [[11, 12]](#References). In contrast
to lumped ports, where the voltage is defined as an area-averaged integral with a specific analytic
form, wave port ``V`` and ``I`` are obtained from line integrals on the port cross-section. The
wave port configuration uses [`"VoltagePath"`](config/reference.md#config-boundaries-waveport-voltagepath) for
``V`` and mode polarity, while
[boundary-mode impedance postprocessing](config/reference.md#config-boundaries-postprocessing-impedance)
can additionally define a current path for ``I``.

**Voltage.** The mode voltage is defined as a path integral of the electric field:

```math
V = \int_\mathcal{C} \bm{E} \cdot d\bm{l}
```

where ``\mathcal{C}`` is a user-specified path between two conductors on the port cross-section. For
TEM and TM modes, this integral depends only on the endpoints and not on the path between them; for
TE and hybrid modes, it is path-dependent [[11]](#References).

**Current.** The mode current is defined as a closed-loop path integral of the in-plane magnetic
field:

```math
I = \oint_\mathcal{L} \bm{H}_t \cdot d\bm{l}
```

where ``\mathcal{L}`` is a user-specified closed contour encircling one conductor. The in-plane
magnetic field ``\bm{H}_t = \mu_r^{-1}\bm{B}_t`` is obtained from the mode fields via

```math
\bm{B}_t = -\frac{k_n}{\omega}(\hat{\bm{n}}\times\bm{E}_t)
    + \frac{1}{i\omega}(\nabla_t E_n \times\hat{\bm{n}})
```

where ``\hat{\bm{n}}`` is the port normal (propagation direction), ``k_n`` is the propagation
constant, ``\bm{E}_t`` the transverse electric field, and ``E_n`` the normal (longitudinal) electric
field component on the port.

**Impedance.** The *power-voltage* characteristic impedance is defined as

```math
Z_{PV} = \frac{|V|^2}{2P^*}
```

where ``P = \frac{1}{2}\int_\Gamma(\bm{E}\times\bm{H}^*)\cdot\hat{\bm{n}}\,dS`` is the complex
time-averaged power flux of the mode through the cross-section for the peak-phasor fields. It is
real for a lossless propagating mode, and complex for a lossy one. For a TEM mode with a voltage
path between the two conductors, ``P = \frac{1}{2} V I^*`` and ``Z_{PV} = V / I`` is the
conventional complex characteristic impedance of the line, which has the phase of ``k_n`` for a
quasi-TEM mode on a line with a lossless dielectric. Wave ports report ``Z_{PV}`` when
`"VoltagePath"` is specified, consistent with the total-field impedance ``|V|^2 / (2P^*)`` of the
port, and boundary-mode solves with impedance postprocessing.

As a diagnostic, boundary-mode impedance postprocessing also reports the complex
*voltage-current* impedance when a current path is specified:

```math
Z_{VI} = V / I
```

where ``V`` and ``I`` are computed independently from different paths. Its sign is chosen such
that ``\text{Re}\{V I^* / P\} > 0``, as for a TEM mode, so that it does not depend on the
directions of the voltage path and of the current loop. Note that independently specifying both
voltage and current does not in general define a valid characteristic impedance [[11]](#References).
For TEM modes ``Z_{VI} = Z_{PV}``; for other modes they will generally differ.

The normal convention ``+\hat{\bm{n}}`` is the outward mesh normal. For a passive port
cross-section, the propagation constant has ``\text{Re}\{k_n\}\ge 0``, corresponding to forward
propagation in the ``+\hat{\bm{n}}`` direction, and ``\text{Im}\{k_n\}\le 0``, for which the mode
decays in that direction. In particular, below cutoff, where ``k_n = -i\alpha`` is imaginary for a
lossless cross-section, the port boundary condition is matched to the evanescent mode which decays
away from the model.
De-embedding ``\tilde{S}_{ij} = S_{ij}e^{ik_{n,i}d_i}e^{ik_{n,j}d_j}`` uses positive ``d`` to shift
the reference plane toward the device (removing waveguide), consistent with [[12]](#References).

### Scattering Parameters

In the frequency domain, the scattering parameters can be postprocessed from the computed
electric field for each lumped port with boundary ``\Gamma_i`` as

```math
S_{ij} = \frac{\displaystyle\int_{\Gamma_i}\bm{E}\cdot\bm{E}^{inc}_i\,dS}
    {\displaystyle\int_{\Gamma_i}\bm{E}^{inc}_i\cdot\bm{E}^{inc}_i\,dS} - \delta_{ij} \,.
```

For a resistive excited port, the incident field ``\bm{E}^{inc}`` is normalized so that the
time-averaged incident power integrated over the port boundary is unity, referenced to the port resistance
``R = R_{ref}``, and the excitation and termination coefficients coincide. A lumped port
with nonzero inductance and/or capacitance may also be excited. In that case the port's
full ``R``, ``L``, and ``C`` still enter the system matrix as a physical parallel
termination through ``\gamma = i\omega/Z_s`` with the complex ``Z_s(\omega)``, while the
source term is assembled with the real ``\gamma_{exc} = i\omega/R_{ref}`` defined above
(``R_{ref} = Z_0 \approx 376.7~\Omega`` for a purely reactive port with ``R = 0``); the
port reactance therefore acts on the solution through the termination, not through the
drive normalization. The
scattering parameters at resistive ports (observation or drive) retain their standard power-wave
interpretation. For a purely reactive drive port (``R = 0``), the reported ``S_{ii}`` is related
to the loaded port impedance by

```math
S_{ii} + 1 = \frac{2\,Z_{\text{loaded}}}{Z_0}
```

where ``Z_{\text{loaded}} = Z_p \parallel Z_{\text{struct}}`` is the parallel combination of
the port impedance ``Z_p = (1/R + 1/(i\omega L) + i\omega C)^{-1}`` (zero-valued branches
are omitted from the sum: the ``1/R`` term is dropped when ``R = 0``, and likewise for
``L`` and ``C``) and the structure's input impedance at the port plane. This is a
reciprocal, frequency-dependent quantity — but it is not bounded by unity and should not
be interpreted as a power reflection coefficient. Transmission parameters ``S_{ji}``
(``j \ne i``) between a reactive drive and a resistive observation port are
real-reference-normalized transmission amplitudes: each side is normalized to its own real
reference (``Z_0`` at the reactive drive, ``R_j`` at the resistive observation port), so a
fixed ``\sqrt{R_j/Z_0}`` conversion factor separates them from a voltage-transfer ratio.
They satisfy reciprocity (``S_{ji} = S_{ij}``). The same unit-reference projection applies
to *passive* purely reactive lumped ports (``R = 0`` with ``L`` and/or ``C``) appearing as
observation ports: their S-parameter rows are finite and referenced to ``Z_0``, rather
than identically zero. Likewise, the incident voltage and current columns of the port
postprocessing output (``V^{inc}``, ``I^{inc}``) at a purely reactive excited port are
finite and referenced to ``Z_0`` — like the S-parameter row, they are bookkeeping
quantities consistent with the assembled drive normalization, not physical incident
waves (an ``R = 0`` port supports no incident traveling wave).

In the time domain, the time histories of the port voltages can be Fourier-transformed to
get their frequency domain representation for scattering parameter calculation.

For wave ports, the scattering parameters are the modal amplitudes of the computed field at each
port, obtained from its reaction with the port mode, normalized as described in
[Wave ports](#Wave-ports):

```math
S_{ij} = \frac{\displaystyle\int_{\Gamma_i}(\bm{E}\times\bm{H}^{inc}_i)\cdot\bm{n}\,dS}
    {\displaystyle\int_{\Gamma_i}(\bm{E}^{inc}_i\times\bm{H}^{inc}_i)\cdot\bm{n}\,dS} - \delta_{ij} \,.
```

For a lossless propagating port mode, this is the projection
``\frac{1}{2}\int_{\Gamma_i}(\bm{E}\times[\bm{H}^{inc}_i]^*)\cdot\bm{n}\,dS`` onto the unit-power incident
wave, and
the scattering parameters have the standard power-wave interpretation. For a lossy port mode, the
unconjugated reaction separates the incident and reflected modal amplitudes, also from those of
other modes of the port cross-section, and the scattering parameters are those of the pseudo-waves
of the port modes [[11]](#References). A uniform line between two ports with the same cross-section
has ``S_{11} = S_{22} = 0`` and ``S_{21} = S_{12} = e^{-ik_n L}``, and the scattering matrix of a
reciprocal structure is symmetric, up to the small differences in ``R^{inc}`` between lossy ports of
different cross-sections.

For wave ports, since the propagation constants are known, we allow additional de-embedding by
specifying an offset distance ``d`` for each wave port:

```math
\tilde{S}_{ij} = S_{ij}e^{ik_{n,i}d_i}e^{ik_{n,j}d_j} \,.
```

Lumped and Floquet ports have ``d = 0``, so the S-parameters between a wave port and a port of
another type carry the factor of the wave port once, whichever of the two is excited.

With a [Floquet wave vector](#Floquet-periodic-boundary-conditions) ``\bm{k}_p``, the
solution and the field output are the periodic envelope ``\bm{E}_p`` of the physical field
``\bm{E}``, while lumped ports, wave ports, surface currents, and current dipoles are
defined for ``\bm{E}``. Their sources, S-parameters, and voltages include the Floquet phase
``e^{-i \bm{k}_p \cdot \bm{x}}`` between the two. The phase of the S-parameters between a
lumped or wave port and a Floquet port therefore depends on the origin of the mesh
coordinates. At periodic boundaries:

  - A lumped port, wave port, or surface current which goes through the cell from one side
    to the opposite one continues in the neighboring cells with their phases. It takes the
    phase of the part of ``\bm{k}_p`` perpendicular to this direction. Along it, lumped
    ports and surface currents are uniform in ``\bm{E}_p``. The phase of such a port to
    others depends on the origin of the mesh coordinates along this direction, as for a
    Floquet port. With `"FloquetReferenceFrequency"`, a wave vector longer by a reciprocal
    lattice vector along the port describes another port.
  - The mode of such a wave port depends on the component of ``\bm{k}_p`` along this
    direction, but is calculated without it. A warning is printed if it is not zero.
  - The parts of a port or surface current which is cut by the sides of the cell are joined
    across them. Its phase is that of the copy which contains the part with the lowest
    corner (the lowest ``x``, then ``y``, then ``z`` coordinate). A uniform lumped port can
    only be cut along its `"Direction"`, and a coaxial one not at all.
  - Elements or areas of the same port which do not touch each other are joined each by
    itself, so the sides of the cell must not separate them. The same holds for the two
    `"PolarityAttributes"` of a wave port.

Wave ports which touch second-order absorbing boundaries do not include the phase, and a
warning is printed. They lose power, as they only partly couple to their own mode, and their
phase to other ports is wrong.

## Adaptive driven solver and reduced-order modeling

The driven solver assembles a frequency-dependent linear system of the form

```math
\bm{A}(\omega)\bm{x} =
\left[\bm{K} + i\omega\bm{C} - \omega^2\bm{M} + \bm{A}_2(\omega)\right]\bm{x}
= i\omega\bm{b} + \bm{b}_2(\omega),
```

where ``\bm{x}`` contains the finite-element electric-field degrees of freedom.
The matrices ``\bm{K}``, ``\bm{M}``, and ``\bm{C}`` represent the discretized curl-curl,
displacement, and dissipative terms, respectively. The additional terms
``\bm{A}_2(\omega)`` and ``\bm{b}_2(\omega)`` account for boundary conditions that are not
quadratic in frequency, such as numeric wave ports or far-field boundaries.

The adaptive driven solver constructs a projection-based reduced-order model (PROM) for this
system. It seeks a real basis ``\bm{Q}\in\mathbb{R}^{N\times n}``, with ``n \ll N``, and
projects the high-dimensional system onto that basis:

```math
\left[\bm{K}_r + i\omega\bm{C}_r - \omega^2\bm{M}_r\right]\bm{x}_r
= i\omega\bm{b}_r,
```

with, for example, ``\bm{K}_r = \bm{Q}^T\bm{K}\bm{Q}`` and
``\bm{b}_r = \bm{Q}^T\bm{b}``. Once the reduced system is solved, the high-dimensional field
is recovered as ``\bm{x}\approx\bm{Q}\bm{x}_r``. The expensive part is the offline
construction of ``\bm{Q}``; the online evaluation of the reduced system is cheap for many
output frequencies. This follows the standard projection-based model-order-reduction
framework [[7]](#References), [[8]](#References).

The PROM basis is built from full high-dimensional model (HDM) solutions at selected
internal sample frequencies. For each complex HDM solution ``\bm{x}^*``, *Palace* adds the
orthogonalized real and imaginary components, ``\mathrm{Re}(\bm{x}^*)`` and
``\mathrm{Im}(\bm{x}^*)``, as separate real basis vectors. The Gram-Schmidt
orthogonalization variant is controlled by
[`config["Solver"]["Driven"]["AdaptiveGSOrthogonalization"]`](config/reference.md#config-solver-driven),
though most users should not need to change it. `"MGS"` and `"Default"` are applied as
`"CGS2"`, classical Gram-Schmidt with reorthogonalization, which is as stable with two
reductions per vector, one per pass, instead of one per basis vector.

An HDM solution is only as accurate as its linear solve:
[`config["Solver"]["Linear"]["Tol"]`](config/reference.md#config-solver-linear) bounds a
residual (for GMRES, that of the preconditioned system), not the error, which can be much
larger, and for an ill-conditioned system the factorization of a direct solver can be
inaccurate as well. Late in the sampling, the new direction which the real or the imaginary part
of a sample adds to the basis can be as small as this error, and then consists largely of
it. The Galerkin projection can amplify the error carried by such a direction, so that the
PROM with it is farther from the sample, and from the exact solution, than without it. With
an accurate sample in its basis, the Galerkin PROM reproduces the sample, so after adding a
sample, *Palace* evaluates the error ``\varepsilon`` defined below at this sample, with the
sample in the basis. If it is not below
[`config["Solver"]["Driven"]["AdaptiveTol"]`](config/reference.md#config-solver-driven), the
sample is removed, refined and added again, up to four times: a step of iterative refinement adds
to it a correction for its true residual, solved with the same linear solver to a relative
tolerance of `1e-2` (or `config["Solver"]["Linear"]["Tol"]`, if looser). A part of a sample
in the span of the basis, to the orthogonalization tolerance, carries no new information and
adds no direction. If the sampling of an excitation reaches
[`config["Solver"]["Driven"]["AdaptiveMaxSamples"]`](config/reference.md#config-solver-driven)
before converging, *Palace* warns. It also warns if the PROM does not reproduce some of the
samples even after their refinement: `"AdaptiveTol"` is then likely below the accuracy
which the HDM solutions can reach, for example because of the conditioning of the system,
which refinement does not improve, and has to be looser.

### Internal sample selection

The remaining question is how to choose the internal sample frequencies. *Palace* uses a
greedy sampling strategy based on minimal rational interpolation, following Pradovera
[[9]](#References), [[10]](#References). For a linearized state ``\bm{u}(\omega)``, the
interpolation has the barycentric form

```math
\bm{u}(\omega) =
\frac{\sum_i w_i \bm{u}(\omega_i) / (\omega - \omega_i)}
     {\sum_i w_i / (\omega - \omega_i)},
```

where ``\omega_i`` are already-sampled frequencies and ``w_i`` are fitted weights. For the
quadratic ``KCM`` part of the driven system, *Palace* uses the linearized state
``\bm{u}^T = (\bm{x}^T, i\omega\bm{x}^T)``. This is analogous to rewriting a second-order
time system as a first-order system with twice as many state variables.

Each excitation pattern gets its own rational interpolation for selecting future samples.
The initial samples are the frequency-domain endpoints and any user-requested samples with
[`"AddToPROM": true`](config/reference.md#config-solver-driven-samples). After
that, the interpolation suggests the next sample from an error indicator that can be
evaluated without another HDM solve. The selected HDM solution is then added to the shared
PROM basis.

HDM solutions are solved from zero. When
[`config["Solver"]["Linear"]["InitialGuess"]`](config/reference.md#config-solver-linear) is
enabled (the default), the sample which would complete the convergence memory (see below) is
solved from the PROM solution there instead, to certify the PROM: if the linear solver
converges, to the tighter of its tolerance and `"AdaptiveTol"`, and changes the PROM
solution by less than `"AdaptiveTol"`, the sweep of this excitation has converged, and this
solution is added to the basis as the last sample, unless it is already in the span of the
basis to round-off (for example when the PROM solution already meets this tolerance, so
that the solve takes no iteration). Otherwise, the solve is stopped as soon as the change
exceeds `"AdaptiveTol"` (with GMRES and left preconditioning, the defaults; FGMRES or right
preconditioning solve to convergence), and the sample is solved again from zero, reusing
the assembled operators and preconditioner. The other samples are not started from the
PROM solution: the linear solver controls the residual of the preconditioned system, and
while the PROM is still inaccurate, a solution started from it can keep errors of the PROM
which barely affect this residual, for example in weakly excited, high-Q modes, and which
would then degrade the PROM.

### Convergence criterion

At a proposed sample frequency ``f^*``, *Palace* compares the HDM solution against the PROM
solution using

```math
\varepsilon =
\frac{\|\bm{x}_\mathrm{HDM}(f^*) - \bm{x}_\mathrm{ROM}(f^*)\|}
     {\|\bm{x}_\mathrm{HDM}(f^*)\|}.
```

Convergence is declared when this quantity is below
[`config["Solver"]["Driven"]["AdaptiveTol"]`](config/reference.md#config-solver-driven) for
[`config["Solver"]["Driven"]["AdaptiveConvergenceMemory"]`](config/reference.md#config-solver-driven)
consecutive samples. Since ``\varepsilon`` is measured against HDM solutions, it is in
general not smaller than their error: if they are less accurate than `"AdaptiveTol"`, even
after their refinement, the sampling may not converge. The norm here is the
finite-element coefficient-space L2 norm. It is related to, but not the same as, a physical
energy norm such as
``\int \bm{E}^*(\bm{r})\cdot\bm{E}(\bm{r})\,d^3r``. Consequently, the adaptive tolerance is
not a strict relative-error bound for every derived quantity, such as S-parameters or domain
energies.

The tolerance of the linear solver
([`config["Solver"]["Linear"]["Tol"]`](config/reference.md#config-solver-linear)) bounds the
relative residual of the preconditioned system (with the default left preconditioning), not
the error of the HDM solution, which can be much larger. Near the accuracy of the HDM
solves, ``\varepsilon`` no longer measures the PROM error alone, and an `"AdaptiveTol"`
tighter than this accuracy may not be reached before `"AdaptiveMaxSamples"`.

The indicator is also not a mathematical certificate of the maximum error over the entire
frequency interval. The convergence memory mitigates accidental early termination when one
suggested sample happens to fall below tolerance before the broader approximation has fully
settled.

### Multi-excitation simulations

For multi-excitation driven simulations, *Palace* constructs a separate rational
interpolation for each excitation, but the PROM basis ``\bm{Q}`` is shared across all
excitations. Samples selected for earlier excitations can therefore improve the basis used
for later excitations. `"AdaptiveMaxSamples"` is interpreted per excitation.

### Non-quadratic boundary terms

When non-quadratic frequency terms ``\bm{A}_2(\omega)`` are present, the HDM samples still
include the full operator and the projected reduced problem includes the projected
``\bm{A}_{2,r}(\omega)`` during online evaluation. For boundary conditions whose frequency
dependence factors as a scalar times a frequency-independent boundary operator (the
second-order absorbing boundary, surface conductivity, rational surface impedance, and
Floquet port Robin terms), the boundary operator is projected onto ``\bm{Q}`` once and only
the scalar is re-evaluated at each output frequency, so the online cost matches the purely
quadratic case. Wave ports have the same structure,
``\bm{A}_{2,r}(\omega) = i\,k_n(\omega)\,\bm{Q}^T\bm{M}_p\bm{Q}``, but the propagation
constant ``k_n(\omega)`` and the port mode field used for excitation and S-parameter
postprocessing come from a two-dimensional boundary eigenvalue problem that depends on
frequency.

Rather than solving that eigenvalue problem exactly at every output frequency, *Palace*
builds a per-port reduced model during the offline phase: each exact port mode computed for
an HDM sample is added to a complex basis of port eigenvectors. Online, the boundary
eigenvalue problem is projected onto this basis and solved densely (a Rayleigh-Ritz
procedure); the mode is selected in the same way as the exact solver. The reduced
eigenpair ``(\lambda, \bm{x})`` is accepted only if its full-space backward residual

```math
\eta = \frac{\|\bm{B}\bm{x} - \lambda\bm{A}(\omega)\bm{x}\|}
            {\|\bm{B}\bm{x}\| + |\lambda|\,\|\bm{A}(\omega)\bm{x}\|}
```

is below a tolerance derived from the port eigensolver tolerance and `"AdaptiveTol"`.
Otherwise, or whenever the reduced problem does not yield the requested number of
well-separated modes, the exact eigenvalue problem is solved instead and its eigenvector
enriches the basis, up to a fixed capacity above the offline rank. The dense reduced problem
on a basis of ``n`` vectors costs ``\mathcal{O}(n^3)``, and an exact solve of the sparse
cross-section problem with ``N`` unknowns roughly ``\mathcal{O}(N^{3/2})``: the reduced model
is only used with a basis of at most ``2\sqrt{N}`` vectors, a limit which also caps its
enrichment, and otherwise all port modes are solved exactly. A basis above the limit occurs
for a small port cross-section with a port mode whose shape changes with frequency, as for a
lossy line, where every exact solve adds a basis vector. The port mode reconstructed from an
accepted reduced eigenvector feeds the excitation, the modal correction, and the S-parameter
postprocessing exactly as an exact mode would.
Complex-frequency queries (from the eigenmode solver) and the cross-section samples taken
for circuit synthesis always use the exact solver. At the end of the sweep,
*Palace* prints per-port statistics: the basis size and capacity, the numbers of reduced
and exact solves, the number of fallbacks, the worst accepted residual, and whether the basis
is above the size limit.

The sample-selection interpolation is based on the quadratic linearization and does not
fully represent arbitrary non-quadratic frequency dependence. If the non-quadratic
contribution is large compared with the ``KCM`` part of the operator, the selected samples
can be less effective and the adaptive solve may require tighter tolerances, more samples,
or additional validation against a uniform sweep.

### Finite-precision effects

The rational interpolation assumes that the sampled HDM solutions are accurate. In practice,
they inherit the error of the linear solver. If
[`config["Solver"]["Linear"]["Tol"]`](config/reference.md#config-solver-linear) is too close
to `"AdaptiveTol"`, the interpolation can become ill-conditioned and *Palace* may warn
about rank-deficient minimal rational interpolation matrices. In that case, tighten the
linear solver tolerance, loosen the adaptive tolerance, or validate with a uniform solve.
Near high-Q resonances, where the samples are dominated by the same few modes, the
linearized state of a new sample can even be in the span of those of the previous samples,
to round-off: the sample is then a support point of the interpolation, which does not
suggest it again, but adds no direction to it.

## Other boundary conditions

The first-order absorbing boundary condition, also referred to as a scattering boundary
condition, is a special case of the general impedance boundary condition described above:

```math
\bm{n}\times(\mu_r^{-1}\nabla\times\bm{E})
    + i\omega\sqrt{\mu_r^{-1}\varepsilon_r}\bm{n}\times(\bm{n}\times\bm{E}) = 0 \,.
```

This is also known as the Sommerfeld radiation condition, and one can recognize the
dependence on the impedance of free space ``Z_0^{-1} = \sqrt{\mu_r^{-1}\varepsilon_r}``. The
second-order absorbing boundary condition is

```math
\bm{n}\times(\mu_r^{-1}\nabla\times\bm{E})
    + i\omega\sqrt{\mu_r^{-1}\varepsilon_r}\bm{n}\times(\bm{n}\times\bm{E})
    - \beta\nabla\times[(\nabla\times\bm{E})_n\bm{n}] = 0
```

where assuming an infinite radius of curvature ``\beta = \mu_r^{-1}c_0/(2i\omega)``, and the
contribution depending on ``(\nabla\cdot\bm{E}_t)`` has been neglected.

The remaining second-order term only acts on fields whose curl has a normal component on the
boundary. For a plane wave, it improves on the first-order condition for TE polarization,
with the electric field tangential to the boundary, while for TM polarization the condition
is the first-order one: the neglected term would have improved it. For a TE plane wave with
the tangential wavenumber ``k_t``, the condition imposes the normal wavenumber
``k - k_t^2/(2k)`` instead of ``\sqrt{k^2 - k_t^2}``, where ``k = \omega\sqrt{\mu_r\varepsilon_r}``
is the wavenumber in the material at the boundary. For ``k_t > \sqrt{2}k``, this normal
wavenumber is negative: the second-order condition is not passive and injects energy into
the field. This can happen for evanescent fields at the boundary, like guided modes below the
light line or evanescent diffraction orders of a periodic structure, and in particular when
the part of a [Floquet wave vector](#Floquet-periodic-boundary-conditions) tangential to the
boundary exceeds ``\sqrt{2}k``, for which *Palace* prints a warning. The first-order
condition is passive.

In the two-dimensional eigenvalue problem of a wave port or a boundary mode simulation, the
absorbing boundary conditions apply on the edges of the cross-section, which are
boundaries of the 3D model parallel to the direction of propagation, for the field
``\bm{E} = (\bm{E}_t + E_n\hat{\bm{n}})e^{-ik_n x_n}``. On an edge with the unit tangent
``\bm{\tau}`` in the plane of the cross-section, the component of the curl of the field
normal to the boundary is ``(\partial_\tau E_n + ik_n E_\tau)e^{-ik_n x_n}``, and the
second-order term of the weak form of the 3D problem, the integral over the boundary of
``\beta`` times the product of these components of the curls of the field and of the test
function, becomes

```math
\beta\int_{\partial\Omega}(\partial_\tau E_n + ik_n E_\tau)(\partial_\tau v_n - ik_n v_\tau)\,dl
```

per unit length, for the test function ``\bm{v} = (\bm{v}_t + v_n\hat{\bm{n}})e^{ik_n x_n}``.
Its ``k_n^2`` term adds to the matrix of the eigenvalue ``k_n^2``, which then depends on
frequency. The propagation constant is part of the tangential wavenumber on the edges, so
the second-order condition is not passive on the edges where the effective index
``\text{Re}\{k_n\}/k_0`` of a mode exceeds ``\sqrt{2}`` times the refractive index of the
material: for example, on edges in vacuum, for the quasi-TEM mode of a coplanar waveguide on
a substrate with a relative permittivity above 3. *Palace* warns about the modes which have
field on such edges, whose loss is then underestimated, or which gain energy along the guide,
with ``\text{Im}\{k_n\} > 0``.

Where a wave port meets a second-order absorbing boundary, the integration by parts of the
second-order term over the absorbing faces beyond the port, which the port boundary
condition stands for, leaves a term along the edge ``e`` of the port on the absorbing
boundary. With the outward normals ``\hat{\bm{n}}_p`` of the port and ``\hat{\bm{n}}_a`` of
the absorbing boundary, and ``\bm{t} = \hat{\bm{n}}_p\times\hat{\bm{n}}_a``, the normal
component of the curl of the outgoing port mode on the absorbing boundary is
``\bm{t}\cdot(\nabla_t E_n + ik_n\bm{E}_t)``, and the full modal ``\hat{\bm{n}}\times\bm{H}``
of the port boundary condition (in the modal correction, the excitation and the
S-parameters) has the added term

```math
\frac{\beta}{-i\omega}\int_e \bm{t}\cdot(\nabla_t E_n + ik_n\bm{E}_t)\,(\bm{v}\cdot\bm{t})\,dl
```

so that a port is matched to its mode also next to a second-order absorbing boundary.

Additionally, while metals with finite conductivity can be modeled using an impedance
boundary condition with constant impedance ``Z_s``, a more accurate model taking into
account the frequency dependence of the skin depth is

```math
Z_s = \frac{1+i}{\delta\sigma}
```

where ``\delta = \sqrt{2/\mu_r\sigma\omega}`` is the skin depth and ``\sigma`` is the
conductivity of the metal. Another model, which takes into account finite thickness effects,
is given by

```math
Z_s = \frac{1}{\delta\sigma}\left(\frac{\sinh{\nu}+\sin{\nu}}{\cosh{\nu}-\cos{\nu}}
    + i\frac{\sinh{\nu}-\sin{\nu}}{\cosh{\nu}-\cos{\nu}}\right)
```

where ``\nu = h/\delta`` and ``h`` is the layer thickness. This model correctly produces the
DC limit when ``h\ll\delta``. Both are ``Z_s = i\omega\mu/k`` and ``Z_s\coth(kh/2)`` with
``k^2 = i\omega\mu\sigma``, ``k = (1+i)/\delta``, which hold for a complex conductivity as
well: *Palace* evaluates them with
``k^2 = i\omega\mu(\sigma + i\omega\epsilon_0\epsilon(\omega))`` when the conductor has a
permittivity. For a London superconductor, ``Z_s = i\omega\mu\lambda_L\coth(h/2\lambda_L)``.

## Energy-participation ratios

The energy-participation ratio (EPR) for lumped inductive elements is computed from the
electric and magnetic fields corresponding to eigenmode ``m``, ``\bm{E}_m`` and
``\bm{H}_m``, using the formula

```math
p_{mj} = \frac{1}{\mathcal{E}^{elec}_m} \, \frac{1}{4} \, L_j |I_{mj}|^2
```

where ``p_{mj}\in[-1,1]`` denotes the signed participation ratio for junction ``j`` in mode
``m``, ``L_j`` is the provided junction circuit inductance, ``I_ {mj}`` is the peak
junction current for mode ``m``, and ``\mathcal{E}^{elec}_m`` is the time-averaged electric
energy in mode ``m`` (the numerator is likewise the time-averaged energy stored in the
inductor). The junction current is computed using the mean voltage across the port,
``\overline{V}_{mj}``, as ``I_{mj} = \overline{V}_{mj}/Z_{mj}``, where
``Z_{mj} = i\omega_m L_j`` is the impedance of the inductive branch of the lumped
circuit. The mean port voltage depends on the computed electric field mode and the shape of
the port:

 1. *Rectangular ports*:
    ``\overline{V}_{mj} = \frac{1}{w_j}\int_{\Gamma_j}\bm{E}_m\cdot\hat{\bm{l}}_j\,dS``.

 2. *Coaxial ports*:
    ``\overline{V}_{mj} = \frac{1}{2\pi}\int_{\Gamma_j}\frac{\bm{E}_m}{r}\cdot\hat{\bm{r}}_j\,dS``.

Finally, the total time-averaged electric energy in mode ``m`` is

```math
\mathcal{E}^{elec}_m
    = \frac{1}{4} \, \text{Re}\left\{\int_\Omega\bm{D}_m^*\cdot\bm{E}_m\,dV\right\}
    + \sum_j \frac{1}{4} \, C_j|V_{mj}|^2
```

where ``\bm{D}_m = \varepsilon_r\bm{E}_m`` is the electric flux density for mode ``m`` and
the second term on the right-hand side accounts for any lumped capacitive boundaries with
nonzero circuit capacitance ``C_j``. For a lossless mode with nondispersive storage,
equipartition gives the total energy ``\mathcal{E}_m = 2\mathcal{E}^{elec}_m``, and the
port-Q estimate below uses it. This holds for weak loss. It can fail for strongly damped,
open or dispersive modes, and when the port field is not uniform, since the lumped L/C energy
then differs from the energy stored in the boundary sheet.

The EPR can also be used to estimate mode quality factors due to input-output (I-O) line
coupling. The mode coupling quality factor due to the ``j``-th I-O port is given by

```math
Q_{mj} = \frac{\text{Re}\{\omega_m\}}{|\kappa_{mj}|}
```

The magnitude of the port coupling rate ``\kappa_{mj}`` is the time-averaged power
dissipated in the resistive boundary of port ``j`` divided by the total stored energy
``\mathcal{E}_m`` of mode ``m``, and its sign is the sign of the real part of the port
current ``I_{mj} = \overline{V}_{mj}/R_j``:

```math
\kappa_{mj} = \text{sign}(\text{Re}\{I_{mj}\}) \, \frac{1}{\mathcal{E}_m} \,
    \frac{1}{2} \sum_e \int_{\Gamma_e} \frac{|\bm{E}_{m,t}|^2}{R_{s,e}} \, dS
    = \text{sign}(\text{Re}\{I_{mj}\}) \, \frac{1}{2\mathcal{E}^{elec}_m} \,
    \frac{1}{2} \sum_e \int_{\Gamma_e} \frac{|\bm{E}_{m,t}|^2}{R_{s,e}} \, dS \,,
```

where ``\bm{E}_{m,t}`` is the tangential electric field of mode ``m`` on element ``e`` of
the port and ``R_{s,e}`` is the sheet resistance of that element.

When the active resistive ports are the only loss, the energy balance of the eigenvector
gives ``\sum_j |\kappa_{mj}| = 2\,\text{Im}\{\omega_m\}`` to round-off (see
[Eigenmode calculations](#Eigenmode-calculations)), so ``\sum_j 1/Q_{mj}`` is
``|\omega_m|/\text{Re}\{\omega_m\}`` times the ``1/Q`` of `eig.csv`, and close to it only
when ``Q \gg 1``.

## Bulk and interface dielectric loss

The quality factor due to bulk dielectric loss resulting from an electric field ``\bm{E}``
present in domain ``j`` with associated loss tangent ``\tan{\delta}_j`` is given by

```math
\frac{1}{Q_j} = p_j \tan{\delta}_j =
    \frac{1}{\mathcal{E}^{elec}} \, \frac{1}{4} \, \tan{\delta}_j \,
    \text{Re}\left\{\int_{\Omega_j}\bm{D}^*\cdot\bm{E}\,dV\right\}
```

where, as above, ``\mathcal{E}^{elec}`` is the total time-averaged electric field energy in
the domain, including the contributions due to capacitive lumped elements.

Likewise, the quality factor due to surface interface dielectric loss for interface ``j`` is
given by

```math
\frac{1}{Q_j} = p_j \tan{\delta}_j =
    \frac{1}{\mathcal{E}^{elec}} \, \frac{1}{4} \, t_j\tan{\delta}_j \,
    \text{Re}\left\{\int_{\Gamma_j}\bm{D}^*\cdot\bm{E}\,dS\right\}
```

where ``t_j`` is the thickness of the layer and ``\bm{D} = \varepsilon_{r,j}\bm{E}`` is the
electric displacement field in the layer evaluated using the relative permittivity of the
interface ``\varepsilon_{r,j}``. On an interior boundary, where ``\bm{E}`` can be
discontinuous, the integrand uses the average of the fields on the two sides, except on an
uncracked sheet with a boundary condition, such as a metal sheet, where the contributions of
the two faces of the sheet are summed as on a cracked mesh (see
[Interior boundaries](guide/boundaries.md#Interior-boundaries)).

The above formula for interface dielectric loss can be specialized for the case of a
metal-air, metal-substrate, or substrate-air interface [[4]](#References). In each case, the
quality factor for interface ``j`` is given by

  - *Metal-air*:

```math
\frac{1}{Q^{MA}_j} =
    \frac{1}{\mathcal{E}^{elec}} \, \frac{1}{4} \,
    \frac{t_j\tan{\delta}_j}{\varepsilon_{r,j}^{MA}} \,
    \text{Re}\left\{\int_{\Gamma_j}\bm{E}_n^*\cdot\bm{E}_n\,dS\right\}
```

  - *Metal-substrate*:

```math
\frac{1}{Q^{MS}_j} =
    \frac{1}{\mathcal{E}^{elec}} \, \frac{1}{4} \,
    \frac{t_j\tan{\delta}_j(\varepsilon_{r,j}^{S})^2}{\varepsilon_{r,j}^{MS}} \,
    \text{Re}\left\{\int_{\Gamma_j}\bm{E}_n^*\cdot\bm{E}_n\,dS\right\}
```

  - *Substrate-air*:

```math
\frac{1}{Q^{SA}_j} =
    \frac{1}{\mathcal{E}^{elec}} \, \frac{1}{4} \,
    t_j\tan{\delta}_j\left(\varepsilon_{r,j}^{SA} \,
    \text{Re}\left\{\int_{\Gamma_j}\bm{E}_t^*\cdot\bm{E}_t\,dS\right\}
    + \frac{1}{\varepsilon_{r,j}^{SA}} \,
    \text{Re}\left\{\int_{\Gamma_j}\bm{E}_n^*\cdot\bm{E}_n\,dS\right\}\right)
```

where ``\bm{E}_n`` denotes the normal field to the interface and
``\bm{E}_t = \bm{E}-\bm{E}_n`` denotes the tangential field.

For an infinitely thin metal model, the fields in these integrals are singular at the
metal perimeter. Interface dielectric entries may specify one or more `EdgeDistances`
together with exactly one edge source. `EdgeAttributes` manually identifies boundary
surfaces whose geometric perimeter defines the edges. Alternatively, `AutomaticEdges`
extracts the physical perimeter associated with that interface from the configured metal
boundary conditions. Palace then evaluates, for each matching radius ``R``,

```math
\mathcal{E}^{surf}_j(d \geq R), \qquad
\mathcal{E}^{surf}_j(R \leq d < 2R),
```

and writes both energies and their participation ratios to `surface-Q-edge.csv`. These
quantities expose a matching region that is separated from the unresolved singular edge.
They are diagnostics for constructing an edge subgrid correction; they do not by
themselves replace the raw participation in `surface-Q.csv`. The matching radii should be
large compared with the local surface mesh size and small compared with nearby geometric
features.

`AutomaticEdges` is currently supported on 3D meshes for interfaces with explicit `SA`,
`MS`, or `MA` type. It recognizes PEC, terminal or prescribed-potential, conductivity,
impedance, and rational-impedance metal surfaces. Palace forms their global perimeter
graph, removes segments supported by exterior simulation cut surfaces, and selects the
remaining physical segments that geometrically coincide with the requested interface.
This does not require additional boundary splitting beyond the existing interface
attributes. Manual `EdgeAttributes` and automatic extraction are mutually exclusive.

An optional `EdgeDistanceSmoothing` value ``f`` replaces each hard indicator at ``R`` by
a cubic transition from zero to one over
``R(1-f) \leq d \leq R(1+f)``. The reported outside energy uses this smooth indicator,
the inside energy uses its complement, and the annular energy uses the difference
between the indicators at ``R`` and ``2R``. This preserves the inside/outside partition
while reducing changes caused by quadrature points crossing a hard cutoff during mesh
refinement. The default ``f=0`` retains the hard partition.

Setting `LocalizeEdgeEnergy` writes `surface-Q-edge-local.csv`. For every physical
perimeter segment and matching radius, this table reports the segment endpoints and
length, the total surface energy assigned to its nearest-segment region, surface energy
inside ``R``, surface energy in the matching annulus, and electric energy in the
surrounding volume annulus. The latter scales approximately as ``R`` near an ideal
thin-sheet edge and provides an interface-independent local singular-amplitude proxy.
Localized volume integration adds postprocessing cost and can produce large tables on
detailed 3D perimeters.

Set `SaveLocalEdgeEnergy` to `false` to retain localized edge-energy computation for
response matrices while suppressing the ordinary per-source
`surface-Q-edge-local.csv` table. Coupon generators use this option because their
qualified output is the response matrix, not the redundant source-by-source local
diagnostic.

For automatically extracted edges, the table also reports `p_vertex_in` and
`p_bulk_vertex_ann`. The first is the surface-core participation at points with
``d_{edge}<R`` whose graph distance along the physical edge chain to a non-regular
vertex is less than ``R``. The second applies the same along-edge condition to the
volume annulus ``R \leq d_{edge}<2R``. Non-regular vertices are corners, open endpoints,
and junctions. The graph distance continues across regular mesh vertices, so the
neighborhood does not depend on how a physical chain is subdivided into mesh segments.
These quantities measure how much of the correction input lies near topology which is
not represented by a locally straight, translation-invariant edge coupon. Automatic
closed loops with no non-regular vertices and manual edge selections report zero for
both quantities. When `EdgeDistanceSmoothing` is nonzero, its cubic transition is
applied to both the radial and along-edge cutoffs.

The local table also records the edge geometry used by the automatic path. `component`
labels a connected physical perimeter and `chain` labels a maximal path which continues
through locally straight vertices but stops at corners, endpoints, and junctions.
`v0_type` and `v1_type` classify the segment endpoints as regular (0), corner (1),
endpoint (2), or junction (3). `process_nx`, `process_ny`, and `process_nz` contain the
unit process normal used for polarization, and `automatic` is one when this metadata was
inferred. Manual edge selections use `-1` for unavailable topology labels but still
report their configured, edge-projected process normal. These columns allow correction
postprocessing to pool short mesh segments on one physical edge chain and to treat
corner or junction neighborhoods separately.

Corner classification is necessarily a mesh-geometry heuristic because the finite-element
mesh does not retain whether a polygonal turn came from a sharp CAD vertex or a tessellated
smooth curve. Palace treats local turns below 30 degrees as smooth curve faceting and larger
turns as corners. This removes dependence on ordinary curve tessellation and preserves common
45- and 90-degree layout corners, but a very coarsely faceted curve or an intentional shallow
corner may require inspection of the local table.

For manual edge selection, `LocalizeEdgeEnergy` also requires `EdgeFrameNormal`, a vector
which points from the substrate or fabrication-process side of the metal toward air or
vacuum. With `AutomaticEdges`, Palace instead infers a separate process normal for every
segment from its supporting metal faces. Adjacent material wave speeds orient the normal
from the process or substrate side toward the air or vacuum side, so opposing flip-chip
layers acquire opposite directions without additional boundary splitting.
`EdgeFrameNormal` is optional in this mode and acts as a fallback where the adjacent
materials do not distinguish the two sides.

Palace projects the selected or inferred normal perpendicular to each physical edge
segment and constructs a local right-handed frame: `n` is the projected process normal,
`l` follows the edge, and `m = n x l` is transverse to the edge in the metal plane. In
2D, `l` is the out-of-plane direction. A configured fallback must therefore not be
parallel to any selected 3D edge segment.

The local table resolves surface energy into normal and tangential terms with columns
such as `p_total_n`, `p_in_n`, and `p_ann_n` (and corresponding `_t` columns). It also
resolves volume-annulus energy into
`p_bulk_top_n_ann`, `p_bulk_top_m_ann`, `p_bulk_top_l_ann` and matching `bottom`
columns. `top` is the side toward the configured or inferred process normal; reversing a
configured normal swaps the top and bottom channels. The polarized terms sum exactly to their
unpolarized surface or volume quantity. These channels allow a process calibration to
distinguish fields on the two sides of a zero-thickness sheet and to separate
cross-sectional from edge-longitudinal polarization.

Setting `EdgeRefinement` resolves a correction tube independently of the field-based
error indicator. Before the first field solve, Palace refines every element whose
bounding sphere intersects ``d \leq \alpha R`` until its diameter is at most ``R/N``.
Here ``R`` is `Radius`, ``N`` is `ElementsPerRadius`, and ``\alpha`` is
`OuterRadiusFactor` (default 2). This refinement also occurs when the configured number
of AMR iterations is zero. Identical requests shared by several interface entries are
deduplicated. `Radius` must match one of the entry's `EdgeDistances`, ensuring the
geometrically resolved and suppressed core is the same core used by postprocessing.

After the tube is resolved, `CoreIndicatorWeight` multiplies the field-based AMR
indicator for elements wholly inside ``d<R``. The default value zero prevents the
thin-sheet singular core, which is replaced by the subgrid correction, from dominating
subsequent marking and the AMR stopping criterion. Elements crossing ``R`` retain full
weight so the inside/outside partition remains resolved. This weighting changes mesh
selection only; the field solve and raw participation still use the complete domain.

For MA, MS, and SA interfaces, setting `FluxRecovery` evaluates the normal
electric displacement using the same H(div)-conforming flux recovery used by the
finite-element error estimator. This supplies a single-valued normal trace and can
improve convergence of the outside and annular interface energies. The tangential
SA contribution remains evaluated from the native H(curl) electric field.
`FluxRecovery` is not supported on an interface over interior boundary sheets, whether or
not the mesh is cracked along them (the sheets of
[Interior boundaries](guide/boundaries.md#Interior-boundaries), including
prescribed-potential sheets), nor on cracked internal boundaries; an interface over an
exterior metal or terminal boundary keeps it. The recovery is a volume L2 projection and
its boundary trace is not controlled for the singular thin-sheet field.

### Mesh cracking and the thin-metal postprocessing

The edge identification (`AutomaticEdges`, `EdgeAttributes`), the edge-distance
diagnostics, and the fabrication response correction described below are meant for both
mesh treatments of interior boundaries described in
[Interior boundaries](guide/boundaries.md#Interior-boundaries): the default, where PEC,
ground, terminal, and prescribed-potential sheets are not cracked and impedance-type
sheets are cracked only with `"Crack": true`, and the deprecated
[`config["Model"]["CrackInternalBoundaryElements"]`](config/reference.md#config-model-crackinternalboundaryelements)
set to `true`, which cracks every interior boundary with a boundary condition except
lumped ports. The identification works on the geometric metal faces: the two faces of a
cracked sheet and duplicate boundary elements count once, and both neighboring elements of
a sheet face are read, so the same edges, patches, and patch weights are found either way
(only the order of the rows in the patch tables follows the mesh). The correction samples
the solved field and does not depend on the crack structure. Cracking does change the
mesh that is solved: a cracked mesh may be refined next to the crack where the decoupling
requires it (`config["Model"]["RefineCrackElements"]`, default `true`), so cracked and
uncracked runs from one input mesh are in general not on the same mesh.

In a correction run (a response-correction block of either solver family) the deprecated
global key set to `true` stays accepted where the interior metal it cracks is impedance
(Ls) sheets: it then cracks the same sheets as `"Crack": true` on each of them, with its
per-face law as before. With the global key each face of an Ls sheet carries 2 Ls (the
cracked sheet equals the uncracked one); with `"Crack": true` each face carries the
configured Ls, a different sheet (0.35 % apart in energy on the cpw3d all-Ls case). Where it
would crack an interior perfect conductor (PEC or `Ground`, `Terminal`,
`PrescribedPotential`) the run stops at mesh load with a message naming those attributes and
the per-sheet `"Crack"`, since the correction never cracks perfect conductors; with
`"Developer": true` in the correction block it cracks them as before and the run lists the
option (`DEVELOPER OPTIONS (mesh)`).

The coupon generators and library-build tools under `examples/` write the key explicitly:
`--crack-policy legacy`, their default in this version, writes
`CrackInternalBoundaryElements: true`, and `--crack-policy default` omits the key. The
device-run writers (`prepare_maxwell_validation.py`, `corner_validation/prepare_*.py`,
`window_validation/write_window_es_configs.py`) write the v1 form by default
(`developer_form.py`: `--crack-policy default` and no parked key); `--developer` writes the
recorded developer form (the records' `legacy` crack with `"Developer": true`), which
`--crack-policy legacy` needs. The preflight writer (`preflight_config.py`) keeps the
coupon tools' default `legacy` and writes `"Developer": true` with it. The
policy is part of their cache keys and of the qualification records, so a coupon solved
under one policy is not reused for a build under the other, and a model qualified against
a reference made under the other policy is labelled as such; a reference without a
crack-policy record counts as made under `legacy`, so a model qualified under `default`
against it is labelled. A coupon library does not
yet record the crack policy of each model; the libraries built so far use cracked thin
coupons and are applied to cracked and uncracked targets alike.

```@raw html
<!-- UPSYNC-P3 TODO (P3-38, upstream integration P3, decision 1593; waits for the T1-D / P4
readings, not for P3-14): the identification paragraph above is READ from the code and
MEASURED on the pre-integration binary only (R4-CRACKING T3 / T4: six local cases, cracked
vs uncracked: identical identification, corrected participations within 3.5e-4). Confirm
it on the integrated binary both ways (SHARED-DECISIONS SD-000; P3 plan review m-7). -->
```

### Experimental quadrature-point interface ownership

Electrostatic interface postprocessing can opt into a geometric slot partition using
`OwnershipDataFile`, `OwnershipGroup`, `OwnershipSlot`, and
`OwnershipQuadratureOrder`. Specify all four fields and an explicit MA, MS, or SA
`Type`. This changes surface integration, not the potential solve, FEM order, raw AMR,
or physical mesh. The existing attribute-only behavior is unchanged when omitted.

The CSV header is
`Group,Conductor,Slot,Role,Radius,X0,Y0,Z0,X1,Y1,Z1`. Coordinates and radius are in
mesh units and are scaled with the mesh during nondimensionalization. Each group has
one process plane and radius. `Signature` rows contain the already-extended finite
segments used for slot selection. Optional `Boundary` rows describe the actual
polygonal physical perimeter: within three radii they select the nearest conductor
first, followed by its nearest signature slot (the SA ownership rule); farther away,
all signature segments compete. Ties use the smallest physical label, independent of
CSV row order. Curved boundaries must not be silently exported as straight chords.

Configure every slot of a group on the same boundary attributes, with the same
interface type, thickness, permittivity, flux-recovery mode, and quadrature order.
Incomplete or duplicate slot sets fail. Different process layers require distinct
groups and appropriately separated physical attributes. The experimental exporter
currently handles single-plane polygonal signatures and rejects unsupported inputs.

`OwnershipQuadratureOrder` controls integration accuracy, **not** FEM order. The
implementation uses positive Gauss-product surface rules (symmetrized Duffy rules on
triangles), preserving positive-semidefinite Gram matrices and sample-wise partition
conservation. The discontinuous ownership indicator still requires quadrature
convergence checks. Agreement between orders is not a rigorous continuum error bound.
For response matrices the selected ownership also applies to `Q_total_ij` and the
localized surface `Q_ij`. Ownership does not partition localized volume diagnostics;
use `SaveLocalEdgeEnergy: false` when enabling `LocalizeEdgeEnergy` for matrix output.
The quadrature points an ownership entry keeps (its slot and its `Region`), with their
weights, edge-distance windows and nearest edges, are found once per entry and mesh and
reused by every source's energies; this changes run time only, never a value.

Identification v2 (in development, behind its developer switch `"IdentificationV2"`)
replaces this quadrature ownership on the device side by exact owner cells: every target
face of the configured interfaces is cut exactly at the walls between the owners of the
near-edge region (the nearest owner of each point), each owner's area and quadrature
samples are made inside its pieces, and the sums are exact and the same at every process
count. An element the cut cannot treat exactly (a curved or a degenerate one) is left raw
and counted, never
a stop. Without a Version-4 library the cells are a diagnostic written to the
identification's dump directory; with one, an electrostatic run serves from them (below).

This path does not by itself qualify a library, establish convergence of the PDE
field, or prove stability of the assembled domain correction. It is separate from
the global-device mortar coupling.

#### Identification v2: serving a Version-4 library (electrostatic)

!!! warning "A developer route"
    The route below runs with the developer switch `"IdentificationV2"` on and a Version-4
    library (`process-library.json` with its `Entries3D` and `Sections` lists). It is
    electrostatic in this version (the eigenmode and driven forms are their own route).
    Every row it adds to `surface-participation.csv` reads `DO-NOT-USE` until the
    resolution study of the route gives its word: that is the summary's own rule on this
    route. On this route **a corrected participation is the corrected interface energy over
    the energy-consistent total E_cons at fixed trace** (below), not over the solved total.

**A terminal configuration made by attribute must hold one potential a connected
conductor.** Where two prescribed potentials meet on one connected conductor (a terminal
attribute and a ground attribute on pieces of one metal), the route's conductor check
cannot pass there and the energy near it stays raw. The run says so and never stops: one
line, `Identification v2 conductors: N carry two prescribed potentials (...)`, and
`palace.json` `SurfaceResponse.V2Serving.TwoPotentialConductors` (`Count` and the
`Conductors`, each with its attributes and potentials).

**The order of serving.** Every near-edge owner of the identification is served by the
first that applies: (1) a stored 3D model whose built representative lies within the
tolerance t of the owner's own stretch; (2) a stored section within t, station by station
along the stretch's runs; (3) for a 3D owner whose model is in the library as NOT-BUILT,
its own stations by sections; else (4) RAW, its near-edge energy counted by its word
(NO-MODEL, NOT-BUILT, SHEET-SIDE, OFF-PLANE, METAL-SIDE-UNDECIDED, ...). A nearest
representative beyond t is never served. At run time a taken model may fall back to its
own stations by sections: DRIVE (the placed model's wall cannot be read from the device's
field: a vertex or rule point of it lies in no cell of the mesh), CONDUCTORS (a conductor group of the model reads two device conductors at
one excitation), SLOTS (no sub-slot of the model is assigned on the owner's stretch, or
one exceeds its end bound); without a section run of its own such an owner is raw by that
word.

**The contact check and its one bar.** A placed model's conductor groups and a section
run's contacts are read on the device's own field at every excitation; every point read
lies on prescribed metal, so it departs from its conductor's potential by round-off alone.
The departure and a group's spread over its points are read over the drive (the
excitation's largest |phi|) and refused beyond one bar, the square root of the machine
epsilon, 2^-26 (about 1.49e-8): CONDUCTORS, counted, never a stop (a 3D owner goes to its
own station runs, a section run stays raw). For a placed 3D model the contact check is
implied by the spread check under this one bar (the points of its readable pieces are among
the points the spread reads), so it cannot refuse alone. `palace.json` prints
both margins (`ContactLargestPassing`, `ContactSmallestRefused`, `SpreadLargestPassing`,
`SpreadSmallestRefused`). A section's group is read at every interval of the device's
cross-section wider than 2 t that holds a guaranteed point. **A named limit:** a stored
model with a facing sheet sits its facing contacts at its stored facing distance g, so it
serves an owner only where the device's facing distance h equals g to round-off; the
matching tolerance on the facing distance serves nothing today (on the preflights of the
library's two chips and of two unseen designs every matched owner's h equals g to two ulps).

**Places not read.** The contact places a stored section holds that the station's own
cross-section does not are not read; `palace.json` counts their runs, places and the
groups left with none read (`ContactUnreadRunsSections`, `ContactUnreadPlacesSections`,
`ContactBlindGroupsSections`) and the served energy resting on them, per Type
(`ContactUnreadServedShareSections`: the served energy of those runs over all served). A
section run whose stations differ only in such places stays one run, its places per piece.

**What the unread places' share means for a designer.** `ContactUnreadServedShareSections`
is a count, not a caution about the value. A run with one place not read is counted whole,
so the share bounds from above the served energy resting on places the conductor check did
not read. The served value at such a run is still that of a section matched within t; what
the unread places limit is the conductor check: `CONDUCTORS 0` holds for the places read.
No summary word reads the share: every row of this route reads DO-NOT-USE by the route's own
clause, and the share is no input of the word. It can be large with nothing wrong: on the
electrostatic twins 81 to 99.8 percent, on a whole chip about a third (almost every served
run has one stored contact beyond the device's own cross-section at some station). A
designer reads it beside the conductor counts and the contact margins, never on its own.

**Stops by name, and a builders' word.** Of the route's stops by name (each told on every
rank, where a wrong number would otherwise be printed), two are the library's: an index row
whose entry is refused when read (a file missing or changed since the index was written),
and SECTION-FRAME (a stored section with a facing sheet whose facing height, placed, is not
the device's within t). A taken
model the product cannot use (its wall's sheet flags not one a vertex, or no stored
response of a Type) is refused instead: MODEL-MALFORMED, a run-time fallback like DRIVE.
It is counted on the coverage line, in `palace.json`'s `ByCause` and the per-record file; a
designer who sees it reports it: it is a defect of the library's builders, not of his mesh.

**A library that changes under the run.** Nothing stored is served from bytes that were not
checked, and a changed library costs its builds, never the run after its solve. The store
read before the solve checks each entry.json against the sha256 its index row pins. Every
later read checks its bytes before any parse: the serving reads each held 3D build's
entry.json again (after the solve) and compares its sha256 with that pin right after the
read; each read of an archive (the lookup's contacts read of a candidate before the solve,
a stored model's and a section's full read at the serving) hashes the bytes it parses, read
once, against the sha256 its entry.json pins. A build refused by a hash check, `JSON-SHA`
(its entry.json is no longer the one checked before the solve, the serving cannot read the
index, or the index no longer lists it) or `NPZ-SHA` (its archive is not the one its
entry.json pins: changed since it was written), serves nothing; a file that cannot be read
(removed, unreadable) is refused by the same check with the word `UNREADABLE`. A placement
whose candidate is refused is served by its next candidate where there is one, else raw by
the refusing check's own name, `JSON-SHA` or `NPZ-SHA`, a word of its own in every table
and in `RawByWord` (`STAMP` keeps its meaning alone); a section's pieces likewise. The
stage's line (the stored models', the section pass's) counts those builds by each check's
name after the words `THE LIBRARY CHANGED`: the holds summed over the processes, the
distinct builds, the unreadable and the first by name; a warning says it once a stage; the
lookup's line counts its own refusals the same way; an unchanged library prints none of it.
The served builds' records (MA's numbers, the stored entry's list and key) come from what
the store read checked, kept on the root (about 6.7 MB for a library of 2,121 3D builds and
22,545 sections): no index and no entry.json is read for them after the solve. A change
after the stage read a build can still reach a later batch of the same run (a driven or
eigenmode run of several batches reads its builds again: refused from that batch on, told
on that batch's line). The archive's hash costs about 1 s a GB a process with the CPU's
SHA-2 instructions (measured on an aarch64 Neoverse V1 core); a build without that hardware
path takes the portable routine, 7 to 8 times slower. A run takes t, R and a Maxwell run's
metal thickness from the process the load read (the root's one read of the index, broadcast
to every process; an index that cannot be read or parsed there stops the run by name before
the solve), never from the index read again: a Maxwell run no longer re-reads the index a
batch.

**GROUP-UNMAPPED, for a designer.** A 3D owner reads GROUP-UNMAPPED when the stored model
within t has a conductor group none of whose contacts, placed on the device, lies on a
device conductor at least t + OveretchDepth from its edge: the model cannot tell which
device conductor that group is, so it is not used. The owner's cells and the stations of
its own stretch are then RAW by that word (only NOT-BUILT falls back to the owner's own
stations by sections). On the preflights of the library's two chips 12 and 155 owners read
it, on two unseen designs 12 and 24; every one is a plain window. The run's records do not
name the model that failed (no candidate is handed for such an owner), so whether a device
conductor too narrow there or the model's build gives it is not shown by them.

**The totals, each formed once on the root a source.** `E_raw` is the solved
electrostatic energy; `U_T^raw` the Type's interface energy over its unboxed target
entries. The corrected interface energy is
`U_T = U_T^raw - SUM theta_T(k) + SUM served_k[T]` over the served records k, where
`theta_T(k)` is the device's own thin energy of Type T over the record's owner cells (the
cut-cell routine on the solved field) and `served_k[T]` the stored model's or sections'
energy of the same cells. The energy-consistent total is
`E_cons = E_raw - SUM [E_dev(C) - a^T D a]` over the served pieces whose stored cell
matrix D is read (`E_dev(C)` the device's energy of the piece's cells, `a^T D a` the
stored one); the covered share is the device energy of those pieces over that of every
served piece. A served record with D whose device cells were not evaluated adds nothing
to `E_cons` and is counted under `D-NOT-EVALUATED` (the run then reads `ECONS-PARTIAL`).
Both participations are printed: `p raw = U_T^raw / E_raw` and
`p corrected = U_T / E_cons`.

**The coverage line, a source and a Type.** `served X % (3D models, sections NOT-BUILT,
run-time fallbacks DRIVE, SLOTS, CONDUCTORS, ...); raw Y % by word {...}; served + raw
100.00 %`: the near-edge energy `N_T` accounted to 100 % by cause and word. The route's
ledgers close or the run stops by name: the owners (handed = by cause + not handed by
word), their owned length, the stations, the owner cells per target entry against the
cut's own ledger, and the energy (served + raw by word = `N_T`).

**The device cells.** The cut-cell rules of the owners' cells are built once for a mesh
and its cells and reused by every field part (source) on that geometry; only the
energies are formed per part.

**The per-record file `surface-response-owners.csv`** (on the root, beside the patch
file): one row a served or raw record of each source, keyed by `owner h (hand-over
index)` (the identification's hand-over), `owner c (canonical index)` (the axis of the
owner cells' arrays; -1 for a section home's run, keyed by its `run`), the `OwnerList
row`, the `run`; `served by` and `word`; the stored entry that served it by `stored list`
(`Entries3D` or `Sections`), `stored key` (written `sha256:<digits>`) and `stored build`
(`-`: not served); per Type
`served` and `thin` (J); the cell form's energies and word; and per boxed target entry its
`thin in box` and `served in box` (J), so that a boxed row reads by hand as its raw energy
minus the records' thin energy in the box plus their served energy in it. Per Type
`holds target <Type>` (1 or 0) says whether the record holds a target region of the Type:
a 1 beside a 0 thin energy is a region at zero field (it adds its served energy alone).
A record is served where its `word` is `-` and its `served by` is not `raw`. A 3D owner
whose stored model falls back at a field keeps that cause in `served by` on its 3D row
with the same `word` (`served` 0: that row is not served), and its run rows serve the
rest. A field's corrected Type total is its raw total plus, over the served records
holding that Type's target (`holds target <Type>` = 1), `served` less `thin`.
Two pieces of an owner's stretch are one chain where one's last point equals the other's
first exactly; a served record carries its piece count, and served pieces whose device
cells were not evaluated are counted by it.

**The boxed rows.** A boxed target entry's row takes from each served record the share of
its served energy that the Type's whole's own samples put in the box. P4's samples are
signed, so a share can leave [0, 1] where a box's plane splits a leaf from its negated
samples: never a stop, the share is clipped to the nearer end and counted with its energy
(the rows line; `BoxedRows` `ClippedShares`, `ClippedServed`). Each boxed row says how far
its two quadratures are apart: `QuadratureGap` (J: the served energy given to the box by
the whole's samples less that given by the box's copies), the rows line the largest over a
box's value. A Type whose every entry is boxed has no U_T; its records' thin is its whole's.

**The stage and memory lines.** `Identification v2 serving, stage times: <stage> <s> s;
the root's high water <GB>; over the ranks: current <GB> at most, <GB> in all; high water
<GB> at most, <GB> in all`: a stage's wall time on the root, the root's process high-water
mark, and the ranks' current and high-water resident memory, the largest rank and the sum.

**Samples and points accepted by their image.** A sample of a target interface, and a
point the route locates in a cell that is not a linear simplex, is a point of its element
when the image of the reference point MFEM's inverse map returns lies within
`1e-10 x the element's scale + 64 ulps of the point`, whatever the map's flag; beyond that
bar the run stops by name on every rank. The counts: `SamplesOutsideElementByDesign` (the
signed nodes of the cut cells' decomposition of a circular segment, where the element's
own polynomial is read extended: by design, information), `SamplesUnconvergedAcceptedByImage`
and `PointsUnconvergedAcceptedByImage` (an inverse map that did not converge, accepted by
its image: rare; the counts a gate watches), each on a stage line and in `palace.json`
`SurfaceResponse.V2Serving`.

### Quadrature-level interface regions

An interface dielectric entry may carry a `Region`: a spatial filter evaluated at every
surface quadrature point, so that the energies of one physical interface can be
partitioned into several entries on the same boundary attributes without re-tagging mesh
faces (a face-based partition is coarse along and across the metal edges: on a graded
reference mesh the band faces are several micrometres long). The region is the
intersection of an optional axis-aligned box (`BoxMin`, `BoxMax`) with, when `Segments`
are given, the union of their translational cells: with the plane `Normal` (default
``\hat z``) projected out, a point belongs to the cell of a segment when its
along-coordinate lies between the perpendicular cuts at the segment's ends and its
in-plane transverse distance to the segment's line is at most `Distance` — the
construction of the thin device's longitudinal response cells and of the reference
controls. Coordinates are mesh length units. The along-range and the box are half-open
(start / lower bound inclusive, end / upper bound exclusive) in a canonical segment
orientation (the direction made lexicographically positive, whichever end is listed
first), so that a quadrature point lying exactly on a cut or box face shared by two
adjacent regions is counted once: on extruded reference meshes the cuts of a
device-derived partition do coincide with quadrature points, and closed bounds would
double count them. For the same reason adjacent regions must share one cut coordinate
exactly: cells whose ends are rounded independently overlap or gap by the rounding
(1e-10 of a mesh unit sufficed on the S6 reference to double count 5-7 % of the energy).
The transverse bound is closed.

```json
"Dielectric": [
  {"Index": 2, "Attributes": [5, 8], "Type": "MS", "Thickness": 0.002, "Permittivity": 11.45},
  {"Index": 20, "Attributes": [5, 8], "Type": "MS", "Thickness": 0.002, "Permittivity": 11.45,
   "Region": {"Segments": [[100.0, 50.0, 0.0, 160.0, 50.0, 0.0]], "Distance": 5.0,
              "BoxMin": [0.0, 0.0, -0.5], "BoxMax": [400.0, 400.0, 0.5]}}
]
```

The filter applies to every energy of the entry: the total of `surface-Q.csv`, the
`EdgeDistances` outside and annulus energies, the localized edge energies and the response
matrices; the entry's quadrature rule is unchanged. A set of entries whose regions
partition the interface (adjacent cells, complementary boxes) sums to the unfiltered
entry to roundoff. Like the ownership partition, a region filters surfaces only: enabling
`LocalizeEdgeEnergy` on a region-filtered entry requires `SaveLocalEdgeEnergy: false`
(no localized volume diagnostics). Without `Region` every output is unchanged.

When an entry with a `Region` is a response-correction target, its corrected energies
(fixed-trace, fixed-flux and self-consistent, and the fabricated energy of its coverage
summary) count, of each patch's fabricated energy, the share of the patch's own within-R raw
energy that lies in the region (ruling 2251). The patch's own points are the entry's
within-R quadrature points whose nearest foot on the edge tree lies on the patch's claim and
that no kept class (Missing, DomainBoundary, SpatialClusterPriority, ConductorConsistency)
holds at that excitation; the region test is the entry's own 0 / 1 test at the same points
as its raw energies, on the field of the column (the raw field, or the corrected field for
the self-consistent column). Where those points carry no energy, every point of the claim
decides by energy, then by area, and a claim that holds no within-R point of the entry
counts whole where its reference point (the patch origin) lies in the region. On a
two-dimensional mesh no claims exist: every patch counts whole where its origin lies; a wall
within R of an edge splits the raw terms but not the patches (a warning says so once per
construction; the run is not refused). A patch wholly inside counts whole, one wholly
outside not at all, and targets whose regions partition the interface sum to the unfiltered
entry. Such targets are separate runs: two targets of one `Type` on the same metal-perimeter
segment end the run with `Automatic response matching found multiple target interfaces of
type <T> on the same three-dimensional metal-perimeter segment!` (on a two-dimensional mesh:
`... with the same EdgeAttributes!`). The rule is an apportionment by the raw field, not a
model: where a region wall runs along an edge inside the matching distance (a distance
band), the split follows the thin-sheet raw field, which does not describe how the true
energy is distributed with distance from the edge, and a large share of cut patches is the
sign of it. The point sampling of the region and distance tests is unchanged. A warning
prints once per construction when a region wall cuts patches, when the reference point
assigned part of the box's fabricated energy, or when the mesh is two-dimensional;
`Diagnostics.RegionTargets` in the `SurfaceResponse` block of `palace.json` records, per
evaluation, the window-wide and the box fabricated energies, the patches inside, cut and
outside and per tier, the cut patches' share, the closure spread and failure fraction of the
patches weighted with their shares, and per tier the sums of the magnitudes of the patches'
fabricated energies (`FabricatedEnergyMagnitudeByTier`) and of their counted parts
(`CountedFabricatedEnergyMagnitudeByTier`; fixed trace, in J). `ReferencePointShare` is the
last tier's part of the counted sum: the share of the box's fabricated energy assigned by
the reference point. For those patches no within-R quadrature point of the entry lies on the
claim (a cell shorter than the spacing of the quadrature points along the edge, faces too
coarse to have a point within R of a long edge, or no claim at all), so the product cannot
tell whether the wall cuts them: each counts whole where its origin lies, and the
construction's one warning names this share for the target and evaluation it reports, when
above zero; `Diagnostics.RegionTargets` records it for every evaluation. With `PatchEnergy`
the per-patch shares are written to `surface-response-region-share.csv`. The `Excitation` of
`Diagnostics.RegionTargets` and the `excitation` column of the share file are the terminal
index on an electrostatic run; on an eigenmode or driven run they are the 0-based ordinal of
the measurements of the response operator's construction (an eigenmode run measures mode m
as m - 1; a driven run counts its measurements over excitations and frequencies, from 0 in
each construction, so again from 0 in a restarted run); a self-consistent record carries the
index of its raw record. The record-only impedance-metal rule candidate
(`ImpedanceMetalRule` `Record`) forms its values of such a target by the same rule but does
not record them: its warning says so and names as its excitation the driven excitation index
or the 0-based eigenmode index. The entry's own closure spread, the run's maximum spread and
`confident`, the model and patch tables and the census stay window-wide: for such an entry
they describe the patches of the whole window, not those of the box.

### Local fabrication response matrices

An electrostatic fabrication-resolved coupon can be driven by a set of
`PrescribedPotential` boundary traces. A four-column `x,y,z,V` CSV describes an
ordered closed polyline. For a three-dimensional coupon, a five-column
`x,y,z,V,triangle` CSV describes a piecewise-linear surface: each positive integer
triangle index must occur in exactly three rows, and the potential is interpolated
barycentrically on the nearest triangle. Enabling
`Solver.Electrostatic.ResponseMatrix` treats these traces as basis functions
``\phi_i`` and writes `surface-response-matrix.csv`. For every dielectric interface,
physical edge, and matching radius, the file contains the upper triangle of symmetric
matrices ``Q`` such that the interface energy inside the matching radius is

```math
\mathcal{E}^{surf}_{in}(\bm{a}) =
\sum_i a_i^2 Q_{ii} + 2 \sum_{i<j} a_i a_j Q_{ij}
= \bm{a}^T Q \bm{a}.
```

Here ``\sum_i a_i\phi_i`` is the imposed coupon potential trace. The coefficients
``a_i`` scale the voltages stored in the corresponding trace files, and the reported
matrix entries are dimensional energies in joules. Separate `Q_ij normal` and
`Q_ij tangential` columns provide the same operator for the polarized interface terms.
The `Q_total_ij` columns provide total surface energy assigned to the edge's
nearest-segment patch, without the matching-radius cutoff, and its normal and tangential
components. These full-patch operators can be differenced between matched fabricated and
thin coupons to obtain a process-local surface-energy defect operator.
Which column a library model adds to a device follows the model's geometry: a
translational (two-dimensional cross-section) model spans exactly the matching radius on
either side of its edges in the plan view, so its whole-box `Q_total_ij` is the energy
within ``R`` of the edges (laterally: the device measures the Euclidean distance to the
thin edge, so a metal-top point at lateral ``R`` lies at ``sqrt(R^2 + t^2)`` for a metal
thickness ``t``; the slivers are a ~0.1 % lateral span at weak-field locations); a spatial
(three-dimensional box) model — `SpatialEdgeCluster`, corners, endpoints, junctions — reads
the localized `Q_ij` rows at the device's matching radius (`R (m)` equal to the largest
target `EdgeDistances`), because the device keeps its own raw energy beyond ``R`` inside
that box (adding `Q_total` counted it twice). The coupon's `Q_ij` is the energy within ``R``
of every perimeter edge in its box, including the continuations of the claimed portions to
the box faces; where a translational model claims those continuations the two tubes overlap
(a residual of the order of 0.5 % of a cluster box). A spatial model's surface matrix file
must therefore carry the `R (m)` and `Q_ij (J)` columns at that radius; a compact corner
file written by `finalize_corner_response.py` carries both columns.
The basis indices are the `Index` values of the `PrescribedPotential` entries.
Setting `Solver.Electrostatic.AggregateResponseMatrix` sums the physical-edge entries
for each interface and matching radius before writing, using one synthetic edge index in
the output. This preserves both the core- and full-patch interface response operators
while substantially reducing output size for three-dimensional coupon libraries.
Setting `Solver.Electrostatic.BlockSolveSize` to n > 0 solves the right-hand sides of n
basis excitations at a time by one application of the sparse direct solver, after the
first excitation, whose solve factors the matrix. Each excitation's block solution is the
initial guess of its own Krylov solve, which tests it and iterates on when it is above the
tolerance: the response matrices move at round-off only. The key requires STRUMPACK or
MUMPS on one multigrid level with FGMRES (or GMRES preconditioned on the right)
and an initial guess; a block of n excitations holds 2 n vectors of the system's size.
For the symmetric positive definite matrix of an electrostatic or transient problem,
STRUMPACK factors its dense fronts by Cholesky: the pivot block of a front F11 = L L^H, one
triangular solve and a symmetric update, about half the operations of LU; L is stored once
and the solves, of one right-hand side or of a block, use L and its transpose. There is no
key: the problem type decides, as for STRUMPACK's selective inversion, when no
`STRUMPACKCompressionType` is set and STRUMPACK is a CPU build with Palace's patch
(superbuild and Spack package); otherwise the fronts are factored by LU as before, also for
the other problem types (the curl-curl matrix of a magnetostatic problem is only
semi-definite, and the shifted preconditioner matrix of an eigenmode or driven problem
gains nothing). STRUMPACK's matrix equilibration is skipped (it would make the matrix
unsymmetric) and its selective inversion applies to LU fronts only. Within a front the
Cholesky factorization of the pivot block and the update are single LAPACK and BLAS calls:
with OpenMP, unlike LU, they make no tasks within a front (the tree of fronts and the
triangular solves make tasks as for LU). A front whose pivot block is not positive definite
is factored by LU: the answer stays right and the log says how many fronts (`STRUMPACK: M of
the N fronts were not positive definite and were factored by LU instead of Cholesky`); with
`Problem.Verbose` 2 or more it says when all N were factored by Cholesky. On the
electrostatic runs measured (one and two nodes, up to 20 million unknowns, Orders 3 to 5)
the numeric factorization took 0.44 to 0.60 of the time of LU, the whole run 0.49 to 0.93,
and the peak memory of a node 0.85 to 0.91 of LU's; the solves take longer where LU inverts
its distributed fronts (selective inversion). On the transient cases measured (Orders 5 and
6, one factorization for 200 time steps, two and eight processes) the preconditioner took
0.86 to 1.00 of its time with LU; at the size of the repository's transient examples there
is no measurable gain, and the peak memory of a transient run was not measured.
Electrostatic results, and transient results with the fixed-step integrators
(`GeneralizedAlpha`, `RungeKutta`), change at round-off. With the adaptive integrators
(`ARKODE`, `CVODE`) the step control amplifies any round-off change: transient results
move within the integrator's tolerance (in the runs compared, up to 3e-4 of a table's
largest entry, and the number of time steps by under one percent), as they already do
between one and two processes with the LU fronts.
For a coupled coupon containing two independent conductors, the final excitation combines
a conforming conductor-state trace on `Attributes` with `TerminalAttributes` held at one
volt. This adds the conductor-voltage basis field while all other essential boundaries
remain at zero:

```json
{
  "Index": 97,
  "Attributes": [1],
  "TerminalAttributes": [5],
  "DataFile": "trace-conductor-b.csv"
}
```

When the matching boundary intersects conductor B, the trace must equal one at that
junction; a zero trace would impose incompatible Dirichlet values and create an
artificial singularity. The thin and fabricated coupons must use the same conductor-cut
trace topology: include both endpoints of every finite-thickness cut, remove all
cut-constrained knots from the free basis, and make the final trace zero on conductor A
and one on conductor B.

Palace also writes `domain-response-matrix.csv`. Its matrix ``Q_domain`` satisfies

```math
\mathcal{E}^{domain}(\bm{a}) = \bm{a}^T Q_{domain} \bm{a}
```

for the complete coupon electric-field energy. Equivalently, ``2 Q_domain`` is the
energy-form Dirichlet-to-Neumann operator on the matching contour. Differencing this
matrix between geometrically matched fabricated and thin coupons measures how the
fabrication details change the local contour response independently of the surrounding
device geometry.

This mode requires at least one dielectric entry with `LocalizeEdgeEnergy`. Palace
performs one electrostatic solve for each of the ``N`` basis traces. It obtains cross
terms by applying the existing surface postprocessor to summed basis fields, so no
pairwise PDE solves are required; the remaining surface-integration work scales as
``N^2``. Only the upper triangle is written because ``Q`` is symmetric.

The basis must be converged in the induced interface-energy norm, not only in an L2 norm
of the potential trace. Small trace errors can produce large relative errors in a weak
SA, MS, or MA channel. Local finite-element or spline bases on the matching contour are
therefore generally safer than assuming that a low-order global Fourier truncation is
adequate. Validate the reconstructed trace against direct coupon solves before reusing a
process matrix.

When any participating interface sets `FluxRecovery`, the recovered normal flux also
enters the response matrix. In that case `Solver.Linear.EstimatorTol` controls a physical
postprocessing solve and must remain tight even if the simulation performs no AMR.

Coupon libraries with many basis traces can split this work between runs with
`Solver.Electrostatic.ResponseArchive`. `"Mode": "Archive"` solves every
prescribed-potential source and writes its potential (and recovered flux) to `Directory`
without postprocessing; `"SourceTiming": true` then prints one timing line per source and
`"RecycleInitialGuess": true` starts each solve from the previous source's field.
`"Mode": "Reduce"` assembles `surface-response-matrix.csv` and
`domain-response-matrix.csv` from that archive without solving, streaming `BlockSize`
sources at a time (default 3); `"Mode": "Estimate"` evaluates the error indicator of the
archived fields for the excitations listed in `EstimateRequest`. `"Mode": "None"` (the
default) with a `Directory` is the ordinary solve that also writes the archive. Both
archive modes require `ResponseMatrix` and `AggregateResponseMatrix`. The archive holds one
file per source, rank and field, so the reduction runs at the rank count of the archiving
run. A relative `Directory` is taken against the working directory of the process: a
reduction in another run, or on more than one node, needs an absolute path on a shared file
system. A key that has no effect in the resolved mode (`SourceTiming` or
`RecycleInitialGuess` outside `"Archive"`, `BlockSize` outside `"Reduce"`,
`EstimateRequest` outside `"Estimate"`), and a `"Mode"` of `"Archive"` or `"Reduce"`
without a `Directory`, stop Palace before the mesh is loaded.

Each key has an alias environment variable, read on the root rank and broadcast:
`PALACE_RESPONSE_ARCHIVE_ONLY=1`, `PALACE_RESPONSE_REDUCE_ONLY=1` and
`PALACE_RESPONSE_ESTIMATE_ONLY=1` for the three modes, `PALACE_RESPONSE_ARCHIVE_DIR`,
`PALACE_RESPONSE_BLOCK_SIZE`, `PALACE_RESPONSE_SOURCE_TIMING=1`,
`PALACE_RESPONSE_RECYCLE_INITIAL_GUESS=1` and `PALACE_RESPONSE_ESTIMATE_REQUEST`. A setting
given only by its key or only by its variable takes that value; a key and its variable that
are both set must agree, otherwise Palace stops with an error naming both. The resolved
configuration echoes the `ResponseArchive` block as given (an absent key is left to its
variable); when a mode or a `Directory` is active, the log has one
`Response-archive settings:` line naming each resolved setting and its source (key,
variable, both, or default).

The keys of the surface-response product (`Solver.SurfaceResponseCorrection`,
`Solver.Electrostatic.ResponseCorrection`, and the `"LocalizeEdgeEnergy"`,
`"EdgeDistances"`, `"FluxRecovery"`, `"Ownership"`, `"OwnershipQuadratureOrder"` and
`"Region"` keys of a `Dielectric` entry) are refused at load, with a message that names the
key, in a configuration with a frequency-dependent `"Permittivity"` or with PML regions
(`config["Domains"]["PML"]` or `config["Boundaries"]["PML"]`): the library is made at one
static permittivity and without PML, and the corrected participations are not validated
there. Without these keys such configurations run as without the product.

### Self-consistent thin-metal response correction

The experimental `Solver.Electrostatic.ResponseCorrection` option uses matched
fabricated- and thin-coupon domain response matrices to alter the global thin-metal
field solve:

```math
K_{corr} = K_{thin} + P^T (S_{fabricated} - S_{thin}) P,
\qquad S = 2 Q_{domain}.
```

Here ``P`` samples the global potential at the coupon contour knots relative to the
potential at `Reference`. Each `Models` entry defines one reusable coupon response, and
each `Patches` entry places that model in the global mesh. `Origin`, `AxisU`, and
`AxisV` map the coupon coordinates into the global frame. For a one-edge coupon,
`AxisU` points from metal into the gap and `AxisV` points from the process side toward
vacuum. The fabricated and thin response matrices must use the contour ordering in
`BasisPoints`, followed by any explicitly documented conductor-state coefficients. This
hand-placed form (`Models` and `Patches`, or the one-model `FabricatedMatrix` / `Edges`
syntax) is a developer option: it needs `"Developer": true` in the block, since the
default correction places its models from the `Library`.

For repeated use of one fabrication process, `Library` replaces the explicit `Models`
and `Patches` lists:

```json
"ResponseCorrection": {
  "Library": "process-library.json",
  "TargetInterfaces": [1, 2, 3],
  "UnmatchedPolicy": "Warn",
  "GeometryFailurePolicy": "RecordRaw",
  "PatchConstruction": "Features",
  "CorrectionMode": "PostprocessOnly",
  "TraceCoupling": "Collocated"
}
```

`TargetInterfaces` is optional. If omitted, Palace considers every typed MA, MS, and SA
interface with edge-distance postprocessing. In 2D, all targets with the same
`EdgeAttributes` form one physical interface group and must use the same
`EdgeFrameNormal`. The largest `EdgeDistances` value must equal the library matching
radius. Palace intersects the perimeter of each group with the perimeter of the union
of all configured metal boundary conditions. This removes points introduced only by a
change in boundary attribute, such as a ground plane continuing into a bump bond. It
also removes endpoints on exterior simulation-domain truncations.

A target interface must border metal: an entry (typically `SA`) whose surfaces have no metal
edge of their own, such as the walls of a cavity or an extruded vacuum region, cannot be
corrected, and Palace stops with "No physical metal perimeter was found for automatically
extracted interface <i>!". Leave such an entry out of `TargetInterfaces`; it is still
postprocessed, uncorrected, like every other `Dielectric` entry.

`PatchConstruction` selects how the three-dimensional patches are built from the automatic
classification: `Features` (the default) consumes the geometry identification's feature list
(`Identification.Features` of the preflight manifest): every feature matched by signature
becomes its patches, an unmatched feature is omitted alone (never an interface group), and
excluded segments are never corrected. `Legacy` keeps the former per-interface-group
classification for comparison only (a developer option: it needs `"Developer": true`).
The geometry-only preflight
(`--surface-response-preflight`) is also the patch dry run: it writes
`surface-response-patches.csv` next to the manifest with the feature id, model, segment
portion and weights of every patch without any field solve. The dry run holds the placed
cells: a translational cell owned by a spatial coupon inside its box (see below) is written
clipped, with its weight and quadrature weight scaled by the kept fraction (zero when wholly
inside) and its origin and strip on the kept interval, while its segment portion stays the
unclipped one; the owned cells are listed under `Diagnostics.ContinuationOwnership`. A
patch whose placed coupon section leaves the device mesh (see the domain-boundary exclusion
below) is written with weight zero and its unscaled quadrature weight and cell, and is
listed under `Diagnostics.DomainBoundaryExclusions`; the manifest's `Summary` reports the
excluded cell length next to `Missing` (`TotalEdgeLengths.DomainBoundary`), separately
from the matched inventory, since it is not a library gap. The excluded cells remain
counted in `Exact` (they are matched cells left uncorrected): the uncorrected length is
`Missing` + `DomainBoundary`, and `Exact` + `Interpolated` + `Missing` + `DomainBoundary`
double counts them.

`CorrectionMode` selects `PostprocessOnly` (the default), `SelfConsistent`, or `Both`.
Postprocessing-only mode evaluates fixed-trace and fixed-flux responses on the raw field
without constructing a corrected global solver. Self-consistent mode solves only the
globally coupled corrected field; fixed-trace/fixed-flux and their confidence columns are
retained in the output schema as `NaN`. `Both` preserves the historical behavior and
computes both families (the default before schema 4-6-0). The raw field, ordinary output,
and raw AMR estimator remain unchanged in every mode.

`Developer` (default `false`) is the developer switch of the correction. The default
correction is post-processing only, with the fabrication-process `Library`; the options
set aside from it (parked) are refused by name at set-up unless the same block sets
`"Developer": true`: `CorrectionMode` `SelfConsistent` and `Both` (`SolveTol` and
`TranslationalDomainCorrection` configure that solve only: they are read with it, and in a
block without it they are not read and are named in one warning, `keys ignored`); the
legacy options `PatchConstruction` `Legacy` and `ConductorConsistency.Exclusion` `Sticky`;
the alternatives `TraceCoupling` `SurfaceMortar` (its quadrature key `MortarOversampling`
is not read without it, as the keys of the self-consistent solve) and the hand-placed form
without `Library`; the two-dimensional boundary-mode correction, the conductivity or
rational-impedance coupons of a library where the device carries a boundary of that law
(refused when the library is read, listed as `DEVELOPER OPTIONS (library)` with the
switch; a coupon is matched only to a boundary of its own law, so a coupon of a law the
device does not carry is not refused) and
`"Crack": true` on a `Conductivity` or `RationalImpedance` boundary of a correction run;
`ConductorConsistency.ControlFlipProbePiece`; the magnetic leaves (`Magnetic` `true`, `AllowElectricOnlyFallback`
`true`, `ConductorConsistency.ControlStateAnchorSetbackOverR`; without the switch the
leaves are not read); and the global crack key where it would crack an interior perfect conductor (see the
[mesh cracking](#Mesh-cracking-and-the-thin-metal-postprocessing) above). With the
switch the run prints one line `DEVELOPER OPTIONS: <the parked options in use>` and
`palace.json` records the same list as `SurfaceResponse.Developer`; every other default is
unchanged, so a developer run that also states `"CorrectionMode": "Both"` is the run of
the historical default. Without the switch the parked columns are not written (their
values are still computed): in `surface-Q-corrected.csv` the `E_elec` postprocessed
fixed-flux and `E_elec` corrected (self-consistent) totals and, per interface, the
postprocessed fixed-flux and corrected `E` / `p` / `Q`; the `corrected` (self-consistent)
matrices of `terminal-C-corrected.csv`, `terminal-Cinv-corrected.csv` and
`terminal-Cm-corrected.csv`; and `SurfaceResponse.TerminalCapacitance.SelfConsistent` in
`palace.json`. Every other column keeps its header, order and value.

`SolveTol` (a key of the self-consistent solve, a developer option; not read without it)
controls only the optional self-consistent
corrected-field solve. The raw thin-metal field and AMR estimator retain `Solver.Linear.Tol` and `EstimatorTol`,
respectively. The default `1.0e-6` is normally well below the accuracy of the local
fabrication response model; it can be tightened independently when needed.

`TranslationalDomainCorrection` (a key of the self-consistent solve, a developer option;
not read without it) controls how isolated-edge, gap,
strip, and parallel-edge
coupon domain matrices enter the self-consistent global operator. `FixedTrace` preserves
the original additive defect, while `FixedFlux` pulls the fabricated domain response back
to the thin trace under conserved coupon flux. `Disabled` omits only these translational
domain defects; their fabricated surface energies are still evaluated on the corrected
field, and spatial clusters, corners, endpoints, and junctions remain fixed-trace coupled.
`Disabled` is an isolation diagnostic, not a production approximation: translational
families represent most transmission-line edge length. An independently discretized
coupon-thin matrix is not generally an exact suboperator of the global thin-metal
stiffness, and point-collocated trace coupling is not uniformly bounded under three-
dimensional mesh refinement, so either enabled translational mode can become poorly
conditioned as AMR resolves additional trace modes. Production self-consistent use
therefore requires an energy-compatible mortar trace and response-aware preconditioner;
until those are available, use the converged fixed-trace/fixed-flux estimates rather than
silently disabling translational physics.

`TraceCoupling` selects the map from the global field into coupon coefficients.
`Collocated` (the default path) preserves the historical point evaluation. The
experimental `SurfaceMortar` option (a developer option; `MortarOversampling` is read with
it only) uses a piecewise-linear L2 projection around each translational
coupon contour and over a finite longitudinal matching-surface strip: the patch's
longitudinal cell, the interval of its edge portion that its quadrature point integrates
(the cells of a portion tile it), sampled in slices at the contour resolution and averaged,
so that each patch coefficient is the length-average of the transverse projection over its
cell rather than the projection in one cross-section. Its quadrature is
refined with the global mesh resolution, preventing a fixed-weight point functional from
dominating successively smaller H1 finite-element modes. The translational hat basis is the
coupon's own: the constrained metal-band knots where the fabricated metal meets the
matching contour (listed as `ZeroTraceIndices`, or inserted at library load from the model's
topology and `Fabrication.MetalThickness` when the library publishes the free knots only) are
vertices of the basis without a coefficient, so no hat spans the band; a library whose knots
disagree with its constraints is refused, and the rule applied to every model is recorded
under `Diagnostics.ConsistentMortar`. Fixed-trace and fixed-flux
postprocessing remain available and use the same selected trace map. The mortar
implementation covers electrostatic isolated-edge, gap, strip, and parallel-edge models,
as well as single-conductor spatial clusters and corners represented by equal closed
contour rings. Multi-conductor spatial models with open paths remain collocated until the
library carries their complete constrained trace-surface connectivity; H(curl)-compatible
Maxwell mortars are also not yet enabled. A spatial model may supply an explicit
`TraceMesh` object with `Vertices` and `Triangles` CSV paths. Each trace vertex records
its canonical local coordinate and one-based basis/conductor ownership. Explicit trace
connectivity removes all assumptions about edge count, equal rings, cap triangulation, or
conductor count. `SurfaceMortar` fails closed when a spatial model with `OpenContourPaths`
lacks this metadata. Current spatial and corner generators write it automatically;
`export_legacy_trace_mesh.py` upgrades retained legacy generation artifacts without
rerunning coupon solves. `MortarOversampling` refines the surface quadrature relative to
the local finite-element mesh size and is intended for fixed-mesh quadrature convergence
checks. `SurfaceMortar` is therefore an experimental convergence path, not yet a
production default.

The remaining sites are assigned to their electrostatic conductor and clustered when
their separation is less than ``2R``. A one-site cluster uses an `IsolatedEdge` model.
A two-site cluster is classified as `SameConductorGap`, `DifferentConductorGap`, or
`SameConductorStrip` from its conductor ownership and the directions in which the metal
continues. Palace first looks for a model within its declared separation tolerance. If
none matches, it linearly combines the nearest lower- and upper-separation models with
the same topology and compatible conductor-state representation. It does not
extrapolate. A cluster with three or more collinear sites requires an exact
`ParallelEdgeCluster` signature. Noncanonical orientations, opposing process normals,
missing cluster signatures, and unbracketed pair separations are unsupported. With
`UnmatchedPolicy` set to `Warn`, Palace reports the unsupported topology and disables
correction for the complete interface group, avoiding a partial correction. `Error`
instead terminates the run.

`Magnetic` reads the library's optional magnetic (inductive) leaves on the Maxwell path
(the section *The magnetic (inductive) defect of finite-thickness metal* below); `false`
runs the same library electric-only, byte-identical to the library without leaves. The
leaves are a developer option: without `"Developer": true` they are never read (the run
is that of `false`) and `"Magnetic": true` is refused; with the switch the default is
`true`. `AllowElectricOnlyFallback` (default `false`; `true` needs the switch) lets a model
whose magnetic leaf is refused by rule r1 / r2 / r3 continue electric-only by name instead
of aborting the run. Both are ignored by a library without leaves.
The self-consistent eigenmode solve (`CorrectionMode` `SelfConsistent` or `Both`) with
loaded magnetic leaves is refused under `Solver.Eigenmode.NonlinearType: "SLP"` (wave ports
or absorbing boundaries): no case exercises the magnetic defect beside the exact A2 term;
use `"Hybrid"`, `PostprocessOnly`, or `"Magnetic": false` there.

`GeometryFailurePolicy` (`"RecordRaw"` or `"FailClosed"`; absent = `RecordRaw` on a solve
run and `FailClosed` on `--surface-response-preflight`) governs the former abort sites of
the identification / placement that a valid configuration and library can still reach
through the DEVICE GEOMETRY (a library matching no feature of the device, every coupon
leaving the mesh, a metal perimeter that does not exist, two coupon supports overlapping
without an owner, a refused placement, an alias whose key does not reproduce the
identification's, a coupon whose metal-edge reference lies off the mesh beyond the boundary
tolerance `1e-3 R` (`UnlocatedPatch`; a reference within it lies on the mesh boundary to
roundoff and is read as located), a matched model whose interface slots cannot bind the
feature's distinct interface target maps (`InterfaceMappingConflict`: a listed gap next to a
differently listed one at a one-slot corner coupon; the feature is read as Missing, never
mapped through slot 0)). Two same-class coupon supports overlap when their ORIENTED boxes
(the frame-aligned boxes of their placed basis points, the separating-axis test) overlap,
not merely their mesh-aligned boxes; the spatial-cluster priority over a vertex coupon keeps
the mesh-aligned test. Under `RecordRaw` the affected feature / patch is EXCLUDED, its raw
within-R energy stays in the raw term exactly like a `DomainBoundary` claim (no new energy
term), the run continues, and the fallback is NEVER silent: one entry per fired site under
`SurfaceResponse.Diagnostics.GeometryFallbacks` in `palace.json` (class, site, reason,
features / patches / models, length, the raw share per interface type by length and, on
the electrostatic path, by within-R energy), the rows of
`surface-response-geometry-fallbacks.csv`, and a `*** LOW CONFIDENCE ... ***` banner closing
the run summary with the raw share per type. A whole-run fallback (no model or patch
applies) runs the thin solve without the correction and reports 100 % per type by length
and by energy on the preflight and the solve alike (its entry's length is the total
selected perimeter length). Under `FailClosed` the same entries are collected and the run
aborts with their summary once the placement is complete (before the operator's matrices);
the preflight writes `surface-response-requirements.json`
(with `Identification.Diagnostics.GeometryFallbacks` and `Summary.GeometryFallbacks`) before
it aborts, so the manifest predicts every geometry fallback of the solve (a Missing-only
manifest is the normal discovery state: a solve with no matched feature is predicted by
`Summary.Counts`, not by a fallback entry). A configuration with fallbacks is never written
to the response-geometry cache. Nothing is written when no site fires. A preflight that
ends this way exits with status `3` after writing its manifest (see the preflight below);
a solve keeps the abort.

In 3D, targets selecting the same automatically extracted physical metal segments form
one interface group. Palace infers the process normal and the in-plane direction from
metal toward gap directly from the supporting metal faces. It partitions straight,
parallel edge segments wherever the active set of edges within ``2R`` changes.
Longitudinally overlapping pairs use the same three coupled topologies as 2D, and active
sets with three or more edges require an exact `ParallelEdgeCluster` signature; the
remaining one-edge intervals use `IsolatedEdge`. The 2D coupon response is integrated
along each interval using a Gauss rule selected from the global FEM order. Separation
interpolation evaluates both pair-coupon traces at every longitudinal quadrature point
and combines their domain and surface responses with convex weights. The normalized
bracket width contributes to `max library distance`. A matching `ConvexCorner`,
`ConcaveCorner`, `Endpoint`, or `Junction` response replaces a physical vertex and trims
a distance ``R`` from each
incident straight arm. A rounded corner first uses an angle- and radius-tolerance match.
Otherwise, Palace searches the version-3 library's explicitly qualified
`CornerRadiusInterpolation` spans. It linearly combines the endpoints only when a
held-out coupon has qualified that span, both endpoint radii are positive, and topology,
angle, and boundary law are compatible. A sharp-corner model is not an interpolation
endpoint, and Palace does not extrapolate outside a qualified range. A rounded corner
with neither an exact match nor a qualified span remains uncorrected and contributes to
the unmatched-corner diagnostics. `UnmatchedPolicy: "Error"` rejects such a corner;
`Warn` retains the documented straight-edge fallback. The response operators and
conductor reference are combined with convex weights; the normalized bracket width
contributes to `max library distance`. Locally connected arms are not treated as an
unsupported nearby-edge pair. An exact
`SpatialEdgeCluster` model can replace a localized nonparallel or endpoint-adjacent
interaction among physical edge chains, including an interaction across target-interface
groups when the model declares explicit interface slots. Nonparallel nearby edges
without that model, cross-layer interactions without an exact multi-slot cluster,
multi-edge active sets without an exact cluster signature, a nearby edge outside the
selected target interfaces, and partially overlapping interface groups fail closed
locally. With `UnmatchedPolicy` set to `Warn`, Palace omits the affected physical edge
segments, reports the reduced per-interface matched fraction, and continues to correct
supported segments in the same interface group. `Error` instead terminates at the first
unsupported interaction. This prevents Palace from silently combining incompatible
local responses without discarding unrelated edge neighborhoods.

A version-1 process library has the following form:

```json
{
  "Version": 1,
  "Name": "100nm-Al-50nm-overetch",
  "MatchingRadius": 2.0,
  "CouponDepth": 1055.0,
  "Models": [
    {
      "Name": "isolated-edge",
      "Topology": "IsolatedEdge",
      "FabricatedMatrix": "isolated/fabricated/domain-response-matrix.csv",
      "ThinMatrix": "isolated/thin/domain-response-matrix.csv",
      "FabricatedSurfaceMatrix":
        "isolated/fabricated/surface-response-matrix.csv",
      "ThinSurfaceMatrix": "isolated/thin/surface-response-matrix.csv",
      "BasisPoints": "isolated/basis-points.csv",
      "Interfaces": [
        {"Type": "SA", "Coupon": 1},
        {"Type": "MS", "Coupon": 2},
        {"Type": "MA", "Coupon": 3}
      ]
    },
    {
      "Name": "same-conductor-gap-2um",
      "Topology": "SameConductorGap",
      "Separation": 2.0,
      "SeparationTolerance": 0.01,
      "Reference": [-1.0, 0.0, 0.0],
      "FabricatedMatrix": "gap-2um/fabricated/domain-response-matrix.csv",
      "ThinMatrix": "gap-2um/thin/domain-response-matrix.csv",
      "BasisPoints": "gap-2um/basis-points.csv"
    }
  ]
}
```

All lengths use the mesh coordinate unit of the application config. Matrix and basis
paths are resolved relative to the library file. `CouponDepth` is the implicit extrusion
depth represented by each 2D response matrix and should equal `Model.Lc` from the coupon
simulation. Palace divides longitudinal 3D quadrature weights by this depth. It also
uses the value to transfer a 2D coupon between applications with different
characteristic lengths. `CouponDepth` is required for 3D; a model-level value overrides
the library default. Omitting it preserves the legacy 2D assumption that coupon and
application use the same `Lc`.

Curved coupons (a curvature family) are built on axisymmetric $(r, z)$ meshes
(`Model.Axisymmetric`: the cross-section placed at $r = \rho$ with the metal inside the
circle, `"Convexity": "Convex"`, or outside, `"Concave"`). Their records carry
`"Topology": "CurvedEdge"`, `"Kappa"` $= R / \rho$ and `"Convexity"`, and their response
matrices are full-revolution energies, so `CouponDepth` must be the edge length
$2 \pi \rho$. The straight model of the analogous topology is the $\kappa = 0$ anchor. A
curved feature of curvature $\kappa$ is corrected by a runtime model interpolated in
$\kappa$: the exact coupon at a node, the linear combination of the anchor and the node at
$\kappa = 0.1$ for $\kappa$ at or below $0.1$ (reported unmatched when the family has no
node there) (the first-order correction of straight-like features),
otherwise the cubic Lagrange interpolant on the four nearest nodes, formed on the matrices
(negative weights never reach a patch). A portion of a straight-like feature whose
first-order split fraction (its $\kappa$ over $0.1$, the $\kappa$ of the node the split goes
to) is at or below $10^{-12}$ is treated as straight (the anchor alone): a turn that small
is floating-point round-off on a straight edge. A $\kappa$ beyond the largest node is reported
unmatched, never treated as straight. On an axisymmetric application mesh, every isolated
edge site at $r = \rho$ is such a curved edge with patch weight $2 \pi \rho /$ `CouponDepth`.

Paired-edge models require a positive `Separation`. Palace prefers the closest model
within its nonnegative `SeparationTolerance`. Otherwise it uses the narrowest bracket
formed by lower- and upper-separation entries of the same topology. It combines the two
responses and conductor references with linear convex weights. A
`DifferentConductorGap` bracket cannot mix a legacy one-reference entry with a
two-conductor-state entry. Palace never extrapolates beyond the library range. The
bracket span divided by `MatchingRadius` contributes to `max library distance`, so a
sparse but technically complete bracket can still fail confidence.

`Reference` is the local coupon point whose sampled potential is subtracted from every
contour coefficient. Surface matrices and `Interfaces` are optional as a set, but are
required for corrected participation output.

A version-2 library can give a `DifferentConductorGap` coupon an independent voltage
state for its second conductor:

```json
{
  "Version": 2,
  "MatchingRadius": 2.0,
  "Models": [
    {
      "Name": "different-conductor-gap-2um",
      "Topology": "DifferentConductorGap",
      "Separation": 2.0,
      "SeparationTolerance": 0.01,
      "ConductorReferences": [
        [-3.0, 0.0, 0.0],
        [ 3.0, 0.0, 0.0]
      ],
      "OpenContourPaths": [
        {
          "Indices": [7, 8, 1, 2],
          "StartConductor": 1,
          "EndConductor": 2
        },
        {
          "Indices": [6, 5, 4, 3],
          "StartConductor": 1,
          "EndConductor": 2
        }
      ],
      "FabricatedMatrix": "gap/fabricated/domain-response-matrix.csv",
      "ThinMatrix": "gap/thin/domain-response-matrix.csv",
      "BasisPoints": "gap/basis-points.csv"
    }
  ]
}
```

The two references must be distinct points on conductors A and B in coupon coordinates.
For ``N`` free contour knots, the matrices are ``(N+1)`` by ``(N+1)`` and their
coefficient ordering is

```math
[V(\bm{x}_1)-V_A,\ldots,V(\bm{x}_N)-V_A,V_B-V_A].
```

Generate the last row and column by appending the conforming `TerminalAttributes` coupon
excitation described above after the free contour basis excitations. A version-2 library
may also contain legacy `DifferentConductorGap` entries without `ConductorReferences`,
which retain the original single-reference, contour-only approximation. This permits
version-1 and version-2 model libraries to be combined without rewriting their matrices.

Version 3 records the dielectric layers used when generating the surface-response
matrices:

```json
{
  "Version": 3,
  "Fabrication": {
    "InterfaceLayers": {
      "SA": {"Thickness": 0.002, "Permittivity": 4.0},
      "MS": {"Thickness": 0.002, "Permittivity": 11.45},
      "MA": {"Thickness": 0.002, "Permittivity": 10.0}
    }
  }
}
```

Thickness uses the application mesh coordinate unit, like `MatchingRadius`. Palace
requires an entry for every interface type represented by a version-3 model. The
surface-response matrices already include both layer properties, so every selected
runtime interface is compared with its type's entry. Version-1 and version-2 libraries
remain usable, but Palace warns that their interface properties cannot be verified when
they omit this metadata.

The numbers above are one process's: copy the values from the `Fabrication` block of the
library you use, never from this page. Palace compares a device configuration with its
library ONCE, at load, before the mesh is read (a designer learns every mismatch in the
first seconds, all in one message); only the substrate, which needs the mesh, is compared
after it.

THE RULE. A mismatch is tolerated while its estimated effect on a corrected value stays
within 1 %: inside, one warning lists every mismatching entry with its size and its
estimated effect, and the run goes on; beyond, the run stops with the same list. The stop
has no override: `"Developer": true` does not relax it. The effect of one mismatch is its
factor times its relative size ``|c / l - 1|`` (``c`` the configuration's value, ``l`` the
library's); on one target interface the effects of its own layer's permittivity and
thickness add, and of the substrate the largest one is added (a value is a sum over patches,
each on one substrate); the 1 % applies to that sum. A layer's permittivity and thickness
have the factor 1 on their own type (the error is at most the mismatch: the library-served
share of the value times it). The substrate's permittivity changes the field itself; its
factor was measured on two electrostatic windows of two designs, the DESIGN-C flat window
(Order 3, three terminals, six target interfaces) and the DESIGN-D window C2 (Order 4, one
terminal, five target interfaces, one fixed mesh), the substrate moved by +0.175 % and +1 %
with the library unchanged, as the move of the corrected value minus the move of the raw
value (the largest over the window's values, per unit mismatch): `MA` 0.157 and 0.230,
`MS` 1.858 and 1.795, `SA` 0.102 and 0.019; the larger of the two, rounded up to one
decimal, is used: `MA` 0.3, `MS` 1.9, `SA` 0.2. Alone, a layer may thus differ by 1 % and
the substrate by about 0.5 %; an effect of exactly 1 % (a slip of exactly 1 % written in
decimal) is within the rule.

THE DECISION TABLE AT LOAD. Before the mesh says which domains touch the corrected metal,
every configured material is classed as vacuum (Palace's own test, below), of the substrate
class (not vacuum, and no permittivity component nearer to 1 than to the library's
substrate) or neither, and the message names every material of the last two classes with
its value. With the configured target interfaces:

| Row | When                                                                                                                     | At load                                                                                                                      | After the mesh                                          |
|:--- |:------------------------------------------------------------------------------------------------------------------------ |:---------------------------------------------------------------------------------------------------------------------------- |:------------------------------------------------------- |
| (a) | an `MA` or `SA` target and no vacuum material                                                                            | the run stops: "set the air's permittivity to exactly 1.0"                                                                   | -                                                       |
| (b) | any corrected target (`MA` included) and no material of the substrate class                                              | the run stops: "no configured material can be the library's substrate", naming every material that is neither with its value | -                                                       |
| (c) | materials of the substrate class, none of which passes the rule with the layer mismatches on every target interface      | the run stops (the closest material's row)                                                                                   | -                                                       |
| (d) | some of them pass (they could be the substrate) and some fail                                                            | the failing ones are named with their mismatch; the verdict reads "TOLERATED unless" one of them touches the corrected metal | a failing one next to the corrected metal stops the run |
| (e) | materials that are neither, beside a passing substrate (and a vacuum material when an `MA` or `SA` target is configured) | named; the verdict reads "TOLERATED unless" one of them touches the corrected metal                                          | one next to the corrected metal stops the run           |

Rows (a) and (b) can hold together. Row (b) holds for an `MA` target too: a metal edge with
no substrate is not what the library was built for. A material that is neither is never
judged as a substrate slip: if it is the air, set its permittivity to exactly 1.0; if it is
a dielectric, use a library made for it.

THE AIR MUST BE EXACTLY VACUUM. Palace takes the vacuum side of an `MA` or `SA` interface
only where the material is vacuum: permittivity and permeability 1 (Palace's own test: a
light speed within 1e-6 of 1) and no frequency dependence. Air entered as, say, 1.0006 is
not vacuum: no interface then has a vacuum side, the raw `MA` and `SA` values are zero and
the corrected ones are wrong, with no message from the postprocessing (row (a) stops such a
run). The check inherits a property of Palace's test: it takes the largest light speed of
the principal values, so a material with one principal permittivity of 1 (say
`[1.0, 11.45, 11.45]`) counts as vacuum. Set the air's permittivity to exactly 1.0.

| In the device configuration                                                                    | In the library                                                                     | On a mismatch                                                                                                                                                                     |
|:---------------------------------------------------------------------------------------------- |:---------------------------------------------------------------------------------- |:--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Thickness` of every target `Boundaries.Postprocessing.Dielectric` entry (mesh units)          | `Fabrication.InterfaceLayers.<Type>.Thickness`                                     | THE RULE (was: the run stops at any difference)                                                                                                                                   |
| `Permittivity` of every target `Dielectric` entry                                              | `Fabrication.InterfaceLayers.<Type>.Permittivity`                                  | THE RULE (was: the run stops at any difference)                                                                                                                                   |
| `Domains.Materials` `Permittivity` of the domains next to the corrected metal (after the mesh) | `Fabrication.SubstratePermittivity` (and 1 for vacuum)                             | THE RULE (was: a warning at any size); at load the run stops as the decision table at load says (rows (b) and (c)), else one line names the materials that could be the substrate |
| the largest `EdgeDistances` value of every target entry (mesh units)                           | `MatchingRadius`                                                                   | the run stops (any difference)                                                                                                                                                    |
| a target entry's `Type`                                                                        | an `InterfaceLayers` entry of that type                                            | the run stops                                                                                                                                                                     |
| `Model.L0`                                                                                     | `Fabrication.LengthUnit`, when the library states it (`m`, `cm`, `mm`, `um`, `nm`) | the run stops                                                                                                                                                                     |
| the metal laws of the device                                                                   | a model of a parked law (conductivity, rational impedance)                         | the run stops without `"Developer": true`, every such model named                                                                                                                 |
| `TargetInterfaces`                                                                             | -                                                                                  | the run stops (unchanged, now at load)                                                                                                                                            |
| the boundary law of the metal (`PEC`, `Impedance` with its `Rs` / `Ls` / `Cs`, ...)            | each model's `BoundaryCondition`                                                   | no error: the features have no model (Missing, uncorrected); the warning names the law when the library holds the same geometry under another law                                 |

The library file itself (opened, read, its `Version`, its entries) is read at load by the
reader of the run, so its refusals also come before the mesh. `Fabrication.LengthUnit` may
also be written `µm`, `μm` or `micron` (as `um`); another word stops the run as an unknown
`LengthUnit` word. The load message prints the library's fabricated profile
(`MetalThickness`, `OveretchDepth`, `SidewallAngle`, `TopRoundingRadius`,
`BottomRoundingRadius`); the configuration has no profile to compare
with. A tolerated mismatch is named in the outputs: the flags word `library mismatch tolerated` on every affected row of `surface-participation.csv`, and
`SurfaceResponse.LibraryMismatch` in `palace.json` (`Mismatches` with `Quantity`, `Entry`,
`Config`, `Library`, `Mismatch` and `EstimatedEffect` per type; `EstimatedEffectPerType`;
`Interfaces`); without a mismatch neither is written.

`OpenContourPaths` is required when conductor cuts interrupt the free matching contour.
Each one-based `Indices` list orders a disjoint subset of `BasisPoints` from
`StartConductor` to `EndConductor`; the paths must partition all free contour points.
Their conductor graph must also connect every `ConductorReferences` entry. The coupon
generator emits this metadata automatically. Electrostatics samples the same point
coefficients directly. Maxwell uses a spanning tree of open paths to reconstruct every
conductor voltage relative to conductor 1, then reconstructs the contour knots from
their starting conductor. Additional paths close independent loops and contribute to
the loop-residual diagnostic. No integration segment crosses an omitted metal cut.

Three or more nearby collinear edges use a `ParallelEdgeCluster` entry:

```json
{
  "Name": "cpw-four-edge-cluster",
  "Topology": "ParallelEdgeCluster",
  "EdgeOffsetTolerance": 0.01,
  "Edges": [
    {"Offset": 0.0,  "GapDirection":  1, "Conductor": 1},
    {"Offset": 12.0, "GapDirection": -1, "Conductor": 2},
    {"Offset": 32.0, "GapDirection":  1, "Conductor": 2},
    {"Offset": 44.0, "GapDirection": -1, "Conductor": 3}
  ],
  "ConductorReferences": [
    [0.0, 0.0, 0.0],
    [12.0, 0.0, 0.0],
    [44.0, 0.0, 0.0]
  ],
  "OpenContourPaths": [
    {"Indices": [1, 2], "StartConductor": 1, "EndConductor": 2},
    {"Indices": [3, 4], "StartConductor": 2, "EndConductor": 3}
  ]
}
```

An exact cluster entry is self-contained over its matched longitudinal span. The
library does not also need redundant pair entries for every pair of edges inside
that span; pair coupons are required only on residual spans where exactly two
edges interact.

`Offset` starts at zero and increases along the canonical in-plane cluster axis.
`GapDirection` is the sign of the local metal-to-dielectric direction along that axis.
`Conductor` labels are contiguous and assigned in order of first occurrence. Palace
matches edge count, directions, conductor ownership, and every offset within
`EdgeOffsetTolerance`. In 3D it applies the cluster over each longitudinal span where
the active close-edge set is constant. With ``N`` contour knots and ``C`` conductor
references, response matrices are ``(N+C-1)`` by ``(N+C-1)``.

A localized three-dimensional interaction among nonparallel or endpoint-adjacent edges
uses a `SpatialEdgeCluster` entry:

```json
{
  "Name": "offset-corner-pair",
  "Topology": "SpatialEdgeCluster",
  "EdgePositionTolerance": 0.01,
  "EdgeAngleTolerance": 1.0,
  "Edges": [
    {
      "Point": [0.0, 0.0, 0.0],
      "GapDirection": [0.0, -1.0, 0.0],
      "ProcessNormal": [0.0, 0.0, 1.0],
      "Interval": [0.0, 2.0],
      "Conductor": 1,
      "BoundaryCondition": "PEC"
    },
    {
      "Point": [0.0, 0.0, 0.0],
      "GapDirection": [1.0, 0.0, 0.0],
      "ProcessNormal": [0.0, 0.0, 1.0],
      "Interval": [-2.0, 0.0],
      "Conductor": 1,
      "BoundaryCondition": "PEC"
    },
    {
      "Point": [1.25, -1.25, 0.0],
      "GapDirection": [-1.0, 0.0, 0.0],
      "ProcessNormal": [0.0, 0.0, 1.0],
      "Interval": [-2.0, 0.0],
      "Conductor": 2,
      "BoundaryCondition": "PEC"
    },
    {
      "Point": [1.25, -1.25, 0.0],
      "GapDirection": [0.0, 1.0, 0.0],
      "ProcessNormal": [0.0, 0.0, 1.0],
      "Interval": [0.0, 2.0],
      "Conductor": 2,
      "BoundaryCondition": "PEC"
    }
  ],
  "ConductorReferences": [
    [0.0, 0.0, 0.0],
    [1.25, -1.25, 0.0]
  ]
}
```

`Point`, `GapDirection`, and `ProcessNormal` define each edge in one rigid coupon
frame. The vectors must be orthonormal unit vectors. `Interval` gives the signed portion
of the physical edge, along
``\bm{t}=\text{GapDirection}\mathbin{\times}\text{ProcessNormal}``, replaced by the
spatial coupon. Automatically generated entries can also contain `PlanViewBoundary`, a
canonical integer segment representation of the local conductor mask at resolution
``10^{-9} R``. Palace compares that descriptor after rigidly aligning the edge frames;
it is process-library metadata and is not a user-authored device-mesh input. Each
component's `Segments` describe its complete clipped boundary. The optional
`ContinuationSegments` subset marks artificial coupon-window cuts; all other segments
are physical fabrication boundaries. `MaskRegularization` records the fabrication
policy applied to those classes. The supported version-1 policy tapers and rounds
physical boundaries while keeping continuation cuts vertical.
`BoundaryCondition` uses the same string or object form described below.
`EdgeAngleTolerance` is in degrees. `InterfaceSlot` is an optional nonnegative integer
and defaults to zero. Edges belonging to one physical fabrication layer use the same
slot.

A `SpatialEdgeCluster` entry carrying the identification's canonical `Signature` may list
`LegacyContractAliases`: explicit mappings from a contract-3 signature key (a cluster
signature carrying `Box` + `Context`, the device plan clipped to the support box) to this
model, built under the earlier straight-continuation contract. Each entry gives the aliased
`Key` (the feature's 64-hex hash), the `ContextDigest` (the 64-hex SHA-256 of the signature's
serialized `{"Box", "Context"}`, recorded by the preflight as `SpatialSupport.ContextDigest`)
and a `Reason`; an optional `Context` copy is informative. The matching pass resolves an
alias only for a feature whose hash is exactly the listed key, verifies the feature's context
digest and its claims-only key (`SpatialSupport.ClaimsKey`) against the alias and the model's
`Signature` (a mismatch aborts), places the model in the feature's claims-only canonical frame
and records the match as `Match.LegacyContract` (manifest), `Summary.LegacyContract` /
`Summary.Counts.LegacyContract` (inventory) and `SurfaceResponse.Diagnostics.LegacyContract`
(operator record). An alias is never a fallback for any other key.

Palace forms interaction events from the minimum-distance approach of each pair of
physical edge chains and groups nearby events into local neighborhoods. It matches the
complete edge count using one rigid transformation, a one-to-one edge assignment, and a
bijection between canonical and physical conductor labels. Every point, orientation,
process normal, and boundary law must match within tolerance. It does not
interpolate or extrapolate spatial clusters. A successful model creates one spatial
response patch, trims each declared interval from the straight-edge response, and
suppresses corner or endpoint models inside the replaced neighborhood. A mismatch
omits only that local interaction neighborhood under `Warn`.

For a cross-layer coupon, each `Interfaces` entry also declares the corresponding slot:

```json
"Interfaces": [
  {"Slot": 1, "Type": "SA", "Coupon": 1},
  {"Slot": 2, "Type": "SA", "Coupon": 2}
]
```

Palace globally matches the exact spatial cluster, binds each model slot to the complete
target-interface signature on its physical edges, and maps the slot's coupon output to
those target indices. This permits repeated interface types such as separate L1 and L2
SA outputs without additional correction-specific boundary splitting. Slot-to-signature
matching is one-to-one, and the coupon interface mappings in every slot must cover all
corresponding physical target-interface types. Extra compatible type aliases remain
permitted so one coupon can support different selected subsets. Absent, incomplete,
ambiguous, or geometrically mismatched cross-layer coupons retain the normal
`UnmatchedPolicy` behavior. `Slot` defaults to zero in `Interfaces`, preserving existing
single-group libraries.

A spatial cluster coupon is calibrated on the cluster's claimed edge portions and their
straight continuations to the faces of its box (the bounding box of the model's
`BasisPoints` placed by the patch frame: the claims plus 3R past every claim-cut end
along its edge). Where a translational feature (an isolated edge, a pair, or a parallel
stack) continues one of those claims through the claim cut, its longitudinal cells inside
the box would correct the same surface a second time. At placement the cells of every
translational stretch that continues a cluster's claim are therefore owned by that coupon
inside its box and clipped exactly at the box face: the kept part of a cell is the part
outside every box whose claims its stretch continues (a cell on the continuations of two
coupons is removed once), the patch weight scales by the kept fraction (a cell wholly
inside keeps weight zero and is skipped), and the patch origin moves to the midpoint of
the kept interval. A stretch continues a claim only through its own edge: for a pair or a
parallel stack, whose cells sit on the midline or the first side, each side is judged by
its own edge (a cell on the claimed mesh segment, or the side's edge abutting the claim end
within the signature parameter tolerance along and across the chain), so the side whose edge
the cluster does not claim keeps its cells. Cells of foreign features inside the box keep
their patches (the coupon's twins do not contain that metal; the mismatch is second order).
The response-geometry cache (`PALACE_RESPONSE_GEOMETRY_CACHE`, version 20) stores the
unplaced patches with the provenance this needs, the corner-arm trim records and the
uncovered portions; older caches are refused. The placed cells
are reported under `Diagnostics.ContinuationOwnership` (per cell, per coupon) and the
stretch record `Diagnostics.TranslationalStretchesInsideSpatialSupport` carries the owned
length per record. A stretch that enters a coupon's box on one of its `Chain: true` context
edges without lying wholly inside it is judged
per cell on the cell's inside interval: its cells inside the box are owned, a cell straddling
a box face is re-cut at the face like a continuing cell (the inside part owned, the outside
part kept), a cell outside stays; such stretches are recorded under
`Diagnostics.TranslationalStretchesPartiallyInsideSpatialSupport` (only when present) and
their owned cells carry `PartialStretch: true`; a straddling cell with the box strictly
inside it and the cells of such a stretch on a `Chain: false` piece are recorded and left
untouched.
Two cluster boxes may overlap in their margins only (no claim of either
lies inside the other's claims); the edge length corrected by both coupons there — one
coupon's continuation over the other's claims or over the other's continuation — is
recorded under `Diagnostics.SpatialSupportMarginOverlaps` with a warning and cannot be
removed at placement. A claim inside the other cluster's claims remains an error.

A coupon's trace coupling is defined on the device domain only: its basis points sample the
device field on the coupon contour, so a contour point outside the mesh has no value.
Wherever a metal edge meets an artificial domain cut — a window cut through a chip layout,
a chip outline — obliquely, the coupon cross-sections at the edge end stick out of the cut
by up to R |sin θ| (θ the angle between the edge and the cut's normal). A library-placed
patch any of whose placed coupon points (its model's basis points and conductor references
at the patch origin cross-section and, for a translational cell, at both cell ends moved
10⁻³ R inward, so that a cell ending exactly on the cut stays inside) lies outside the
device mesh is therefore not applied and is recorded as a domain-boundary exclusion under
`Diagnostics.DomainBoundaryExclusions` (per patch: feature, model, cell and portion with
their lengths, the number of points outside, the outside point nearest the mesh), with a
summary line in the log. One containment test — the operator's own element point locator
on every rank, with the found flags reduced over all ranks — decides for the preflight and
the solve alike, so the decision does not depend on the number of ranks or on the point
locator used afterwards. Only the applied patches are then located; a point of an applied
patch (or of an explicitly configured patch) that cannot be located remains an error naming
the patch. The exclusion is for a cut through a placed coupon: a patch whose first
conductor reference at the origin cross-section (the metal-edge point, which lies on a mesh
face for every correctly placed patch) is not located, or none of whose tested points is,
is a misplaced or mis-scaled coupon and is an error naming the patch (0-based, as in the
record), model, point and coordinates; the exclusion must leave at least one applied patch.
The excluded cell length is the surface left uncorrected and is reported in the manifest
`Summary` next to `Missing` for the coverage bound; the matched inventory (`Exact`) is
unchanged and still contains the excluded cells.

Across the AMR cycles of an electrostatic solve the operator is rebuilt on every refined
mesh, but two of its setup terms depend on the models and the device domain only, not on the
mesh, and are cached per process from the first construction on. The derived model matrices
(the unit-scaled fabricated and thin domain matrices, their defect, the fixed-flux transform
and defect, and the per-interface surface sums: a dense eigensolve and products on each
model's basis) are keyed on the model's source files (path, size, write time), its blend
weights, its `ZeroTraceIndices`, its interface mappings and the unit scale factors; a hit
returns the first computation's bits, so every output is identical to a run without the
cache. `PALACE_RESPONSE_DERIVED_CACHE=0` recomputes every hit and aborts unless the
recomputation equals the cached matrices bit for bit. The domain-boundary containment result
is kept with the automatic geometry the solver retains across cycles and reused on a
first-order mesh (h-refinement leaves the domain boundary in place) whose tested patches are
the first construction's; a curved mesh recomputes it, and
`PALACE_RESPONSE_CONTAINMENT_RECHECK=1` recomputes it on every cycle and aborts on any
difference in the classification or in the tested patches. Both act from the second
construction on; the log reports the cache hits and the reuse per construction.

A spatial coupon holds its metal cross-sections on its box faces at the conductor
potentials while the device trace is imposed around them. At solve time, before any energy
of an excitation is formed, the conductor-consistency gate samples the device potential at
every conductor vertex of the coupon's trace mesh on the process plane (the coupon's metal
bottom, which lies on the device's metal sheet) and compares it with the potential at that
conductor's reference point, relative to the patch's trace amplitude floored at 1e-3 of
the excitation's largest potential (so a patch that barely sees the excitation cannot be
excluded on noise; the record marks `FloorApplied`). Real metal reads the conductor
potential exactly; coupon metal where the device has gap (a straight continuation past a
device corner, a mis-keyed or misplaced coupon) reads the gap potential. A patch whose
worst knot exceeds 2 % of the normalization is excluded like a domain-boundary cell (weight
zero). `"ConductorConsistency": {"Exclusion": ...}` sets where: `"PerExcitation"` (the
default) excludes it at the excitation whose own test fails and there only (an eigenmode, a
driven port excitation at one frequency, an electrostatic terminal): every patch is tested
again at every excitation, so an excitation's result does not depend on the order of the
excitations; `"Sticky"` (the rule of results made before this setting existed; a
developer option that needs `"Developer": true`) excludes it at that and every later
excitation and does not test it again. Run-level outputs (the
`ModelCatalog` `PatchWeight`, `Count`, `ClaimLength`, `CellLength`, `RawPortions` and the
electrostatic corrected capacitance matrices) take the patches excluded at one or more
excitations, which are the same on both rules. `surface-response-patches.csv` depends on
the driver: an electrostatic run rewrites it at each exclusion, so it ends with the patches
excluded at one or more terminals at weight zero; an eigenmode run writes it once, at
construction, with the construction weights; a driven run also writes it once, at
construction, with the construction weights (each on both rules).
`"PerExcitation"` adds `ExcludedByExcitation`, `ConstructionPatchWeight`, a log line per
excitation naming the models excluded there and their raw share per interface and Type, and
the `conductor-consistency raw share of W` of each flagged coverage cell. On an eigenmode
run `Source` (and the per-mode line's `source`) is the 0-based mode index m - 1, while the
tables' `source` and `m` columns carry m. An eigenmode's
self-consistent problem is solved once, before the gate. The patch is
recorded under `Diagnostics.ConductorConsistency` of the solve's `palace.json` with the
claimed edge length left uncorrected, next to every tested patch's reading (lengths and
coordinates in the mesh file's units). The solver does not apply the coverage bound: the
consumer of that bound must add `ClaimLength` to the `Missing` and `DomainBoundary`
lengths. The excluded patch's claimed perimeter window (its raw claim by the
domain-boundary rule: a translational cell's own-edge interval, a corner's arm windows, a
spatial cluster's claims with the cell parts and uncovered portions its box removed from
others) is never dropped: at each excitation that excludes it (`"Sticky"`: from the
excluding excitation on), its RAW within-`R` surface
energy is kept in the corrected interface energies like a `Missing` or `DomainBoundary`
portion (fixed trace and fixed flux on the raw field, self-consistent on the corrected
field; the response operator itself is unchanged, weight zero stands) and reported per
feature type in `surface-response-conductor-consistency-energy.csv` beside
`surface-response-uncovered-energy.csv` and `surface-response-domain-boundary-energy.csv`
(`source`, `evaluation`, `type` with a `Total` row, `portions`, `length (m)`, `geometric
cells`, then per target interface `conductorconsistency raw energy[k] (J)` and
`conductorconsistency share[k]`; written only when a patch was excluded), with the portions under
`Diagnostics.ConductorConsistency.RawPortions`. On an electrostatic run the table has rows
at every terminal, and a terminal that excluded nothing (`"Sticky"`: evaluated before the
exclusion) reads zero. On an eigenmode or driven run it has rows only at a mode or a
(frequency, port excitation) at which a patch is excluded (`"PerExcitation"`: whose own
test excluded something; `"Sticky"`: from the first exclusion on): an absent row means that
nothing was excluded there (no zero rows are written). A solve with no exclusion writes nothing
new. On the Maxwell path a postprocessing interface that is not a response target carries
its raw energy in the corrected and fixed-flux columns of `surface-Q-corrected.csv` (the
electrostatic driver's convention; trace closure spread 0, matched edge length fraction and
unmodeled corner neighborhood fraction 0 / 0), and a run with such an interface adds the
column `response target` (1 / 0) to that table; the self-consistent columns stay NaN when
no self-consistent solve was requested. A corner / vertex coupon that an exact spatial cluster drops whole (its basis-point
box overlaps the cluster's: the `SpatialClusterPriority` rule) keeps the part of its arm
windows OUTSIDE every matched cluster's box raw the same way (the part inside is the
cluster coupon's; the corner's own correction outside the box stays missing until the
cluster coupon's box is grown), reported in
`surface-response-spatial-cluster-priority-energy.csv` (the same columns, prefix
`spatialclusterpriority`) with the dropped coupons, their owners and the raw portions under
`Diagnostics.SpatialClusterPriority` of `palace.json` and of the preflight manifest
(written only when a coupon is dropped; the dry run's patch table still lists every built
patch). The identification grows a cluster's support box over such a straddling corner
window (the contract-v3 rule T5, `SpatialSupport.CornerContainment`; a library without the
grown coupon places the ungrown one as before and lists the grown key as a `FallbackPlaced`
requirement), and an electrostatic solve with dropped coupons also writes the DIAGNOSTIC
companion table `surface-response-spatial-cluster-priority-clipped-correction.csv`: one row
per dropped coupon, source and evaluation (0 fixed trace / 1 fixed flux on the raw field / 2
the corrected field) with, per target interface, the coupon's fabricated energy on the device
trace sampled at its own basis points (`fab energy`, never applied), the raw within-R energy
of its whole window (`raw whole energy`) and of the window outside every cluster box (`raw
outside energy`, the add-back per patch), `ratio` = fab / raw whole and `clipped correction` =
(ratio - weight) x raw outside — the proportional estimate of the corner's missing correction
outside the box (`weight` is the coupon's model blend weight, the weight it would carry if
applied, never the ownership zeroing of the priority table's `Weight`); derived columns, listed
with their parents in the table's header comment and
under `Diagnostics.SpatialClusterPriority.ClippedCorrection`, never part of a total (the
Maxwell path writes no such table). Only the plane row is gated (the metal-top rows of a thin device read a few
percent of the amplitude and are recorded only), so a coupon frame whose process plane did
not coincide with the device's metal sheet would be excluded wholesale and recorded. A
conductor without a vertex on the process plane aborts at construction naming the model; a
spatial coupon the gate cannot test (applied collocated, or a trace mesh without any
conductor vertex such as a finite-impedance coupon) is recorded under `UnprobedModels` with
a warning and stays applied. The geometry
preflight has no device trace and cannot evaluate this gate; its manifest says so under
`Summary.ConductorConsistency`.

A three-dimensional spatial-vertex coupon is added to the same library. For example, a
corner model has the form:

```json
{
  "Name": "convex-corner-90deg",
  "Topology": "ConvexCorner",
  "Angle": 90.0,
  "AngleTolerance": 2.0,
  "Reference": [0.0, 0.0, 0.0],
  "FabricatedMatrix": "corner-90/fabricated/domain-response-matrix.csv",
  "ThinMatrix": "corner-90/thin/domain-response-matrix.csv",
  "FabricatedSurfaceMatrix":
    "corner-90/fabricated/surface-response-matrix.csv",
  "ThinSurfaceMatrix": "corner-90/thin/surface-response-matrix.csv",
  "BasisPoints": "corner-90/basis-points.csv",
  "ContourGroups": [16, 16],
  "ZeroTraceIndices": [17, 18, 19],
  "Interfaces": [
    {"Type": "SA", "Coupon": 1},
    {"Type": "MS", "Coupon": 2},
    {"Type": "MA", "Coupon": 3}
  ]
}
```

`Angle` and `AngleTolerance` are in degrees; the angle is between the two incident arm
directions and must lie strictly between zero and 180 degrees. The topology distinguishes
an exterior metal corner from a reentrant corner. `BasisPoints` contains spatial
``(u,v,w)`` coordinates in an orthonormal frame whose first axis follows one oriented
incident arm, whose second axis lies in the fabrication plane, and whose third axis is
the process normal. The other arm lies at the model's `Angle` in this frame.
`ContourGroups` partitions those points into independent closed Maxwell voltage
contours. It is optional for electrostatics and defaults to one contour containing all
basis points. `ZeroTraceIndices` optionally lists one-based contour knots constrained to
the reference-conductor potential by PEC. Palace fixes every listed Maxwell trace to
zero and reconstructs each free contour arc between consecutive PEC knots as its own
chain of line integrals that starts at the patch's conductor anchor, a point on the thin
PEC conductor whose potential the coupon calls zero: the anchor line to the arc's first
free knot, the lines between its free knots, the line to the next PEC knot and a return
line from that knot to the anchor, so that every arc closes a loop for the loop residual.
A PEC knot is never the start of a chain: a knot on the fabricated slab top lies in the
air of the thin device, so its potential there is not the conductor's. A `Reference`
inside the thin PEC footprint (a rounded corner) is the right start even when the anchor
line or part of the contour lies on the conductor, since the tangential electric field on
the PEC sheet is zero and such a segment integrates to exactly zero. Palace creates no
line functional on an arc whose endpoints and interior knots are all PEC constrained.
Every Maxwell contour line between two consecutive ring knots follows the model's trace
mesh: a ring edge whose box corner is a slave vertex of `TraceMesh` (the corner family's
trace basis rule, and the basis Palace constructs for an angle-interpolated corner) is
integrated knot to slave to knot, never as a chord across the box corner; the slave
vertex itself carries no coefficient. The anchor, return and hat lines are straight.
Corner matrices are generated by paired thin and fabrication-resolved 3D coupons and
already represent one complete vertex, so Palace applies them once with no `CouponDepth`
scaling. A spatial model with an explicit `TraceMesh` may also carry
`InteriorTraceCount`: the number of trailing `BasisPoints` in the interior of the matching-
box caps (hats above and below claimed features much smaller than the box, such as narrow
junction leads), on no closed contour and no open path. `ContourGroups` /
`OpenContourPaths` then partition the leading ring knots only; the interior hats are trace
coefficients through the trace mesh (collocated or surface-mortar) in electrostatics. On
the Maxwell path each hat is one more line integral, from the nearest contour knot of its
own cap plane (a knot whose trace is already a line integral from a conductor anchor)
along a line inside the cap plane; a second line from the conductor anchor straight to
the hat gives the `hat residual` of `surface-response-confidence.csv`, information only. A
hat with no contour knot in its own cap plane is refused at configuration.

Rounded-radius interpolation is opt-in at the top level of a version-3 process library:

```json
{
  "CornerRadiusInterpolation": [
    {
      "LowerModel": "convex-corner-r0.25",
      "UpperModel": "convex-corner-r0.75",
      "Qualification": {
        "Method": "HeldOutCoupon",
        "Passed": true,
        "HeldoutRadius": 0.5
      }
    }
  ]
}
```

`LowerModel` and `UpperModel` must name distinct compatible corner models whose positive
radii strictly bracket `HeldoutRadius`. Palace does not infer permission to interpolate
from adjacent models alone. The example
`corner_coupon/qualify_corner_interpolation.py` compares an independent held-out coupon
against the weighted endpoint domain, surface, defect, fixed-trace, and fixed-flux
responses. `combine_process_libraries.py --corner-interpolation-qualification REPORT`
embeds only a passed report whose endpoint models are present in the combined library.

Endpoint and junction coupons use the same spatial basis:

```json
{
  "Name": "four-arm-junction",
  "Topology": "Junction",
  "ArmAngles": [0.0, 90.0, 180.0, 270.0],
  "ArmAngleTolerance": 2.0,
  "Reference": [0.0, 0.0, 0.0],
  "FabricatedMatrix": "junction/fabricated/domain-response-matrix.csv",
  "ThinMatrix": "junction/thin/domain-response-matrix.csv",
  "BasisPoints": "junction/basis-points.csv",
  "ContourGroups": [16, 16]
}
```

Every non-`SpatialEdgeCluster` model may set `BoundaryCondition`; the default is `PEC`.
The recommended object forms are:

```json
{"Type": "PEC"}
{"Type": "Conductivity", "Conductivity": 5.8e7, "Permeability": 1.0,
 "Thickness": 1.0e-7, "External": false}
{"Type": "Impedance", "Rs": 0.0, "Ls": 1.0e-13, "Cs": 0.0}
{"Type": "RationalImpedance",
 "Numerator": [5.0e-8, 0.0],
 "Denominator": [5.0e-20, 1.0e-9, 50.0]}
```

These fields have the same SI units and defaults as the corresponding entries in
`Boundaries`: conductivity in S/m, thickness in m, relative permeability dimensionless,
and surface `Rs`, `Ls`, and `Cs` in ohm/sq, H/sq, and F/sq. Rational numerator and
denominator coefficients are in highest-degree-first order for
``Z_s(s)=N(s)/D(s)``, with ``s`` in rad/s and ``Z_s`` in ohm/sq. Palace removes leading
zeros and a common polynomial scale before comparison. It compares conductivity,
permeability, and effective thickness; all three RLC parameters; or the complete
canonical rational function with a relative tolerance of ``10^{-10}``. Unknown object
keys are rejected.

The legacy strings `PEC`, `Conductivity`, `Impedance`, and `RationalImpedance` remain
accepted. A non-PEC string verifies only the class, not its numerical parameters, and
therefore fails the `boundary-law parameters verified` confidence gate. `PEC` has no
numerical parameters and is fully verified in either form.

Palace selects only a model whose boundary law matches every incident metal arm. A
vertex or parallel-edge neighborhood whose arms have different laws is left unmatched.
A `SpatialEdgeCluster` declares the law separately on every `Edges` entry, permitting an
exact mixed-boundary or mixed-parameter coupon.

An `Endpoint` model omits `ArmAngles`; its first local axis points away from the vertex
along the incident edge, its second local axis points from metal into the local gap, and
its third axis is the process normal. A `Junction` model requires at least three strictly
increasing `ArmAngles` in degrees, beginning with zero. Palace compares the complete
detected arm signature up to cyclic rotation while preserving the handedness fixed by
the process normal. Its first local axis follows the matched zero-degree arm, its second
axis lies in the fabrication plane, and its third axis is the process normal.
`ArmAngleTolerance` is applied independently to every arm. A reflected junction
signature therefore requires its own library entry when it is not rotationally
equivalent to the original one.

Like corner matrices, endpoint and junction matrices represent one complete vertex and
are not scaled by `CouponDepth`. Palace trims every incident arm by ``R`` before
integrating the remaining straight-edge response. Spatial endpoint and junction models
support PEC and non-PEC Maxwell metal. A non-PEC spatial model cannot use
`ZeroTraceIndices`; its voltage reference is the physical vertex because the sheet is
not equipotential. A non-PEC rounded-corner model must instead place
`Reference` on the resolved curved metal surface, since the reconstructed virtual sharp
corner and the fillet center are not physical surface points.

A model may contain more than one interacting edge. This is required when two one-edge
matching regions would overlap, for example when the width between two edges is less
than ``2R`` for matching radius ``R``. Palace rejects overlapping patch contours instead
of adding two independent corrections over the same region. In that case, generate one
coupled coupon whose contour encloses all interacting edges and place it as a single
patch. Independent one-edge coupons remain reusable wherever their patch contours do not
overlap.

The correction is applied matrix-free, while the assembled thin-metal Laplace operator
remains the preconditioner. Prescribed terminal values are included through consistent
right-hand-side elimination. Explicit `Models` and `Patches` placement supports 2D
electrostatic meshes. Automatic `Library` matching supports both 2D and 3D electrostatic
meshes. In 3D, every quadrature patch contributes

```math
\frac{ds}{L_{coupon}}\,
P(s)^T (S_{fabricated} - S_{thin}) P(s),
```

where ``L_{coupon}`` is `CouponDepth`.

Palace reports every 3D corner, endpoint, or junction for which no vertex model matched.
It integrates the straight-edge response through an unmatched neighborhood so that the
complete thin core is still replaced consistently. This fallback is not a corner model.
The reported unmodeled vertex-neighborhood fraction excludes successfully matched
spatial-vertex neighborhoods.

Palace solves both the original thin-metal system and the response-corrected system.
The standard saved fields, terminal matrices, `domain-E.csv`, `surface-Q.csv`, and AMR
indicator retain the original thin-metal solution. Enabling response correction
therefore does not change the historical raw result or mesh-refinement sequence.

Three participations of one interface can be printed, and they are different quantities.
The raw `p` of `surface-Q.csv` is the interface energy of the thin-metal field over the
electric energy of the model (with the lumped port capacitances). The participation that an
adaptive driven sweep with `"AdaptiveCircuitSynthesis"` prints for each synthesized
eigenvector (and its matrix `rom-interface-<idx>-C.csv`, see
[circuit extraction](features/circuit_extraction.md)) has the same numerator as the raw `p`
for an interface entry without the keys of this correction and a frequency-independent
material without PML, over the electric energy of the synthesized circuit (every capacitive
boundary term). Neither is a corrected participation: the corrected `p_surf` of
`surface-Q-corrected.csv` and the corrected values of `surface-participation.csv` replace
the near-edge raw energy by the library's, so they differ from both by design. For an entry
with `"EdgeDistances"`, `"FluxRecovery"`, `"Ownership"`, `"OwnershipQuadratureOrder"` or
`"Region"`, the synthesized matrix is the plain energy of the entry's attributes (the
electric field, the default quadrature, no ownership, region or recovered-flux weights), so
it equals the raw energy of `surface-Q.csv` only without `"FluxRecovery"`, `"Ownership"`,
`"OwnershipQuadratureOrder"` or `"Region"` (`"EdgeDistances"` alone leaves it plain).

When the models provide `FabricatedSurfaceMatrix`, `ThinSurfaceMatrix`, and `Interfaces`,
Palace additionally writes `surface-Q-corrected.csv`. This file contains the raw and
corrected total electric energies and, for every configured interface, both raw and
corrected surface energies, participation ratios, and quality factors. The raw columns
are the same quantities reported by the standard output. The corrected interface energy
replaces the complete thin coupon patch:

```math
\mathcal{E}^{surf}_{corr}
= \mathcal{E}^{surf}_{thin,outside\ coupon}
+ \bm{a}^T Q^{surf}_{fabricated,total} \bm{a},
```

where Palace uses the largest configured `EdgeDistances` value as ``R``. Each target
interface therefore requires an edge source and `EdgeDistances` containing the coupon
matching radius. The corrected total electric energy adds the matched
fabricated-minus-thin domain-response defect. Which coupon matrices act: the fixed-trace
interface energies use the FABRICATED surface matrices only (the device's own within-``R``
thin energy is dropped, not cancelled); the thin coupon enters through its DOMAIN matrix
alone — the fixed-trace domain correction ``1/2 a^T (Q^{dom}_{fabricated} - Q^{dom}_{thin})
a``, the self-consistent operator ``K + P^T (Q^{dom}_{fabricated} - Q^{dom}_{thin}) P`` and
the fixed-flux transform, which is built from the two domain matrices (the fixed-flux
interface energy is the fabricated surface matrix evaluated on the fixed-flux trace). The
thin surface matrices do not enter any reported energy.

For equipotential terminal excitations, a response correction also writes
`terminal-C-corrected.csv`, `terminal-Cm-corrected.csv`, and `terminal-Cinv-corrected.csv`
(the layouts of `terminal-C.csv`, `terminal-Cm.csv`, and `terminal-Cinv.csv`, which stay the
raw thin-metal result), each with a `fixed-trace` column group and a `corrected` column
group. The fixed-trace capacitance is the raw bilinear form plus the bilinear fixed-trace
domain defect of the applied patches,

```math
C^{ft}_{ij} = V_j^T M V_i + V_j^T P^T W (Q^{dom}_{fabricated} - Q^{dom}_{thin}) P V_i,
```

so that its diagonal is the fixed-trace energy of `surface-Q-corrected.csv`,
``C^{ft}_{ii} = C_{ii} \, \mathcal{E}^{ft} / \mathcal{E}^{raw}``; the off-diagonals use the
same form and the matrix is symmetric. The patch weights ``W`` are the final weights of
the run (zero for an excluded or `DomainBoundary` cell), so that the matrix is symmetric;
because the conductor-consistency gate can exclude a patch while a later terminal is being
solved, the energy identity holds for every terminal when no patch is excluded after the
first terminal (always for a single terminal), otherwise only for the terminals solved
after the last exclusion. Every model enters in its fixed-trace form whatever its
`TranslationalDomainCorrection`. The `corrected` columns evaluate the same fixed-trace
form on the self-consistent corrected fields; under `TranslationalDomainCorrection:
"FixedTrace"` this is the capacitance of the corrected operator, under `"FixedFlux"` or
`"Disabled"` the corrected fields solve a different domain coupling and the columns are
the fixed-trace form of those fields. They are `nan` unless every terminal's corrected
solve was accepted (converged and positive definite; `PostprocessOnly` never evaluates
them). Conversely, `CorrectionMode: "SelfConsistent"` writes the `fixed-trace` columns as
`nan` (no fixed-trace evaluation of the raw fields, as in `surface-Q-corrected.csv`). No
fixed-flux capacitance is written: the fixed-flux energy mixes a fixed-flux fabricated
response with a fixed-potential thin response and is not the energy of a fixed-potential
ensemble, so ``C \, \mathcal{E}^{ff} / \mathcal{E}^{raw}`` is not a capacitance. The
fixed-trace matrix (and the self-consistent one, or `null`) is also recorded in
`palace.json` under `SurfaceResponse.TerminalCapacitance` with the terminal `Indices`. The
evaluation of these matrices applies the trace operators, so the diagnostic counters
`SurfaceResponse.TraceForwardCalls` and `TraceTransposeCalls` of `palace.json` include one
forward and one transpose application per terminal per available matrix.

Electrostatic correction also writes `surface-response-model-energy.csv`. Numeric
`evaluation` codes 0, 1, and 2 denote raw-field fixed-trace, raw-field fixed-flux, and
self-consistent corrected-field evaluations. Each row reports additive domain correction
and fabricated interface energy for one runtime model. Model index, source-library name,
topology, basis size, patch count, and patch weight are recorded in
`palace.json` under `SurfaceResponse.ModelCatalog`. Summing model rows reproduces the
aggregate coupon response and makes straight, corner, and spatial over-correction
observable without rerunning filtered libraries. Electrostatic runs also write
`surface-response-patches.csv` with each patch origin, frame, model index, and weight. With
`"PatchEnergy": true` in `ResponseCorrection` (default `false`; every other output is
unchanged), electrostatic runs also write `surface-response-patch-energy.csv`: one row
per applied patch, source and `evaluation` (the codes above) with the patch's `model`,
`feature` (the identification's feature id, -1 for an explicit patch), gate-updated
`weight`, longitudinal `cell begin` / `cell end` (offsets along the patch's AxisW, m;
both zero for a single cross-section), `origin` (m), `domain correction (J)` and
`fabricated surface energy[k] (J)` per target interface — for every model kind (isolated
edges, corners, curved nodes, stacks, spatial clusters). `patch` is the 1-based placed
patch index of `surface-response-traces.csv` (the preflight dry run's 0-based `Patch`
plus one). The rows of one source, evaluation and model sum to that model's row of
`surface-response-model-energy.csv` to roundoff, and their count and weight sum to its
`patch count` and `patch weight`; a patch excluded by the conductor-consistency gate
keeps its row with weight 0. The same option on a three-dimensional driven or eigenmode
run (not boundary mode, not a two-dimensional mesh) writes the Maxwell path's
`surface-response-patches.csv` (at construction),
`surface-response-patch-energy.csv` (the electrostatic columns as a strict prefix, `source`
= the excitation on a driven solve / the mode on an eigenmode solve, then `f (GHz)` / `m`
and `exc`, then the patch's `max loop residual`, its `loop share`, `loop fallback` and
`loop weight (J)` of the least-squares lift described below), `surface-response-traces.csv` (the
spatial patches' complex trace coefficients: the electrostatic columns with `value (V)` the
real part, then `value imag (V)`, `f (GHz)` / `m`, `exc`) and
`surface-response-patch-loops.csv` (`source`, `patch`, `model`, `path`, `kind` 0 = a contour
loop / 1 = a cap-interior hat loop, `loop residual` = |sum of the loop's line integrals and
traces| / sum of their magnitudes, `loop scale (V)`, the keys; the maximum over the contour
loops is the `max path loop residual` of the confidence gate). On both paths the option
also writes `surface-response-model-raw-energy.csv` (`source`, `evaluation` 0, `label` = a
`+`-joined `m<idx>` set of the models whose applied patches claim a perimeter piece, or
`unclaimed`, then `raw energy[k] (J)` per postprocessing interface: the raw field's
within-`R` energy partitioned exactly over the applied patches' claims, the labels and
`unclaimed` summing to the within-`R` energy) and `surface-response-model-raw-groups.csv`
(`label`, `model`, `patches`, `weight length (m)`).

The per-patch tables can be kept out of the top level of `Problem.Output` (a
tool that collects the top-level CSV / JSON files of the output directory, such as a run
service that uploads them, then leaves them out). `"Diagnostics": {"Directory": "<name>"}`
in `ResponseCorrection` / `SurfaceResponseCorrection` (one directory name of letters,
digits, `_`, `-` and `.`, not starting with `.`, `-` or `iteration`; absent by default)
writes `surface-response-patches.csv`, `surface-response-patch-energy.csv`,
`surface-response-traces.csv` and `surface-response-patch-loops.csv` into
`<Output>/<name>/` with the same names and bytes; every other table (the corrected,
confidence, model, class-energy and terminal tables) and `palace.json` stay at the top level,
unchanged. Under adaptive mesh refinement each `iterationNN/` folder holds its own
`<name>/` (the final iteration's is `<Output>/<name>/`). `"ConductorConsistencyRecords":
"Directory"` (the default since schema 4-6-0) writes the `Records` array of
`SurfaceResponse.Diagnostics.ConductorConsistency` (one entry per tested patch and
excitation, the bulk of `palace.json` on a full chip) not into `palace.json` but into
`<Output>/<name>/surface-response-conductor-consistency-records.json`, or, without
`Directory`, `<Output>/conductor-consistency/surface-response-conductor-consistency-records.json`
(each `iterationNN/` folder holds its own), a JSON document with the array at the same key
path and in the same text; `palace.json` then lacks only that member (`TestedPatches`, the
record count, and the gate's summary stay). `"Metadata"` keeps the array in `palace.json`
(the default before). The preflight's
patch list stays beside its manifest. How large `palace.json` gets: on a full design the
conductor-consistency `Records` are nearly all of it (measured on one corrected eigenmode
run of a full chip at element order 4: 362.7 of 363.4 MB, 99.8 %, were
`SurfaceResponse.Diagnostics.ConductorConsistency.Records`); a service that stores
`palace.json` as run metadata may refuse a file that large. `"Diagnostics": {"Directory":
"records"}` puts that array into
`<Output>/records/surface-response-conductor-consistency-records.json` and leaves the rest
of `palace.json` as it was. `Diagnostics.Directory` names a sub-directory of
`Problem.Output`; it is not `Solver.Electrostatic.ResponseArchive.Directory`, which is the
path of the field archive (relative to the working directory of the process).

Two placement rules of the corner class (`SURFACE-RESPONSE-IDENTIFICATION.md`
section (e)): at a matched corner whose arms are not perpendicular, the second arm's
straight cells begin where that arm exits the corner coupon's matching square, at
`R / max(|cos t|, |sin t|)` from the vertex (t the corner angle) instead of `R` — that
stretch was modelled twice; at 90 degrees nothing changes — recorded per corner under
`Diagnostics.CornerArmTrim` of the preflight manifest and of `palace.json`; and a feature
the library has no model for (`Missing`) keeps its RAW within-`R` surface energy in the
corrected interface energies (fixed trace and fixed flux on the raw field, self-consistent
on the corrected field) instead of losing it with the modelled perimeter's within-`R`
energy. That share is reported per feature type in
`surface-response-uncovered-energy.csv`: `source`, `evaluation` 0 / 1 / 2 as above, `type`
with a `Total` row, `portions`, `length (m)`, `clipped by spatial support (m)`, then per
target interface `uncovered raw energy[k] (J)` and the share of the evaluation's corrected
interface energy `uncovered share[k]`; written only when something is uncovered, with the
portions under `Diagnostics.Uncovered`. The part of an uncovered portion inside a matched
spatial cluster's support box is removed at placement (the cluster coupon models its whole
box, so that energy would be counted twice): the removed length per feature and per
cluster is recorded under `Diagnostics.Uncovered.ClippedBySpatialSupport` and in the CSV
column above; without a matched cluster nothing changes. Trimmed corners whose coupon is
then not applied (domain boundary, vertex ownership) are counted under
`Diagnostics.CornerArmTrim.ExcludedCoupons` (their trimmed stretch is modelled by nothing).
The same rule in the other direction: a matched ROUNDED corner's claim runs
`R` along each arm from the fillet's tangent point, `t_d = r / tan(t / 2)` beyond the
square exit, so its arm cells (or an unmatched neighbour's uncovered portion) beginning at
the claim end are extended back to the exit — the stretch was modelled by nothing — and
recorded per corner under `Diagnostics.CornerArmExtension` (`Summary.CornerArmExtension`;
a stretch with no cell or portion to extend is counted in `UnhostedLength` with a warning;
a virtual corner on a natural truncation plane exits at the mirror arm trim's `s_half`,
flagged `HalfByMirror`); sharp corners are unchanged.
The single-transmon plotting helper can overlay these assignments on the chip-plane metal mesh:

```text
python3 examples/transmon/plot_surface_response_assignments.py \
  --mesh mesh/transmon_surface_electrostatic.msh \
  --patches postpro/surface-response-patches.csv \
  --metadata postpro/palace.json \
  --output postpro/surface-response-assignment.png \
  --gmsh /path/to/gmsh
```

`EdgeExcludeAttributes` may be used to remove perimeter segments that lie on artificial
boundaries, such as the front and back faces of an extruded geometry. `EdgeExcludeSegments`
lists explicit segments `[x0, y0, z0, x1, y1, z1]` (mesh length units) whose coincident
perimeter segments are removed as well (both ends and the midpoint within
`EdgeExcludeSegmentTolerance`, by default 1e-3 of the smallest matching radius): a spatial
coupon built from the device plan lists its foreign device edges here so that the
within-radius edge energy covers its own edges only. A listed segment that is a chord of an
arc the mesh resolves as the true arc carries its chord's sagitta in
`EdgeExcludeSegmentSagittas` (one entry per listed segment, mesh length units, default 0):
the coincidence test against that segment uses the tolerance plus the sagitta, since a
perimeter point on the arc lies up to the sagitta off its chord. The perimeter length
actually removed, the listed length and the kept perimeter length containing the listed
chains' end points (at most one kept segment per listed end: a listed end falling inside a
perimeter segment keeps that segment whole), with the number of removed runs and of listed
chains, are recorded per interface in `palace.json`
(`SurfaceResponse.Diagnostics.EdgeExclusion`). In 3D, the
perimeter is represented by straight segments joining the endpoints of the selected
surface mesh edges; curved high-order edges are therefore approximated by their
piecewise-linear mesh geometry.

### Maxwell response correction

Driven, eigenmode, and two-dimensional boundary-mode simulations can apply the same
fabrication-process library to a complex Maxwell field:

```json
"Solver": {
  "SurfaceResponseCorrection": {
    "Library": "process-library.json",
    "TargetInterfaces": [1, 2, 3],
    "UnmatchedPolicy": "Error"
  }
}
```

The standard `surface-Q.csv`, saved fields, error indicator, and AMR sequence remain the
raw thin-metal result. `surface-Q-corrected.csv` is an additional long-form table
containing raw and fixed-trace (`corrected`) normalization energies, interface energies,
participations, and quality factors for each frequency and excitation, eigenmode, or
boundary mode; with the developer switch it also holds the fixed-flux and, when
available, self-consistent columns (the parked values: 8 of its columns, and the 3
self-consistent columns of `surface-response-confidence.csv`, 6 for eigenmode). The
values are computed in both cases; only the columns are left out. The same
`CorrectionMode` semantics apply as for electrostatics, with the same default
`PostprocessOnly` and the same developer switch. `PostprocessOnly` avoids corrected KSP,
PROM, and eigenmode solves; `SelfConsistent` skips raw-field fixed-trace/fixed-flux
evaluation; `Both` computes all correction families available to the problem type. The
two-dimensional boundary-mode correction is a developer option (it needs
`"Developer": true`). Boundary mode has no self-consistent corrected eigensolver: it accepts
`PostprocessOnly` and `Both`, where `Both` means all available boundary-mode correction
paths, and rejects `SelfConsistent`.

In 3D, Palace maps the selected coupon contour into the plane transverse to the physical
edge at every longitudinal edge quadrature point. A corner coupon instead maps its full
spatial basis at one vertex. In a 2D boundary-mode solve, each detected cross-section
edge receives one planar coupon patch. Palace reconstructs each complex
quasi-electrostatic contour voltage using finite-element Nedelec line integrals. The
first knot of every closed contour is referenced to an automatically placed point on the
metal:

```math
a_i = -\int_{\bm{x}_{metal}}^{\bm{x}_i} \bm{E}\cdot d\bm{l}.
```

For PEC, an isolated-edge or gap anchor lies one matching radius inside the metal, and a
same-conductor strip anchor lies inside the strip. For a conductivity, impedance, or
rational-impedance boundary, the anchor is the local physical metal-surface point because
the tangential electric field need not vanish inside a finite-impedance sheet model.
Palace obtains the remaining coefficients by integrating around the coupon contour.
Fixing this reference is essential: contour differences alone leave an arbitrary
constant which changes the coupon response. The complex coefficients are evaluated with
Hermitian domain- and surface-response quadratic forms, time-averaged as every energy of
a frequency-domain solution in *Palace* (one half of the Hermitian form of the complex
peak phasors, since version 0.20.0): the corrected energies, the raw interface energies
and the normalization energy share this convention, so the participations are ratios of
like quantities. The library's coupon responses are static, real-field responses and
are stored unchanged; the time average is applied where they meet the complex traces.

The corrected interface energy keeps the resolved raw energy outside the matching radius
and replaces the complete thin core with the fabricated coupon response. The
normalization energy receives the corresponding fabricated-minus-thin domain-response
defect. A feature the library has no model for (`Missing` under `UnmatchedPolicy` `Warn`)
keeps its RAW within-`R` surface energy in the corrected interface energies exactly as on
the electrostatic path (fixed trace and fixed flux on the raw field, self-consistent on
the corrected field); that share is reported per feature type in the Maxwell
`surface-response-uncovered-energy.csv`, the electrostatic table's columns with the mode
`m` (or `f (GHz)` for a driven solve) and `exc` in place of `source`, written only when
something is uncovered and recorded under `Diagnostics.Uncovered` of `palace.json`. With
`"Diagnostics": {"UncoveredFeatureEnergy": true}` (off by default; Maxwell drivers only,
refused on the electrostatic path) the same raw within-`R` energy is also written per FEATURE
to `surface-response-uncovered-feature-energy.csv`: rows `m` (or `f (GHz)`), `exc`, `type`
(the feature type of the uncovered table), `features` (the identification feature id whose
uncovered portions hold the nearest perimeter foot; where portions of several features of
one type cover the same perimeter piece, their ids joined by `+`), `portions`, `length (m)`
and the bounding box `x min (m)` .. `z max (m)` of those portions, then `uncovered raw
energy[k] (J)` per target interface, raw field only (the energies of the uncovered table's
`evaluation` 0 and 1 rows). Per mode, type and interface the rows sum to the uncovered
table's row up to the quadrature round-off; the feature id is the one of the requirements
manifest (`--surface-response-preflight`) of the same configuration, so a feature row maps
to its key (`Hash`). The partition costs one quadrature pass per target interface and
measurement and keeps only the uncovered portions (already held for the uncovered table)
and one reduced vector per measurement; every other output is unchanged. The
Maxwell correction also writes `surface-response-model-energy.csv`:
the electrostatic driver's column set exactly and in order as a strict prefix — `source`,
`evaluation`, `model`, `patch count`, `patch weight`, `domain correction (J)` and
`fabricated surface energy[k] (J)` for every postprocessing interface (0 for an interface
that is not a target) — followed by the Maxwell key columns `f (GHz)` (or `m`) and `exc`:
the rows of every frequency or mode accumulate in the one file, so a reader keys them by
those columns, not by `source` alone; `source` is the excitation
index of a driven solve and the mode index of an eigenmode or boundary-mode solve. The rows
and codes are the electrostatic ones: per solve, every runtime model at `evaluation` 0
(fixed trace) and 1 (fixed flux) on the raw field, then every model at `evaluation` 2 on
the self-consistent corrected field when `CorrectionMode` produces one (its `domain
correction` is the fixed-trace defect the self-consistent normalization carries, which is
the electrostatic driver's `evaluation` 2 row under the default
`TranslationalDomainCorrection` `FixedTrace`, and its energies are the fixed-trace ones). A
model's row is the sum over its applied patches of
the same per-patch terms that make the interface totals, so the rows of one evaluation sum
to the coupon term of `surface-Q-corrected.csv` to roundoff, and `palace.json`'s
`SurfaceResponse.ModelCatalog` names the model indices as on the electrostatic path. Every
3D target interface must therefore enable `AutomaticEdges`; every 2D
boundary-mode target must specify `EdgeAttributes` and `EdgeFrameNormal`. In both cases,
`EdgeDistances` must include the library `MatchingRadius`.

The Maxwell implementation supports:

  - a two-dimensional boundary-mode or three-dimensional driven/eigenmode simulation,
  - PEC, conductivity, impedance, or rational-impedance metal on isolated or parallel
    target edges, with a compatible boundary law in the coupon library,
  - any number of independent planar fabrication layers,
  - planar isolated-, paired-edge, or `ParallelEdgeCluster` coupon matches in 2D, or
  - isolated edges, paired edges, or longitudinal `ParallelEdgeCluster` spans in 3D,
    with optional spatial corner (exact coupons and the corner family's trace-basis and
    angle-interpolated models alike), endpoint, junction, and exact `SpatialEdgeCluster`
    coupons.

The paired-edge topology and conductor ownership are inferred without additional user
boundary splitting. In 2D boundary-mode meshes, Palace identifies PEC and
finite-impedance conductors from connected metal-boundary components, so disconnected
CPW grounds may share one boundary attribute without producing an anchor path through
the omitted metal.
`SameConductorGap`, `SameConductorStrip`, and
`DifferentConductorGap` library entries use the same separation matching as the
electrostatic path. Locally connected corner arms are handled by the matching corner
model or the unmodeled-corner fallback. Nonparallel close edges can use an exact
`SpatialEdgeCluster`; clusters without an exact library signature, interacting
cross-layer neighborhoods without an exact multi-slot library signature, and unbracketed
library separations follow `UnmatchedPolicy`. Non-PEC spatial-vertex models must declare
a compatible `BoundaryCondition` and cannot specify `ZeroTraceIndices`, because their
contour traces are not constrained by PEC. Object-form metadata verifies the numerical
boundary law against the simulation. Palace does not interpolate coupon matrices over
frequency, so a frequency-dependent non-PEC coupon must still be calibrated and
validated over its intended frequency range. Explicit `Models` or `Patches` are not
supported by the Maxwell path.

Before a field solve, the same production geometry classifier can audit process-library
coverage:

```text
palace --surface-response-preflight config.json
```

This loads, preprocesses, partitions, and applies a priori refinement to the solve mesh,
but does not assemble a Maxwell operator or solve a field problem. It writes
`surface-response-requirements.json` under `Problem.Output`. The deterministic manifest
aggregates equivalent neighborhoods and reports their topology, interface slots, metal
boundary law, count, total edge length, geometric signature, and exact, interpolated, or
missing library selection. Its `Complete` field is true only when no requirement is
missing. During preflight only, `UnmatchedPolicy: "Error"` is treated as `"Warn"` so all
missing requirements can be reported in one pass; a `PreflightOnly` run with
`"UnmatchedPolicy": "Error"` and missing requirements then builds no resolution census (a
solve-form run stops there) and says so in one line: `"Warn"` gives it.

The same preflight can be requested from the configuration, for front ends that start
Palace without command-line options (a cluster run service runs `palace config.json`):
`"PreflightOnly": true` in `Solver.SurfaceResponseCorrection` (Maxwell) or in
`Solver.Electrostatic.ResponseCorrection` (electrostatic; the block of the configured
`Problem.Type` is read) runs exactly the code path of `--surface-response-preflight`, with
the same exit status and the same outputs except that the resolved configuration records
the key; the log says in one line that no field solve is run. Remove the key (default
`false`) to solve. The key requires `Library`, and like the option it cannot be combined
with `--mesh-statistics`.

**Impedance metals: the measuring-only mode (a developer option).** Library models are perfect
conductor coupons of one fabricated film, so a device metal with an `Impedance`,
`Conductivity` or `RationalImpedance` boundary law matches no model and stays raw (its
features are `Missing`) unless the rule below serves it. `"ImpedanceMetalRule": "Record"`
(with `"Developer": true`) in `Solver.SurfaceResponseCorrection`
(three-dimensional driven or eigenmode runs, `PatchConstruction` `"Features"`) measures what
serving such metals would give, without changing any value of record: every corrected value,
table and `palace.json` block of record is computed and written exactly as with `"Off"`.
Beside them a CANDIDATE is written, marked `CANDIDATE: NOT OF RECORD`:
`surface-response-impedance-candidate.csv` (per mode or frequency and interface: the
participation of record, the coverage status the record printed for it, and the
candidate's), `surface-response-impedance-features.csv` (per
candidate feature: device law, law status, both key hashes, written `sha256:<digits>`) and
`surface-response-impedance-law.csv` (per corrected patch and source: the on-metal law reading
L of the conductor-consistency probes) and the candidate's conductor-consistency records
`surface-response-impedance-conductor-consistency-records.json`, always in the diagnostics
directory (`Diagnostics.Directory`, or `impedance-rule-candidate` when it is unset), and the
`palace.json` block `SurfaceResponse.ImpedanceRuleCandidate` (including the measured setup
cost); a preflight writes `surface-response-impedance-candidate-requirements.json` when the
rule acts on a feature (a substitution or a refusal). The candidate
treats a metal as the library's film iff it is a perfect conductor or a purely inductive
`Impedance` sheet (`Rs` = 0 and `Cs` = 0, any `Ls`), an assumption printed on every run; other
laws are not served (one line names each). `"ImpedanceMetalFilmOverrides"` (a developer
option) `[{"Attributes": [...], "Serve": true | false}]` serves or un-serves an attribute
whatever its law; every
override is printed and a served non-inductive law is named on every candidate row. Law
statuses: `PEC`, `SUBSTITUTED`, `EXACT` (a verified library model of the device law matches),
`MIXED-LAW` (film metals of different laws on different conductors), `LAW-JOINT` (a law change
along one conductor or a corner at one: `Missing`), `NOT-DECLARED`, `SERVED-BY-OVERRIDE`,
`NOT-SERVED-BY-OVERRIDE`. The candidate is postprocessing-only (no self-consistent candidate,
no magnetic term); two-dimensional boundary-mode runs, `PatchConstruction` `"Legacy"` and
electrostatic runs are not served. The candidate is always a second operator built beside
the operator of record (its setup time and memory are printed); when the rule acts on no
feature (nothing substituted, nothing refused) it is a twin of the operator of record, and
every measurement checks that the candidate equals the record cell for cell (a mismatch
ends the run with an error). `"Record"` runs
only with `Coverage.Policy` `"Warn"`: with `"MarkNotApplied"` (set by the key or by
default) it is refused at load, since the candidate tables would print values for cells
the tables of record withhold.

**Impedance metals: Ls sheets served by default.** `"ImpedanceMetalRule": "Apply"` is the
default of `Solver.SurfaceResponseCorrection` (`"Off"` stays allowed; the electrostatic
block's default stays `"Off"`). Served at or below `9e-14` H/sq; validated at the designers'
`4.5e-14` H/sq in driven and eigenmode runs, cracked and uncracked: on the benchmark's Ls
cases serving the sheet by the perfect-conductor models adds at most 0.10 % in driven runs
on two coupons and 0.06 % on the graded cells in eigenmode on one window. Every run with an
`Impedance` boundary prints this regime in one line
(`Impedance-metal rule (APPLY): regime: ...`); a run
without one has nothing to serve and runs exactly as `"Off"` (no line, no record, no file).
On the same runs as `"Record"`, the operator of record itself treats a perfect
conductor and a purely inductive `Impedance` sheet (`Rs` = 0, `Cs` = 0, 0 < `Ls` <=
`"ImpedanceMetalMaxInductance"`, cracked or not) as the library's film: its features are
identified, keyed, matched and placed as a perfect conductor's and corrected by the
perfect-conductor models, while the solve keeps the impedance law. No candidate is built
and no law reading is taken. One printed line names what was treated as metal, each sheet's
form and the `Ls` values met: an uncracked sheet is one sheet of total `Ls` (each boundary
element carries `1/Ls` once); a cracked sheet (`"Crack": true`) is two faces of `Ls` each; the
deprecated global crack key splits it into two faces of `2 Ls` each. The range check
compares the CONFIGURED `Ls` (the number of the `Impedance` boundary) with
`"ImpedanceMetalMaxInductance"` (H/sq; default `9e-14`, twice the common design value
`4.5e-14`, the validated bound; a smaller value is a stricter bound, a larger one a developer
option) in every form, inclusive: a sheet at exactly the bound is served. On a run with an
`Impedance` boundary, a sheet above it is not served by the perfect-conductor models
(`ABOVE-RANGE`), nor is a sheet with `Rs` or `Cs` or a metal of another law: its values stay
raw unless the library holds a model of its own law (law status `EXACT`: corrected by that
model), one line names it with the bound and the validated range, and `UnmatchedPolicy`
decides for its unmatched features as for any `Missing` feature (`"Error"` stops the run
naming the features; `"Warn"`, the default, runs on). A run without an `Impedance` boundary
(a `Conductivity` metal alone) has nothing for the rule: no line and no flags word; its metal
is named by the law-caused warning, as under `"Off"`. An `Impedance` boundary with `Rs`, `Ls`
and `Cs`
all 0 is no sheet (not served, named; the solve refuses it). In `surface-participation.csv`
every row with a value of a run that served a sheet carries the information word
`Ls sheet served as PEC`, and of a run with an `Impedance` boundary and a feature on a metal
the rule does not serve the flags word `metal law not served: raw there` (its summary reads
`DO-NOT-USE`; a Type's value sums every feature
of the run; a box row is flagged likewise). The other
tables of record keep their columns and status words; `palace.json`
`SurfaceResponse.ImpedanceMetalRule` records the mode, the printed lines, the bound, the `Ls`
met, the law-status counts and the count of the features on impedance sheets:
`ImpedanceSheetFeatures` (n: the features whose device law is an `Impedance` sheet, served
or not), `SubstitutedImpedanceFeatures` (s: those whose law status serves the sheet),
`ServedImpedanceFeatures` (k: those of s corrected by a perfect-conductor model, matched and
placed), `MissingImpedanceFeatures` (m = s - k: no model, Missing as for a perfect
conductor) and `ServedImpedanceLength` (the k features' length in metres). The run prints
"k of n feature(s) on impedance sheets are corrected by perfect-conductor models (m Missing,
as for a perfect conductor)", and its coverage banner adds that line when k > 0; and
`surface-response-impedance-rule-features.csv` (per feature: device law, law status, both key
hashes (`sha256:<digits>`), the model that corrects it or `-`) is written in the diagnostics directory
(`Diagnostics.Directory`, or `impedance-rule` when it is unset). A preflight's manifest of
record is the served identification, with an `ImpedanceMetalRule` block. Under `"Apply"` an
override (a developer option) may un-serve any metal and may serve only what the rule
serves by default (any
other `Serve` true is refused before the solve). `"Apply"` runs under either coverage policy
(it prints no candidate value). Electrostatic runs solve no impedance boundary: there an
explicit `"Apply"` serves nothing (one line; every value as with `"Off"`); two-dimensional
boundary-mode runs and `PatchConstruction` `"Legacy"` have no seam (one line; as `"Off"`).

Exit status of a preflight: `0` when it completed; `3` when it wrote its manifest and patch
dry run (3D) in full and then ended because `GeometryFailurePolicy` is `FailClosed` (the
preflight's default) and geometry fallbacks were recorded: the last log line names their
count and classes and the files written (see `Identification.Diagnostics.GeometryFallbacks`
of the manifest). A run service shows a nonzero status as a failed run with that exit
code; the manifest and the patch dry run are written in full (as before this exit status
existed, `palace.json` then carries no timing or memory record). Every other error still
stops the run as before.

A direct preflight uses the configured library's production partition. To discover the
complete geometry inventory from an empty or partial seed in one user-visible operation,
run exhaustive closure discovery:

```text
python3 examples/cpw2d/discover_surface_response_requirements.py config.json \
  --output /tmp/device-requirements \
  --palace build/bin/palace
```

The two helper scripts (this one and the coupon planner below) need Python 3.11 or newer and
the packages of `examples/cpw2d/requirements.txt` (`numpy`, `scipy`, `meshio`); a system
Python without them fails at the first import. A private environment is enough, for
example `python3.11 -m venv .venv && .venv/bin/pip install -r examples/cpw2d/requirements.txt`,
then run the helpers with `.venv/bin/python`. The coupon builds of `--execute` also need
Julia with Gmsh for the coupon meshes.

The helper adds in-memory/on-disk virtual model descriptors and repeats only the cheap
geometry preflight until the canonical partition is stable. It performs no coupon mesh or
field solve. The virtual descriptor of a missing `SpatialEdgeCluster` requirement that
carries a `MirrorFormedContract` (a mirror-formed cluster configuration) carries the
Signature-keyed `Edges` of the real coupon's library entry with the contract's per-edge
`Weight` (1 real / 0 image) and its `MirrorFormed` record, because the placement applies a
model to such a configuration's real half only through those edges; a descriptor without
them would leave the key missing on every pass. The final
`surface-response-requirements.json` is relabeled against the original source library, so
model availability changes `Exact`/`Interpolated`/`Missing` status but does not hide nested
geometry requirements. `closure-history.json` records the
internal passes. The final generated library should still receive one direct preflight as
a verification gate.

The example coupon planner can turn this exhaustive manifest into a deterministic work
plan and, for PEC libraries, generate and qualify missing coupons:

```text
python3 examples/cpw2d/prepare_surface_response_coupons.py \
  /tmp/device-requirements/surface-response-requirements.json \
  --output /tmp/device-process-coupons \
  --execute \
  --palace build/bin/palace \
  --orders 2 3
```

With `--execute` the coupon meshing and the coupon Palace solves run on the machine where
the command is started (a workstation build, through the `--palace` binary given); no
cluster form of this build is documented yet. Without `--execute` the planner only writes
the work plan, including the reason for every coupon it cannot build.

The generated library is written under `library/process-library.json`. Coupon FEM order
is independent of device FEM order: qualify candidate orders with `--probe-study-only`,
then assemble a full dense library only once at the lowest converged order. The planner
can execute independent non-straight families concurrently with `--coupon-jobs`; the
maximum simultaneous MPI rank count is `--coupon-jobs` times `--ranks`.

Content-addressed cache entries include the complete local geometry, fabrication
metadata, discretization settings, and generator sources. Cheap thin/fabricated probe
FEM-order convergence is required before a full response matrix is assembled. Corner,
parallel-cluster, and spatial candidates also compare the highest requested FEM order
across independent mesh resolutions. Aggregated electrostatic response matrices use a
batched Gram assembly over all basis traces, avoiding a full surface traversal for each
basis pair. Matrix and held-out trace qualification is required before an entry is
merged. The current automatic builders can construct candidate
isolated and paired edges, parallel edge clusters, convex and concave corners with
angles strictly between zero and 180 degrees, and exact spatial edge clusters. Cluster
and corner candidates use at least quadratic mesh geometry; corner and spatial
candidates additionally reject nonpositive high-order Jacobians. A manifold trace
cap or T/cross branch has a degree-two perimeter and is represented by corners, smooth
chains, and exact spatial clusters rather than a graph endpoint or junction. Such graph
vertices do not arise from an ordinary manifold sheet. Automatic generation never
invents their closure: an endpoint requires an exact closed mask, while point-touch or
otherwise nonmanifold junction masks fail closed. An entry is merged only after its
generated geometry passes the configured probe-convergence and held-out gates. An
edge-only spatial-cluster signature can also leave the local conductor footprints
underdetermined. The candidate generator rejects reconstructed half-strip
geometry when two different conductors overlap instead of inventing a plan-view closure.
For bootstrapping a new process, the configured version-3 library may contain complete
`Fabrication` metadata, a positive `MatchingRadius`, and an empty `Models` array.
Geometry preflight accepts this metadata-only seed and reports every required coupon;
ordinary correction still requires at least one qualified model.
For device preflights, Palace automatically exports clipped plan-view facets from each
connected metal sheet in such a neighborhood. The spatial mesher intersects its inferred
edge strips with this exact mask. Surface facets remain rank-local. During ordinary
correction Palace exchanges compact canonical vertex keys to classify connected
conductors and, for an exact-mask model, only the facets clipped to that interaction
neighborhood. Cache keys and coupon plans use the canonical boundary of the facet union,
so equivalent surface-mesh triangulations are aggregated and reuse the same qualified
coupon. The generated
`SpatialEdgeCluster`, `Endpoint`, or `Junction` stores this `PlanViewBoundary` and
matches only the same boundary.
Older edge-only models remain valid for unambiguous neighborhoods, but are rejected when
reconstructed half-strips from different conductors overlap. In the fabricated coupon,
the full manifold conductor footprint is lofted through the configured metal thickness.
Every physical mask boundary receives the configured taper, corner rounding, and
substrate overetch; only `ContinuationSegments` remain vertical and receive no overetch.
Open or nonmanifold masks, including components which touch only at a point, fail closed
because their fabricated topology is ambiguous. The qualification gates remain
mandatory for spatial-neighborhood response models.

Automatic generation also rejects finite-impedance coupons and unsupported corner angles
while preserving them as explicit coverage failures in the work plan. Coupon families
are qualified independently: one failure does not prevent other signatures from being
cached and merged into the partial output library. The planner exits unsuccessfully and
sets `Execution.Complete` to false until every required signature qualifies.

A multi-conductor coupon appends one ``V_i-V_1`` coefficient for every conductor after
the first. Electrostatics uses H1 point values. Maxwell integrates the declared open
paths and accumulates their signed voltage differences along a conductor spanning tree.
Any redundant path contributes an independent loop-closure check. Version-1
different-conductor coupons retain one PEC reference and no independent second
conductor voltage, so their use should be restricted to validated field families.
Same-conductor pairs and isolated PEC edges do not need an additional state.

The fixed-trace result applies the fabricated coupon matrices directly to the
reconstructed thin-field trace. The fixed-flux result transforms that trace by
``S_{fabricated}^{-1}S_{thin}`` before evaluating the fabricated response. Their relative
surface-energy difference, after summing each target interface, is the interface
`trace closure spread`; a large spread means a postprocessing-only correction is not
determined by the thin field. Palace also computes the spread independently for every
coupon patch and target interface. It reports the RMS of those local spreads weighted by
the larger-magnitude fixed-trace or fixed-flux response, and the fraction of that response
weight whose local spread exceeds 0.05. These patch-local diagnostics prevent opposite
closure errors in different neighborhoods from canceling in an interface total.
For a PEC coupon with `ZeroTraceIndices`, the fixed-flux equation is solved only on the
free trace subspace and the constrained coefficients remain exactly zero. Matrix rows
associated with those constrained calibration traces do not enter the physical closure.

For uniform and adaptive driven sweeps, Palace also solves

```math
A_{corr}(\omega)
= A_{thin}(\omega)
- \omega^2 P^T(S_{fabricated}-S_{thin})P
```

The trace action ``P`` and its exact transpose use the same Nedelec line-integral
representation as postprocessing. A uniform sweep uses the raw thin operator as the
preconditioner and the raw field as the initial guess. An adaptive sweep constructs a
second, independent corrected PROM: corrected HDM snapshots define its basis, the response
mass is projected into that basis, and a separate greedy loop checks corrected HDM-to-PROM
error. This avoids assuming that the raw basis resolves resonances shifted by the
fabrication response. The raw PROM field remains the ordinary output and supplies the AMR
error indicator.

For eigenmode problems, Palace also solves the fabrication-response-corrected problem

```math
\left[
K + \lambda C
+ \lambda^2\left(M + P^T(S_{fabricated}-S_{thin})P\right)
+ A_2(\lambda)
\right]\bm{E}_{corr}=0,
```

where ``\lambda=i\omega``. This reduces to the corresponding generalized linear
eigenproblem when damping ``C`` and the frequency-dependent operator ``A_2`` are absent.
The raw eigenproblem remains unchanged and supplies the ordinary output and AMR error
indicator. The corrected eigenproblem uses the same target and the raw shifted operator
as its preconditioner. Palace pairs raw and corrected modes using a maximum-total-weight
one-to-one assignment of their normalized raw-``M`` overlaps. The corrected frequency,
paired-mode index, and overlap are reported separately; a self-consistent corrected
eigenmode requires overlap at least 0.8 to pass confidence. For a frequency-dependent
hybrid solve, Palace independently refines the raw and corrected interpolated polynomial
seeds with the full nonlinear operators. SLP uses the corrected mass in its nonlinear
operator directly.

!!! warning "Caveat OI-MAXWELL-SC-ELECTRIC-ONLY: electric-only self-consistent correction"

    Both self-consistent operators above add ONLY the electric (capacitive) defect of the
    finite-thickness metal: the term ``-\omega^2 P^T(S_{fabricated}-S_{thin})P`` is the
    ELECTROSTATIC coupon domain response, ``S = 2 Q_{domain}`` of the section
    *Self-consistent thin-metal response correction* above, scaled by ``\omega^2`` and
    added to the thin Maxwell operator (the driven solver's `corrected_A` in
    `palace/drivers/drivensolver.cpp` and the eigensolver's `corrected_A` in
    `palace/drivers/eigensolver.cpp`, each adding its `response_mass` wrapper of the one
    `SurfaceResponseOperator`; the eigensolver folds the same defect into its corrected
    mass). No magnetic (inductive) defect of the finite-thickness metal is modelled
    anywhere on this path: neither the exclusion of the magnetic field from the metal
    volume, nor the redistribution of the surface current at the thick edges, nor any
    change of the sheet (kinetic) inductance with the metal thickness enters the corrected
    stiffness or mass. Consequently every output derived from the self-consistent corrected
    field is NOT validated and can be biased: the corrected FREQUENCIES / eigenvalues
    (`f corrected (GHz)` of the eigenmode console output; `Re{f self-consistent} (GHz)` /
    `Im{f self-consistent} (GHz)` in `surface-response-confidence.csv`), the self-consistent
    columns of `surface-Q-corrected.csv` (normalization energies, interface energies,
    participations, quality factors) and the saved `E_corrected_real` / `E_corrected_imag`
    fields (and `D_corrected_real` / `D_corrected_imag` when flux recovery runs). The
    ordinary outputs (every port and S-parameter quantity, `surface-Q.csv`, the saved
    `E` / `B` fields, the error indicator and the AMR sequence) are the raw thin-metal
    result and are not touched by the correction. A quasi-TEM estimate, not yet confirmed
    against a thick-metal Maxwell reference, finds that the sidewall capacitance added in
    the vacuum gap comes with a relative decrease of the line inductance larger than the
    relative capacitance increase, so the true frequency shift has the OPPOSITE sign of
    the electric-only correction. The fixed-trace interface participations of
    `surface-Q-corrected.csv`, evaluated on the raw field and normalised by the electric
    energy, remain the result of record and are much less affected by the omission. A
    correction carrying the magnetic defect is under design; until it lands, treat the
    self-consistent Maxwell frequencies, participations and corrected fields as
    diagnostics, not as results.

#### The magnetic (inductive) defect of finite-thickness metal (2D translational models)

The caveat above is lifted for the TRANSLATIONAL (2D cross-section) model families when
the library carries their magnetic leaves. In a translational cross-section the
magnetostatic problem is the exact dual of the electrostatic one at ``\varepsilon = 1``:
with ``\bm{B} = \nabla \times (A_z \hat{z})`` the magnetic energy is
``\tfrac{1}{2\mu_0} \int |\nabla A_z|^2``, ``A_z`` is harmonic outside the conductors and
constant on each PEC conductor, so the 2D magnetic Dirichlet-to-Neumann matrix of a
conductor geometry EQUALS its electrostatic one with ``\varepsilon = \varepsilon_0``
everywhere: ``S_m = Q_{domain,vac}`` in solver units (no scale leaf). A model's vacuum twin
is therefore the SAME electrostatic coupon pair (the same meshes, hats and piece states)
re-run at ``\varepsilon_r = 1`` (`--substrate-permittivity 1.0`), assembled onto a copy of
the library by `examples/cpw2d/attach_magnetic_leaves.py` as the OPTIONAL Version-3 leaves
`MagneticFabricatedMatrix`, `MagneticThinMatrix` and `MagneticSource` (the twin's
provenance: its process parameters, the regenerated electric matrices' maximum relative
deviation from the model of record, the basis / piece counts, the mesh digests) with the
top-level `MagneticRules` (`SameMeshTolerance`, the optional
`SameMeshToleranceWithMeshIdentity`, `PsdFindingRatio`, `PsdRefusalRatio`, the optional
`ConductorConsistencyTolerance` and the probe-form leaves `ProbeLiftOverR` /
`ProbeSetbackOverR` / `ProbeSetbackWidthFraction` / `ProbeSheetNudgeOverR` /
`ProbeBandHeights`; library parameters, never compiled constants). A library WITHOUT the leaves loads and
behaves bitwise as before.

The device side reads the FLUX trace ``a_m = \int \bm{B} \cdot \hat{n}\, ds``
(``\hat{n}`` the in-plane normal of the contour, ``\bm{B} = \nabla \times \bm{E} /
(i\omega)``) along the SAME contour lines, with the same chain and least-squares lift, as
the voltage trace ``a = -\int \bm{E} \cdot \hat{t}\, dl``: the magnetic defect is the
K-side, frequency-independent operator
``dK = P_m^T W (S_{m,fab} - S_{m,thin}) P_m`` with ``P_m`` the curl trace, which enters
EVERY corrected operator (the uniform driven sweep, the adaptive PROM as a projected
``\omega``-independent matrix, the self-consistent eigenproblem's stiffness ``K + dK``
and ``K_p + dK``, its shift-invert operator and its nonlinear refine). ``dK``
annihilates gradients (the preconditioner is unchanged) and is positive semidefinite by
construction of the vacuum twin: the fabricated slab constrains ``A_z`` on a region
containing the thin sheet, so the frequency goes UP, consistent with ``dL' < 0``. The
first-order fixed-trace frequency shift of the RAW mode,
``\delta\omega / \omega = (U_{m,defect} - U_{e,defect}) / (2 U_{raw})`` with
``U_{m,defect} = \tfrac{1}{2} \sum_p w_p a_m^H dS_m a_m`` and ``U_{e,defect}`` the
electric domain correction, is THE CORRECTED FREQUENCY OF RECORD:
`fixed-trace frequency shift` and `f fixed-trace corrected (GHz)` in
`surface-response-confidence.csv`, gated by the magnetic term's own loop gate (`magnetic
confidence pass`: the response-weighted dual loop residual, the in-plane circulation of
``\bm{B} \cdot \hat{n}`` around every closed contour, at most 0.05, and the
response-weight fraction of paths above 0.05 at most 0.01, the electric gate's two
components) and NOT by the closure-independent confidence gates nor the trace-closure
spread, which are printed beside it (the shift follows the SAME coverage
rule as the electric fixed-trace correction it extends, which is printed on partial
coverage with the uncovered requirements kept raw; the closure-independent
gate's coverage criterion ``\geq 1 - 10^{-10}`` had withheld the shift on every device with
ends). `fixed-trace shift coverage` is the matched energy share the shift rests on: one
minus the raw within-R energy of the target interfaces that the electric correction keeps
RAW (the uncovered requirements, the DomainBoundary claims, the spatial-cluster-priority
and conductor-consistency exclusions, the loop remainder) over their raw within-R energy
(1 at full coverage). Both halves are read on the SAME patch set: a patch the electric loop fit
serves raw (`loop fallback`, share above 0.25) adds neither its electric nor its magnetic
domain correction to the shift; the magnetic part it would have added is printed as
`withheld magnetic domain correction (J)` with `magnetic fallback patches` (the magnetic
image of the loop-fit CSV's `withheld domain correction (J)`), while the self-consistent
operator carries both terms on such a patch as before. The dual residual's detector weight
is the patch's magnetic DEFECT energy ``|\tfrac{1}{2} w_p a_m^H dS_m a_m|`` (the electric
one weighs by the fabricated RESPONSE energy, which the magnetic leaves do not carry):
OI-MAGNETIC-DETECTOR-WEIGHT, so the unweighted `magnetic loop residual` is printed beside
the gated weighted one. The MAGNETIC conductor-consistency gate (the dual R0-a gate: the
probes' H-line integrals at the conductor cross-sections against the conductor's flux
state) reads the optional library rule `MagneticRules.ConductorConsistencyTolerance`
(an interim value; absent = the electric gate's 0.02, bitwise as before): on a device
its probe line integrals read the discretisation error of the singular edge field (the
(ii) stub: ratio medians 7.1e-2 / 3.7e-2 / 2.3e-2 at ``p = 2 / 3 / 4``, excluding 96 / 84 /
57 % of a line whose unwithheld term sits inside the Phase-0 band), so a library sets the
tolerance it has calibrated with a discrimination control; the per-patch ratios stay
printed in `surface-response-magnetic.csv` and the magnetic LOOP gate stays the term's gate
of record. THE PER-ORDER FORM (OI-MAGNETIC-DUAL-GATE-3D-ENCLOSED-FLUX, named: with the
probe legs lifted AND the state anchors set back, two flux paths between two pieces of the
3D driven field still differ by the enclosed ``-\int \partial_w B_w \, dA`` — path
independence holds only in the quasi-TEM limit — by ~3 % at ``p = 3`` and ~1.5 % at ``p =
4`` on the (ii) stub, nearly ``h``-independent, so no probe or state form reaches the
electric scale; an enclosed-flux-free comparison is a future design item): the leaf may be
an object keyed by the solve's Order, `{"3": t_3, "4": t_4, ...}` (each value 1.25 x the
LIFTED mode-1 maximum measured at that order, the discrimination control holding ``\geq
4\times`` at each value); the run's order selects its entry, an order ABSENT from the object
is refused at configuration by name (the gate is not calibrated there), a scalar keeps its
one-value meaning; the value in effect is printed on the gate line and recorded
(`palace.json` `Correction.MagneticGateTolerance`). THE PROBE FORM: the magnetic probes read their flux along LIFTED legs
instead of the electric gate's flat chain. On a PEC piece ``A_z`` is constant, so the flux
``\int (\hat{w} \times \bm{B}) \cdot d\bm{l}`` from a point of the anchor's piece to a point
of the probe's piece has the same continuum value along ANY path in the current-free region
above the sheet; the flat chain ends ON the singular edges (``|\bm{B}| \sim r^{-1/2}``), where
the FE curl's error is O(1) per element at any order. The lifted path is anchor* -> A -> B
-> probe*: BOTH ends set back INTO their piece away from the singular edge by the GENERIC
rule (a point closer than ``s`` to a bounding edge of its piece moves to ``s`` inside along
``-\mathrm{GapDirection} \times \hat{u}``; a piece bounded on both sides caps ``s`` at a
fraction of its width; the unbounded ground side binds no cap; a point already ``\geq s``
inside is unchanged — the six anchor forms of the placement are covered by the one rule),
nudged ``\varepsilon`` off the sheet to the vacuum side (``\hat{n}`` = AxisV), joined by the
horizontal leg at the height ``h_m``. The library leaves (`MagneticRules`, never compiled
constants): `ProbeLiftOverR` (``h_m / R``, default 0.5), `ProbeSetbackOverR` (``s / R``, 0.5,
applied to both ends), `ProbeSetbackWidthFraction` (0.45), `ProbeSheetNudgeOverR` (1e-6),
`ProbeBandHeights` (1 = LIFTED at ``h_m``; ``\geq 2`` = BAND, the reading averaged over
that many Gauss heights in ``[h_m / 2, 3 h_m / 2]``, the pre-registered fallback); a value
outside its bounds is refused by name. FLAT = `ProbeLiftOverR` 0 AND `ProbeSetbackOverR` 0 =
the electric legs verbatim (the comparison form of record). The electric gate and its legs
are untouched; the term ``dK`` is untouched; with no magnetic leaf nothing is built. The
form and its leaves are printed at configuration and recorded (`palace.json`
`Correction.MagneticProbeForm` / `MagneticProbeLines`; the manifest's
`Library.Magnetic.Rules`). The DIAGNOSTIC CONTROL `SurfaceResponseCorrection.
ConductorConsistency.ControlFlipProbePiece: [{Model, Edge, Piece}]` (NOT a
modelling option) relabels the local piece of one model edge's probes at the probe
construction so that the gate's discrimination of a one-label mis-mapping is MEASURED on a
device; it is admitted only with `RecordOnly: true` and `"Developer": true`, refused when
it applies to no probe, printed and recorded as a CONTROL; a run of record never carries
it. THE STATE-ANCHOR
SETBACK OF THE TERM (R-MAG-17; the mx-sc-magnetic Phase 3 measurement: with the chain's
conductor-path anchor lines starting at the EDGE anchors, the magnetic states carry a
state-side edge error of ``+0.06..+0.08`` pt of the fixed-trace shift on the (ii) stub): the
library leaf `MagneticRules.StateAnchorSetbackOverR` (``s_a / R``, in ``[0, 1]``) starts the
magnetic chain's anchor / end / return lines of every translational magnetic patch from the
conductor anchors set back ``s_a`` into their piece by the same generic rule (the width
fraction and the sheet nudge apply), as MAGNETIC TWIN lines beside the electric ones; the
magnetic chain, its own loop fit (the same cycle-space equations on the twin lines), the
dual gate's flux states, the fixed-trace shift and the self-consistent ``dK`` (its transpose
on the twins) all read them; the electric chain and the electric gate are untouched. Absent
= 0 = the LEGACY edge anchors (every library without the leaf: bitwise); the form of record
is 0.5, written explicitly in every magnetic library built from now on. The setback in
effect and the patches re-anchored are printed and recorded (`palace.json`
`Correction.MagneticStateAnchorSetbackOverR` / `MagneticStateAnchorPatches`). A conductor
anchor is the DEVICE's edge point while the patch's probe edges carry the device sides' feet
at the origin cross-section, which differ by roundoff or by the local geometry (a tapered or
curved pair): the library leaf `MagneticRules.StateAnchorEdgeToleranceOverR`
(in ``[0, 1]``, absent = 0.1) makes an anchor within that fraction of ``R`` of an edge offset
lie ON that edge (its piece; the setback measured from the edge offset); an anchor farther
from every edge must lie in a metal piece (refused by name otherwise). ONE set-back rule
serves the term's state anchors (with `StateAnchorSetbackOverR` > 0) and the
LIFTED probe form's anchor end (with `ProbeSetbackOverR` > 0: the device anchor a hair into
the gap by roundoff would otherwise be read at the edge point with no record); a library with
both setbacks 0 is bitwise. The tolerance must stay below half the narrowest magnetic model
gap / width (a pair model's `Separation`, a cluster's gaps), asserted at load when either
setback is in effect (the minimum is recorded as `StateAnchorMinGapOverR`), and below half of
every device gap of a patch; the anchors on an edge, those snapped from a nonzero distance
and the farthest snap (``/ R``) are printed and recorded
(`Correction.MagneticStateAnchorSnapped`). The
DIAGNOSTIC CONTROL `ConductorConsistency.ControlStateAnchorSetbackOverR`
(`RecordOnly: true` and `CorrectionMode: "PostprocessOnly"` only) applies the same setback
to a library in the legacy form and is refused by name on a library whose leaf already sets
the anchors back. The per-model
`magnetic domain correction (J)` / `magnetic thin energy (J)` (COL-1: the "energy" rows and
trailing columns of `surface-response-magnetic.csv`) and the per-patch ones (COL-2: two
columns of `surface-response-patch-energy.csv` with `Diagnostics.PatchEnergy`, NaN on a
patch without a leaf) are written only with magnetic leaves. `Diagnostics.WithinRVolumeEnergy`
(COL-3, the share census of the mx-sc-magnetic Phase 3 (b)) adds to
`surface-response-patch-energy.csv` the raw field's magnetic and electric energies integrated
over the patch's within-``R`` box (`within-R magnetic energy (J)`, `within-R electric energy
(J)`, `within-R volume (m^3)`: the model's full lateral span ``\pm R`` by the cell length, on
every patch of a translational model, with or without a leaf). A multi-edge model's patches
tile its cross-section ONCE PER EDGE FEATURE (a gap's two sides, a cluster's ``n`` edges), each
carrying the trace weight ``1 / n_\mathrm{edges}`` while each patch's box is the model's full
span: a per-model SUM of the within-``R`` columns over-counts the box energy by
``n_\mathrm{edges}`` (measured on the (b) devices: the sum exceeded the device's total
magnetic energy, 1.24x on a DCG line, 2.9x on a 4-edge cluster) and a reader divides by the
model's edge count (OI-WITHIN-R-MULTI-EDGE-OVERCOUNT; the per-patch values and the trace
sums are right as written). The self-consistent solve with ``dK`` on a device stagnates in
GMRES (~0.997 per iteration against the raw solve's 51 iterations; `MaxIts` exhausted, the
self-consistent confidence record fails; the non-converged iterate carries the raw field):
OI-MAGNETIC-SC-GMRES-STAGNATION, an S1-class open item of the self-consistent operator; the
first-order fixed-trace shift of record needs no self-consistent solve. At ``p = 2`` the magnetic loop gate
fails on the (ii) stub (the shift is NaN there): a device-order floor ``p \geq 3``, named. On the Maxwell path `TranslationalDomainCorrection` is not read:
the electric domain term and the magnetic term are both fixed-trace by construction (the
key governs the electrostatic driver only). The self-consistent eigenvalue is the check:
with a magnetic library, `Re{f self-consistent} (GHz)` is the self-consistent eigenvalue of
the corrected operator AS CONFIGURED (electric + magnetic), the flag column `magnetic term
applied` is 1 when that operator carried a NON-ZERO ``dK`` (a patch carries the term after
the dual gate's exclusions: `magnetic patches` > 0), and `Re{f self-consistent (magnetic)}
(GHz)` repeats the eigenvalue exactly then; no previously recorded number changes (a
magnetic library is a NEW library). To reproduce the
electric-only self-consistent result of the same library, run it again with
`SurfaceResponseCorrection.Magnetic: false` (the leaves are then not read: that run is
byte-identical to the library without leaves).

Refusal rules, by name (every verdict in `surface-response-magnetic.csv`, written and the
magnetic columns present whenever a leaf was READ, also when every leaf is refused or
continued electric-only, their numerics `nan` when no model carries the term; and in the
preflight manifest's `Library.Magnetic` / `Summary.MagneticElectricOnly` on the MAXWELL
preflight only: the electrostatic path carries no magnetic term by construction and its
manifest is the leaf-less one): (r1) the twin's
basis / piece counts or basis file differ from the model's; (r2) the twin's recorded
process parameters differ from the library's `Fabrication` block; (r3) the regenerated
electric matrices deviate from the model of record by more than `SameMeshTolerance` (the
same-mesh proof; TWO-TIER: a twin whose `MagneticSource.MeshOfRecordSha256Match` records
BOTH coupon meshes identical to the model's meshes of record is read against the optional
`SameMeshToleranceWithMeshIdentity` instead, when the library sets it — a cross-binary /
cross-rank regeneration of the same mesh deviates at the rounding level, never at the
different-mesh level; absent, `SameMeshTolerance` applies everywhere); (r4) ``-\lambda_{min}(\mathrm{sym}\, dS_m) / \|dS_m\|_2`` above
`PsdRefusalRatio` (a value in (`PsdFindingRatio`, `PsdRefusalRatio`] is a named FINDING,
the leaf applied: the thin-vs-fabricated mesh-matching error at the discretization
scale). An r1 / r2 / r3 refusal aborts the run unless
`SurfaceResponseCorrection.AllowElectricOnlyFallback` is true; an r4 refusal, a leaf on a
SPATIAL model and a blend whose sources do not all carry leaves continue electric-only by
name, always. A separately named dual conductor-consistency gate reads the flux trace at
the R0-a probes against the piece's flux state and drops the MAGNETIC term of a failing
patch only (its electric term stays; a patch R0-a excluded carries neither).

SCOPE (option (C) of the design): the magnetic term exists for the 2D translational
families only (IsolatedEdge, DifferentConductorGap, SameConductorGap / Strip,
ParallelEdgeCluster and their curved blends). The SPATIAL families (corners, junctions,
endpoints, SpatialEdgeCluster) have no scalar duality and stay ELECTRIC-ONLY; their patches
are NAMED in the coverage report's `MagneticElectricOnly` row (count, length, energy share).
The kinetic (London) inductance of a real superconductor is a MATERIAL term, not the
thin-to-fabricated geometric defect, and is OUT OF SCOPE of this term (both coupon sides
are PEC); it is not modelled. A two-dimensional
device mesh has no in-plane ``\bm{B}`` (the trace is identically zero): a magnetic leaf
is refused there by name.

Boundary modes also report raw, fixed-trace, and fixed-flux results only. Their correction
uses the transverse field ``\bm{E}_t`` and is intended for quasi-TEM modes whose
longitudinal electric-field contribution is negligible. Palace does not solve a second
corrected boundary-mode eigenproblem.

Palace writes one row per frequency and excitation, eigenmode, or boundary mode to
`surface-response-confidence.csv`. `confidence pass` is one only when all of the
gating limits in the following table hold. `surface-Q-corrected.csv` also reports the
matched and unmodeled-corner fractions for each target interface; nontarget interfaces
receive `NaN` in those columns.

When a uniform driven or eigenmode solve provides a self-consistent
corrected field,
`self-consistent confidence pass` applies the same limits except for trace closure.
The global corrected solve supplies the exterior coupling which fixed-trace and
fixed-flux postprocessing leave undetermined. Its corrected-field contour diagnostics
are reported separately. For the value of record of v1 (the fixed-trace postprocessed
estimate, `surface-participation.csv`) the three trace-closure rows are the gap between two
closures: information, not a verdict (that table prints no confidence word and the log
prints one line per run); their limits act on `confidence pass` of the developer tables
(`surface-response-confidence.csv`, `surface-Q-corrected.csv`), whose columns are
unchanged. The last column of the table below says what each gate does for that value.
A failed trace-closure gate does not invalidate a self-consistent result either.
Electrostatic correction has the same distinction: the fixed-trace/fixed-flux
spread is diagnostic of the postprocessed thin field, while the separately reported
corrected solution is globally self-consistent. On the Maxwell path, a passing
`self-consistent confidence pass` certifies the coupling and the contour diagnostics only;
it does not lift the electric-only caveat above (OI-MAXWELL-SC-ELECTRIC-ONLY) on the
corrected frequencies, the self-consistent columns of `surface-Q-corrected.csv` and the
corrected fields.

| Column                                         | Meaning                                                                                                                                                     | Current limit                 | The v1 value (`surface-participation.csv`)              |
|:---------------------------------------------- |:----------------------------------------------------------------------------------------------------------------------------------------------------------- |:----------------------------- |:------------------------------------------------------- |
| `kR`                                           | Electrical size of the coupon, ``|\omega|R/v_{min}``                                                                                                        | ``\leq 0.1``                  | flags word `kR <v> above 0.1`; the row cannot read `OK` |
| `loop residual`                                | Maximum ``|\oint \bm{E}\cdot d\bm{l}|`` divided by the sum of absolute contour-segment integrals over all contour paths                                     | diagnostic only               | none                                                    |
| `response-weighted loop residual`              | RMS loop residual weighted by the fabricated surface response carried by each contour path                                                                  | ``\leq 0.05``                 | flags word `loop residual <v> above 0.05`; not `OK`     |
| `loop-response fraction above limit`           | Fraction of fabricated surface response assigned to paths whose loop residual exceeds 0.05                                                                  | ``\leq 0.01``                 | flags word `loop fraction <v> above 0.01`; not `OK`     |
| `hat residual`                                 | Maximum, over cap-interior hats, of the hat's value by its cap-rim line minus its value by the direct anchor line, divided by the sum of the absolute terms | information only              | none                                                    |
| `response-weighted hat residual`               | RMS hat residual weighted by the fabricated surface response of the hat's patch                                                                             | information only              | none                                                    |
| `matched edge length fraction`                 | Minimum, over target interfaces, of the selected physical edge LENGTH assigned a library model (a length figure, not an energy coverage)                    | effectively 1                 | no word (the coverage word says it)                     |
| `unmodeled corner neighborhood fraction`       | Maximum, over target interfaces, of the matched edge length within ``R`` of an unmatched corner, endpoint, or junction                                      | ``\leq 0.1``                  | no word (the coverage word says it)                     |
| `max R/rho`                                    | Largest matching-radius to local-curvature-radius ratio                                                                                                     | ``\leq 0.25``                 | information word `R/rho <v> above 0.25` (not a verdict) |
| `max library distance`                         | Largest normalized paired-edge mismatch, separation-interpolation span, corner mismatch, or rounded-radius interpolation span                               | ``\leq 0.8``                  | flags word `library distance <v> above 0.8`; not `OK`   |
| `boundary-law parameters verified`             | One when every selected coupon declares PEC or object-form numerical boundary parameters matching the simulation                                            | 1                             | flags word `boundary law not verified`; not `OK`        |
| `max trace closure spread`                     | Largest relative difference between interface-aggregated fixed-trace and fixed-flux surface response                                                        | ``\leq 0.05``                 | information: one log line per run; no word              |
| `response-weighted local trace closure spread` | RMS patch/interface closure spread weighted by the larger-magnitude fixed-trace or fixed-flux response                                                      | ``\leq 0.05``                 | information; no word                                    |
| `trace-closure response fraction above limit`  | Fraction of patch/interface response weight whose local closure spread exceeds 0.05                                                                         | ``\leq 0.01``                 | information; no word                                    |
| `self-consistent M-overlap`                    | Raw-``M`` normalized overlap between paired raw and corrected eigenmodes                                                                                    | ``\geq 0.8`` (eigenmode only) | none (developer path)                                   |

The maximum loop residual identifies the worst local violation of the quasi-electrostatic
approximation or contour resolution. It does not gate confidence because an arbitrarily
small trace can have a large relative residual without affecting the corrected energy.
For response weighting, each coupon patch is assigned the larger of its fixed-trace and
fixed-flux fabricated surface energies on the chain trace (the one-route lift the loop
residuals read, so that the loop statistics are a property of the field and its contour
routes alone), summed over target interfaces. That weight is
split among a patch's contour paths in proportion to the squared sum of absolute segment
integrals.

The trace that feeds the coupon response is not the chain but a weighted least-squares
lift of it: per patch, every line the contour paths evaluate is an equation between the
potentials of its two end knots (the reference anchor and every PEC knot at zero), weighted
by the inverse of its length, and the knot potentials are the least-squares solution. The
chain solves the equations of the tree it walks exactly; the loop misclosures of the
closing lines (a ring's last step, a free arc's step onto its PEC knot and its return line,
a non-tree open path's end line) are distributed over each loop's steps in proportion to
their lengths through the cycle matrix of the step lengths. On a curl-free field every
loop closes and the lift is the chain to roundoff; on a field with a circulation (an
inductive patch) the lift is the curl-free part of the line integrals and the remainder,
with its W-norm fraction ``s_p`` of the patch's route norm ``\sum_j L_j^2 / \ell_j``
(the patch's `loop share`), is counted RAW: its share ``s_p`` of the raw within-R
interface energy on the patch's own claims is added to the corrected interface energies on
both closures like the uncovered requirements. A patch whose share is at most ``10^{-4}``
contributes no remainder; a patch whose share exceeds ``0.25`` (`loop fallback` 1) has no
potential worth correcting and is served raw: its fabricated energies and domain defects
are not added and its whole raw claim is kept. Every Maxwell run writes
`surface-response-loop-fit.csv` (per source and evaluation the `max loop share`, the
`response-weighted loop share` with the loop-residual weights, the `remainder patches` and
`fallback patches` counts, the share-weighted claim length and the `withheld domain
correction (J)` of the fallback patches) and
`surface-response-loop-remainder-energy.csv` (per model row `m<idx>` with a remainder and
`Total`: `patches`, `weighted claim length (m)`, `remainder energy[k] (J)` per target
interface; a window without a remainder writes the `Total` row with zeros), and records
the bounds under `SurfaceResponse.Diagnostics.LoopFit` in `palace.json`. The
self-consistent correction applies the least-squares lift without the fallback. On a
two-dimensional mesh there are no raw claims to put a remainder back with, so the lift is
applied with no remainder and no fallback for every patch (the shares are still reported;
`Diagnostics.LoopFit.RemainderMeasured` is `false`). The route
share stands in for the circulating part's share of the surface energy and the cross term
between the two parts on the surfaces is neglected. The weighted RMS and failed-response fraction gate whether nonconservative
paths carry a material fraction of the modeled response. The remaining columns test
whether the geometry is
represented by the isolated-, paired-, or corner-response library. The interface-wise
extrema prevent a large-perimeter interface from hiding poor coverage of a smaller one.
The closure weighting uses each patch/interface response directly, before summation over
patches, so a low-response neighborhood does not dominate confidence while a material
local closure failure cannot be hidden by cancellation. Electrostatic
`surface-Q-corrected.csv` reports the same three closure diagnostics and confidence pass
for each source. Corrected values are still written when a limit fails, but Palace warns
that they are not validated. The unmodeled corner fraction is a geometric length
fraction, not a statistical confidence interval.

The implementation and validation work required for production use is tracked in the
[thin-metal surface-response roadmap](developer/surface_response_roadmap.md).

#### Identification v2 on a Maxwell field

With `"IdentificationV2": true` (it needs `"Developer": true`) and a Version-4 library
(the store of identification v2), an eigenmode or driven run is the raw thin-metal run:
its solve, its frequencies, the quality factors of its ports and their energy
participations are unchanged, and none of the corrections above is applied. After the
solve, the surface participations are corrected by post-processing alone, by the same
route as an electrostatic run's: each near-edge owner is served by a stored model, by its
section runs, or left raw and counted by a word. The fields are held in volts and served
in batches of at most 16, their size set once at the first field by a byte law (a memory
cap, not physics; no output depends on it): the held fields' two vectors and one round of
the stored models may take 1 / 12 of the headroom of the node with the least (its memory,
or its scheduler's cgroup limit where one is set, less its ranks' resident memory, never
above its available memory; one field a batch where nothing can be read); the run's log
prints the law's numbers once, in the line `Identification v2 Maxwell batch law: ...` (the
headroom, a field's bytes, a process's chunk, the fields a batch). An eigenmode run's
converged modes, a batch when it is full and the rest after its mode loop; a driven run's
post-processed fields (a uniform sweep's solved field a step, an adaptive sweep's field
expanded at each output frequency, of every excitation; its reduced post-processing is
not used on this route); what belongs to the mesh is still formed once a batch. The stored
models are placed in rounds on each process (every route): a round holds at most 5 % of
what the node with the least holds (its processes' resident memory), over the most
processes on a node, at least 64 MiB, never more than 1 / 12 of the least headroom over
them (a model larger than that is a round of its own); the stored models' stage line says
so (`chunks of at most N stored triangles a rank (the byte law: ...)` and `R rounds of the
walk, A placements above a chunk`); the rounds are formed on the root by where each
model's cells are (its centre located): a round's walk and line integrals wait for their
slowest process, so models whose cells one process holds go to different rounds where the
budget allows; the served models' records are read once for all the run's batches. The
section runs that serve owners without a stored model are dealt from the root: a process
holds its own runs and the outline of those its mesh's vertices can meet (each run's count
of processes is tested again against every process's box without the root's grid: a run
the grid leaves out stops the run on every process, named). A Maxwell batch gives its
freed memory back to the system at its end (the log says how much). A run with
no converged mode serves nothing and says so.

The stored models are electrostatic. A Maxwell field drives them through its potential on
the placed wall, read from the line integrals of `E` along the wall's edges, for its real
and imaginary parts apart; a part whose wall does not hold each conductor at one
potential, within 2 % of the field's largest conductor potential difference, is not served
by its model: the owner falls back to its own section runs, and a section run failing the
same reading keeps its thin energy raw (both counted `CONDUCTORS`). The stored models are
read against their own pass's largest difference, the section runs against the larger of
it and their own (the scale), so the stored side is the stricter: a stored model it sends to
its section runs may lie within the bar of the final scale, and those are counted. The two
parts' energies are then
combined with the time-average weight `1/2` of a complex peak phasor, as Palace's raw
energies are, so that a mode or a driven solution is one field for the totals and the
rows. The near-edge premise is quasi-static: the library radius `R` must be small against
the wavelength. The reading's 2 % bar does not check that: it checks that the wall's field
is one pattern of conductor potentials (its edge integrals a gradient, each conductor at
one potential, to within the bar), whatever its cause.

Per field the log prints the totals line (the raw total `E_raw`, the participations'
denominator `U = E_elec + E_cap`; the energy-consistent total `E_cons`), the ledgers', the
rows' and the coverage lines of each type, and the reading (the sections' largest
conductor potential difference, the scale and the count of stored models read
`CONDUCTORS` within the bar of it); once, the feet that anchor no wall and the words of the
route. A NAMED LIMIT of the Maxwell route: a wall component that meets a conductor only on
its far face is anchored through its foot on the nearer sheet plane, accepted where any
device metal face lies within the foot's reach (`0.01 R`, 0.019 um at R = 1.9 um); that the
face is the group's own conductor is not checked, so a foot within its reach of a second
conductor is not detected (the smallest gap between two conductors measured on two
device windows, 0.12 um, is six times that reach; full chips not measured). Per field the premise line is information, with no bar: `kR` (`k` from the field's
frequency and the largest `sqrt(eps_r mu_r)` of the materials, `R` the library's) and,
over the served owners, the largest loop residual of a stored model's read (the part of
the wall's edge integrals that is not a gradient, over both parts), misclosure of a
section run and reading (each conductor's departure from one potential), both over the
owner's own wall scale, and imaginary share; `palace.json`'s `Reading` holds them (`kR`,
`LargestLoopResidual3D`, `LargestMisclosureOwnSections`, `LargestReadingOwn`,
`LargestImaginaryShare`), and each record of `surface-response-owners.csv` its own
(`residual`, `departure`; NaN where the record has none: not read, or read on a wall
without an own scale, its `word` or `by` says why, and the premise line counts the served
ones) with its `frequency` and `excitation`. `Reading` also holds
`ServedShareReadingOwnBeyondBar` per type: the share of the served energy in owners whose
reading over their own wall scale passes 2 %, served because the bar reads the run's
largest difference (an open question, read on the runs; neither way shown). Each row of `surface-participation.csv` carries `p corrected` over `E_cons` and
`p corrected over the raw total` over `E_raw`, at the mode's index or the driven step, its
frequency and its excitation; `palace.json` holds `SurfaceResponse.V2Serving` (one entry
a field in `Fields`: `Source`, `Frequency` (GHz), `Excitation`, `RawTotal` and
`ConsistentTotal` (J), `CoveredShare`, `PiecesWithoutD`, `DriveOwners`, per type `Types`
(`Raw`, `Corrected`, `NearEdge`, `ByCause`, `RawByWord` in J; `L5` and `RowsResidual`
relative), `BoxedRows`, `MA`, `BoundaryWedges`, `Reading` (`SectionsAmax`, `Scale` and
`Amax3D` in V; counts; the contact departures over the wall's own scale) and `PortInCell`
(a count); once, `Words`, `Records`, `MaLibraryConvergenceBar`, `FeetOffMetal`,
`FeetBeyondThickness` and `PortFacePoints`) and, with `"PatchEnergy": true`,
`surface-response-owners.csv` lists the served records. A field's outputs do not depend
on its batch-mates: each field reads its own section runs only (an owner's runs at the
fields where it falls back), and both per-record files list their rows by source: within
a source the per-owner file lists the 3D owners' records by owner, then the section
records (owner -1) by run, and the per-run file its rows by run. Palace's own outputs stay
the thin run's: the frequencies and quality factors, the ports' participations, `surface-Q.csv`
(its `p` and `Q` are raw) and, in a driven run, a synthesized circuit's interface
matrices. At every adaptive level each row of this route is read by the settled test: it
reads `RESOLVED-INTERIM` when both columns (and, for an eigenmode, the mode's frequency)
moved by less than 1 % a doubling of the unknowns since the latest level with at least 1.2
times fewer, with the same served set, or a changed one whose bound's term added to the move
stays below 1 % (`SERVED-SET-HELD`); else `MARGINAL` with its cause; a run on one mesh
reads `MARGINAL` with `resolution not evaluated: one mesh; run adaptive rounds` (summary
`CHECK`); a row of this route whose resolution was not read reads `DO-NOT-USE`. The served
set's term is counted cautiously: a row near the bar can read `MARGINAL` where an exact
count would read `RESOLVED-INTERIM`, never the reverse. A Maxwell
run on a Version-4 library asking for a self-consistent correction (`CorrectionMode`
`"SelfConsistent"` or `"Both"`) or a fixed-flux one stops by name; eigenmode and driven
runs go on with adaptive mesh refinement (each level re-makes its route).

THE STORED 3D MODELS PLACED BY THE SOLVED FIELD (`"StoredModelPlacing"` in the same block:
`"ByEnergy"`, the default, places them as follows; `"All"`, asked by the key, places every
stored model). After the solve and before any stored 3D model is
placed, each field (each source of an electrostatic run) reads its own solved field over
the whole region of every owner the plan gives a stored model (a 3D owner). It keeps the
largest owners by their share of the thin near-edge energy, summed over the types, until
those left out hold at most 1e-4 of each type's near-edge energy and of each box's; it
also keeps, for each target row (each unboxed target entry), the owners holding most of
that row's own thin near-edge energy until those left out hold at most 1e-4 of it, so that
a small feature's row is covered as a total is (the bound is on the thin energy left out,
not on the correction the full serving would have given it). Of the owners the types' and
the boxes' lines leave out it places a sample drawn with probability proportional to that
share (an owner a row's line keeps is placed whatever its draw; one
sampled owner stands for 32 expected ones, a probability of at least 1/128; the draw a
fixed hash of the owner's geometry, the same at any rank count). An owner neither kept nor
sampled is not placed at that field: its region reads raw under `NOT-PLACED-LOW-ENERGY`,
counted in `ByCause` `raw`, `RawByWord` and the coverage share that the summary word reads
(no new bar). A field with fewer than 4,096 3D owners places every one (one log line).
From the sample each field gives, per type and per target row (a box's row among them),
the estimate D ± 5 s of what the owners not placed would have added (Horvitz-Thompson: D
unbiased, s² an unbiased estimate of its variance). Were s the true spread, Chebyshev's
inequality would put the missing part inside D ± 5 s with a probability of at least 96 %
whatever the owners' terms; s is estimated from the same sampled owners, so the interval is
an estimate whose reliability is MEASURED, not proved: on two full chips every total inside
it (offline over redrawn samples 1,200 of 1,200 and 3,600 of 3,600; in chip runs 9 of 9, 12
of 12 and 36 of 36); on small test windows 87 to 98 % inside over 1,000 redrawn samples,
weaker where few owners are sampled; the expected sample is about the number of owners the
line leaves out over 32, whatever the number of 3D owners. One draw serves every field (the
hash reads the owner alone), so the fields' estimates are not independent: summing over
fields (modes, frequencies, sources), add their spreads s, not in quadrature. THE ESTIMATE
IS PRINTED ONLY WHERE AT LEAST 25 EFFECTIVE OWNERS WERE DRAWN ON THE ROW: n = (D/s)² ≥ 25,
n the effective number of sampled owners on the row (the number of equally weighted owners
that would give the estimate the same relative spread: 1 where a single owner was drawn,
however many the row holds). IT IS AN ESTIMATE, NOT A BOUND: it can miss where an owner
that was not drawn carries a large share of the loss, which no count of the drawn owners
can see. The 25 is Cochran's rule (n > 25 G₁², which keeps a 95 % normal interval's misses
near 5 %) for owners of equal corrections drawn at one p; with unequal corrections n counts
only the drawn owners and does not meet the rule. An owner drawn at probability p weighs
1/p, and with one such term D ± 5 s is about [-4 D, 6 D] whatever the row lost. In
`palace.json` as
`Placing` of the field or source (`Owners3D`, `Kept`, `Sampled`, `NotPlaced`; per type
`NearEdge`, `ThinNotPlaced`, `Estimate`, `Spread`; per target entry `Entry`, `Boxed`,
`ThinNotPlaced`, `Estimate`, `Spread`; for each, `EstimatedBySample` and
`ThinNotPlacedShare`; in J), in the `information` of each row of
`surface-participation.csv` (`3D models not placed: estimate D/U +- 5s/U of the row's
energy`, U the row's corrected energy: the estimate of what the owners not placed would
have added to it) and on a log line after the field's totals. The row's
`p corrected (fixed-trace)` = U / E_cons also moves, opposite in sign, by E_cons's own
share, which no line estimates: an owner not placed takes its cut-cell terms out of E_cons
(measured at most 3e-7 of the value on two full-chip pairs, a driven and an electrostatic
run, and on a small test window); `p corrected over the raw total` moves by U's share
alone. EACH ROW (a type's total, a target row) READS ONE OF THREE CASES: NONE ON THIS ROW
where no owner not placed holds the row's region (energy or area in the field's own
reading, whatever its thin energy: a region of thin energy 0 can still be served, as MA's
often is): its energy loses exactly 0 (`EstimatedBySample` false, `Estimate` and `Spread`
0); THE ESTIMATE D ± 5 s where at least 25 effective owners were drawn on the row
(`EstimatedBySample` true; an estimate that can miss, not a bound); else NOT
ESTIMATED BY THE SAMPLE: it prints n (rounded down to one decimal), its thin energy not
placed as a share of the row's
energy and of its own near-edge energy (the rule holds the latter at most 1e-4), and that
this is no bound of the loss, which is that thin energy's correction (larger or smaller
than it); `EstimatedBySample` false, `Estimate` and `Spread` null, so that no pair can be
read as an interval without ignoring the flag; the log line counts such target rows. A batch
places the union of its fields' owners; a field's outputs do not depend on its batch (the
union is on the batch's log line alone).
`"All"` places every stored model: run it to check the estimate on a new design. Known
limits: a field whose every target entry is boxed places every model (no Type ranks the
owners; said on the log); the Maxwell contact scale A_max is read over a field's booked
owners, so where the
full serving's largest amplitude sits on an owner not placed, a booked owner's refusal can
differ from the full serving's; an adaptive run decides the booked set again at each level
(an owner's draw, read from its geometry, stays the same while its key does), and the
settled test reads a changed booked set as the served set moving. A COST: an electrostatic
run serves the device cells of all its sources from one rule set only where they book the
same owners; where the rule acts, each source books its own and its device cells take
their own rules, a stage that grows with the sources of a batch and can cost more time than
placing fewer stored models saves; `"All"` keeps the one rule set.

THE DRIVEN POINTS CORRECTED (`"CorrectedFrequencies"` in the same block: a list in GHz).
Absent, every post-processed point of a driven run is corrected. Given, it names the sample
frequencies that are: each must be an explicitly sampled frequency of `"Samples"`,
matched and snapped as `"Save"`'s entries are (of an adaptive sweep, the same: the points
it post-processes; its reduced-order model is built as before). A point not named is not
served (no cut, no ledger, no stored model for it; the batch law and its cap count the
corrected fields only): its rows of `surface-participation.csv` keep their raw `p` and
`Q`, their corrected columns read NaN, their `reason` reads `frequency not
corrected (CorrectedFrequencies)`, their summary `DO-NOT-USE` and their `information`
`resolution not evaluated: frequency not corrected (CorrectedFrequencies)` (its resolution
is not read); `palace.json`'s `SurfaceResponse.V2Serving` counts them (`NotCorrected`) and
lists each in `Fields` with `Source`, `Frequency`, `Excitation`, `RawTotal` and `Corrected`
false; the log names each such frequency once (its corrected cells read NaN). A named
point's outputs are those of a run that corrects
every point; the run's once-counts (`Words`, `Records`, `SamplesOutsideElementByDesign`,
`SamplesUnconvergedAcceptedByImage`, the feet) read the corrected fields only.
Refused by name on an eigenmode or boundary-mode run and in the electrostatic block; refused
at load, before the mesh, where the run holds no new route (the switch off, or a library that
is not Version-4), every rank's stop naming the key. On an electrostatic, magnetostatic or
transient run the whole
`"SurfaceResponseCorrection"` block is refused already (it serves driven, eigenmode and
boundary-mode runs); an empty list is refused by the configuration schema (its reason is in
the root's lines above the stop; the other ranks' stop names the schema's check alone).

### Coverage of the response correction

Every corrected run (both solve families) measures how much of the surface energy the
correction actually covers. The definitions are energies of the RAW field:

  - ``W`` is the raw within-``R`` surface energy of an interface: its raw energy minus its
    energy outside the matching radius ``R`` (the corrected energies' own split). A cell
    (an eigenmode, a driven frequency and excitation, or an electrostatic source) sums
    ``W`` over the target interfaces of one interface `Type`. By definition, a
    postprocessing interface that no model targets has no correction radius, so its
    within-``R`` region is empty and its ``W`` is 0: it carries its raw energy, not
    corrected. Every share of a cell is over the TARGETED interfaces of its `Type` only; the
    raw energy on the `Type`'s untargeted interfaces is printed beside them.
  - ``U`` is the part of ``W`` where NO correction is applied in that cell (fail-closed:
    whatever is not served by an applied patch is uncovered, whatever diagnostic switch is
    on or off). ``U`` = missing + method gap: the missing share lies on uncovered features
    whose key the identification reports `Missing` (a library could hold a model for it);
    the method gap is the rest of ``U``. UNCOVERED IS NOT THE SAME AS KEPT RAW: of ``U``,
    the corrected total KEEPS the raw energy of the Missing class (the Unboxable and
    placement-rejected keys included), the DomainBoundary claims, the part of a
    `SpatialClusterPriority`-dropped window outside every matched cluster box, the
    conductor-consistency-excluded claims and the circulating loop remainder, and it DROPS
    the rest (neither a model's energy nor the raw energy is in the corrected total): the
    unpatched pairs, the excluded remainder, the unclaimed remainder and the part of a
    dropped window beyond every box or inside a box whose model is excluded at the
    excitation (the energy budget below lists every class). The
    method gap is a LOWER BOUND of what no library can cover today, so `NOT-ACHIEVABLE` is
    conservative.
  - HELD BY A BOX AS CONTEXT: a within-``R`` point that no kept class and no claim holds,
    whose foot lies on a piece of a `SpatialClusterPriority`-dropped coupon's window that
    the clip by the matched cluster boxes removed, is held AS CONTEXT by the boxes of that
    clip that contain the point. The coverage counts it as SERVED (out of ``U``; in the
    pending and no-status shares by the holders' models; in the denominator of the covered
    correction factor), because the coupon of such a box is taken to model its whole box
    (the code tests the point against the box only, never against the coupon's geometry).
    Served by context is a statement of bookkeeping, not of accuracy: the coupon's model is
    taken to include those edges, but no qualification of a coupon covers the energy at its
    context corners. CONTEXT IS SERVED ONLY BY A HOLDER THAT SERVES AT THAT EXCITATION: a box
    whose patch the conductor-consistency test excludes at the excitation (per excitation;
    from the excitation of the exclusion on under `"Exclusion": "Sticky"`; in the final
    electrostatic measurement of the corrected matrix, a patch excluded at any terminal)
    holds nothing. In an overlap with one holder excluded the point is held by the serving
    holder alone (labelled by it); a point that only excluded holders contain is INSIDE A
    BOX WHOSE MODEL IS EXCLUDED AT THIS EXCITATION: no model serves it and it is not kept
    raw, so it stays in ``U`` and is dropped (a bin of its own: its cause and remedy differ
    from those of a point beyond every box). A point held by two or more boxes lies in a BOX
    OVERLAP: its share is
    printed on its own, and a warning names the holders (the fabricated energy of that
    region may be counted by each holder; not measured). A point on such a piece that no
    such box contains is BEYOND EVERY BOX: no coupon models it and it is not kept raw, so
    it stays in ``U`` (reported only). No corrected value changes through this rule (under
    `MarkNotApplied` the mark follows the coverage, below): the
    claims, the Region apportionment and the corrected tables read the claims alone.
  - A served claim whose end point differs from the end point of the perimeter segment it
    lies on by arithmetic round-off only (at most 16 units in the last place per coordinate)
    is taken to end exactly there, so ``U`` no longer counts a convex vertex's exterior
    quadrant as uncovered because a claim end sits one round-off short of the vertex (0.8 to
    1.3 % of ``W`` on a refined test case). Only the coverage partition does this; the
    corrected values are unchanged. `palace.json` `SurfaceResponse.Coverage.ClaimEndCensus`
    and one banner line count, per run, the served ends so snapped and the kept-class ends
    (Missing, DomainBoundary, SpatialClusterPriority, conductor consistency) that are a
    round-off short of a segment end (counted, never changed: the corrected value then
    leaves that quadrant's raw energy out of its kept part), each with the largest distance
    and the exact quadrant energy concerned (served: the raw energy the snap gives back;
    kept: the raw energy at that vertex no kept class holds), the ends within round-off
    whose foot on the segment already reaches the vertex (round-off beyond: the end lies
    past the vertex; nothing is snapped and nothing is at stake), and the ends beyond
    round-off but within ``10^{-5} R`` (never snapped; their energy, all of the raw energy
    at those vertices, is an upper bound).
  - The pending-model share is the served energy on model-set labels that hold a model
    admitted with a non-`Qualified` `QualificationStatus` (or `LibraryQualified` false and no
    status), counted whole; the no-status-model share is the served energy on labels that
    hold a model whose record carries no `QualificationStatus` (information only: most 2D
    families of a library carry no qualification record today). A configuration with
    explicit models instead of a `"Library"` has no records at all: all of its served energy
    is no-status.
  - The covered correction factor is the corrected (fabricated) energy of the covered part
    divided by its raw energy, on the closed partition: the fabricated energy of the
    applied patches over the SERVED raw within-``R`` energy ``W - U``. The raw energy of
    conductor-consistency-excluded claims is NOT served (it is kept raw and counted in
    ``U``), so it is in neither term. A validated range must be derived on this same basis:
    a ratio that counts those claims in its denominator (the fabricated energy over the
    raw energy of every model claim, excluded ones included) is smaller than this factor by
    the factor ``1 + E_{CC} / (W - U)`` (``E_{CC}`` the excluded claims' raw energy)
    where such an exclusion is the only one of these terms that acts (a moved loop
    remainder, an end snap, an owner credit or the context held by a box also separates the
    two: the context's raw energy is in ``W - U``, so a range derived before the context
    rule on a cell with a dropped window inside a box is on the former basis), and equal to
    it where no exclusion, moved loop remainder, end snap, owner credit or context acts.

The files (plain text, the cell keys of the run's other tables; written as each mode,
frequency or source completes; under AMR in every iteration's directory; `nan` where a
value does not exist):

  - `surface-response-coverage.csv`: one row per cell and `Type`: `W within-R raw (J)`,
    `uncovered raw share of W`, `missing raw share of W`, `method-gap raw share of W`,
    `pending-model share of W`, `no-status-model share of W`, `covered correction factor`,
    `validated factor min`, `validated factor max`, `coverage status`, `regime status`,
    `partition within-R raw (J)` (the partition pass's own within-``R`` total: it differs
    from ``W`` by round-off only), `untargeted raw energy of the Type (J)` and `untargeted
    raw share of the Type interface energy` (over the targeted plus untargeted raw interface
    energy of the `Type`; `nan` when that total is 0), `loop remainder unserved (J)` (the
    circulating loop remainder that lies on no served claim) and `loop remainder of
    excluded patches kept raw twice (J)` (see below), and `method-gap raw share of W signed
    (before the clamp at 0)` (the method-gap share is clamped at 0; this column keeps the
    signed value, so that served plus Missing energy above ``W`` is never hidden; it never
    sets a status). A `Type` whose interfaces are all
    untargeted has a `NOT-TARGET` row: ``W = 0``, shares and factor `nan`.
  - `surface-response-uncovered-energy-by-key.csv`: one row per Missing-class key (the
    identification's feature `Hash`, written `sha256:` and its 64 hexadecimal digits, keys
    joined by `+`; every key or hash cell of an output table is written so, since a bare
    digest can read as a number; `palace.json` and the JSON records keep the bare digest: a
    reader that joins them strips `sha256:`): `class` (`Missing`, `Unboxable`,
    `PlacementRejected`),
    `reason` (the placement rejection's class), `method gap` (1 for Unboxable and
    placement-rejected keys), `features`, `portions`, `length (m)`, then per target
    interface `raw within-R energy[k] (J)` and `raw share of W[k]`. Where portions of
    several keys cover one perimeter piece, the row's key joins their hashes with `+`: such
    a row cannot be attributed to one key. A Missing key is a model to build; a
    PlacementRejected key has a model whose placement the geometry refused (its reason says
    why: the model or the layout must change); an Unboxable key has a signature no coupon box
    can hold (the chain cannot build it today).
  - `surface-response-near-edge-energy-budget.csv` (every corrected run): the NEAR-EDGE
    ENERGY BUDGET, one row per cell and `Type`: `W within-R raw (J)`, then every bin of the
    coverage partition as a raw share of ``W``, each within-``R`` point counted ONCE by the
    partition's first-list rule (the kept classes' own tables, such as
    `surface-response-uncovered-energy.csv`, integrate each class alone and can count a
    point that lies in two windows twice; the budget never does), then the mirror and the
    closure. What the corrected total does with each bin's raw energy:

    | Column (`... raw share of W`) | Corrected total |
    |:----------------------------- |:--------------- |
    | `served` (by a claim) | replaced by the model's fabricated energy |
    | `held by one box as context`, `held by a box overlap as context` | replaced by the holding coupon's model (bookkeeping; see above: only a holder that serves at that excitation holds context) |
    | `missing`, `missing on method-gap keys` | kept raw |
    | `domain boundary` | kept raw |
    | `spatial-cluster priority outside every box` | kept raw |
    | `conductor-consistency` | kept raw |
    | `loop remainder` (the part the partition moved out of the claims) | kept raw |
    | `unpatched pairs` | dropped |
    | `excluded remainder` (with `Diagnostics.ExclusionEnergy` only) | dropped |
    | `beyond every box` | dropped |
    | `inside a box whose model is excluded at this excitation` | dropped |
    | `unclaimed at a claim end`, `unclaimed on an edge without claims`, `unclaimed elsewhere on a claimed edge` | dropped |

    "At a claim end": the point's foot on its segment lies within ``0.05 R`` of an end of a
    piece of a kept class, a claim or the excluded remainder there. `spatial-cluster
    priority inside a box (part of its class; not in the sum)` = the points of the kept
    outside part that lie inside a matched box (kept raw AND inside a matched box; the
    mirror does not ask whether that box's model is excluded at the excitation).
    `context on a pending model` and `context on a no-status model` (parts of the two
    context bins; not in the sum) = the context the coverage counts in its pending and
    no-status shares, so that those shares without the context rule are the coverage's
    shares minus these. `closure (W minus the bins) share of W` = ``(W - \sum \text{bins}) /
    W``: 0 up to about ``\epsilon \cdot (E_{raw} / W)`` (``W`` = ``E_{raw}`` minus the raw
    energy beyond ``R``, ``E_{raw}`` the interface's raw energy, ``\epsilon`` the machine
    epsilon), never clamped; a value beyond that is a defect to report. The
    coverage's ``U`` = ``W`` minus the served and context bins; its missing part = the
    `missing` bin. A warning at the end of each adaptive level (a run without AMR: once, at
    its end) names the largest share held in a box overlap (with its holders) and the
    largest dropped share (with its parts).
  - `terminal-C-corrected-coverage.csv` (electrostatic terminals): entry (i, j) is the worse
    coverage status of sources i and j. The corrected matrix is formed with the FINAL patch
    weights, so a source measured before a later conductor-consistency exclusion is
    re-measured with the final exclusions for this file; each row also carries the source's
    final worst status, its largest uncovered share and whether it was re-measured. Its own
    rows in `surface-response-coverage.csv` keep the measurement that matches what they
    print.
  - Appended columns (every existing column keeps its position, name and value): the
    Maxwell `surface-Q-corrected.csv` gains `coverage Type`, `W within-R raw (J)`,
    `uncovered raw share of W` of the row's interface and `Type uncovered raw share of W`,
    `Type method-gap raw share of W`, `Type pending-model share of W`, `Type covered
    correction factor`, `coverage status`, `regime status` of its cell, then the row's
    `loop remainder unserved (J)` and `loop remainder of excluded patches kept raw twice
    (J)`; an untargeted interface's row reads its `Type`, ``W = 0``, `nan` shares and factor,
    `NOT-TARGET` and `NO-MODEL`; the electrostatic `surface-Q-corrected.csv` gains per
    interface `W within-R raw[k] (J)` and `uncovered raw share of W[k]`, then per `Type` the
    six columns suffixed with the `Type`; `surface-response-confidence.csv` gains `worst
    uncovered raw share of W`, `worst coverage status` and `worst regime status`.
  - INTERIM: every coverage-status column (`coverage status` in
    `surface-response-coverage.csv` and `surface-Q-corrected.csv`, `worst coverage status`
    in `surface-response-confidence.csv`, the entries and `source final worst coverage
    status` of `terminal-C-corrected-coverage.csv`) is read on the INTERIM bars below
    (placeholders until the status validation fixes them). The CSV column names carry no
    marker of it; `palace.json` (`SurfaceResponse.Coverage.Thresholds.Interim`: true) and the
    end-of-run banner ("interim thresholds") do.

The coverage status of a cell, on ``(U + U_{pending}) / W`` with the INTERIM bars of
`"Coverage"`: `OK` at or below `BuildTarget`, `LOW` at or below `MaxUncoveredShare`,
`PARTIAL` above; `NOT-ACHIEVABLE` when the method-gap share alone exceeds
`MaxUncoveredShare`; `NO-ENERGY` when ``W = 0`` (its shares print `nan`, never 0);
`NOT-MEASURED` when no partition exists for the cell (a SelfConsistent-only run of either
solve family, which evaluates no response on the raw field); `NOT-TARGET` for an untargeted
interface and for a `Type` with untargeted interfaces only (never counted as a covered
cell); `INCONSISTENT` when the signed method-gap share is below ``-10^{-9}``: the served and
Missing energy exceed ``W``, so the partition and the corrected total disagree: a defect to
report (never `OK`; ``U`` is printed as computed; the worst status of all);
`TARGET-NOT-SERVED` for a `Type` holding a configured target that no loaded model serves
(an interface of `TargetInterfaces`, or without that list any typed interface with
`EdgeDistances`, on which no loaded model has a fabricated surface: it is not corrected at
all, its corrected values are its raw values): its within-``R`` raw energy is in its
`Type`'s ``W`` and counts as uncovered, and the cell reads `TARGET-NOT-SERVED` whatever its
band (worse than every band, never `OK`); a startup warning names the interface. Every
cell whose status is not `OK` (`NOT-TARGET` aside) or whose regime status is `OUT` or
`NO-MODEL` (an `OK` cell that reads `OUT`: its correction factor is computed, NOT VALIDATED
in this regime; an `OK` cell whose only flag is `NO-RANGE` is not listed: a factor range is
no validity statement for a new design) is listed by the end-of-run banner, one line per cell and at most 40 such
lines (then one line counting the others), which names the bars as interim thresholds and
the untargeted interfaces once, and in `SurfaceResponse.Coverage` of `palace.json`: the
status counts, the regime counts, every flagged cell (`Flagged`: all of them, also those
beyond the banner's 40 lines), the counts of served pending and status-less models, `UntargetedInterfaces`,
`ConfiguredTargetsNotServed` (each such interface with its `Type` and the reason),
`CellSet` (the kind of cell key, the number of measurements, the `Type`s and the number of
cells: the rows of `surface-response-coverage.csv`), `"Complete": true`, `Level` and
`Levels`, and `DroppedWindows` (only when a cell holds context, a box overlap, a dropped
window's part beyond every box or inside a box whose model is excluded, or the mirror:
`Rule` the context rule's text, `Table` the near-edge energy budget's file name, and
`Overlaps` one entry per cell, `Type` and set of holders in a box overlap: `Cell`, `Type`,
`Holders` and its `raw share of W`). That block is written at the END of each solve (also
when no cell was measured:
`Cells` 0, `NoCellsReason` naming why, e.g. `RawFallback: NoMatchedFeature: no correction
applied`, and a banner line; with no cell and no reason `"Complete"` is false): `Level` is
the solve of the adaptive sequence that wrote it (1 = the initial mesh) and `Levels` the
largest number of solves (`Refinement.MaxIts` + 1; 1 without AMR). `"Final": true` is added
only once the AMR loop has ended (a run without AMR: after its only solve), by the run's
end-of-run write of the timing record (no load of `palace.json` of its own). Under AMR the
root output holds the last COMPLETED level until the next level writes, so a run killed
during a later level keeps an earlier level's block, which reads `"Complete": true` but
has no `Final`; a run killed during its first solve has no block at all, except an
electrostatic raw-fallback run, which writes its 0-cell block before the solve (killed
during that solve, it keeps that block; it has no `Final`). Only a block with
`"Final": true` is the coverage of a finished run; the tables of a killed run hold the
finished cells only. The expected cell set of a design (the cells a run should have
measured) and a coverage certificate are not written by this version.

The regime status says whether the covered correction factor lies in the range validated
for this library and excitation class (`ElectrostaticTerminal`, `Eigenmode`, `Driven`; a
file with a `Driven` range is refused by name in this version, because that class lumps
every driven excitation, so every driven cell reads `NO-RANGE`):
`IN` (the factor lies in the validated range; it does not say that the corrected value is
right), `OUT` (the covered part is corrected by a factor outside what was validated for
this library and excitation class; its physical cause is not established: it does not say
that the value is wrong, nor by how much), `NO-RANGE` (the factor is computed but NOT
VALIDATED in this regime: no validated range for the `Type` and class; every eigenmode and
driven cell reads `NO-RANGE` today, since the ranges of record are electrostatic only) or
`NO-MODEL` (nothing served: the factor prints `nan`). A regime status is a status,
never a correction: no value depends on it. It is no word of the designer table
(`surface-participation.csv`): a factor range is no validity statement for a new design
(candidate ranges from the benchmark's development windows marked `OUT` none of its 18
wrong cells and `IN` all of them). The ranges are data, not code: an optional
sidecar file named by `"Coverage": {"ValidatedRegime": <path>}`, a PARKED developer option
(refused by name without `"Developer": true`; no range file is shipped) (`Version` 1; `Library`
with the `Sha256` of the loaded library file, refused when it does not match; `Tolerance`
``\tau`` in ``[0, 0.1]``; `Ranges` of `Type`, `ExcitationClass`, `FactorMin`, `FactorMax`,
`N` (the number of validation windows, an integer of at least 1: printed in the banner) and
`Provenance` (a non-empty object or text), each required); `IN` when ``F_{min}/(1+\tau) \leq F \leq F_{max}(1+\tau)``. Without the file
every cell reads `NO-RANGE` (in `surface-response-coverage.csv` and `palace.json`; the
end-of-run line counting the `NO-RANGE` cells is printed only when a file is loaded). The product does not check on which basis a file's ranges were
derived: they must be on the basis of the covered correction factor above (the
fabricated energy over the served raw energy on the closed partition, the
conductor-consistency-excluded claims not served), and the range's `Provenance` should name
that basis in its rule text.

The configuration block, on both paths (`Solver.SurfaceResponseCorrection.Coverage` and
`Solver.Electrostatic.ResponseCorrection.Coverage`): `"Policy"` (`"Warn"`, the default, or
`"MarkNotApplied"`; any other value is an error; `"Abort"` is not in this version: the schema's
enum refuses it in a run with its generic message, like any other value), `"MaxUncoveredShare"` 0.05
and `"BuildTarget"` 0.02 (interim bars, FIXED: any other value is an error until the status
validation rules otherwise), and `"ValidatedRegime"` (a parked developer option, above).

`"Policy": "MarkNotApplied"` (not the default) prints no corrected value that a cell with a
marked coverage status was built from. The marked statuses are `PARTIAL`, `NOT-ACHIEVABLE`,
`INCONSISTENT`, `TARGET-NOT-SERVED` and `NOT-MEASURED` (`palace.json`
`SurfaceResponse.Coverage.MarkedStatuses`); `OK`, `LOW`, `NO-ENERGY` and `NOT-TARGET` cells
and every regime status never mark. Two fail-closed marks need no marked status: a
measurement without any coverage cell marks its whole values, and a coverage interface whose
`Type` has no cell marks that interface's values (both counted in `MarkedMeasurements` and
listed in `MarkedWithoutCell` with the reason). A marked cell prints the bare token `nan` and its value
moves to an appended column with the same header and the suffix ` partial (uncovered part
raw)` (nan where the cell is not marked): the value is the corrected value itself, the
covered part corrected plus, of the uncovered part, the kept-raw classes raw (the dropped
bins of the near-edge energy budget are in neither part, despite the suffix's words). The
mark follows the coverage it reads: what the coverage counts as served (a dropped window
held by a box as context included) sets the status, and so whether a value is withheld; the
value itself does not depend on it. Per interface of `surface-Q-corrected.csv` the `E` / `p` /
`Q` corrected, corrected fixed-flux and self-consistent columns follow the interface's `Type`
cell (the electrostatic `E` / `p` / `Q` postprocessed fixed-trace, fixed-flux and corrected
columns the same); the corrected normalizations (`E_norm` / `E_elec` corrected, fixed-flux,
self-consistent), the self-consistent frequency, the fixed-trace frequency shift and
corrected frequency, the magnetic domain correction and the self-consistent magnetic
frequency follow ANY marked cell of their measurement. An unmarked `Type` beside a marked one
keeps its `p` / `Q` (its normalization is the partial one: the appended column `not-applied
uncovered raw share of E_norm` / `E_elec` prints the raw within-`R` energy the marked cells
leave uncorrected over the raw normalization). Entry `(i, j)` of
`terminal-C-corrected.csv` is marked when ANY cell of the final measurement of source `i`
or `j` is (not by the worse-of-two status of `terminal-C-corrected-coverage.csv`); a
diagonal entry of `terminal-Cm-corrected.csv` when any entry of its row of `C` is; every
entry of `terminal-Cinv-corrected.csv` when any entry of `C` is; `palace.json`
`SurfaceResponse.TerminalCapacitance` prints null for a marked entry and the value in
`FixedTracePartial` / `SelfConsistentPartial`. On the eigenmode path the log's corrected
eigenvalue line names no value and the self-consistent mode-matching table is printed after
the modes are measured. The `palace.json` block gains `MarkedStatuses`, `MarkedCells`, `MarkedMeasurements`,
`MarkedWithoutCell` (when any) and `Flagged[].Marked`; the banner names the marked cells.
Every corrected table states each cell's mark EXPLICITLY in integer columns appended last
(`1` = the cells print `nan`, their values in the partial columns; `0` = printed as
computed): `surface-Q-corrected.csv` of a Maxwell run `coverage mark E_norm` (the row's
`E_norm` corrected, corrected fixed-flux and self-consistent cells) and `coverage mark
E_surf` (the row interface's `E` / `p` / `Q` corrected, corrected fixed-flux and
self-consistent cells); `surface-Q-corrected.csv` of an electrostatic run `coverage mark
E_elec` (the source's `E_elec` postprocessed fixed-trace, fixed-flux and corrected cells) and
`coverage mark[k]` per interface `k` (its `E` / `p` / `Q` postprocessed fixed-trace,
fixed-flux and corrected cells); `surface-response-confidence.csv` `coverage mark
measurement` (the row's frequency and magnetic cells above); `terminal-C-corrected.csv`,
`terminal-Cm-corrected.csv` and `terminal-Cinv-corrected.csv` `coverage mark[i][j]` (entry
`(i, j)`, fixed-trace and corrected). A reader keys on these headers exactly, never on a
`nan` token. No computed number changes and every
raw column is unchanged. For a marked cell, the shares of the uncovered-energy and portion
tables (`surface-response-uncovered-energy.csv` and the conductor-consistency, domain-boundary,
spatial-cluster-priority and exclusion portion tables) are taken on its PARTIAL corrected
energy, the value of its ` partial (uncovered part raw)` column: a share is a diagnostic, not
a corrected value, and the marked number is printed on purpose in that column (the banner
says so in one line). The product prints no uncertainty band: a reader of its tables
alone has the coverage and regime columns but no uncertainty statement. `"Warn"` prints
every value as before.

The corrected surface energy of a Maxwell run keeps raw the energy of the
conductor-consistency-excluded patches' claims and, separately, the circulating loop
remainder of every patch with a remainder, the excluded ones included: where an excluded
patch has a loop remainder, that part of its raw energy is counted twice and the printed
corrected energy is overstated by it (a known open item of the corrected bookkeeping; the
coverage outputs do not change it). The column `loop remainder of excluded patches kept raw
twice (J)` prints that amount, integrated on its own; the coverage partition counts every
point once.

Before the solve, the log prints one stage-0 line: per interface `Type`, the length of the
Missing-class uncovered portions on the `Type`'s target interfaces over the length of
their perimeter, with the method-gap (placement-rejected or unboxable) length beside it
("n/a" for a `Type` with no target interface), and the identification's all-feature
figure, unmatched / (matched + unmatched) length ("n/a" when the features were read from
the response-geometry cache). It is a LENGTH figure: it is not the energy share, and a
small value does not mean good coverage: on one device, 0.83 % of the perimeter by length
stood beside 22 to 60 % of ``W`` by energy uncovered in some modes.

A coverage status is about coverage only; the regime status says whether the covered
part's correction factor lies in the range validated for this library and excitation
class; NEITHER says that the mesh of the solve resolves the field at the correction
radius.

### Resolution census of the response correction

The fixed-trace correction samples the thin-metal solution on the coupon contour, between
``R`` and ``\sqrt{2} R`` around the edge, and replaces the raw energy within ``R``. It can
only be right where the mesh resolves the field at that distance. Every corrected run (both
solve families, every AMR level) therefore reports an edge-resolution census of the trace
contour, controlled by `"Resolution"` in the correction block (`"Enabled"`, default `true`
whenever the correction is on; `"BarsFile"`, optional). The census changes outputs only: no
corrected value, coverage status or policy reads it.

The measure was tested offline, in-sample, on 64 graded electrostatic window cases of two
windows (selected from three measures on those same cases; a thin margin): for each applied
patch, the knots are the basis points of its runtime model (a curvature blend uses its
anchor's), placed as the correction places them; the owner of a knot is the mesh element
containing it (the correction's own point locator, no fallback search; a knot on a face
shared by several elements takes the one of the LARGEST longest edge, so a knot never reads
finer than any element containing it (a patch's size, the lower median over its knots, can
still read finer than the coarsest element holding one of its knots), and on a given mesh
the reading does not depend on the rank count (an AMR run's refined mesh itself may differ
by rank count)); its size is the owner's LONGEST EDGE (its own vertices: a nonconforming
leaf's hanging nodes do not enter); the patch's size ``h`` is the LOWER median over its
located knots, and the patch is NOT-EVALUATED when it has no knot or fewer than half of them
are located. With
``m = h / R`` the patch is RESOLVED when ``m \le b_5(p)``, MARGINAL when ``m \le b_{10}(p)``
and UNDER-RESOLVED otherwise, at the solve's order ``p`` (order 5 and above use the order 4
bars). The built-in bars are INTERIM placeholders from a two-dimensional map at
``R = 1.9`` µm ONLY: order 1 ``-`` / 0.266, order 2 0.541 / 1.328, order 3 0.541 / 2.597,
order 4 1.328 / 3.242. A run whose matching radius differs from 1.9 µm (relative 10⁻⁶)
reads NO-BARS unless `"BarsFile"` gives bars for its radius (a JSON file
`{"RadiusMicrons": R, "Bars": {"1": {"b5": null, "b10": x}, ..., "4": {...}}}`; a file of
another radius than the run's is a configuration error).

Per cell (source, mode, or frequency and excitation), interface `Type` and plane (every
plane, and each plane: the patch origin's ``z`` rounded to 0.1 µm), the shares of the
patches' fixed-trace fabricated energy of the postprocessed response on RESOLVED,
MARGINAL, UNDER-RESOLVED and NOT-EVALUATED patches give the status: NOT-EVALUATED when more
than half of the energy is on patches without a reading (or the cell has no energy),
RESOLVED when at least 90 % is on RESOLVED patches, UNDER-RESOLVED when more than half is
on UNDER-RESOLVED patches, MARGINAL otherwise (INTERIM share placeholders). The energy
quantiles `m10`, `m50` and `m90` of ``m`` come from a histogram of 600 bins in
``\log_{10} m \in [-3, 3]`` (bin centres: 0.01 decade resolution). They are written to
`surface-response-resolution.csv` (top level, one row per cell, `Type` and plane, also with
`Diagnostics.Directory`), to `palace.json` `SurfaceResponse.Resolution` (the measure, the
radius, the bars and their source, the knot counts, the status counts, the worst status
per `Type`, the flagged cells, the PREFLIGHT rows, `"Complete"`, `Level` / `Levels` and
`"Final"` like the coverage block) and to one banner line per `Type`. The status counts,
the worst status per `Type`, the flagged cells and the banner's `m50` range, share beyond
``b_{10}`` and count of cells not RESOLVED are taken over EVERY cell, each plane and the
all-planes cell: a `Type` whose energy on one plane is not RESOLVED never reads RESOLVED.
They count DISTINCT readings: in a run with a single plane each plane cell repeats the
all-planes cell of its measurement and `Type` (the same patches), and such a plane cell is
counted once (`"RepeatedPlaneCells"` gives how many; the table keeps both rows; `"Cells"`
counts the table's rows). `"Flagged"` lists at most the first 200 flagged cells;
`"FlaggedCount"` counts every DISTINCT flagged reading; `surface-response-resolution.csv`
keeps every row, so in a run with a single plane its flagged rows can exceed
`"FlaggedCount"` (a layout with many planes reaches the cap sooner). A run that measures no
cell (a raw fallback that applies no patch) names its reason in `"NoCellsReason"`, as the
coverage block does; without a reason it does not read `"Complete"`. With `PatchEnergy`,
`surface-response-resolution-patches.csv` gives every patch's reading. A SelfConsistent-only
run has no postprocessed energy: its cells are NOT-EVALUATED; with `"Enabled": false`
nothing is located and every cell reads NOT-EVALUATED (reason `disabled`).

Read the census of a run only from a `palace.json` whose `SurfaceResponse.Resolution` has
`"Final": true` and the `Level` / `Levels` you intend (for an AMR run, the last level). A run
ended inside a level keeps the previous level's block without `"Final"` (in the iteration
directory) and may leave a truncated top-level `palace.json`; the top-level
`surface-response-resolution.csv` has no level column and may already hold rows of the
level that did not finish.

Before the first solve of each level, the log prints a PREFLIGHT line per `Type` and plane,
and `SurfaceResponse.Resolution.Preflight` records each row: ONE resolution verdict, the
per-iteration table's word (its rule and its verdict data, below) of the census weighted by
length, since no field exists before a solve, with no convergence evaluated: `MARGINAL`
(``m_{90} \le 2 B``), `UNDER-RESOLVED` (``m_{90} > 2 B``), `NO-BARS` (orders 1 and 5 and
above) or `NOT-EVALUATED` (no reading); never `RESOLVED`. It is the word the table prints
at a first iteration, there from the energy-weighted census. The weights: an edge patch its
longitudinal cell length; a spatial patch (corner and cluster models; no cell) as much as
edge patches with as many knots (its knot count times the edge patches' cell length per
knot of the same `Type` and plane; by its knots alone where there is no edge patch); each
times the patch's model weight, so that an interpolated feature (two or three models, each
with its own patches, their weights summing to 1) counts its edge once, as the energy
census does (`EdgeLength` is then the length the census reads, once per edge).
`LengthM90` is that census's 90 % quantile of ``h/R`` (the bin-centre rule of the energy
census); `Status` its word; `EdgePatches`, `EdgeLength`, `SpatialPatches` and the shares
`EdgeShares` / `SpatialShares` by the census bars below stay as numbers (no word is made of
them). On measured meshes this word agreed with the table's first-iteration word on 225 of
225 first levels of three designs' ladders and on 21 of 21 rows of the merge tier. It can
read better than the table's later word: a length-weighted ``m_{90}`` does not see a short,
coarse stretch that carries the field (a junction lead: the v1 transmon mesh refined once at
order 4 reads `MARGINAL` before the solve and `UNDER-RESOLVED` in the table after it).
Hence THE FLAG OF CELLS BEYOND TWICE THE BAR: where at least one patch of a row's census is
coarser than twice the bar (``h/R > 2 B``, ``2`` being the verdict's `UnderResolvedFactor`;
``h/R`` read by the census's bin centre, as the table's ``m_{90}``), the PREFLIGHT line
adds
`cells beyond twice the bar: <share> % of the length, largest h/R <m>: may read UNDER-RESOLVED after the solve`,
and the rows of that `Type` in a PreflightOnly `surface-participation.csv` add the flags
word `cells beyond twice the bar: may read UNDER-RESOLVED after the solve` (its region
rows too). Every `Preflight` row records
`UnderResolvedLengthShare` (the share of the census weight with ``h/R > 2 B``; `0` when
none, `null` at orders without a bar) and `LargestM` (the largest ``h/R``). THE
GUARANTEE: WITHOUT THE FLAG NO CELL IS BEYOND TWICE THE BAR, so the table's energy-weighted
``m_{90}`` cannot exceed ``2 B`` on that mesh whatever the field: a pre-solve `MARGINAL`
without the flag cannot become `UNDER-RESOLVED` after the solve (a `Type`'s all-planes
census reads every patch the table's census of that mesh can weigh, a box's included, with
the same ``h/R``). At orders without a bar there is no flag. On refined levels the
pre-solve word can also read `UNDER-RESOLVED` where the table reads `MARGINAL` (101 of 678
ladder rows).

RESOLVED IS NECESSARY, NOT SUFFICIENT: it says that the mesh at the trace contour is as fine
as the interim bars ask, never that a corrected value is accurate (the exact-trace floor,
coverage, the regime and every other three-dimensional error remain). The bars and share
placeholders are interim, in-sample and valid for ``R = 1.9`` µm ONLY; their transfer from
electrostatic windows to eigenmode chips is a hypothesis. An UNDER-RESOLVED or MARGINAL
reading asks for a finer mesh near the metal edges, with the bar values as the target: at
orders 2-3 RESOLVED needs ``h \le b_5 R = 0.541 R`` (about 1.03 µm at ``R = 1.9`` µm), at
order 4 ``h \le 1.328 R`` (about 2.52 µm); order 1 has no RESOLVED bar (MARGINAL needs
``h \le 0.266 R``, about 0.50 µm). AMR prints its census per level.

Under AMR the census follows the refined mesh: the patches are identified once, on the
first mesh, and the census and the corrected values of each level are those of that
level's mesh. Because a knot on a face shared by several elements takes the LARGEST owner,
refinement on one side of a face only does not lower that knot's size: the census can read
coarser than the finer side, never finer (the conservative side). `PreflightOnly` evaluates
the census of the first mesh without a solve: it builds the FE space and the response
operator as a corrected run does before its first solve (no system matrix is assembled and
nothing is solved; a wave port's boundary-mode matrices are built with the space operator)
and prints the same knots and PREFLIGHT lines, writes the same
`surface-response-resolution-patches.csv` (with `"PatchEnergy": true`) and the same
`SurfaceResponse.Resolution` block of `palace.json` (`Knots`, `Preflight` and the bars;
`"Cells": 0`, `"NoCellsReason": "PreflightOnly: no solve"`) and, where the impedance-metal
rule acts, the same `SurfaceResponse.ImpedanceMetalRule` record (its regime and served-`Ls`
lines). The energy-weighted census (`surface-response-resolution.csv`, the banner) needs the
solved field and is not written. On a designers' chip (31,759 features, 1.6 million
patches, 115 million unknowns, one node of 192 cores) the census was printed about 114
minutes after the start (measured before the matrix-step prediction, which adds one
eigendecomposition per model on the root; not re-measured), against 72 to 76 minutes for a
solve-form run to reach the same census: the manifest pass comes first (about 100 minutes,
36 of them its knife-edge census, a preflight-only diagnostic), and the census operator
reuses that pass's identification (about 12 minutes more).
A preflight that ends by its default `GeometryFailurePolicy` (`FailClosed` with the key
absent; exit status 3) prints its summary line as before, then builds this census as a
solve-form run builds it under its own default `RecordRaw` (raw recorded for the failed
geometry; a line after the census names how many features), and then ends with exit status
3; with `"GeometryFailurePolicy": "FailClosed"` set (a solve-form run aborts too) no census
is built and the log names `"RecordRaw"` as the value that gives it, also when only the
response operator's construction records a fallback. Wherever a solve-form run stops before
its census (`"UnmatchedPolicy": "Error"` with missing requirements, a library its reader
refuses, a placed discovery placeholder, a response model whose fabricated domain matrix its
matrix step refuses (a negative-energy mode beyond roundoff, by the operator's own test), or
a library file the operator's model loop refuses: a basis-point, domain-matrix or
surface-matrix file that cannot be read, holds a cell the table parser refuses (text, a
binary file, a cell beyond the header's columns: read in one pass by the parser's own
rules without stopping, since a build without MFEM exceptions cannot catch the parser's
stop), or does not fit its basis points (a missing column or entry, a non-finite entry,
another size), a
surface-matrix file that reads but lacks a mapped coupon's response (a header-only file),
blend sources without the same coupon interfaces, or interface mappings without surface
matrices), `PreflightOnly` builds no census, prints one line
`Resolution census: not evaluated: <why> (a solve-form run stops there)`
and ends with the exit status it had before the census existed (0, or 3 after a
`FailClosed` summary). For the library files the line names EVERY model the loop refuses,
each once, with EVERY refused file's message in the loop's order (basis points, domain
matrices, the matrix step, the interface mappings, surface matrices, the blend, the coupon
check; the first is the one the solve form stops with; a model whose basis-point file is
refused adds `(its matrices are not checked without its basis points)`):
`response model "<name>": <message> <message>`, models separated by `; `. Every census
that is not evaluated (these reasons, an explicit `"GeometryFailurePolicy": "FailClosed"`,
a whole-run raw fallback, a problem type without a census) is named by its one line, and
the same line is
`SurfaceResponse.ResolutionCensusNotEvaluated` of `palace.json` (absent when the census is
built). On `"PatchConstruction": "Legacy"` (a developer option) the requirements
manifest's `Complete` is the features comparison's: the `"UnmatchedPolicy": "Error"` line
can be printed where `Complete` is true (the legacy builder cannot serve a feature, and a
solve-form run stops there).

### The per-iteration table of the response correction

Every corrected electrostatic, eigenmode or driven run writes `surface-participation.csv` at
the top level of its output directory: one row per (adaptive iteration, point, excitation,
interface), the same 28 columns for the three problem types, appended at the end of every
converged level (the file of a finished run holds every level; the iteration archive leaves
it at the top level; a new run in the directory replaces it; a level whose solve did not
converge adds nothing). It changes no other output. The columns: `iteration` (1 = the first
mesh), `unknowns` (the level's global unknowns), `problem`, `point` (the terminal index; the
mode index; the 1-based index of the output frequency in its excitation's sweep), `f (GHz)`
(the mode's Re{f}, the output frequency; `nan` for electrostatics), `exc` (the driven
excitation; 0 otherwise), `interface`, `Type`, `scope`, `p raw`, `p corrected (fixed-trace)`
(the fixed-trace postprocessed participation, the `p_surf postprocessed fixed-trace` column
of an electrostatic `surface-Q-corrected.csv` and the `p_surf corrected` column of a Maxwell
one: the same values; never another corrected column), `summary` (`OK`, `CHECK`,
`DO-NOT-USE`, `NOT-TARGET` or `NOT-COMPUTED`: below), `corrected / raw`, `Q raw`,
`Q corrected`, `resolution`, `h/R m90`, `h/R m50` (the row's census cell), `coverage`,
`uncovered+pending share of W`, `change corrected (fraction)`, `change raw (fraction)` (``p_k / p_{k-1} - 1``
against the joined row of the previous level, a fraction, information only; the log prints
it in %), `change per doubling (%; an interface row: its Type's)` (the indicator below; an
`interface` row prints its `Type`'s, the value its words are of, beside its own plain
change), `convergence`, `S corner+cluster share (fraction)` (below), `flags`,
`information` and `reason`. `scope` names THE VALUE a row's verdicts are
of: `Type` (interface 0: the sum over the `Type`'s whole target interfaces of the point,
``Q = 1 / \sum 1/Q_i``; the value the rule was measured on), `region` (an entry with a
`Region`: its box value) or `interface` (one whole interface: its own p and change, and its
`Type`'s indicator and words). A `Type` row reads its `Type`'s cells; a `region` row reads
cells of its own: the census of the patches that add to the box, each patch's fabricated
energy counted with its region share, and a coverage cell of the box interface alone, so a
box on coarse elements reads UNDER-RESOLVED where its `Type` does not. No value is withheld:
`p corrected` is printed whatever the verdicts (`nan` only for an interface that is not a
response target, reason `NOT-TARGET: raw only`, and on a raw fallback run, reason
`RawFallback: <classes>`); `flags` lists the bad words only: the verdicts not met
(resolution, coverage, convergence), a failed Maxwell gate of the value (below),
`developer: MarkNotApplied` where that policy marked the cell,
`metal law not served: raw there` and `library mismatch tolerated`; `information` lists words that are not verdicts
(`Ls sheet served as PEC`, the two `S` words, `R/rho <v> above 0.25`, `MA not certified`).
Neither prints a regime or confidence word (the developer tables keep both). `S corner+cluster share (fraction)` is the share of the row's
within-R corrected energy (its census cell's fixed-trace fabricated energy: the `Type`'s, or
the box's) served by spatial-basis models, corner and spatial-cluster models, whose map of
the device trace onto their 16-knot rings is not within 1 % on the library's own corner
test: at ``S \ge 5`` % a held-out reading found SA off by up to ``5 S`` points and MS by up
to ``6 S`` (``S`` below 5 %: no effect seen), and `information` adds
`S >= 5% on corner and cluster models`; with more than 10 % of that energy on
spatial-cluster models it adds `S over 10% on cluster models`. Information only: no value
changes (`nan` without a census reading, on a `NOT-TARGET` row and on a `PreflightOnly`
row). Rows join the previous level's row of the same point, excitation and
interface; a driven row only at the same frequency (10⁻¹² relative). Each row keeps the
history of its value through these joins.

The summary word of a row, decided in this order: `NOT-TARGET` on a `NOT-TARGET` row and
`NOT-COMPUTED` on a `PreflightOnly` row; `DO-NOT-USE` when the value is raw where a
correction is due (`metal law not served: raw there`, coverage `TARGET-NOT-SERVED`), when
its resolution reads `UNDER-RESOLVED` (or `UNDER-RESOLVED-UNTESTED`) or `NOT-EVALUATED`,
when `p corrected` is not a number, or when `"Policy": "MarkNotApplied"` marked its cell;
else `OK` when the row is an `SA` or `MS` value whose resolution reads `RESOLVED` or
`RESOLVED-UNTESTED`, whose coverage reads `OK`, with no failed Maxwell gate and no
tolerated library mismatch, and that is not a box (`region`) row while the bars' region
scope is untested (`TestedScopes` without `"Region"`, as the built-in bars); else `CHECK`
(a served value the run cannot certify: `MARGINAL`, `NO-BARS`, coverage `LOW` / `PARTIAL` /
`NOT-ACHIEVABLE`, a failed gate, a tolerated mismatch, a box row under such bars, and every
`MA` row, whose `information` reads `MA not certified`). `OK`
says that the run's own checks pass; it cannot say that a value is right on a geometry no
thick reference covers. The Maxwell gates of the value (eigenmode and driven rows with a
fixed-trace estimate; the electrostatic path computes none of them) add a flags word with
the number and its limit when they fail: `kR <v> above 0.1`, `loop residual <v> above 0.05`
(the response-weighted loop residual), `loop fraction <v> above 0.01` (the loop-response
fraction above its limit), `library distance <v> above 0.8` and
`boundary law not verified`; the log names them in a Warning. THE RECORD of the word on the
benchmark's 188 graded `SA` and `MS` cells against thick references: `OK` 98 within 5 % and
1 beyond (an electrostatic window's `SA` at -5.14 %, 0.14 points past the bar), `CHECK` 27
and 12, `DO-NOT-USE` 6 and 44; the `OK` cells of the held-out windows are within 5 % on 25
of 25 (13 windows of 11 designs carry `OK` cells). BY PROBLEM TYPE: electrostatic and driven
cells read `OK` on the benchmark (98 of 99 within 5 %, the one exception above); NO
eigenmode cell reads `OK` there yet. BY SCOPE: every `OK` cell is a `Type` value; NO box
(`region`) value reads `OK` in v1 yet: a box row reads `CHECK` while the bars' region scope
is untested, because no box value has read `OK` on the benchmark and a box's census reads
its own patches (optimistic on junction boxes); the benchmark is to test the bars on boxes.
`OK` is a 5 % word only (44 of the 99 are within 2 %), and it has no record on a whole chip.

An eigenmode's index can change between levels, so its rows join the previous level's mode
that is the same physical mode, by its fingerprint: the raw participations of its whole
interfaces with the magnitudes of its lumped ports' energy participations (`port-EPR.csv`; a
junction mode sits on its own junction, while the surface participations of modes of one
field are nearly parallel, cosines 0.997-0.9993 on a measured device). Mode ``m`` joins the
previous mode ``j`` nearest to it in Re{f} when (1) ``|f_m - f_j|`` is below half the
distance from ``f_j`` to its nearest other previous mode, (2) ``m`` is the current mode
nearest to ``f_j``, (3) their fingerprints overlap by at least 0.9 (cosine), (4) the join is
unique: no other previous mode whose fingerprint overlaps ``m``'s by 0.9 lies within
``2 |f_m - f_j|`` of ``f_m``, and (5) ``j``'s rank in frequency among the previous modes of
``m``'s field (overlap at least 0.9) equals ``m``'s among the current modes of ``j``'s
field. A mode whose match is not unique is UNMATCHED for that level and its indicator reads
`MOVING: UNMATCHED`: the safe side, never the neighbour's history. A mode of the same field
entering or leaving the solved window below a mode changes its rank, so it is UNMATCHED for
one level. The log prints every join and every UNMATCHED mode with the two frequencies and
the overlap. On the five modes of one design shifted uniformly by 0 to 4 GHz (801 shifts,
4005 joins), these conditions made no wrong join (conditions (1)-(3) with the surface
participations alone made 152) and kept the 240 right ones.

The verdicts. The indicator of a value ``p_k`` at a level of ``N_k`` unknowns is the change
per doubling of the unknowns against the LATEST earlier level ``j`` of its history with
``N_k \ge G N_j``, read only when the value's own cell census fell since then,
``m_{90,k} \le F\, m_{90,j}``: ``g_k = 100\, |p_k / p_j - 1| / \log_2(N_k / N_j)`` (% per
doubling). `convergence` reads `SETTLED` when ``g_k < T`` and `MOVING` otherwise; ``g_k`` is
not evaluated, and the word reads `MOVING: FIRST-ITERATION` (the first level, every fixed
mesh), `MOVING: UNKNOWNS-GREW-<20%` (no earlier level that much smaller: rounds that refine
a few elements say nothing about the error), `MOVING: UNMATCHED` (no row of the previous
level joined: an eigenmode with no match, a new driven frequency or interface),
`MOVING: ZERO-ANCHOR-VALUE` (``p_j = 0``), `MOVING: NO-VALUE` (``p_k`` or ``p_j`` not
finite) or `MOVING: CELL-NOT-REFINED` (the value's own census did not fall: on a large
device the unknowns can grow elsewhere while this value's edges stay as they were, and no
change then means nothing); ``g_k = T`` reads MOVING (strict). The plain change is not a
stopping rule. `resolution` reads RESOLVED when the cell census ``m_{90} \le B(p)`` AND the
value is SETTLED, UNDER-RESOLVED when ``m_{90} > 2 B(p)``, MARGINAL otherwise
(``m_{90} = B`` with ``g < T`` is RESOLVED; NO-BARS at orders 1 and 5 and above, which have
no bar, the indicator still printed; NOT-EVALUATED without a census reading); the census
alone does not resolve a value, so A SINGLE SOLVE NEVER READS RESOLVED. The interim share
rule of `surface-response-resolution.csv` is unchanged there and is not the table's word.
The numbers are data: the built-in values are the file
`palace/models/surfaceparticipationverdict.json` of the source tree (embedded at build
time), ``G = 1.2``, ``F = 0.95``, ``T = 1.0`` % per doubling, ``B = 1.7 / 2.0 / 4.0``
(``h/R``) at orders 2 / 3 / 4, and the problem types the rule was tested on (electrostatic);
the optional `"Verdict"` member of the `Resolution.BarsFile` file replaces them:

```
"Verdict": {"MinUnknownsRatio": G, "MaxCensusRatio": F, "MaxChangePerDoublingPercent": T,
            "CensusBarOverR": {"1": null | B, ..., "4": ...}, "UnderResolvedFactor": 2,
            "TestedProblems": ["Electrostatic"], "TestedScopes": ["Type"],
            "Interim": false, "Provenance": "..."}
```

While data are interim the words read `SETTLED-INTERIM` and `RESOLVED-INTERIM` and the
headers say INTERIM; on a problem type the rule was not tested on (eigenmode, driven) they
read `SETTLED-UNTESTED` and `RESOLVED-UNTESTED` and the headers say NOT YET TESTED; such
rows stay flagged. `TestedScopes` names the census the bars were graded with (it must name
`"Type"` and may name `"Region"`): the box values of the data were graded with their cell's
census, while a `region` row reads the census of its own patches, which reads finer for
junction boxes (2.85 against 3.27 ``R`` on one measured level), so with `["Type"]` the
resolution words of `region` rows read `RESOLVED-UNTESTED`, `MARGINAL-UNTESTED` and
`UNDER-RESOLVED-UNTESTED` (their convergence word and its guard on the box's own census are
unchanged) until the box values are graded with their own census; until then a box row's
summary reads `CHECK`. They were measured on 634
values of three designs (two electrostatic windows and the junction boxes of a third; one
eigenmode design; perfect conductors; ``R = 1.9`` µm): SETTLED values within the bar were
within 5 % of a thick-metal reference in every case (39 values), the safe ``T`` per design
was 1.26 / 1.28 / 2.97 % per doubling, a value printed RESOLVED was up to 4.0 % off (26 of
39 beyond 2 %), and ``B`` is the edge of the tested domain, not a size that gives 5 %.
SETTLED cannot see a bias of the library or of the reference. NOT SUPPORTED by these data
(the words are printed but not validated): a 2 % target; eigenmode values (no eigenmode
value settled within the ladders' size bound, so none read RESOLVED there); driven problems;
Ls sheets; the etched pocket; whole chips; stretched elements (the census reads the longest
edge); orders 1 and 5 and above; box values other than junction boxes; per-interface values
(the rule was measured on `Type` totals and box values); designs beyond those three. For an
eigenmode the history must follow the same physical mode across the rounds (the match
above). The log prints the eigenmode joins and the values (the `Type` rows and the targeted
`region` rows) in short form at the end of each level (above 40 values, one line per `Type`
and scope with the ranges of the raw and the corrected values), and `palace.json` records
`SurfaceResponse.ParticipationTable` (the file, the levels, the rows and the verdict data
with their source).

A `PreflightOnly` run solves nothing, so it computes no value and no convergence:
its `surface-participation.csv` holds one row set of iteration 1 (the first solve's
unknowns), `point` and `exc` 0, one row per target interface and its `Type` totals, in
which every number is `nan` (also `h/R m90` and `h/R m50`, the energy-weighted census
of a solve), `resolution` reads the table's own word before a solve (the `Type`'s
all-planes word of the PREFLIGHT line above: `MARGINAL`, `UNDER-RESOLVED`, `NO-BARS` or
`NOT-EVALUATED`, never `RESOLVED`; a `region` row `NOT-EVALUATED`: a box has no census of
its own before a solve), `coverage`, `convergence` and `summary` read
`NOT-COMPUTED`, `information` reads `MA not certified` on an `MA` row and nothing else (no
`Ls` sheet or `S` word: those words qualify a value), `flags` reads `PREFLIGHT-ONLY` followed by `; cells beyond twice the bar: may read UNDER-RESOLVED after the solve`
on every row of a `Type` whose census has a cell beyond twice the bar (the flag above; its
region rows too), and `reason` says why
(`PREFLIGHT-ONLY: no solve; values not computed; resolution = the table's rule on the census weighted by length (no field before a solve); no convergence evaluated: never RESOLVED`);
`SurfaceResponse.ParticipationTable` records `"PreflightOnly": true`. The pre-solve word
and the word of the first solve are the same rule on two weights (length, energy) and may
differ on the same mesh. A run whose targets are all Regions has no word in the table:
read the PREFLIGHT line.

## Electrostatic Simulations

For electrostatic simulations, the Maxwell capacitance matrix is computed in the following
manner. First, the Laplace equation subject to Dirichlet boundary conditions is solved for
each terminal with boundary ``\Gamma_i`` in the model, yielding an associated voltage field
``V_i(\bm{x})``:

```math
\begin{aligned}
\nabla\cdot(\varepsilon_r\nabla V_i) &= 0 \,,\; \bm{x}\in\Omega \\
V_i &= 1 \,,\; \bm{x}\in\Gamma_i \\
V_i &= 0 \,,\; \bm{x}\in\Gamma_j \,,\; j\neq i \,.
\end{aligned}
```

The unit voltage on ``\Gamma_i`` is that of the nondimensionalization,
``\sqrt{Z_0} \approx 19.41`` V, reported in `terminal-V.csv`. The energy of the electric
field associated with any solution is

```math
\mathcal{E}(V_i) = \frac{1}{2}\int_\Omega\varepsilon_r\bm{E}_i\cdot\bm{E}_i\,dV
```

where ``\bm{E}_i=-\nabla V_i`` is the electric field. Then, the entries of the Maxwell
capacitance matrix, ``\bm{C}``, are given by

```math
\bm{C}_{ij} = \mathcal{E}(V_i+V_j)-\frac{1}{2}(\bm{C}_{ii}+\bm{C}_{jj}) \,.
```

## Magnetostatic Simulations

Magnetostatic problems for inductance matrix extraction are based on the magnetic vector
potential formulation:

```math
\begin{aligned}
\nabla\times(\mu_r^{-1}\nabla\times\bm{A}_i) &= 0 \,,\; \bm{x}\in\Omega \\
\bm{n}\times(\mu_r^{-1}\nabla\times\bm{A}_i) =
    \bm{n}\times\bm{H}_i &= \bm{J}_s^{inc} \,,\; \bm{x}\in\Gamma_i \\
\bm{n}\times(\mu_r^{-1}\nabla\times\bm{A}_i) &= 0 \,,\; \bm{x}\in\Gamma_j \,,\; j\neq i \,.
\end{aligned}
```

For each port with boundary ``\Gamma_i``, a unit source surface current ``\bm{J}_s^{inc}``,
with a total current of ``1/\sqrt{Z_0} \approx 51.5`` mA reported in `terminal-I.csv`, is
applied, yielding an associated vector potential solution ``\bm{A}_i(\bm{x})``.
Homogeneous Dirichlet boundary conditions ``\bm{n}\times\bm{A}_i=0`` are also imposed on
specified surfaces of the model. The magnetic field energy associated with any solution is

```math
\mathcal{E}(\bm{A}_i) = \frac{1}{2}\int_\Omega\mu_r^{-1}\bm{B}_i\cdot\bm{B}_i\,dV
```

where ``\bm{B}_i = \nabla\times\bm{A}_i`` is the magnetic flux density.

In a superconducting domain ``\Omega_L``, with London penetration depth ``\lambda_L``, the
static London equations relate the supercurrent to the vector potential, in the London
gauge, as ``\bm{J} = -(\mu_r\lambda_L^2)^{-1}\bm{A}``. The first equation then becomes

```math
\nabla\times(\mu_r^{-1}\nabla\times\bm{A}_i) + (\mu_r\lambda_L^2)^{-1}\bm{A}_i = 0 \,,\;
    \bm{x}\in\Omega_L
```

and the energy includes the kinetic energy of the supercurrent:

```math
\mathcal{E}(\bm{A}_i) = \frac{1}{2}\int_\Omega\mu_r^{-1}\bm{B}_i\cdot\bm{B}_i\,dV
    + \frac{1}{2}\int_{\Omega_L}(\mu_r\lambda_L^2)^{-1}\bm{A}_i\cdot\bm{A}_i\,dV \,.
```

With the vector potential in the London gauge, every closed loop within a superconducting
domain has zero fluxoid: a superconducting ring screens the flux of the sources rather than
trapping flux. Then, the entries of the inductance matrix, ``\bm{M}``, are given by

```math
\bm{M}_{ij} = \frac{1}{I_i I_j}\mathcal{E}(\bm{A}_i+\bm{A}_j)
    - \frac{1}{2}\left(\frac{I_i}{I_j}\bm{M}_{ii}+\frac{I_j}{I_i}\bm{M}_{jj}\right)
```

where ``I_i`` is the excitation current for port ``i``, computed by integrating the source
surface current ``\bm{J}_s^{inc}`` over the surface of the port.

## Error estimation and adaptive mesh refinement (AMR)

Error estimation is used to provide element-wise error estimates for AMR, as well as a
global error indicator used to terminate AMR iterations or provide an estimate for solution
accuracy. A Zienkiewicz–Zhu (ZZ) error estimator based on [[5]](#References) is
implemented, which measures the error in the recovered magnetic field and electric flux
density. On element ``K``, we have

```math
\eta^2_K = \eta_{m,2}^2+\eta_{e,K}^2 =
    \|\mu_r^{1/2}\bm{R}_{ND}(\mu^{-1}\bm{B})
    - (\mu_r^{-1/2}\bm{B})\|_{L^2(\Omega_K)}^2
    + \|\varepsilon_r^{-1/2}\bm{R}_{RT}(\varepsilon_r\bm{E})
    - (\varepsilon_r^{1/2}\bm{E})\|_{L^2(\Omega_K)}^2
```

where ``\bm{R}_{ND}`` and ``\bm{R}_{RT}`` are the smooth-space recovery operators which
project their argument onto ``H(\text{curl})`` and ``H(\text{div})``, discretized by Nédélec
and Raviart-Thomas elements, respectively. Each projection is orthogonal in the weighted
``L^2`` inner product of the norm it is measured in (``\mu_r`` for ``\bm{R}_{ND}``,
``\varepsilon_r^{-1}`` for ``\bm{R}_{RT}``), so the recovered field minimizes the estimate.

## Far-field extraction

This feature is based upon Stratton-Chu's transformations [6] in the limit of ``kr \gg 1``
(with ``k`` wave number and ``r`` observation distance). One can show (see below) that, in
this limit,

```math
r \mathbf{E}_p(\mathbf{r}_0) = \frac{ik}{4\pi} \mathbf{r}_0 \times \int_S [\mathbf{n} \times \mathbf{E} - Z \mathbf{r}_0 \times (\mathbf{n} \times \mathbf{H})] \exp(ik\mathbf{r} \cdot \mathbf{r}_0) dS
```

where:

  - ``E_p`` is the electric field at the observation point
  - ``k`` is the wave number
  - ``r₀`` is the unit vector from source to observation point, parameterized by ``(\theta, \phi)``
  - ``n`` is the surface normal (to ``S``)
  - ``E, H`` are the tangential fields on the surface
  - ``Z`` is the impedance

The integral is over the exterior surface ``S``.

Note, we obtain ``r \mathbf{E}_p`` because the electric field decays with
``exp(ikr)/r``, so multiplying it by ``r`` ensures that the quantity is finite.
Note also that the solution is defined up to a global phase factor.

This equation relies on an analytic form for Green's function and is only valid
in 3D and if ``S`` only crosses isotropic materials.

From ``r \mathbf{E}_p``, one can obtain the magnetic field assuming that the
waves are propagating in free space,

```math
r \mathbf{H}_p = \frac{r_0 \times r \mathbf{E}_p}{Z_0}\,,
```

with ``Z_0`` impedance of free space.

With this, one can immediately compute the far-field relative radiation pattern
as ``|r \mathbf{E}_p|``.

#### How to obtain the equation above from Stratton-Chu's original equations

Let us start from Stratton-Chu's transformation for the electric field (we will get the magnetic field from ``E``):

```math
\mathbf{E}(\mathbf{r}_0) = \int_S \left[ i \omega \mu (\mathbf{n} \times \mathbf{H}) g(\mathbf{r}, \mathbf{r}_0) +
(\mathbf{n} \times \mathbf{E}) \times \nabla g(\mathbf{r}, \mathbf{r}_0) + (\mathbf{n} \cdot \mathbf{E}) \nabla g(\mathbf{r}, \mathbf{r}_0) \right] dS
```

with Green's function (here is where the assumption of isotropicity comes in):

```math
g(\mathbf{r}, \mathbf{r}_0) = \frac{e^{-i k |\mathbf{r} - \mathbf{r}_0|}}{4 \pi |\mathbf{r} - \mathbf{r}_0|}.
```

Let us take the limit for ``r \to \infty`` and define ``R = |\mathbf{r} - \mathbf{r}_0|`` (``R \to \infty`` when ``r \to \infty``).
For ``r \gg r_0`` (far-field approximation):

```math
R \approx r - \mathbf{r}\cdot\mathbf{r}_0
```

where ``\mathbf{r}_0 = \mathbf{r}/r`` is the unit vector in the direction of ``\mathbf{r}``.

The far-field approximation for Green's function becomes:

```math
g(\mathbf{r}, \mathbf{r}_0) \approx \frac{e^{-i k r}}{4 \pi r} e^{i k \mathbf{r}_0\cdot\mathbf{r}}.
```

For the gradient of ``g``, we start with the exact expression and expand phase and magnitude to reach:

```math
\nabla g(\mathbf{r}, \mathbf{r}_0) = -\frac{e^{-i k R}}{4 \pi R}\left(\frac{1}{R} + i k\right)\hat{R}
```

where ``\hat{R} = (\mathbf{r} - \mathbf{r}_0)/R`` is the unit vector pointing from ``\mathbf{r}_0`` to ``\mathbf{r}``.

In the far-field limit, ``R \approx r`` and ``\hat{R} \approx \mathbf{r}_0``, so:

```math
\nabla g(\mathbf{r}, \mathbf{r}_0) \approx -i k \mathbf{r}_0 g(\mathbf{r}, \mathbf{r}_0)
```

where we've neglected the ``1/R`` term since ``k R \gg 1`` in the far-field.

With these ingredients, one then uses the triple vector product rule and drops
the radial terms (i.e., those proportional to ``\mathbf{r}_0``, in the wave zone
there are only transverse fields) to arrive at the equation presented in the
previous section and implemented in *Palace*.

## References

[1] J.-M. Jin, *The Finite Element Method in Electromagnetics*, Wiley-IEEE Press, Hoboken,
NJ, Third edition, 2014.\
[2] P. Monk, *Finite Element Methods for Maxwell's Equations*, Oxford University Press,
Oxford, 2003.\
[3] L. Vardapetyan and L. Demkowicz, Full-wave analysis of dielectric waveguides at a given
frequency, *Mathematics of Computation* 72 (2003) 105-129.\
[4] J. Wenner, R. Barends, R. C. Bialczak, et al., Surface loss of superconducting coplanar
waveguide resonators, *Applied Physics Letters* 99, 113513 (2011).\
[5] S. Nicaise, On Zienkiewicz-Zhu error estimators for Maxwell’s equations, *Comptes Rendus Mathematique* 340 (2005) 697-702.\
[6] J. A, Stratton and L. J. Chu, Diffraction theory of Electromagnetic
Waves, *Physical Review*, 56, 1, (1939), 99-107.\
[7] P. Benner, D. C. Sorensen, and V. Mehrmann, Eds., _Dimension Reduction of
Large-Scale Systems_, Lecture Notes in Computational Science and Engineering,
vol. 45, Springer, 2005. doi: [10.1007/3-540-27909-1](https://doi.org/10.1007/3-540-27909-1).\
[8] A. C. Antoulas, _Approximation of Large-Scale Dynamical Systems_, SIAM, (2005). doi:
[10.1137/1.9780898718713](https://doi.org/10.1137/1.9780898718713).\
[9] D. Pradovera, Toward a certified greedy Loewner framework with minimal
sampling, _Advances in Computational Mathematics_ 49, 92 (2023). doi:
[10.1007/s10444-023-10091-7](https://doi.org/10.1007/s10444-023-10091-7).\
[10] D. Pradovera, Interpolatory rational model order reduction of parametric
problems lacking uniform inf-sup stability, _SIAM Journal on Numerical
Analysis_ 58 (2020) 2265-2293. doi:
[10.1137/19M1269695](https://doi.org/10.1137/19M1269695).\
[11] R. B. Marks and D. F. Williams, A general waveguide circuit theory, *J. Res. Natl. Inst. Stan.* 97, 533 (1992).\
[12] D. M. Pozar, *Microwave engineering*, Fourth edition. John Wiley & Sons, Hoboken, NJ, 2012.\
[13] Y. Su and Z. Bai, Solving rational eigenvalue problems via linearization, *SIAM Journal on Matrix Analysis and Applications* 32 (2011) 201-216.
