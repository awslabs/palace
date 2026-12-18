```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Problem Types

## Eigenmode problems

For eigenmode simulations,
[`config["Problem"]["Type"]: "Eigenmode"`](../config/reference.md#config-problem),
the user should specify a nonzero (but arbitrarily small) frequency above which to search
for eigenmodes. The computed eigenfrequencies are written to an ASCII file named `eig.csv`, in
the directory specified by
[`config["Problem"]["Output"]`](../config/reference.md#config-problem). Also in
this file are the mode quality factors and errors (absolute and backward) computed for each
eigenpair, and, for models with
[perfectly matched layers](boundaries.md#Perfectly-matched-layer), the fraction of the
field energy of each mode in the PML regions, which identifies the spurious modes of the
layer.

The real part of each frequency, `Re{f}`, is that of the eigenvalue, while its imaginary
part, `Im{f}`, and the quality factor `Q` are computed from the energy balance of the
eigenvector: the decay rate at which the power the mode dissipates balances the decay of
its stored energy ([reference](../reference.md#Eigenmode-calculations)). The eigenvalue
solver computes an eigenvalue to within an absolute error which is shared by its real and
imaginary parts, and for a weakly damped mode, whose imaginary part is a fraction
``1/(2Q)`` of the frequency, the quality factor of the eigenvalue can be far less accurate
than its backward error suggests. *Palace* warns when an eigenvalue differs from the energy
balance of its eigenvector by more than ten times
[`config["Solver"]["Eigenmode"]["Tol"]`](../config/reference.md#config-solver-eigenmode),
relative to the frequency: the eigenvalues are then not converged to the tolerance, and a
smaller [`config["Solver"]["Linear"]["Tol"]`](../config/reference.md#config-solver-linear)
reduces the error of `Re{f}`.

With adaptive mesh refinement, the eigenvalue solves of later adaptation iterations can
start from the eigenmodes of the previous one, transferred to the refined mesh, and then
need fewer Krylov restarts. Setting
[`config["Solver"]["Eigenmode"]["StartVector"]`](../config/reference.md#config-solver-eigenmode-startvector)
to `false` turns this off.

For problems with damping, the SLEPc eigenvalue solver does not search for strongly damped
or growing modes with a quality factor `|Q|` below
[`config["Solver"]["Eigenmode"]["MinQ"]`](../config/reference.md#config-solver-eigenmode-minq),
whose slow convergence would delay the other modes. ARPACK and the `"SLP"` nonlinear solver
search for all modes, and the `"Hybrid"` nonlinear solver restricts only its initial guess,
so its refinement can still return a mode below `MinQ`. Structures whose wanted modes have
quality factors close to 0.5 need a lower `MinQ`: otherwise these modes are not found, and
the solve can end with fewer modes than requested. With adaptive mesh refinement, a solve
which starts from the eigenmodes of the previous adaptation iteration then accepts an
eigenpair at its first Krylov restart only if its error estimate is below a tenth of the
tolerance: the eigenvalue errors of damped modes can be several times their error
estimates, and without the strongly damped Ritz values nothing else delays these first
acceptances. After a solve which takes more than 10 Krylov cycles, as on a dense cluster of
modes, the later solves use 6 more basis vectors than the default
[`config["Solver"]["Eigenmode"]["MaxSize"]`](../config/reference.md#config-solver-eigenmode-maxsize),
and converge to a tenth of the tolerance: with more vectors, the error estimates can fall
below the tolerance well before the eigenvalue errors do.

With a [frequency-dependent permittivity](model.md#Frequency-dependent-permittivity), the
eigenvalue problem is nonlinear in the frequency. When the `Drude`, `Debye`, `Lorentz`, and
`PoleResidue` terms of the materials are its only frequency-dependent terms, the default
`"Hybrid"` setting of
[`config["Solver"]["Eigenmode"]["NonlinearType"]`](../config/reference.md#config-solver-eigenmode)
solves it as a linear eigenvalue problem, with SLEPc or ARPACK. The linearization that is
used for problems with losses gets one more unknown for each pole of a material, on the
region of that material [[13]](../reference.md#References). Each of these unknowns is
stored as a vector of the size of the whole problem, however small the material: each pole
adds the memory of one such vector to every basis vector of the eigenvalue solver. With
SLEPc, the modes are then those nearest above `Target`, as for constant materials, on both
sides of a material resonance and where they accumulate at it. ARPACK selects the
eigenvalues ``\theta = 1/(\lambda-\sigma)`` of the shift-and-invert problem
(``\lambda = i\omega``, ``\sigma`` at `Target`) with the smallest imaginary part, which ranks
a mode by ``\Delta\omega/|\lambda-\sigma|^2``, with ``\Delta\omega`` its angular frequency
above `Target`: a strongly damped mode, as in a strongly lossy `Drude` or `Debye` material,
can be passed over for a mode farther above `Target` with less loss. Each step of the
eigenvalue solver solves one linear system at the target, so the errors in `eig.csv`
cannot be smaller than the accuracy of these solves: with a small
[`config["Solver"]["Eigenmode"]["Tol"]`](../config/reference.md#config-solver-eigenmode),
reduce [`config["Solver"]["Linear"]["Tol"]`](../config/reference.md#config-solver-linear)
too. With `"NonlinearType": "SLP"`, or with SLEPc and `"PEPLinear": false`, the nonlinear
eigensolver described next is used instead.

Other frequency-dependent terms are not solved in this way: wave ports, second-order
absorbing boundaries, finite conductivity and rational impedance boundaries, absorbing
boundaries next to a frequency-dependent material, and `DjordjevicSarkar` terms.
With any of them, for constant and frequency-dependent materials alike, the nonlinear
eigensolver of `"NonlinearType"` is used. With `"Hybrid"`, its starting values come from the
same linearization of the pole terms of the materials, with only the other
frequency-dependent terms interpolated between `Target` and `TargetUpper`. The iteration
from a starting value converges to a mode which need not be the one the starting value
approximates. The starting values are refined in turn until the requested number of modes is
found: with more of them than requested modes, those with an error within 100 times the
smallest come first, nearest the target first in each group. Each starting value left which
is nearer the target than the last of these modes, in frequency and in the complex plane, or
equal to the starting value of that mode, is then refined once, and the nearest modes found
are returned, with all those found of a degenerate last mode. An attempt ends when it stalls
(see `NonlinearMaxIts`). A starting value which stalls before the requested number of modes
is found is refined again: without this end before a random start if fewer modes are found,
and otherwise once, with it, as a starting value left, if it is nearer the target. These are
converged modes, but not always the ones nearest the target: a mode which no starting value
leads to is missed, such as a strongly damped mode far from the real frequencies where the
interpolated terms are accurate, and a small error for a returned mode does not show that no
lower mode was missed. Changing `Target`, `TargetUpper`, or the number of modes changes its
starting values. It can also converge fewer modes than were requested, for example near a
material resonance with a wave port or an absorbing boundary next to the material, or with
`"SLP"` or `"PEPLinear": false`, which do not linearize the pole terms; the converged modes
are then postprocessed, with a warning. A wave port or an absorbing boundary next to a
frequency-dependent material can make it miss modes nearest the target also without a
resonance, as with a `Debye` or `Drude` material, and *Palace* warns of such a boundary on
this route. A wave port mode solve at a complex frequency that does not converge is fatal.

The divergence-free projection is disabled for frequency-dependent permittivity: a fixed
high-frequency projector does not impose the frequency-dependent interface condition, and
longitudinal modes at a permittivity zero can be physical. In a material with no
conductivity and no London penetration depth, at the complex frequency where its
permittivity is zero, every gradient field which vanishes outside that material solves the
equations, with no magnetic field. (With a conductivity or a London response, the complete
coefficient of the field in the material must vanish, not the permittivity alone.) This
eigenvalue is infinitely degenerate in the continuous problem, and its multiplicity in the
discrete problem grows with the mesh. A request for modes near it returns these fields, not
the electromagnetic modes above them: place `Target` above the frequency of the zero to
pass it. *Palace* warns which of the computed modes have a magnetic energy below
``10^{-8}`` of their electric field energy with ``\epsilon_\infty`` (with the permittivity
of the constant materials), as these fields do, and keeps them in `eig.csv`.

The divergence-free projection is also disabled when a material has a conductivity: the
eigenvectors then satisfy ``\nabla\cdot((i\omega\epsilon+\sigma)\bm{E}) = 0``, and the
projection with the permittivity alone at the interfaces of conductive regions would change
the eigenvalues. Without it, the eigenvalue solve can take more linear solves when the
computed modes are far from `Target`.

Optionally, the tolerance of the linear solves is relaxed as the requested modes converge
([`config["Solver"]["Eigenmode"]["LinearSolverRelaxation"]`](../config/reference.md#config-solver-eigenmode-linearsolverrelaxation)),
and only the requested number of modes is reported. The linear solves after the first one
of each eigenvalue solve can be deflated with the harmonic Ritz vectors closest to zero of
the preconditioned operator from the first solve
([`config["Solver"]["Eigenmode"]["LinearSolverDeflation"]`](../config/reference.md#config-solver-eigenmode-linearsolverdeflation)),
which removes the eigenvalues that slow down the convergence of GMRES. It is off by
default: deflation can shift the eigenvalues of modes far from the shift by more than the
tolerance. With adaptive mesh refinement, the shift of the shift-and-invert spectral
transformation of each adaptation iteration is moved from the target into the band of the
frequencies of the modes of the previous iteration
([`config["Solver"]["Eigenmode"]["AdaptiveShift"]`](../config/reference.md#config-solver-eigenmode-adaptiveshift)),
and the iterations before the last one can use looser tolerances
([`config["Solver"]["Eigenmode"]["IntermediateTol"]`](../config/reference.md#config-solver-eigenmode-intermediatetol)).

The coarse-level sparse direct solver of the multigrid preconditioner factorizes by default a
real-valued approximation of the complex-valued coarse operator, the sum of its real and
imaginary parts. Unless
[`config["Solver"]["Linear"]["ComplexCoarseSolve"]`](../config/reference.md#config-solver-linear-complexcoarsesolve)
is set, eigenmode simulations on Linux whose coarse-level solver is STRUMPACK on the host, with
fourth-kind Chebyshev smoothers (the default), check this approximation at the setup of the
preconditioner with a short GMRES probe on the coarse level. When the approximation is poor,
for example with Floquet periodic boundaries
([`config["Boundaries"]["Periodic"]["FloquetWaveVector"]`](../config/reference.md#config-boundaries-periodic-floquetwavevector))
or absorbing boundaries
([`config["Boundaries"]["Absorbing"]`](../config/reference.md#config-boundaries-absorbing)),
they also factorize the complex-valued coarse matrix, compare short GMRES probes with the whole
multigrid cycle, and keep the complex-valued coarse solve if it is predicted to need at least
1.5 times fewer linear solver iterations than the real-valued one: this can reduce the
iterations several times. With SuperLU or MUMPS, whose memory with the complex-valued matrix is
harder to predict, set `"ComplexCoarseSolve": true` to use it.

The complex-valued factorization keeps about 1.5 (SuperLU, MUMPS) to 3 (STRUMPACK) times the
memory of the real-valued one, peaks higher during the factorization (several times the memory
of the real-valued setup, more with SuperLU and MUMPS than with STRUMPACK), grows with the later
factorizations of nonlinear eigenvalue solves, and its setup takes several times longer. The
automatic choice does not try it if it is estimated not to fit, with a reserve for the later
allocations, in the memory available to the process (the available memory of the node, or less
in a memory-limited control group), or if that is unknown (for example off Linux). Limits
enforced without control groups (for example by the polling of a scheduler) and other jobs
sharing the node are not seen. The setup of the complex-valued coarse solve then holds both
factorizations, and prints its estimate first: a failure in it stops the simulation, and if
the simulation runs out of memory there, set `"ComplexCoarseSolve": false`. The choice is
reused for the later shifts and adaptive mesh refinement iterations of the simulation while
the size of the coarse level changes by at most a factor of 1.5. Set
`"ComplexCoarseSolve": false` to keep the real-valued approximation, for example when memory
is tight.

If
[`config["Solver"]["Linear"]["MGSmoothOrder"]`](../config/reference.md#config-solver-linear-mgsmoothorder)
is not set, eigenmode simulations of solution order 2 use Chebyshev smoothers of order 8 instead
of 4 on the multigrid levels whose shifted operator is nearly positive semi-definite,
unless a short GMRES probe with the multigrid preconditioner at setup predicts that order 8
needs more linear solver iterations than order 4. This can happen when the coarse-grid
correction is a poor approximation, for example with the real-valued coarse solve of a
complex operator that it approximates poorly.

Geometries with symmetries, such as a circular cylinder or a square box, have degenerate
eigenvalues, shared by several modes. The Krylov-Schur eigenvalue solver builds its subspace
from a single starting vector, which in exact arithmetic contains only one mode of each set
of degenerate modes: the others enter the subspace only through rounding errors and the
errors of the iterative linear solves, after more iterations. An eigenvalue solve can then
return one mode of a degenerate set and the next distinct mode in place of the others, most
likely for a degenerate set at the end of the requested modes, depending on the number of
processes. *Palace* tests the convergence after each step of the Krylov-Schur iteration
(for subspaces of up to 128 vectors,
[`config["Solver"]["Eigenmode"]["MaxSize"]`](../config/reference.md#config-solver-eigenmode-maxsize))
and ends each cycle after the first as soon as the requested modes have converged, which
saves linear solves but leaves fewer iterations for the missing modes to appear than the test at
the end of each cycle of SLEPc; a cycle is not ended early either while two of the converged
eigenvalues are within a relative distance of ``10^{-6}`` of each other. For models with
symmetries, request more modes than needed with
[`config["Solver"]["Eigenmode"]["N"]`](../config/reference.md#config-solver-eigenmode-n), so
that the degenerate modes of interest are not the last ones, and check the multiplicities of
the computed eigenvalues. To test the convergence only at the end of each cycle, set the
PETSc option `-eps_krylovschur_check_interval 0`, for example with the environment variable
`PETSC_OPTIONS="-eps_krylovschur_check_interval 0"` for all processes
(`mpirun -x PETSC_OPTIONS ...` with Open MPI).

!!! warning "Linear solver deflation"

    `"LinearSolverDeflation"` is opt-in, with a fixed number of vectors `k` or with `-1`
    for its automatic choice. Check its results against a run without deflation before
    relying on it:

      - **Accuracy.** Deflated solves can shift the eigenvalues of modes far from the shift
        of the spectral transformation by more than the tolerance, and their backward
        errors do not show it. The automatic mode changes the results even when it ends up
        deflating nothing.
      - **When it helps.** The deflation removes a few eigenvalues of the preconditioned
        operator close to zero which persist over the linear solves of an eigenvalue solve:
        typically from many requested modes in a dense part of the spectrum near the
        target, from strongly damped port modes, or from degenerate tetrahedra. Without the
        sliver patch solves of geometric multigrid
        ([`config["Solver"]["Linear"]["MGSliverAngle"]`](../config/reference.md#config-solver-linear-mgsliverangle)),
        a fixed `k` of 16 to 64 can save a large part of the iterations of the deflated
        solves. These patch solves, on by default for eigenmode simulations, already remove
        the slow directions of slivers: with them, deflation saves less, mostly on models
        with many modes near the target.
      - **When it does not.** The deflation does not pay when the small eigenvalues of the
        preconditioned operator form a broad cluster rather than a few outliers, when most
        linear solves of the eigenvalue solve belong to its first Krylov cycle, or when the
        slow directions are those of modes which converge early. Its cost per iteration,
        `k` more inner products (one global reduction) and `2 k` more vector updates, can
        then make the solves slower, in particular with small problem sizes per process.
      - **Memory.** The basis takes `2 k` vectors of the size of the problem, in single
        precision on CPUs, per eigenvalue solve.
      - **Interactions.** Deflation is only used with GMRES with left preconditioning, and
        the deflated solves start from a zero initial guess. The basis is computed again
        for each eigenvalue solve, for example after each adaptive mesh refinement.

Calculations related to
[energy-participation ratio (EPR) quantization](https://www.nature.com/articles/s41534-021-00461-8)
can be performed with *Palace* when the user specifies lumped ports corresponding to the
linearized lumped circuit elements in the model. In this case, the participation matrix for
inductive elements is automatically generated for the specified number of modes and number
of inductive lumped ports. The participation matrix is output in an ASCII file named
`port-EPR.csv`.

The EPR framework can be used to characterize the dissipative elements in the model as well.
In particular, lumped ports with nonzero resistance in the model will trigger coupling rate
and quality factor calculations based on input-output (I-O) line coupling loss: By
specifying resistive lumped ports in the model, the mode coupling quality factors will be
computed as ``Q_{ml} = \mathrm{Re}\{\omega_m\}/|\kappa_{ml}|``. The magnitude of the coupling
rate ``\kappa_{ml}`` is the time-averaged power dissipated in the resistive boundary of port
``l`` divided by the total stored energy of mode ``m``, twice its time-averaged electric-side
energy ``U`` (see [Energy and postprocessing](model.md#Energy-and-postprocessing)), and its
sign is the sign of the real part of the port current. For a mode whose voltage across the
port cancels, this current is at the level of round-off and the sign has no meaning: only
the magnitude does. This power includes field that does not match the voltage mode of the
port, so when the port does not match the field it can be much larger than the I-O line
coupling loss ``|V_{ml}|^2/(2R_l)``. The output file `port-Q.csv` will be created in the
output directory containing these mode quality factor contributions. For bulk and
interface dielectric loss calculations, which are not unique to the eigenmode simulation
type, see the sections [Domain postprocessing](postprocessing.md#Domain-postprocessing) and
[Boundary postprocessing](postprocessing.md#Boundary-postprocessing) of this guide.

## Driven problems in the frequency domain

For frequency domain driven simulations,
[`config["Problem"]["Type"]: "Driven"`](../config/reference.md#config-problem), the
model is excited by a time harmonic incident field (port boundary) or surface current.
The user can specify a port excitation using
[lumped ports or numeric wave ports](boundaries.md#Lumped-and-wave-port-excitation).
For scattering problems, the model can instead be excited by an
[incident plane wave](../features/planewave.md), with the far field and the radar cross
section of the scattered field computed on a far-field surface.

The default frequency sweep behavior for frequency domain driven simulations is to perform a
uniform sampling from the minimum to the maximum specified frequency of interest, using the
user specified step size. An adaptive fast frequency sweep strategy can also be used,
activated by specifying a nonzero value for `"AdaptiveTol"` under the
[`config["Solver"]["Driven"]`](../config/reference.md#config-solver-driven) object. In this
case, using the high-dimensional model solution computed at a few automatically selected
frequency samples, a low-cost model is constructed and used to compute the frequency
response over the entire frequency range of interest. The specified error tolerance ensures
that the approximate low-cost model is reliably accurate relative to the high-dimensional
model within the frequency band of interest. This is particularly useful for
fine-resolution sweeps containing many sample points, where it can yield a significant
speedup over the default strategy.

With a geometric multigrid preconditioner, the linear solver of a uniform sweep reuses the
sparse direct factorization of the coarse level for the frequencies within 5% of the
frequency where it was computed, instead of factoring the coarse level again for every
frequency
([`config["Solver"]["Driven"]["CoarseReuseTol"]`](../config/reference.md#config-solver-driven-coarsereusetol)).
The solves still converge to the linear solver tolerance. Adaptive sweeps factor the coarse
level for every sample unless `"CoarseReuseTol"` is set: their samples are rarely that close
to each other, and a different coarse solve can change which samples the adaptive sampling
selects. An explicit value applies to both kinds of sweeps, so `"CoarseReuseTol": 0.0` turns
the reuse off for uniform sweeps too.

Port scattering parameters, or S-parameters, are postprocessed for the column of the
scattering matrix corresponding to the driven port index automatically for this simulation
type and stored in an ASCII file named `port-S.csv`, in the directory specified by
[`config["Problem"]["Output"]`](../config/reference.md#config-problem). Both the
``\text{dB}`` magnitude (``20\log_{10}(|S_{ij}|)``) and the phase ``\angle(S_{ij})``
(in degrees) are written to the file. In the case that more than a single lumped or wave
port is excited or surface current excitations are used, scattering parameter output will
be disabled for the simulation (though other quantities of interest are still
postprocessed). When lumped ports are present, the peak complex lumped port voltages and
currents computed for each excitation frequency are written to ASCII files named
`port-V.csv` and `port-I.csv`, respectively, Additionally, the surface current excitations
are written to `surface-I.csv`.

It is often the case that a user wants to compute the entire scattering matrix rather than
just a single column. In this case, each column can be computed in parallel by running
*Palace* multiple times. For example, consider the following short Python code which
modifies a base configuration file `config.json` to generate a complete 4x4 scattering
matrix by running 4 *Palace* simulations, each with 2 MPI processes:

```python
import json
import os
import subprocess

# Base configuration file
config_path = "config.json"

for i in range(4):
    # Prepare configuration file for simulation
    with open(config_path, "r") as f:
        config_json = json.loads(f.read())
    for port in config_json["Boundaries"]["LumpedPort"]:
        port["Excitation"] = (1+i == port["Index"])

    # Write new config file
    config_path_i = os.path.splitext(config_path)[0] + f"-{1+i}.json"
    with open(config_path_i, "w") as f:
        f.write(json.dumps(config_json))

    # Run Palace simulation (alternatively, use Popen and wait)
    subprocess.run(["palace", "-np", 2, config_path_i])
```

## Driven problems in the time domain

The previous simulation types describe simulations based on frequency domain formulations of
Maxwell's equations. Time domain simulations are also possible through the transient
simulation type:
[`config["Problem"]["Type"]: "Transient"`](../config/reference.md#config-problem).

Similar to the driven simulation type in the frequency domain, transient simulations involve
simulating the response of the system to a time-dependent excitation field specified at
lumped ports or surface current excitations in the model. The system is always started from
rest with zero initial conditions and time-integrated for a user specified duration, given
in nanoseconds. There are several available excitation types which define the time
dependence of the pulse or excitation waveform. These are specified under the
[`config["Solver"]["Transient"]`](../config/reference.md#config-solver-transient) object
using the `"Excitation"` keyword.

The time histories of the lumped port voltages and currents are postprocessed and
automatically written to ASCII files named `port-V.csv` and `port-I.csv`, respectively, in
the directory specified by
[`config["Problem"]["Output"]`](../config/reference.md#config-problem).
Additionally, surface current excitation time histories are written to `surface-I.csv`.

## Electrostatic problems

For electrostatic simulations
([`config["Problem"]["Type"]: "Electrostatic"`](../config/reference.md#config-problem)),
the user should specify a number of terminal boundaries
([`config["Boundaries"]["Terminal"]`](../config/reference.md#config-boundaries-terminal))
as well as boundaries which are grounded
([`config["Boundaries"]["Ground"]`](../config/reference.md#config-boundaries-ground)).
For each terminal, an electrostatic field is computed by assigning the terminal of interest
a positive unit voltage and all other terminals and grounded boundaries a zero voltage. The
resulting fields are then used to compute the Maxwell capacitance matrix and its inverse,
which are written to an ASCII file named `terminal-C.csv` and `terminal-Cinv.csv`,
respectively, in the directory specified by
[`config["Problem"]["Output"]`](../config/reference.md#config-problem). The mutual
capacitance matrix is also computed and written to `terminal-Cm.csv` in the same directory.

The unit voltage is not 1 V but one unit of voltage in the
[non-dimensional unit system](../developer/notes.md#Non-dimensional-unit-system) of *Palace*,
``V_{inc} = \sqrt{Z_0 \cdot 1\text{ W}} \approx 19.41\text{ V}``, where ``Z_0`` is the
impedance of free space. It is written to `terminal-V.csv`. The capacitances do not depend
on it, but the energies, fields, and fluxes computed for each terminal (`domain-E.csv`,
`probe-E.csv`, `surface-F.csv`, and the visualization output) are those of this voltage. To
scale them to 1 V, divide fields and fluxes by ``V_{inc}/(1\text{ V}) \approx 19.41`` and
energies and energy densities by ``(V_{inc}/(1\text{ V}))^2 \approx 376.7``.

## Magnetostatic problems

For magnetostatic simulations
([`config["Problem"]["Type"]: "Magnetostatic"`](../config/reference.md#config-problem)),
the user can specify excitations using either surface current boundaries or flux loop
boundaries.

**Surface current boundaries**: Specify a number of source current boundaries to apply unit
currents to specified surfaces. For each current source, a magnetostatic field is computed by
applying a unit current to the source of interest. Surfaces
which are expected to carry current should be labeled as perfectly conducting (PEC), which
prescribes a zero magnetic flux, or
[magnetic insulation](https://doc.comsol.com/5.5/doc/com.comsol.help.comsol/comsol_ref_acdc.17.74.html),
boundary condition.

Like the unit voltage of [electrostatic problems](#Electrostatic-problems), the unit current
is not 1 A but one unit of current in the non-dimensional unit system,
``I_{inc} = \sqrt{1\text{ W}/Z_0} \approx 51.5\text{ mA}``. It is written to
`terminal-I.csv`. The inductances do not depend on it, but the energies, fields, and fluxes
computed for each current source (`domain-E.csv`, `probe-B.csv`, `surface-F.csv`, and the
visualization output) are those of this current. To scale them to 1 A, multiply fields and
fluxes by ``(1\text{ A})/I_{inc} \approx 19.41`` and energies and energy densities by
``((1\text{ A})/I_{inc})^2 \approx 376.7``.

The treatment of the *inactive* current ports during each step of the sweep is controlled
by [`config["Solver"]["Magnetostatic"]["InactivePorts"]`](../config/reference.md#config-solver-magnetostatic).
The default, `"Open"`, applies a natural (zero surface current) boundary condition so that
no current flows across an inactive port. Setting `"Short"` instead treats inactive ports as
perfect conductors (PEC), allowing induced screening currents to flow across them. The mode
can be overridden on a per-port basis using
[`config["Boundaries"]["SurfaceCurrent"]["InactiveMode"]`](../config/reference.md#config-boundaries-surfacecurrent),
which takes precedence over the global default for that port.

The inactive-port treatment affects which inductance entries are well-defined. A port that is
`"Open"` when inactive is never an essential (Dirichlet) boundary, so every excitation of an
`"Open"` port is solved with the *same* operator (any `"Short"` ports acting as fixed
screening conductors) and only the right-hand side changes. The resulting mutual entries are
reciprocal and represent the mutual inductance in the presence of the shorted screens. A port
that is `"Short"` when inactive, by contrast, is added to the essential set on every step
*except* the one that excites it, so exciting a `"Short"` port uses a different operator than
the other excitations; its cross-energy with another column mixes two different
boundary-value problems and does not correspond to a reciprocal mutual inductance.

Palace therefore reports the self-inductance (diagonal) for every port, but writes a mutual
inductance ``M_{ij}`` only between ports that are both `"Open"` when inactive. Off-diagonal
entries involving a `"Short"` port are written as `NaN`, and `terminal-Minv.csv` and
`terminal-Mm.csv` are computed over the reciprocal `"Open"`-`"Open"` sub-block only (their
`"Short"`-port rows and columns are likewise `NaN`). With all ports `"Open"` (the default)
this reduces to the usual full, symmetric inductance matrix (no screening boundaries).

**Flux loop boundaries** ([`config["Boundaries"]["FluxLoop"]`](../config/reference.md#config-boundaries-fluxloop)):
Prescribe magnetic flux through specified holes in conducting surfaces. For each flux loop, a
magnetostatic field is computed by applying flux through the loop of interest, leaving all
other flux loops with zero flux. Loops can instead be driven together as one excitation, in
which case the stored energy of that state is reported in place of the inductance matrix; see
the [flux boundary](boundaries.md#Flux-boundary).

Surface-current and flux-loop excitations can be combined in the same magnetostatic
simulation, in which case the two excitation types are driven with complementary
constraints: a current excitation holds every flux loop at zero flux, while a flux
excitation leaves every current port open. As a result the reported self-inductances are
not directly the entries of a single inductance matrix — the current-port block comes out
*screened* by the zero-flux loops (a Schur complement) and the flux-loop block comes out as
a reluctance — and the coupling between the two types is invisible to the energy-based
formula, because a current state carries no loop flux and a flux state carries no port
current, making the two states energy-orthogonal.

To recover a single inductance matrix in henries, *Palace* measures the coupling directly.
Every surface-current element must specify an `"Aperture"` with `"Attributes"` tiling a
surface spanning that element's current loop and a Cartesian `"Direction"` defining its
positive orientation. The direction accepts the usual `"+X"`, `"-X"`, and similar
Cartesian shorthands or a nonzero three-vector. It selects the sign of the local geometric
normal in the surface integral ``\int \bm{B}\cdot\hat{n}\,dS``; it is not a direction onto
which ``\bm{B}`` is projected. The aperture direction and the element's current `"Direction"`
should follow the right-hand rule so that positive current and positive linked flux are
conjugate coordinates.

For a multielement surface-current port, each element owns its aperture. Because the unit
port current is divided equally between its parallel elements, *Palace* combines their linked
fluxes using the same weights rather than summing them. The selected aperture surfaces may be
tiled by several attributes, but each must admit a consistent orientation by its reference
direction. A direction tangent to the surface is rejected.

Writing ``\bm{G}`` for the matrix of these linked fluxes normalized by the driving fluxes,
the blocks are converted as ``\bm{M}_{ff} = \bm{H}_{ff}^{-1}``,
``\bm{M}_{cf} = \bm{G}\bm{M}_{ff}``, and
``\bm{M}_{cc} = \bm{H}_{cc} + \bm{G}\bm{M}_{ff}\bm{G}^T``, where the last term un-screens the
current-port block. Only the flux-flux block is inverted, exactly as in the flux-only case.
The aperture flux can contain nearly cancelling contributions and may therefore converge
more slowly under mesh refinement than energy-based diagonal entries.

Mixed extraction requires a complete aperture for every current element and requires every
current port's effective `"InactiveMode"` to be `"Open"`. Invalid or incomplete combinations
are rejected rather than producing a matrix containing a mixture of bare, screened, and
unknown entries.

**Superconductors**: A superconducting conductor is modeled either as a
[`"Superconductor"`](../config/reference.md#config-boundaries-superconductor) boundary, a
sheet with the kinetic sheet inductance of a film, or as a domain whose material has a
[`"LondonDepth"`](../config/reference.md#config-domains-materials-londondepth), in which the
London supercurrent flows (see the [reference](../reference.md#Magnetostatic-Simulations)).
The domain model resolves the current through the conductor, so it holds for any thickness
and width, including strips a few penetration depths thick and wide where the sheet models
do not apply, but its elements must resolve the penetration depth at the conductor surfaces.
In both, the inductance includes the kinetic energy of the supercurrent, which the magnetic
field energies in `domain-E.csv` do not. Superconducting loops hold zero fluxoid, except the
holes of films driven by a flux loop, which therefore must not touch a London domain.

When running on GPU, the 2D surface curl solve for flux loop
boundary conditions is performed on the host while the main 3D magnetostatic solve uses
GPU acceleration.

The resulting fields are used to compute the inductance matrix and its inverse, which are
written to an ASCII file named `terminal-M.csv` and `terminal-Minv.csv`, respectively, in
the directory specified by
[`config["Problem"]["Output"]`](../config/reference.md#config-problem). A "mutual"
inductance matrix which has the same form as the mutual capacitance matrix (its entries are
based on current differences between ports rather than absolute currents) is computed and
written to `terminal-Mm.csv` in the same directory.

## Mode analysis problems

For mode analysis simulations,
[`config["Problem"]["Type"]: "BoundaryMode"`](../config/reference.md#config-problem-type),
*Palace* computes the propagation constants and field profiles of guided electromagnetic
modes on a 2D waveguide cross-section at a specified operating frequency. This is useful for
characterizing transmission line parameters such as effective index, characteristic
impedance, and per-unit-length inductance and capacitance.

The mode analysis solver accepts either a native 2D mesh or extracts a 2D cross-section
submesh from a 3D mesh. In the latter case, the user specifies
[`config["Solver"]["BoundaryMode"]["Attributes"]`](../config/reference.md#config-solver-boundarymode-attributes)
to identify the 3D boundary faces from which the 2D submesh is extracted. Boundary
conditions from the parent 3D problem (PEC, impedance, conductivity, absorbing) are
automatically transferred to the submesh.

The user specifies an operating frequency and optionally a target effective index under
[`config["Solver"]["BoundaryMode"]`](../config/reference.md#config-solver-boundarymode).
When the target is zero, it is computed automatically from the material properties. The
eigenvalue solver uses a shift-and-invert spectral transformation to find modes near the
target.

The computed propagation constants ``k_n`` and effective indices
``n_\text{eff} = k_n / k_0`` (where ``k_0 = \omega / c_0`` is the free-space wavenumber)
are written to an ASCII file named `mode-kn.csv`, in the directory specified by
[`config["Problem"]["Output"]`](../config/reference.md#config-problem-output). Both
backward and absolute error estimates are included for each eigenvalue. For a mode below
cutoff, ``k_n`` is the root with ``\text{Im}\{k_n\} < 0``, for which the mode decays in the
direction of propagation.

When impedance postprocessing boundaries are specified under
[`config["Boundaries"]["Postprocessing"]["Impedance"]`](../config/reference.md#config-boundaries-postprocessing-impedance),
the complex characteristic impedance is computed using the power-voltage definition
``Z_\text{PV} = |V|^2 / (2P^*)``, with the complex time-averaged power ``P`` of the mode, and,
when a current path is also specified, the voltage-current definition ``Z_\text{VI} = V / I``
(see the [reference](../reference.md) for details). The per-unit-length inductance
``L = \text{Re}\{n_\text{eff} Z\} / c_0`` and capacitance
``C = \text{Re}\{n_\text{eff} / Z\} / c_0`` are derived from each impedance ``Z``, from the
series impedance ``i k_n Z = R + i\omega L`` and shunt admittance ``i k_n / Z = G + i\omega C``
per unit length of the line. The results are written to `mode-Z.csv`. Similarly, when voltage
postprocessing boundaries are specified under
[`config["Boundaries"]["Postprocessing"]["Voltage"]`](../config/reference.md#config-boundaries-postprocessing-voltage),
the complex mode voltages are written to `mode-V.csv`.

Domain energy postprocessing for energy participation ratios is also available, as described
in [Domain postprocessing](postprocessing.md#Domain-postprocessing).

The mode solve loses accuracy when the smallest elements of the cross-section are many
orders of magnitude smaller than the wavelength, for example for thin superconducting strips
meshed with elements of a few nanometers, at a few GHz. The propagation constant of a
quasi-TEM mode, whose transverse field is nearly a gradient, is set by terms of order
``k_n^2``, which are summed with the curl-curl term, of order ``1 / h^2`` on the smallest
elements of size ``h``: the relative error of ``k_n`` from roundoff is proportional to the
machine precision divided by ``(k_n h)^2``, with a factor which grows with the order of the
elements and with their aspect ratio. After the solve, *Palace* estimates how large this
error can be, and warns when the estimate exceeds ``10^{-5}`` for a postprocessed mode, as
wave ports do for their mode. The linear solves of the eigenvalue solve stop converging when
the estimate reaches about ``0.2``, and a `"BoundaryMode"` simulation fails when a linear
solve of its eigenvalue solve does not converge. When the materials do not depend on
frequency, the effective index, impedance, and per-unit-length inductance and capacitance of
a quasi-TEM line barely change with frequency, and can be computed at a higher frequency.
Otherwise, avoid elements much smaller than needed.
