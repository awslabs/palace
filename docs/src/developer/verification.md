```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Numerical Verification

Numerical verification checks that the discretized equations implemented by *Palace*
recover the expected solution and convergence behavior for problems with known answers.
These studies complement regression tests: regression tests detect changes in established
outputs, while verification tests compare against mathematical solutions and theoretical
rates.

The method-of-manufactured-solutions (MMS) tests below follow the verification process of
Garcia-Donoro et al. [[1]](#References). Each test prescribes a solution, derives the source
and boundary data that make it exact, assembles them into the right-hand side, and solves
with the production operators, finite element spaces, and linear solvers. The paper's five
tests verify the electromagnetic formulation one term at a time:

| Paper test | Term verified                          | *Palace* problem                                                         |
|:---------- |:-------------------------------------- |:------------------------------------------------------------------------ |
| Test 1     | Mass term                              | [Driven: mass projection](#Driven-method-of-manufactured-solutions)      |
| Test 2     | Curl-curl term                         | [Magnetostatic](#Magnetostatic-method-of-manufactured-solutions)         |
| Test 3     | Curl-curl and mass terms, PEC boundary | [Driven: PEC problem](#Driven-method-of-manufactured-solutions)          |
| Test 4     | Natural (Neumann) boundary             | [Driven: Neumann-face problem](#Driven-method-of-manufactured-solutions) |
| Test 5     | Impedance (Cauchy) boundary            | [Driven: impedance problem](#Driven-method-of-manufactured-solutions)    |

The [electrostatic tests](#Electrostatic-method-of-manufactured-solutions) apply the same
process to the scalar potential, including the paper's mixed Dirichlet-Neumann setup.
Errors are reported as absolute ``L^2`` norms rather than the paper's relative ones.

## Reproducing the verification data

The machine-readable results used below are committed in
[`electrostatic_mms.csv`](../assets/verification/electrostatic_mms.csv),
[`magnetostatic_mms.csv`](../assets/verification/magnetostatic_mms.csv), and
[`driven_mms.csv`](../assets/verification/driven_mms.csv). The numerical data are
collected from the serial analytic MMS tests by
[`generate_mms_data.jl`](https://github.com/awslabs/palace/blob/main/docs/generate_mms_data.jl),
and the figures are produced by
[`generate_mms_plots.jl`](https://github.com/awslabs/palace/blob/main/docs/generate_mms_plots.jl).
From the repository root, refresh the numerical data and figures with

```bash
make docs-mms-refresh BUILD_DIR=build
```

and restrict the refresh to some of the problems with, for example,
`MMS_PROBLEMS="magnetostatic driven"`. Structured data reporting is disabled during normal
test and documentation builds, so this explicit command is required only when updating the
committed verification snapshot.

The analytic convergence studies and the branch-by-branch impedance exactness check (the
slowest of the exactness checks) are tagged `[Long]` (see [Testing](testing.md)), so CI
runs them in the long-tests workflow, on `PALACE_TEST_NUMPROC` processes (the physical core
count of the runner), rather than in the default unit-test sweep. The other polynomial
exactness checks, including the combined impedance face at ``\omega=0.8``, the
electrostatic Neumann check, and the Enzyme-backed MMS tests (in Enzyme-enabled builds)
stay in the default sweep. Run the analytic tests of one problem directly with

```bash
palace-unit-tests "[electrostatic][mms][analytic]" --skip-benchmarks
mpirun -np 2 palace-unit-tests "[electrostatic][mms][analytic]" --skip-benchmarks
```

replacing `[electrostatic]` with `[magnetostatic]` or `[driven]`, or `[analytic]` with
`[enzyme]` in an Enzyme-enabled build.

## Electrostatic method of manufactured solutions

The electrostatic MMS tests solve

```math
-\nabla\cdot\left(\boldsymbol{\varepsilon}\nabla V\right)=\rho,
\qquad
\boldsymbol{E}=-\nabla V,
```

using the production electrostatic operator, finite element spaces, and linear solver. The
source ``\rho`` and boundary values are derived from a prescribed potential
``V_{\mathrm{mms}}`` and assembled into the right-hand side by the test. The computed potential and
recovered electric field are compared with the manufactured solution using the absolute
``L^2`` errors

```math
e_V = \left\|V_h-V_{\mathrm{mms}}\right\|_{L^2},
\qquad
e_E = \left\|\boldsymbol{E}_h-\boldsymbol{E}_{\mathrm{mms}}\right\|_{L^2}.
```

The implementation is exercised by the electrostatic MMS unit tests
([`test-mms-electrostatic-analytic.cpp`](https://github.com/awslabs/palace/blob/main/test/unit/test-mms-electrostatic-analytic.cpp)
and the shared harness in
[`test-mms-electrostatic.cpp`](https://github.com/awslabs/palace/blob/main/test/unit/test-mms-electrostatic.cpp)).

### Convergence on Cartesian and curved meshes

The smooth Cartesian study uses isotropic relative permittivity on the unit cube and the
non-homogeneous manufactured potential

```math
V_{\mathrm{mms}} =
\cos(\pi x)\cos(2\pi y)\cos(\pi z),
\qquad
\rho_{\mathrm{mms}} = 6\pi^2 V_{\mathrm{mms}}.
```

The exact potential is prescribed on every boundary, so this non-homogeneous case exercises
the Dirichlet lift in addition to the interior operator and volumetric source. The
convergence sweep uses hexahedral meshes with ``N=4,8,16`` elements per direction and
solution orders ``p=1,2,3``.

The curved-geometry study uses the polynomial

```math
V_{\mathrm{mms}} = x^2+2y^2+3z^2
```

on quadratic isoparametric tetrahedra covering a cylinder. This physical-space polynomial
is not generally represented exactly after the curved coordinate transformation, so its
error should decrease under refinement. The curved sweep uses ``p=2`` and three uniform
refinement levels.

For smooth solutions, the expected physical-mesh convergence rates are

```math
e_V=\mathcal{O}\left(h^{p+1}\right),
\qquad
e_E=\mathcal{O}\left(h^p\right).
```

The figure uses the global number of ``H^1`` unknowns on the horizontal axis to compare the
cost of different polynomial orders. In three dimensions,
``N_{\mathrm{dof}}=\mathcal{O}(h^{-3})``, so the corresponding plotted slopes are
``-(p+1)/3`` for the potential and ``-p/3`` for the electric field. Each dotted guide is
anchored at the coarsest point of the data series it accompanies. Because the Cartesian
and curved studies use different manufactured solutions, their vertical offsets should not
be interpreted as an accuracy comparison; the convergence slopes are the relevant result.

```@raw html
<br/><p align="center">
  <img src="../../assets/verification/electrostatic-mms-convergence.svg" width="95%" />
</p><br/>
```

The automated test evaluates rates using the physical mesh scale ``h=1/N`` rather than the
DoF coordinate used in the figure. For the curved mesh, ``h`` denotes the uniform
refinement scale. The Cartesian potential rates range from ``1.927``--``1.987`` for
``p=1``, ``2.961``--``2.988`` for ``p=2``, and ``3.965``--``3.990`` for ``p=3``. The
corresponding electric-field rates are ``1.013``--``1.039``, ``1.979``--``1.995``, and
``2.976``--``2.994``. For the curved ``p=2`` case, the potential rate improves from
``2.712`` to ``2.881`` and the electric-field rate from ``1.919`` to ``1.961``, indicating
mild coarse-mesh pre-asymptotic behavior.

The insets show the same quadratic solution on affine order-2 hexahedral and tetrahedral
meshes. Potential errors of approximately ``10^{-14}`` and electric-field errors of
approximately ``10^{-13}`` show that the source construction and affine polynomial
representation are accurate to near machine precision. This supports interpreting the
nonzero curved-mesh error as a consequence of the isoparametric mapping. The affine check
also uses anisotropic permittivity to exercise the material tensor.

### Automated acceptance criteria

In both serial and distributed-memory runs, for every
consecutive refinement pair, the tests require:

  - Monotonically decreasing potential and electric-field errors.
  - Potential rates within ``0.30`` of ``p+1`` on the Cartesian meshes.
  - Electric-field rates within ``0.30`` of ``p`` on the Cartesian meshes.
  - Curved-mesh rates within ``0.35`` of the corresponding theoretical values.
  - Near-machine-precision reproduction of the affine order-2 polynomial.

## Magnetostatic method of manufactured solutions

The magnetostatic MMS tests verify the curl-curl term alone (the paper's Test 2) with the
production magnetostatic operator, Nédélec (``H(\mathrm{curl})``) spaces, and linear solver
(CG preconditioned by AMS for the singular operator). For a manufactured vector potential
``\boldsymbol{A}_{\mathrm{mms}}`` with ``\boldsymbol{n}\times\boldsymbol{A}_{\mathrm{mms}}=0``
on ``\partial\Omega``, the tests solve

```math
\int_\Omega \boldsymbol{\mu}^{-1}(\nabla\times\boldsymbol{A})\cdot(\nabla\times\boldsymbol{\phi})\,d\Omega
=\int_\Omega \boldsymbol{\mu}^{-1}(\nabla\times\boldsymbol{A}_{\mathrm{mms}})\cdot(\nabla\times\boldsymbol{\phi})\,d\Omega,
\qquad
\boldsymbol{n}\times\boldsymbol{A}=0 \text{ on } \partial\Omega,
```

with the anisotropic relative permeability ``\boldsymbol{\mu}_r=\mathrm{diag}(2,3,5)``. The
right-hand side uses this weak-curl form rather than the strong form
``\int_\Omega \nabla\times(\boldsymbol{\mu}^{-1}\nabla\times\boldsymbol{A}_{\mathrm{mms}})\cdot\boldsymbol{\phi}\,d\Omega``
because the operator is singular: its null space contains the discrete gradients, and the
weak-curl right-hand side is orthogonal to them exactly, by the discrete exact sequence.
For the same reason, ``\boldsymbol{A}_h`` is only determined up to a discrete gradient,
which the iterative solver picks: the potential error
``\left\|\boldsymbol{A}_h-\boldsymbol{A}_{\mathrm{mms}}\right\|_{L^2}`` changes with the
partition and the preconditioner, so it measures the solver rather than the discretization
and is not reported. The verified quantity is the flux density error

```math
e_B = \left\|\boldsymbol{B}_h-\boldsymbol{B}_{\mathrm{mms}}\right\|_{L^2},
\qquad
\boldsymbol{B}=\nabla\times\boldsymbol{A}.
```

The tests and their harness are in
[`test-mms-magnetostatic.cpp`](https://github.com/awslabs/palace/blob/main/test/unit/test-mms-magnetostatic.cpp).
They run on the manufactured fields of the driven tests below
([`test-mms-driven-analytic.cpp`](https://github.com/awslabs/palace/blob/main/test/unit/test-mms-driven-analytic.cpp)),
read as vector potentials.

### Convergence on hexahedra and tetrahedra

The smooth study uses the potential

```math
\boldsymbol{A}_{\mathrm{mms}} =
\left(\sin\pi y\sin\pi z,\ \sin\pi z\sin\pi x,\ \sin\pi x\sin\pi y\right),
```

(plus the gradient that the driven tests add to it, which does not change
``\boldsymbol{B}``), whose tangential components vanish on every face of the unit cube, on
hexahedral and tetrahedral meshes with ``N=4,8,16`` and ``p=1,2,3``. For smooth solutions
on Nédélec spaces of order ``p``, ``e_B=\mathcal{O}(h^p)``, a slope of ``-p/3`` against the
global number of Nédélec unknowns.

```@raw html
<br/><p align="center">
  <img src="../../assets/verification/magnetostatic-mms-convergence.svg" width="95%" />
</p><br/>
```

The measured flux density rates are ``1.00``, ``2.00``, and ``3.00`` on hexahedra and
``0.97``--``0.99``, ``1.96``--``1.99``, and ``2.99``--``3.00`` on tetrahedra for ``p=1,2,3``.

The insets show the polynomial exactness check with the bubble potential
``\boldsymbol{A}_{\mathrm{mms}}=(a(y)a(z),\ a(z)a(x),\ a(x)a(y))``, ``a(t)=t(1-t)``. Since
only ``\boldsymbol{B}`` is determined, the criterion for exactness is that
``\boldsymbol{B}_{\mathrm{mms}}`` lies in the curl of the discrete space rather than
``\boldsymbol{A}_{\mathrm{mms}}`` in the space itself: ``\boldsymbol{B}_x\in Q_{2,1,1}`` lies in
the curl of the order-2 hexahedral space, while ``\boldsymbol{B}`` has total degree 3 and
needs order 4 on tetrahedra. The flux density errors are ``1.7\times10^{-14}`` on hexahedra
and ``2.9\times10^{-14}`` on tetrahedra.

### Automated acceptance criteria

For every consecutive refinement pair on both element types, the tests require
monotonically decreasing flux density errors with rates within ``0.30`` of ``p``. The
polynomial checks require ``e_B<10^{-10}``.

## Driven method of manufactured solutions

The driven MMS tests verify the frequency-domain operator term by term (the paper's Tests 1,
3, 4, and 5). They assemble the same system as the driven solver,

```math
\boldsymbol{A}(\omega)=\boldsymbol{K}+i\omega\boldsymbol{C}-\omega^2\boldsymbol{M},
```

with the production operators, preconditioner, and complex GMRES solver; only the
right-hand side is assembled by the test. As in the driven solver, the system matrix is
applied through the finest level of the multigrid preconditioner when that represents
``\boldsymbol{A}(\omega)`` (the default with a sparse direct coarse solve), and is otherwise
assembled from the stiffness, damping, and mass matrices (with the shifted AMS
preconditioner, the default without a sparse direct solver). The tests use the default
linear solver of the build, and one exactness check always uses AMS, so both paths are
covered in every build. The material is lossless
with ``\boldsymbol{\mu}_r=\mathrm{diag}(2,3,5)`` and ``\boldsymbol{\varepsilon}_r=\mathrm{diag}(4,2,3)``,
which are distinct so that swapping or dropping either changes the result, and the
nondimensional angular frequency is ``\omega=1``. The ``\omega^2`` lies below the first
cavity eigenvalue of each closed problem, ``\omega_1^2\approx1.32`` with PEC on every face
and ``\approx1.58`` with the Neumann face. Unlike the magnetostatic operator, the system is
nonsingular, so both the field and curl errors

```math
e_E = \left\|\boldsymbol{E}_h-\boldsymbol{E}_{\mathrm{mms}}\right\|_{L^2},
\qquad
e_{\nabla\times E} = \left\|\nabla\times\boldsymbol{E}_h-\nabla\times\boldsymbol{E}_{\mathrm{mms}}\right\|_{L^2}
```

are verified. The tests are in
[`test-mms-driven-analytic.cpp`](https://github.com/awslabs/palace/blob/main/test/unit/test-mms-driven-analytic.cpp)
with the shared harness in
[`test-mms-driven.cpp`](https://github.com/awslabs/palace/blob/main/test/unit/test-mms-driven.cpp).

### Problems

**PEC problem (Test 3).** The manufactured field defines a volume source through the strong
form of the PDE,

```math
\boldsymbol{J}=\nabla\times\left(\boldsymbol{\mu}^{-1}\nabla\times\boldsymbol{E}_{\mathrm{mms}}\right)-\omega^2\boldsymbol{\varepsilon}\boldsymbol{E}_{\mathrm{mms}},
```

and the tests solve

```math
\int_\Omega \boldsymbol{\mu}^{-1}(\nabla\times\boldsymbol{E})\cdot(\nabla\times\boldsymbol{\phi})\,d\Omega
-\omega^2\int_\Omega \boldsymbol{\varepsilon}\boldsymbol{E}\cdot\boldsymbol{\phi}\,d\Omega
=\int_\Omega \boldsymbol{J}\cdot\boldsymbol{\phi}\,d\Omega,
\qquad
\boldsymbol{n}\times\boldsymbol{E}=0 \text{ on } \partial\Omega.
```

Using the strong form, rather than the weak-curl form of the magnetostatic tests, checks
that the discrete operator solves the PDE itself and not only that it matches another
evaluation of the same bilinear form. The smooth field is the magnetostatic field plus a
gradient,

```math
\boldsymbol{E}_{\mathrm{mms}} =
\left(\sin\pi y\sin\pi z,\ \sin\pi z\sin\pi x,\ \sin\pi x\sin\pi y\right)+\nabla\varphi,
\qquad
\varphi=\frac{1}{\pi}\sin\pi x\sin\pi y\sin\pi z.
```

The gradient has zero curl and vanishes tangentially on ``\partial\Omega``, so it leaves the
curl-curl term unchanged but is seen by the mass term. It also makes each component depend
on its own coordinate: without it, ``E_x`` would be independent of ``x``, the direction in
which the hexahedral Nédélec space has reduced degree, and the hexahedral field error would
converge one order too fast.

**Mass projection (Test 1).** Every differential operator is off, which checks the mass
matrix, the volume source, and the PEC elimination in isolation:

```math
\int_\Omega \boldsymbol{\varepsilon}\boldsymbol{E}\cdot\boldsymbol{\phi}\,d\Omega
=\int_\Omega \boldsymbol{\varepsilon}\boldsymbol{E}_{\mathrm{mms}}\cdot\boldsymbol{\phi}\,d\Omega,
\qquad
\boldsymbol{n}\times\boldsymbol{E}=0 \text{ on } \partial\Omega,
```

the ``\boldsymbol{\varepsilon}``-weighted ``L^2`` projection of the PEC problem's field. Only
``e_E`` is asserted: the projection is the best ``\boldsymbol{\varepsilon}``-weighted
approximation of ``\boldsymbol{E}_{\mathrm{mms}}``, but nothing controls its curl. On
hexahedra ``e_{\nabla\times E}`` still converges at order ``p``; on tetrahedra it loses about
one order (rates near ``p-1`` for ``p=2,3``), so it is reported only.

**Neumann-face problem (Test 4).** The PEC problem with the ``x=1`` face natural (PMC)
instead of PEC. Integrating by parts no longer drops the boundary term there, so the
right-hand side gains the inhomogeneous Neumann data

```math
-\int_{\Gamma_N}\left(\boldsymbol{n}\times\boldsymbol{\mu}^{-1}\nabla\times\boldsymbol{E}_{\mathrm{mms}}\right)\cdot\boldsymbol{\phi}\,dS.
```

The smooth field replaces ``\sin\pi x`` with ``s=\sin(\pi x/2)``, which vanishes at ``x=0`` but
not at ``x=1``, so the tangential trace of ``\boldsymbol{E}_h`` on ``\Gamma_N`` is a genuine
unknown:

```math
\boldsymbol{E}_{\mathrm{mms}} =
\left(\sin\pi y\sin\pi z,\ s\sin\pi z,\ s\sin\pi y\right)+\nabla\varphi,
\qquad
\varphi=\frac{1}{\pi}s\sin\pi y\sin\pi z.
```

**Impedance problem (Test 5).** The ``x=1`` face is instead a *Palace* impedance boundary,
the Robin condition

```math
\boldsymbol{n}\times\left(\boldsymbol{\mu}^{-1}\nabla\times\boldsymbol{E}\right)
+\gamma\,\boldsymbol{n}\times\left(\boldsymbol{n}\times\boldsymbol{E}\right)=\boldsymbol{U},
\qquad
\gamma=\frac{1}{L_s}+\frac{i\omega}{R_s}-\omega^2C_s,
```

with ``R_s=2``, ``L_s=1.5``, and ``C_s=0.25`` (nondimensional). *Palace* assembles the
``\gamma`` term itself, branch by branch into ``\boldsymbol{K}``, ``\boldsymbol{C}``, and
``\boldsymbol{M}``, so the right-hand side supplies only
``-\int_{\Gamma_N}\boldsymbol{U}_{\mathrm{mms}}\cdot\boldsymbol{\phi}\,dS``. It is the only
problem with a damping matrix, and ``\gamma`` makes the right-hand side complex: the
imaginary part of ``\boldsymbol{E}_h`` must converge to zero, and ``e_E`` and
``e_{\nabla\times E}`` include it. It reuses the Neumann-face fields, whose nonzero tangential
trace on ``x=1`` lets the ``\gamma`` term act.

### Convergence on hexahedra and tetrahedra

The sweeps use hexahedral and tetrahedral meshes with ``N=4,8,16`` for ``p=1,2`` and
``N=4,8`` for ``p=3``, where the complex solve on the ``16^3`` mesh would dominate the test
time. For smooth solutions, ``e_E=\mathcal{O}(h^p)`` and ``e_{\nabla\times E}=\mathcal{O}(h^p)``,
a slope of ``-p/3`` against the global number of Nédélec unknowns.

```@raw html
<br/><p align="center">
  <img src="../../assets/verification/driven-mms-convergence.svg" width="100%" />
</p><br/>
```

For the PEC, Neumann-face, and impedance problems, all field and curl rates lie within
``0.95``--``1.26`` for ``p=1``, ``1.93``--``2.04`` for ``p=2``, and ``2.99``--``3.02`` for
``p=3``. The largest deviation is the coarsest hexahedral ``p=1`` field rate
(``1.22``--``1.26``), which approaches ``1`` on the next refinement. For the mass projection,
the field rates are ``0.89``--``1.03``, ``2.01``--``2.04``, and ``2.97``--``3.00``.

The polynomial exactness checks use the bubble field of the magnetostatic tests (PEC problem
and mass projection) and
``\boldsymbol{E}_{\mathrm{mms}}=(a(y)a(z),\ x\,a(z),\ x\,a(y))`` (Neumann-face and impedance
problems), each of which lies in the order-2 hexahedral and the order-5 tetrahedral
Nédélec space. The impedance problem is checked branch by branch (``R_s`` alone, with
``L_s``, with ``C_s``, and all three, plus all three at ``\omega=0.8``), so a wrong
coefficient in one branch fails only that branch's check. The second frequency matters:
*Palace* weights ``\boldsymbol{K}``, ``\boldsymbol{C}``, and ``\boldsymbol{M}`` by ``1``,
``i\omega``, and ``-\omega^2``, which coincide in magnitude at ``\omega=1``, so only
``\omega\neq1`` detects a branch assembled into the wrong matrix with a compensating sign.
The hexahedral solve at ``\omega=0.8`` is the one that uses the shifted AMS preconditioner,
and the ``\omega=0.8`` check is the impedance check of the default unit tests. Every check
reproduces the field
to ``e_E<10^{-13}`` and the curl to ``e_{\nabla\times E}<2\times10^{-12}``.

### Automated acceptance criteria

For every consecutive refinement pair on both element types, the tests require
monotonically decreasing errors with rates within ``0.30`` of ``p``, for ``e_E`` in every
problem and for ``e_{\nabla\times E}`` in every problem except the mass projection. The
polynomial checks require ``e_E<10^{-10}`` and ``e_{\nabla\times E}<10^{-10}``. The tests also
require, when the system is assembled from its matrices, that the damping matrix is present
exactly when the impedance face has a resistive branch, so the solved system cannot drift
from the driven solver's.

## References

 1. D. Garcia-Donoro, L. E. Garcia-Castillo, and S. W. Ting, "Verification Process of
    Finite-Element Method Code for Electromagnetics: Using the Method of Manufactured
    Solutions," *IEEE Antennas and Propagation Magazine*, vol. 58, no. 2, 2016.
    [doi:10.1109/MAP.2016.2520308](https://doi.org/10.1109/MAP.2016.2520308).
