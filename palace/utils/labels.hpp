// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_LABELS_HPP
#define PALACE_UTILS_LABELS_HPP

namespace palace
{

// Usable coordinate systems.
enum class CoordinateSystem : char
{
  CARTESIAN,
  CYLINDRICAL
};

// The types of problem Palace is able to solve.
enum class ProblemType : char
{
  DRIVEN,
  EIGENMODE,
  ELECTROSTATIC,
  MAGNETOSTATIC,
  TRANSIENT,
  BOUNDARYMODE
};

// Eigenvalue solver type.
enum class EigenSolverBackend : char
{
  SLEPC,
  ARPACK,
  DEFAULT =
#if defined(PALACE_WITH_SLEPC)
      SLEPC
#elif defined(PALACE_WITH_ARPACK)
      ARPACK
#endif
};

// Nonlinear eigenvalue solver type.
enum class NonlinearEigenSolver : char
{
  HYBRID,
  SLP
};

// Surface fluxes.
enum class SurfaceFlux : char
{
  ELECTRIC,
  MAGNETIC,
  POWER
};

// Interface dielectrics for computing electric field energy participation ratios.
enum class InterfaceDielectric : char
{
  DEFAULT,
  MA,
  MS,
  SA
};

// Mesh entity location: domain/volume elements or boundary/surface elements.
enum class MeshEntityType : char
{
  Domain,
  Boundary
};

// Representation of interior boundary faces (with domain elements on both sides) in the
// boundary visualization output: one cell per face with the average of the traces of the
// two sides, or one cell per side of the face with the trace of that side.
enum class InteriorBoundaryOutput : char
{
  AVERAGE,
  TWO_SIDED
};

// Non-reducing point field outputs for visualization. These produce one value per
// sampled mesh point rather than a globally reduced scalar/array.
enum class PointFieldKind : char
{
  FIELD_E,    // H(curl) vector field values
  FIELD_B,    // H(div)/L2 magnetic flux values
  FIELD_H1,   // H1 scalar field values
  FLUX_Q,     // Surface charge (eps E) . n
  CURRENT_J,  // Surface current n x (mu^-1 B)
  ENERGY_E,   // Electric energy density
  ENERGY_M,   // Magnetic energy density
  POYNTING,   // Poynting vector E x (mu^-1 B)
  MODE_SN     // Boundary-mode z-directed Poynting density
};

// Frequency sampling schemes.
enum class FrequencySampling : char
{
  LINEAR,
  LOG,
  POINT,
  DEFAULT = LINEAR
};

// Time integration scheme type.
enum class TimeSteppingScheme : char
{
  GEN_ALPHA,
  RUNGE_KUTTA,
  ARKODE,
  CVODE,
  DEFAULT = GEN_ALPHA
};

// Excitation type for port excitation.
enum class Excitation : char
{
  SINUSOIDAL,
  GAUSSIAN,
  DIFF_GAUSSIAN,
  MOD_GAUSSIAN,
  RAMP_STEP,
  SMOOTH_STEP
};

// Possible linear solvers
enum class LinearSolver : char
{
  DEFAULT,
  AMS,
  BOOMER_AMG,
  MUMPS,
  SUPERLU,
  STRUMPACK,
  STRUMPACK_MP,
  JACOBI,
  CUDSS
};

// Krylov solvers to use in the linear solver.
enum class KrylovSolver : char
{
  DEFAULT,
  CG,
  MINRES,
  GMRES,
  FGMRES,
  BICGSTAB
};

// Multigrid V-cycles: symmetric ones, one-sided ones, or a choice between them on the first
// two linear solves (see BaseKspSolver::SetAutoMultigridCycle).
enum class MultigridCycle : char
{
  DEFAULT,
  SYMMETRIC,
  ONE_SIDED,
  AUTO
};

// Method of coarsening for p-multigrid.
enum class MultigridCoarsening : char
{
  LINEAR,
  LOGARITHMIC
};

// Solver for the PML subdomain correction of the multigrid preconditioner.
enum class PMLSubdomainSolver : char
{
  DEFAULT,
  NONE,
  DIRECT
};

// Preconditioning side.
enum class PreconditionerSide : char
{
  DEFAULT,
  RIGHT,
  LEFT
};

// Matrix symmetry type for sparse direct solvers.
enum class MatrixSymmetry : char
{
  SPD,        // Symmetric positive definite
  SYMMETRIC,  // Symmetric indefinite
  UNSYMMETRIC
};

// Column ordering method in the symbolic factorization for sparse direct solvers.
enum class SymbolicFactorization : char
{
  DEFAULT,
  METIS,
  PARMETIS,
  SCOTCH,
  PTSCOTCH,
  PORD,
  AMD,
  RCM
};

// Low-rank and butterfly compression scheme for sparse direct solvers which support it
// (mainly STRUMPACK).
enum class SparseCompression : char
{
  NONE,
  BLR,
  HSS,
  HODLR,
  ZFP,
  BLR_HODLR,
  ZFP_BLR_HODLR
};

// Variations of Gram-Schmidt orthogonalization for GMRES/FGMRES iterative solvers and SLEPc
// eigenvalue solver.
enum class Orthogonalization : char
{
  DEFAULT,
  MGS,
  CGS,
  CGS2
};

// Domain orthogonalization type for adaptive circuit synthesis.
enum class DomainOrthogonalizationWeight : char
{
  ENERGY,
  FE_BASIS_IDENTITY,
  SPACE_OVERLAP
};

// Device used to configure MFEM.
enum class Device : char
{
  CPU,
  GPU,
  DEBUG
};

// Inactive port boundary condition mode for magnetostatic sweeps.
enum class InactivePortMode : char
{
  OPEN,
  SHORT,
  DEFAULT = OPEN
};

// How an offline driven substructuring condenses its environment: by one partial
// factorization of the whole, or over the tree of a nested dissection of its partition.
enum class EnvironmentCondensation : char
{
  MONOLITHIC,
  HIERARCHICAL,
  DEFAULT = MONOLITHIC
};

}  // namespace palace

#endif  // PALACE_UTILS_LABELS_HPP
