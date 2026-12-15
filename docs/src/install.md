```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Installation

*Palace* can be built and installed using the [Spack HPC package
manager](https://spack.io/), following the instructions in the [Build using
Spack](#Build-using-Spack) section. Containerized builds using Docker or
Singularity/Apptainer are described in [Build using
containers](#Build-using-containers). Alternatively, compiling from source using
[CMake](https://cmake.org/download) is described in [Build from
source](#Build-from-source).

If you are a user, we recommend you install [*Palace* with
Spack](#Build-using-Spack). If you intend to develop *Palace*, [build from
source](#Build-from-source) instead.

!!! note "Installation issues/questions?"

    If the steps described in the sections below do not work as expected, consult the
    [Frequently Asked Questions](faq.md#Installation) page.

## Build using Spack

*Palace* is a registered package in the built-in Spack package repository. To
install the solver, clone the Spack release series that *Palace* is tested with and
set up its shell environment:

```bash
git clone --depth=2 --branch releases/v1.2 https://github.com/spack/spack.git
. spack/share/spack/setup-env.sh
```

The [Spack instructions](https://spack.readthedocs.io/en/v1.2.0/getting_started.html)
cover other shells. Note that Spack requires basic system utilities that may not be
installed by default on certain systems (such as Ubuntu for Windows Subsystem for
Linux). Consult the [Spack Prerequisites
page](https://spack.readthedocs.io/en/v1.2.0/installing_prerequisites.html) to ensure
all required utilities are installed.

Once you have installed Spack, check that the version of *Palace* you want to
install is available

```bash
spack versions palace
```

If you do not see the latest version, your Spack package repository might be
outdated. Consult the [Frequently Asked Questions](@ref "Spack does not have the
most recent version of Palace") page.

Once you confirmed that the desired version of *Palace* is available, run:

```bash
spack install palace
```

This will install the default version of *Palace*. Spack supports installing
_variants_ of *Palace*. For instance, if you want to install *Palace* with CUDA,
MUMPS, SLEPc and the NVIDIA cuDSS GPU sparse direct solver, call

```bash
spack install palace +mumps +slepc +cuda +cudss cuda_arch=80,90
```

where `cuda_arch` is determined by the [generation of your
GPU](https://developer.nvidia.com/cuda-gpus). Multiple comma-separated values
produce a fat binary that supports several GPU generations. More information
about the available configuration options and dependencies can be found using
`spack info palace`. See the [official
tutorial](https://spack-tutorial.readthedocs.io/en/latest/tutorial_basics.html)
for an introduction.

*Palace* 0.21 and later need MFEM built with CMake. An external MFEM in `packages.yaml`
must be built with CMake and declare it in its spec, for example
`mfem@4.10.0 build_system=cmake`: Spack takes `build_system=generic` for an external that
does not.

If you are developing *Palace*, refer to the [Working with
Spack](developer/spack.md) page.

## Build using containers

*Palace* can be built as a container image using [Spack's container
support](https://spack.readthedocs.io/en/latest/containers.html). Spack can
generate both Dockerfiles and Singularity definition files from a Spack
environment.

### Generating a container recipe

Create a Spack environment file (`spack.yaml`) with the desired *Palace*
configuration. A minimal example for a Singularity image:

```yaml
spack:
  specs:
    - palace
  container:
    format: singularity
    images:
      os: "ubuntu:24.04"
      spack: develop
```

Then generate the recipe and build:

```bash
# Docker/Podman
spack containerize > Dockerfile
podman build --format docker -t palace:latest .  # or docker, or any other OCI-compatible tool 

# Singularity/Apptainer
spack containerize > palace.def
apptainer build palace.sif palace.def
```

For a more complete example with binary caches, custom compilers, and a
Dockerfile template that handles *Palace*-specific setup, see
[`.github/actions/build-container/spack_env/spack.yaml`](https://github.com/awslabs/palace/blob/main/.github/actions/build-container/spack_env/spack.yaml).

You can customize your *Palace* installation by adding variants to the `palace`
spec (e.g., compiling with other solvers or with GPU support).

## Build from source

A build from source requires the following prerequisites installed on your system:

  - [CMake](https://cmake.org/download) version 3.27 or later
  - C++20 compatible C++ compiler
  - C and Fortran (optional) compilers for dependency builds
  - MPI distribution
  - BLAS, LAPACK libraries (described below in [Math libraries](#Math-libraries))
  - [CUDA Toolkit](https://developer.nvidia.com/cuda-toolkit) 12.0 or later, or
    [ROCm](https://rocm.docs.amd.com/en/latest/) installation (optional, for GPU support
    only)

In addition, builds from source require the following system packages which are typically
already installed and are available from most package managers (`apt`, `dnf`, `brew`, etc.):

  - Python 3
  - [`pkg-config`](https://www.freedesktop.org/wiki/Software/pkg-config/)
  - [`libunwind`](https://www.nongnu.org/libunwind/) (optional)
  - [`zlib`](https://zlib.net/) (optional)

### Quick start

To start, clone the code using

```bash
git clone https://github.com/awslabs/palace.git
```

Then, a build using the default options can be performed by running the following from
within the directory where the repository was cloned:

```bash
mkdir build && cd build
cmake ..
make -j
```

This installs the binary executable in `build/bin/`.

### Configuration options

To configure a *Palace* build in `<BUILD_DIR>` using the source code in `<SOURCE_DIR>`,
run:

```bash
mkdir <BUILD_DIR> && cd <BUILD_DIR>
cmake [OPTIONS] <SOURCE_DIR>
```

Here, `[OPTIONS]` is a list of options passed to `cmake` of the form `-D<VARIABLE>=<VALUE>`.
The *Palace* build respects standard CMake variables, including:

  - `CMAKE_CXX_COMPILER`, `CMAKE_C_COMPILER`, and `CMAKE_Fortran_COMPILER` which define the
    desired compilers.
  - `CMAKE_CXX_FLAGS`, `CMAKE_C_FLAGS`, and `CMAKE_Fortran_FLAGS` which define the
    corresponding compiler flags.
  - `CMAKE_CUDA_COMPILER`, `CMAKE_CUDA_FLAGS`, `CMAKE_CUDA_ARCHITECTURES`, and the
    corresponding `CMAKE_HIP_COMPILER`, `CMAKE_HIP_FLAGS`, and `CMAKE_HIP_ARCHITECTURES` for
    GPU-accelerated builds with CUDA or HIP.
  - `CMAKE_INSTALL_PREFIX` which specifies the path for installation (if none is provided,
    defaults to `<BUILD_DIR>`).
  - `CMAKE_BUILD_TYPE` which defines the build type such as `Release`, `Debug`,
    `RelWithDebInfo`, and `MinSizeRel` (`Release` if not otherwise specified).
  - `BUILD_SHARED_LIBS` which is a flag to create shared libraries for dependency library
    builds instead of static libraries (`OFF` by default).
  - `CMAKE_PREFIX_PATH` which lists directories specifying installation prefixes to be
    searched for dependencies.
  - `CMAKE_INSTALL_RPATH` and `CMAKE_INSTALL_RPATH_USE_LINK_PATH` which configure the rpath
    for installed library and executable targets.

Additional build options are (with default values in brackets):

  - `PALACE_WITH_64BIT_INT [OFF]` :  Build with 64-bit integer support
  - `PALACE_WITH_OPENMP [OFF]` :  Use OpenMP for shared-memory parallelism
  - `PALACE_WITH_CUDA [OFF]` :  Use CUDA for NVIDIA GPU support
  - `PALACE_WITH_HIP [OFF]` :  Use HIP for AMD or NVIDIA GPU support
  - `PALACE_WITH_SUPERLU [ON]` :  Build with SuperLU_DIST sparse direct solver
  - `PALACE_WITH_STRUMPACK [OFF]` :  Build with STRUMPACK sparse direct solver
  - `PALACE_WITH_MUMPS [OFF]` :  Build with MUMPS sparse direct solver
  - `PALACE_WITH_CUDSS [OFF]` :  Build with NVIDIA cuDSS sparse direct solver (requires
    `PALACE_WITH_CUDA=ON`; the cuDSS installation directory can be specified with
    `CUDSS_DIR`, which must point at a cuDSS archive installation rather than a pip/conda
    wheel: the MPI communication layer is built from the source it ships against the
    selected MPI)
  - `PALACE_WITH_PARMETIS [OFF]` :  Build ParMETIS, and the sparse direct solvers with it,
    for the `"ParMETIS"` column ordering, which otherwise falls back to METIS
  - `PALACE_WITH_SLEPC [ON]` :  Build with SLEPc eigenvalue solver
  - `PALACE_WITH_ARPACK [OFF]` :  Build with ARPACK eigenvalue solver
  - `PALACE_WITH_LIBXSMM [ON]` :  Build with LIBXSMM backend for libCEED
  - `PALACE_WITH_MAGMA [ON]` :  Build with MAGMA backend for libCEED
  - `PALACE_WITH_GSLIB [ON]` :  Build with GSLIB library for high-order field interpolation
  - `PALACE_WITH_SUNDIALS [ON]` : Build with SUNDIALS ODE solver library
  - `PALACE_BUILD_WITH_SANITIZERS [OFF]` :  Build with AddressSanitizer and UndefinedBehaviorSanitizer
  - `PALACE_GIT_COMMIT_ID []` :  Version string to embed (reported as `GitTag` in
    `palace.json`), for builds from a source tree without Git metadata. When empty, the
    `PALACE_GIT_COMMIT_ID` environment variable is used if set, otherwise `git describe`
  - `PALACE_BUILD_ID []` :  Build identifier reported as `Build:` in `palace --version`. The
    Spack package sets it to `Spack <DAG hash>`

The build step is invoked by running (for example with 4 `make` threads)

```bash
make -j 4
```

or

```bash
cmake --build . -- -j 4
```

which installs the binary executable in `${CMAKE_INSTALL_PREFIX}/bin/`.

With Clang and `PALACE_WITH_OPENMP=ON`, the OpenMP library `libomp` can be in a directory
that the dynamic linker does not search, for example `<LLVM>/lib/x86_64-unknown-linux-gnu`
in a Spack installation of LLVM. CMake leaves this directory of the compiler out of the
RPATHs: the installed programs do not find `libomp`, and the checks of MFEM that run test
programs fail (for example with "Unable to determine HYPRE version"). Add it with
`-DCMAKE_EXE_LINKER_FLAGS=-Wl,-rpath,<DIR>`, and the same for `CMAKE_SHARED_LINKER_FLAGS`
and `CMAKE_MODULE_LINKER_FLAGS`, or set `LD_LIBRARY_PATH` for the build and the runs.

### Math libraries

During the configure step, the build system will try to detect system installations of BLAS
and LAPACK libraries from the following environment variables, in order (each can be given
as `<NAME>_DIR`, `<NAME>ROOT`, or `<NAME>_ROOT`):

  - `ARMPL`: [Arm Performance Libraries (PL)](https://www.arm.com/products/development-tools/server-and-hpc/allinea-studio/performance-libraries),
    intended for `aarch64`/`arm64` systems.
  - `AOCL`: [AMD Optimizing CPU Libraries (AOCL)](https://developer.amd.com/amd-aocl)
    installation of BLIS and libFLAME, intended for `x86_64` systems.
  - `MKL`: [Intel MKL](https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl.html),
    intended for `x86_64` systems.
  - `OPENBLAS`: [OpenBLAS](https://www.openblas.net/), which is permissively licensed and
    available from most package managers.

If none of these are set, the libraries are located by CMake.

This detection can be bypassed by passing a vendor to CMake with `-DBLA_VENDOR=<vendor>`
(see the [CMake documentation](https://cmake.org/cmake/help/latest/module/FindBLAS.html#blas-lapack-vendors)
for the supported values).

On macOS, if none of these environment variables are set, CMake may pick Apple's Accelerate
framework instead of OpenBLAS; set `OPENBLAS_DIR` or pass `-DBLA_VENDOR=OpenBLAS` to use
OpenBLAS.

If the installation path of OpenBLAS is non-standard or is not found by default, it can be
set using the `OPENBLAS_DIR` or `OPENBLASROOT` environment variables, or added to
`CMAKE_PREFIX_PATH` when calling CMake.

It is recommended in most cases to use serial BLAS and LAPACK builds (not multithreaded),
as the standard parallelization approach in *Palace* is to use pure MPI parallelism.

### Build with existing dependencies

To build *Palace* with dependencies that are already installed, as the Spack package does,
configure the `palace/` directory of the repository instead of the top-level directory:

```bash
mkdir <BUILD_DIR> && cd <BUILD_DIR>
cmake -DCMAKE_PREFIX_PATH="<PREFIXES>" -DCMAKE_INSTALL_PREFIX=<INSTALL_DIR> \
      -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON [OPTIONS] <SOURCE_DIR>/palace
make -j install
```

Unlike the top-level build, this build installs to the CMake default prefix and sets no
RPATH unless told otherwise. `CMAKE_INSTALL_RPATH_USE_LINK_PATH=ON` adds the directories
of the libraries it links, except those that the compiler searches by default, which
include the directories of `LIBRARY_PATH`. The environment scripts of Intel oneAPI, for
example, put MKL and Intel MPI there. Add these directories with `-Wl,-rpath,<DIR>`, as
for `libomp` above, or set `LD_LIBRARY_PATH` for the runs. It finds:

  - MFEM built with CMake, with MPI, and with the patches that *Palace* applies to it (in
    `cmake/ExternalMFEM.cmake`; the Spack package applies the same ones), through its CMake
    package. *Palace* links HYPRE, METIS, the sparse direct solvers, SUNDIALS, GSLIB, and
    Umpire through MFEM, and uses OpenMP, CUDA, or HIP when MFEM does. The CMake package of
    MFEM finds some of the libraries MFEM was built with, for example cuDSS, so their
    prefixes must also be in `CMAKE_PREFIX_PATH`. It does not record the GPU architecture:
    set `CMAKE_CUDA_ARCHITECTURES` or `CMAKE_HIP_ARCHITECTURES`. With MUMPS, the complex
    double precision library `zmumps` must be in the same directory as the MUMPS libraries
    of MFEM.
  - libCEED, and PETSc and SLEPc when `PALACE_WITH_SLEPC=ON`, with `pkg-config`
    (`PKG_CONFIG_PATH`, or `LIBCEED_DIR`, `PETSC_DIR`, and `SLEPC_DIR`).
  - ARPACK-NG built with `MPI=ON` and `ICB=ON`, and with the patches in
    `extern/patch/arpack-ng` (without them, eigenvalue solves on more than one process can
    fail), through its CMake package, when `PALACE_WITH_ARPACK=ON`. A static ARPACK-NG
    enables Fortran: set `CMAKE_Fortran_COMPILER` to the Fortran compiler of the same GCC
    as the C++ compiler.
  - The ParMETIS header, on `CMAKE_PREFIX_PATH` or in `PARMETIS_DIR`, when
    `PALACE_WITH_PARMETIS=ON`.
  - MPI, BLAS, and LAPACK, with the CMake modules `FindMPI` and `FindLAPACK`, which do not
    read the environment variables of [Math libraries](#Math-libraries). Set `BLA_VENDOR`,
    or `BLAS_LIBRARIES` and `LAPACK_LIBRARIES`, to the BLAS and LAPACK of the dependencies:
    otherwise `FindLAPACK` can select other libraries, and *Palace* then loads both. For
    example, with dependencies built with the sequential Intel MKL, set
    `-DBLA_VENDOR=Intel10_64lp_seq`, since without a vendor `FindLAPACK` can select the
    threaded MKL. `BLA_VENDOR` cannot select the GNU interface and threading layers of MKL
    (`mkl_gf_lp64`, `mkl_gnu_thread`) that dependencies built with GCC use, and with AOCL
    it adds `-fopenmp` to the link: in these cases, set `BLAS_LIBRARIES` and
    `LAPACK_LIBRARIES`.
  - nlohmann/json, pboettch/json-schema-validator, fmt, scnlib, and Eigen, through their
    CMake packages.
  - Catch2 3 for the unit tests. With `PALACE_FETCH_CATCH2=ON`, the build downloads Catch2
    instead.

Use the versions of `cmake/ExternalGitTags.cmake`, or versions close to them. Older ones
can fail to compile or to run: for example, HYPRE 2.28, Eigen 3.4, and fmt 9.1 do not
compile, and SLEPc 3.19 fails at run time. PETSc and SLEPc must use complex scalars.

Instead of `CMAKE_PREFIX_PATH`, a dependency found through its CMake package can be located
with `<Package>_ROOT`, its installation prefix, or `<Package>_DIR`, the directory of its
package configuration file, for example `MFEM_ROOT`, `arpackng_ROOT`, or `Enzyme_ROOT`.

The `PALACE_WITH_*` options other than `PALACE_WITH_SLEPC`, `PALACE_WITH_ARPACK`,
`PALACE_WITH_PARMETIS`, and `PALACE_WITH_ENZYME` do not apply. `make palace-tests` builds
and installs the unit tests. They need MFEM built with `MFEM_USE_EXCEPTIONS=ON`, read the
*Palace* test data from the install prefix, and read meshes from the `data/` folder that
MFEM installs when its `copy_data` target is built before its install (set
`PALACE_MFEM_DATA_DIR` if it is not next to the library directory of MFEM).

## Dependencies

*Palace* leverages the [MFEM finite element discretization library](http://mfem.org). It
always configures and builds its own installation of MFEM internally in order to support
the most up to date features and patches. Likewise, *Palace* will always build its own
installation of [libCEED](https://github.com/CEED/libCEED), and
[GSLIB](https://github.com/Nek5000/gslib), when `PALACE_WITH_GSLIB=ON`.

As part of the [Build from source](#Build-from-source), the CMake build will automatically
build and install a small number of third-party dependencies before building *Palace*. The
source code for these dependencies is downloaded during the build process:

  - [METIS](http://glaros.dtc.umn.edu/gkhome/metis/metis/overview)
  - [ParMETIS](http://glaros.dtc.umn.edu/gkhome/metis/parmetis/overview) (optional, when
    `PALACE_WITH_PARMETIS=ON`)
  - [Hypre](https://github.com/hypre-space/hypre)
  - [SuperLU_DIST](https://github.com/xiaoyeli/superlu_dist) (optional, when
    `PALACE_WITH_SUPERLU=ON`)
  - [STRUMPACK](https://portal.nersc.gov/project/sparse/strumpack) (optional, when
    `PALACE_WITH_STRUMPACK=ON`), including
    [ButterflyPACK](https://github.com/liuyangzhuan/ButterflyPACK) and
    [zfp](https://github.com/LLNL/zfp) support
  - [MUMPS](http://mumps.enseeiht.fr/) (optional, when `PALACE_WITH_MUMPS=ON`), with real
    and complex double precision
  - [SLEPc](https://slepc.upv.es/) (optional, when `PALACE_WITH_SLEPC=ON`), including
    [PETSc](https://petsc.org/release/)
  - [ARPACK-NG](https://github.com/opencollab/arpack-ng) (optional, when
    `PALACE_WITH_ARPACK=ON`)
  - [LIBXSMM](https://github.com/libxsmm/libxsmm) (optional, when `PALACE_WITH_LIBXSMM=ON`)
  - [MAGMA](https://icl.utk.edu/magma/) (optional, when `PALACE_WITH_MAGMA=ON`)
  - [SUNDIALS](https://github.com/LLNL/sundials) (optional, when `PALACE_WITH_SUNDIALS=ON`)
  - [nlohmann/json](https://github.com/nlohmann/json)
  - [pboettch/json-schema-validator](https://github.com/pboettch/json-schema-validator)
  - [fmt](https://fmt.dev/latest)
  - [Eigen](https://eigen.tuxfamily.org)

For solving eigenvalue problems, at least one of SLEPc or ARPACK-NG must be specified.
Typically only one of the SuperLU_DIST, STRUMPACK, and MUMPS dependencies is required but
all can be built so the user can decide at runtime which solver to use. On CUDA builds, the
NVIDIA cuDSS GPU-resident sparse direct solver is additionally available via
`PALACE_WITH_CUDSS` (selected at runtime with `"Type": "cuDSS"`).

For unit testing, *Palace* relies on the [Catch2
library](https://github.com/catchorg/Catch2), which is automatically downloaded
and built when building the `unit-tests` target. See the [Developer
Notes](developer/testing.md) for more information.
