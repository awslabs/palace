# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

from spack_repo.builtin.build_systems.cmake import CMakePackage
from spack_repo.builtin.build_systems.cuda import CudaPackage
from spack_repo.builtin.build_systems.rocm import ROCmPackage

from spack.package import *


class Palace(CMakePackage, CudaPackage, ROCmPackage):
    """3D finite element solver for computational electromagnetics"""

    tags = ["cem", "fem", "finite-elements", "hpc", "solver"]

    homepage = "https://github.com/awslabs/palace"
    git = "https://github.com/awslabs/palace.git"
    license("Apache-2.0")

    maintainers("hughcars", "sbozzolo", "simlap")

    version("develop", branch="main")
    version("0.20.0", tag="v0.20.0", commit="517fb78665f824d9603a1efd0a5f2f494685f924")
    version("0.19.0", tag="v0.19.0", commit="ca9a6a2d1e64a410229c3d7538507e5eae975cc6")
    version("0.18.1", tag="v0.18.1", commit="0dc74cdf8c36c58b69b21c4a06e816048ec0b83f")
    version("0.18.0", tag="v0.18.0", commit="b92aef83ecfe6d360c4b3d83e2122986297f6778")
    version("0.17.0", tag="v0.17.0", commit="12d8069afb5aa9e169a17e303d735e120968e9f2")
    version("0.16.1", tag="v0.16.1", commit="c13e409f255392b9d78369c386276cf9343c2205")
    version("0.16.0", tag="v0.16.0", commit="869ee5ced4850384410a7aeebc7c25f4c01be161")
    version("0.15.0", tag="v0.15.0", commit="b6762777d85a06072fdf4cc96e8a365da73df170")
    version("0.14.0", tag="v0.14.0", commit="a428a3a32dbbd6a2a6013b3b577016c3e9425abc")
    version("0.13.0", tag="v0.13.0", commit="a61c8cbe0cacf496cde3c62e93085fae0d6299ac")
    version("0.12.0", tag="v0.12.0", commit="8c192071206466638d5818048ee712e1fada386f")
    version("0.11.2", tag="v0.11.2", commit="6c3aa5f84a934a6ddd58022b2945a1bdb5fa329d")

    # Note: 'cuda' and 'cuda_arch' variants are added by the CudaPackage
    # Note: 'rocm' and 'amdgpu_target' variants are added by the ROCmPackage
    variant(
        "cxxstd", default="17", values=("17", "20"), description="C++ standard", when="@0.16:0.18"
    )
    variant("cxxstd", default="20", values=("20",), description="C++ standard", when="@0.19:")
    variant("shared", default=True, description="Build shared libraries")
    variant("int64", default=False, description="Use 64 bit integers")
    variant("openmp", default=False, description="Use OpenMP for shared-memory parallelism")
    variant(
        "superlu-dist", default=True, description="Build with SuperLU_DIST sparse direct solver"
    )
    variant("strumpack", default=False, description="Build with STRUMPACK sparse direct solver")
    variant(
        "sundials",
        default=True,
        description="Build with SUNDIALS differential/algebraic equations solver",
        when="@0.14:",
    )
    variant("mumps", default=False, description="Build with MUMPS sparse direct solver")
    variant(
        "cudss",
        default=False,
        description="Build with cuDSS sparse direct solver",
        when="@0.19:",
    )
    variant(
        "parmetis",
        default=False,
        description="Build with ParMETIS column ordering for sparse direct solvers",
        when="@0.20:",
    )
    variant("slepc", default=True, description="Build with SLEPc eigenvalue solver")
    variant("arpack", default=False, description="Build with ARPACK eigenvalue solver")
    variant(
        "libxsmm",
        default=True,
        sticky=True,  # Do not silently turn this off
        description="Build with libxsmm backend for libCEED"
    )
    variant(
        "gslib",
        default=True,
        description="Build with GSLIB library for high-order field interpolation",
    )
    variant(
        "asan",
        default=False,
        description="Build with address-sanitizer enabled (leads to severe loss of performance)",
        when="@0.16:",
    )
    variant(
        "coverage",
        default=False,
        description="Measure code coverage when running (leads to severe loss of performance)",
        when="@0.16:",
    )
    variant(
        "enzyme",
        default=False,
        description="Build Enzyme-backed automatic-differentiation unit tests",
        when="@0.19:",
    )

    # Fix API mismatch between libxsmm@main and internal libceed build
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "b22f654ab36fe01f1f3176349c60626efed1a6a2/"
        "spack_repo/local/packages/palace/palace-0.12.0.patch",
        sha256="4e6c88ed21b91610f61f6586b7015900f535e0633ef26884f3f1f2f376b199a7",
        when="@0.12",
    )

    depends_on("c", type="build")
    depends_on("cxx", type="build")
    depends_on("cmake@3.18.1:", type="build", when="@0.11")
    depends_on("cmake@3.21:", type="build", when="@0.12:0.14")
    depends_on("cmake@3.24:", type="build", when="@0.15:0.18")
    depends_on("cmake@3.27:", type="build", when="@0.19:")
    depends_on("cuda@12:", when="@0.19: +cuda")
    depends_on("pkgconfig", type="build")
    depends_on("mpi")
    depends_on("blas")
    depends_on("lapack")
    depends_on("zlib-api")
    depends_on("nlohmann-json")
    depends_on("nlohmann-json-schema-validator@2.4.0:", when="@0.16:")
    depends_on("fmt+shared", when="+shared")
    depends_on("fmt~shared", when="~shared")
    depends_on("scnlib+shared", when="+shared@0.14:")
    depends_on("scnlib~shared", when="~shared@0.14:")
    depends_on("eigen", type="build")
    depends_on("lcov@1.15:", when="+coverage@0.16:", type="run")
    depends_on("enzyme@0.0.206:", when="+enzyme@0.19:")

    conflicts(
        "~superlu-dist~strumpack~mumps",
        when="@:0.18",
        msg="Need at least one sparse direct solver",
    )
    conflicts(
        "~superlu-dist~strumpack~mumps~cudss",
        when="@0.19:",
        msg="Need at least one sparse direct solver",
    )
    conflicts(
        "+asan",
        when="platform=darwin %gcc",
        msg="GCC does not support AddressSanitizer on macOS (Apple Silicon). Use Clang instead.",
    )
    conflicts(
        "%gcc@15:15.2,16.0",
        when="target=x86_64:",
        msg="GCC 15.0 to 15.2 and the GCC 16.0 snapshots miscompile complex arithmetic for x86 "
        "targets with FMA (https://gcc.gnu.org/PR124802). Use GCC 14, 15.3, or 16.1 or later.",
    )
    requires(
        "%c=llvm@15:21",
        when="+enzyme",
        msg="Enzyme requires upstream Clang 15-21 built against the same LLVM as the plugin.",
    )
    requires(
        "%cxx=llvm@15:21",
        when="+enzyme",
        msg="Enzyme requires upstream Clang 15-21 built against the same LLVM as the plugin.",
    )

    conflicts("^mumps+int64", msg="Palace requires MUMPS without 64 bit integers")
    with when("+mumps"):
        depends_on("fortran", type="build")
        depends_on("mumps+metis")
        depends_on("mumps+parmetis", when="@:0.19")
        depends_on("mumps+parmetis", when="+parmetis")
        depends_on("mumps~parmetis", when="~parmetis")
        # Real and complex double precision (dmumps and zmumps), with distributed
        # right-hand sides.
        depends_on("mumps@5.3:+double+complex", when="@0.20:")
        depends_on("mumps+shared", when="+shared")
        depends_on("mumps~shared", when="~shared")
        depends_on("mumps+openmp", when="+openmp")
        depends_on("mumps~openmp", when="~openmp")

    with when("+superlu-dist"):
        depends_on("superlu-dist+parmetis", when="@:0.19")
        depends_on("superlu-dist+parmetis", when="+parmetis")
        depends_on("superlu-dist~parmetis", when="~parmetis")
        depends_on("superlu-dist+shared", when="+shared")
        depends_on("superlu-dist~shared", when="~shared")
        depends_on("superlu-dist+int64", when="+int64")
        depends_on("superlu-dist~int64", when="~int64")
        depends_on("superlu-dist+openmp", when="+openmp")
        depends_on("superlu-dist~openmp", when="~openmp")

    with when("+strumpack"):
        depends_on("fortran", type="build")
        depends_on("strumpack+butterflypack+zfp")
        depends_on("strumpack+parmetis", when="@:0.19")
        depends_on("strumpack+parmetis", when="+parmetis")
        depends_on("strumpack~parmetis", when="~parmetis")
        depends_on("strumpack+shared", when="+shared")
        depends_on("strumpack~shared", when="~shared")
        depends_on("strumpack+openmp", when="+openmp")
        depends_on("strumpack~openmp", when="~openmp")

    # The patches of the dependencies, here and below, are the ones that Palace needs to build
    # and for correct results. The others, mostly for performance, are in spack_repo/optional of
    # the Palace repository. They are off the `with` blocks so the Palace variants are not
    # folded into the patch conditions.

    # The STRUMPACK commits 3f30760d and 668cd1b8 (without their other changes), which fix the
    # pivoting of the distributed BLR fronts, and
    # https://github.com/pghysels/STRUMPACK/pull/180 for matrices with 2^31 or more nonzeros
    depends_on(
        "strumpack@8.1:",
        when="@0.20:+strumpack",
        patches=[
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "b87fe1cbf98a5dcd4850c5c967ada69e1c15dea7/extern/patch/STRUMPACK/"
                "strumpack_blr_pivoting.diff",
                sha256="2d5da6e907d735c1588c3aa2a0cfe6554cf0b950c1a3bab3db5e71c7296168c8",
                when="@8.1.0",
            ),
            patch(
                "https://github.com/pghysels/STRUMPACK/commit/"
                "c5698897e9a0c38599b8935787a4333fc21452d5.diff?full_index=1",
                sha256="391a89c1b7b9bb8f974a8bb1cb81886f8ed64999be0f8b0e48197e7cc4f35c0a",
                when="@8.1.0",
            ),
        ],
    )

    # Without ParMETIS, SuperLU_DIST has the METIS ordering since 9.4.0.
    # https://github.com/xiaoyeli/superlu_dist/pull/254 fixes the solves with a 3D process grid.
    depends_on(
        "superlu-dist@9.4:",
        when="@0.20:+superlu-dist",
        patches=[
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "5ef6ed948ed5efb23f4780bc14840c76a3cb0f22/extern/patch/superlu_dist/"
                "superlu_dist_pr254.diff",
                sha256="2b2b92f6658c04056d5c75d552f7e5ffb2cd9385d296b8bb2ecf7f5208d20bea",
                when="@9.4.0",
            ),
        ],
    )

    conflicts("~arpack~slepc", msg="At least one eigenvalue solver is required")

    with when("+slepc"):
        depends_on("slepc~arpack")
        depends_on("petsc+mpi+double+complex")
        depends_on("petsc+shared", when="+shared")
        depends_on("petsc~shared", when="~shared")
        depends_on("petsc+int64", when="+int64")
        depends_on("petsc~int64", when="~int64")
        depends_on("petsc+openmp", when="+openmp")
        depends_on("petsc~openmp", when="~openmp")

    with when("+arpack"):
        depends_on("fortran", type="build")
        depends_on("arpack-ng+mpi+icb")
        depends_on("arpack-ng+shared", when="+shared")
        depends_on("arpack-ng~shared", when="~shared")

    with when("+gslib @0.14:"):
        depends_on("gslib+mpi")
        depends_on("gslib+shared", when="+shared")
        depends_on("gslib~shared", when="~shared")

    depends_on("metis@5:")
    depends_on("metis+shared", when="+shared")
    depends_on("metis~shared", when="~shared")
    depends_on("metis+int64", when="+int64")
    depends_on("metis~int64", when="~int64")

    # As of version 5.1.0, the PETSc fork of METIS provides a better mesh
    # partitioning.
    depends_on("metis+petsc_patches+gkrand")
    depends_on("parmetis+petsc_patches", when="@:0.19")
    depends_on("parmetis+petsc_patches", when="+parmetis")

    conflicts("^hypre+int64", msg="Palace uses HYPRE's mixedint option for 64 bit integers")
    depends_on("hypre@:2", when="@:0.15.0")
    depends_on("hypre@3:", when="@0.16.0:")
    depends_on("hypre~complex")
    depends_on("hypre~unified-memory")
    depends_on("hypre+shared", when="+shared")
    depends_on("hypre~shared", when="~shared")
    depends_on("hypre+mixedint", when="+int64")
    depends_on("hypre~mixedint", when="~int64")
    depends_on("hypre+openmp", when="+openmp")
    depends_on("hypre~openmp", when="~openmp")
    # Use external blas/lapack with hypre
    depends_on("hypre+lapack")

    # NOTE: hypre+gpu-profiling is also useful: it adds NVTX annotations, which
    # are great for GPU profiling with Nsight.

    # +lapack means: use external lapack. Palace 0.16-0.18 build against MFEM
    # 4.9, 0.19+ (including develop) against MFEM 4.10. Kept off a `with` block
    # so the Palace `when=` is not folded into the MFEM patch conditions.
    depends_on(
        "mfem+mpi+metis+lapack@4.9.0",
        when="@0.16:0.18",
        patches=[
            # https://github.com/mfem/mfem/pull/3847
            patch(
                "https://github.com/mfem/mfem/compare/"
                "2d574015756711029556c14d096ca52c15d5b663..."
                "50ead1a9a785e3273b2a72ff59ac8ed8a496b498.diff",
                sha256="e9be1a0d4b2642ed1b72f31c36065cf0aacbe342b6594d5d943782c73a6177f4",
            ),
            # https://github.com/mfem/mfem/commit/e4a2b9568c40f20e24612066d155cc6a9973b247
            patch(
                "https://github.com/mfem/mfem/commit/"
                "e4a2b9568c40f20e24612066d155cc6a9973b247.diff?full_index=1",
                sha256="0ba65bae6c14f3305842f64a094a7d5a12c41f7d292e1314663ee919340414bb",
                when="@4.9.0",
            ),
            # Curated snapshots retain only the parts of these PRs that
            # apply cleanly to MFEM 4.9.
            # https://github.com/mfem/mfem/pull/5246
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "b22f654ab36fe01f1f3176349c60626efed1a6a2/extern/patch/mfem/"
                "mfem_pr5246.diff",
                sha256="d5227c18768369b8fa3a20f4457dd378a360346850329ab1970d18ed5a73b0d6",
                when="@4.9.0",
            ),
            # https://github.com/mfem/mfem/pull/5353
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "b22f654ab36fe01f1f3176349c60626efed1a6a2/extern/patch/mfem/"
                "mfem_pr5353.diff",
                sha256="c35f584090f97c84c12fc80e6d5c068512911d192132e18f5aa4254f507c5e4f",
            ),
            # https://github.com/mfem/mfem/pull/4983
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "b22f654ab36fe01f1f3176349c60626efed1a6a2/extern/patch/mfem/"
                "mfem_pr4983.diff",
                sha256="530532da3ae8815d004bb6ce19f6f08a1248c3d585503551c90d0eeae7fb3f87",
                when="@:4.9",
            ),
            # https://github.com/mfem/mfem/pull/5415
            patch(
                "https://github.com/mfem/mfem/commit/"
                "9d1438d8a2502cc927c63e093cf8c855ff17918e.diff?full_index=1",
                sha256="2cae055c3110f04509b09965cee815aae1358b866bd07bfe8c2e7550ef942663",
                when="@4.9.0",
            ),
            # https://github.com/mfem/mfem/pull/5494 (source-only backport for 4.9)
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "1382ca5e9f72369b33c0ff5e8e0a244ac6597f6a/extern/patch/mfem/"
                "mfem_nc_partition_fixes.diff",
                sha256="a28bf879ecf197856d24ef5427d493f84a159224c22e7cd17ec977e06a222ffb",
                when="@4.9.0",
            ),
            # https://github.com/mfem/mfem/pull/5502
            patch(
                "https://github.com/mfem/mfem/commit/"
                "3091ba40b238c4008b67216314bb26da6738b833.diff?full_index=1",
                sha256="84563db833fc08f50cc759c783235289f4ebdf9850af41ee0daf3801eabb6d64",
                when="@4.9.0",
            ),
        ],
    )
    # The marking of tetrahedra for conforming refinement, first: the patches below apply
    # after it. Palace 0.19 and 0.20 use the interface of mfem/mfem#3847.
    depends_on(
        "mfem@4.10:",
        when="@0.19:0.20",
        patches=[
            # https://github.com/mfem/mfem/pull/3847
            patch(
                "https://github.com/mfem/mfem/compare/"
                "2d574015756711029556c14d096ca52c15d5b663..."
                "50ead1a9a785e3273b2a72ff59ac8ed8a496b498.diff",
                sha256="e9be1a0d4b2642ed1b72f31c36065cf0aacbe342b6594d5d943782c73a6177f4",
            ),
        ],
    )
    depends_on(
        "mfem@4.10:",
        when="@develop",
        patches=[
            # https://github.com/mfem/mfem/pull/5761 (consistent marking of tetrahedra, the
            # same for any partition)
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "a305d530e112dedcec28d6d6b89cecefc801b61c/extern/patch/mfem/"
                "mfem_pr5761.diff",
                sha256="b84c5b1f7dd6ca47d5635c45233428c81dfa0f56f8eff9bd198f77e226e61348",
            ),
        ],
    )
    depends_on(
        "mfem+mpi+metis+lapack@4.10:",
        when="@0.19:",
        patches=[
            # https://github.com/mfem/mfem/pull/5353
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "b22f654ab36fe01f1f3176349c60626efed1a6a2/extern/patch/mfem/"
                "mfem_pr5353.diff",
                sha256="c35f584090f97c84c12fc80e6d5c068512911d192132e18f5aa4254f507c5e4f",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5711 (rebased onto the PR 5353
            # snapshot above, applied after it)
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "3316062b3655bed6aba8e856e066c20ac213f98c/extern/patch/mfem/"
                "mfem_pr5711.diff",
                sha256="4613a04c1cad8953b640c415ad093f4206390bc9bc49ad5d7042ec3bb8f6b470",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5494 (from the PR range)
            patch(
                "https://github.com/mfem/mfem/compare/"
                "10b0b596dbc26dca384b9f25f23026b1a6403592..."
                "399d72c2b7607e25d196dc19fd70b8840eaf1cc8.diff",
                sha256="771d758ce461c7353d2b33ff6b5c9fd5404cae77a0340c1a67c3935ce606fd4c",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5502
            patch(
                "https://github.com/mfem/mfem/commit/"
                "3091ba40b238c4008b67216314bb26da6738b833.diff?full_index=1",
                sha256="84563db833fc08f50cc759c783235289f4ebdf9850af41ee0daf3801eabb6d64",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5531
            patch(
                "https://github.com/mfem/mfem/commit/"
                "641e56439e63a1774f43bc2ba904797694a047ad.diff?full_index=1",
                sha256="418a36909e888844d03fbacf989f62e0b3127d8602dbcb4bf02a0523ba81e601",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5639 (narrow to @4.10.0 once
            # merged upstream and Lookahead flags it)
            patch(
                "https://github.com/mfem/mfem/commit/"
                "864d476acf25135d2059d3379d208e635823f26c.diff?full_index=1",
                sha256="97ddf27f24f7595b411a00eb3426d4675b2bdfc0a3f797f330cbb483281272fc",
                when="@4.10:",
            ),
            # https://github.com/mfem/mfem/pull/5698
            patch(
                "https://github.com/mfem/mfem/commit/"
                "e38d2e051b05ba10e27eeb96dfc556ce6424c649.diff?full_index=1",
                sha256="ea248283d410f4d0cb98fff988aa34cd9d75bd57998f8d01cbbd4377139f3ea3",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5610
            patch(
                "https://github.com/mfem/mfem/commit/"
                "e9247694fb4e8e433df3ce24c4aaa3c5d5487c91.diff?full_index=1",
                sha256="d64d2c4d9bef8cb2e4d657da0fe1ff5cc3d82020f6990ad2b969c11b06e9b99f",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5714 (c09fb9b), without its CHANGELOG
            # entry (narrow to @4.10.0 once merged upstream and Lookahead flags it)
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "ced75cfd261f92b7fbcb577c40704fe0fdec3802/extern/patch/mfem/"
                "mfem_pr5714.diff",
                sha256="e8a698beb9fc25a207738a36f44f2f36eb7e5e11cadd0c32a3ff60225cae459b",
                when="@4.10:",
            ),
            # https://github.com/mfem/mfem/pull/5717
            patch(
                "https://github.com/mfem/mfem/commit/"
                "d7d1f7f944d81f6f30a62a59ad70bf10f6ca1810.diff?full_index=1",
                sha256="343b7d3b1762dd1edcbeacf9c80088b9993ec2a5e19fe578ef2e47a76b8cec14",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5731: setters for the supernode sizes of
            # SuperLUSolver
            patch(
                "https://github.com/mfem/mfem/commit/"
                "67dd11d697fafba16d8826172343a42e7a0c5df1.diff?full_index=1",
                sha256="96ef4106945e25b4f262d7ae2a8f5034e1b08d3276c09615ed429fd0b4c7268b",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5732: SuperLUSolver frees the factors on all
            # the layers of a 3D process grid
            patch(
                "https://github.com/mfem/mfem/commit/"
                "5e9a26308ef95e6a8337f7b266e9a92914adcca0.diff?full_index=1",
                sha256="2f30df267053a925d4fc53513c53b4d75bf3f1dde07c706ab5afd3d59adcac41",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5686: DeviceGroupCommunicator::Exchange
            # synchronizes the device stream before the GPU-aware MPI exchange
            patch(
                "https://github.com/mfem/mfem/commit/"
                "5bee0d22ad3a88626bf577778aa7b31b28e87db0.diff",
                sha256="da325c815dc513f0bc9fc32c17757e82144eaeee5ad734d8b537e816e630c856",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5436: a process without elements reads
            # the nodes of its part of a mesh
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "9ca470aa918a40bcd1294e386f061428fb16d5b9/extern/patch/mfem/"
                "mfem_pr5436.diff",
                sha256="1fd8b4e6dd1581b21d9db50639b911da7d13a69928a811d8673e7317dff648ca",
                when="@4.10.0",
            ),
        ],
    )
    # Palace develop: MFEM patches applied after the ones above.
    depends_on(
        "mfem",
        when="@develop",
        patches=[
            # https://github.com/mfem/mfem/pull/5817 (narrow to @4.10.0 once merged upstream
            # and Lookahead flags it): parallel spaces on nonconforming meshes with prisms
            # constrain the interior edges of master faces whose slave faces are on other
            # processes
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "57674f6ebf8f3d85acdabdee3973e764dce98305/extern/patch/mfem/"
                "mfem_pr5817.diff",
                sha256="45e0b4c05d5dee5b6246c207073249dfcd7e8b40a31c9abc843cccbef05ca1e3",
                when="@4.10:",
            ),
        ],
    )

    with when("@0.16:"):
        depends_on("mfem+shared", when="+shared")
        depends_on("mfem~shared", when="~shared")
        depends_on("mfem+openmp", when="+openmp")
        depends_on("mfem+threadsafe", when="+openmp")
        depends_on("mfem~openmp", when="~openmp")
        depends_on("mfem+superlu-dist", when="+superlu-dist")
        depends_on("mfem~superlu-dist", when="~superlu-dist")
        depends_on("mfem+strumpack", when="+strumpack")
        depends_on("mfem~strumpack", when="~strumpack")
        depends_on("mfem+mumps", when="+mumps")
        depends_on("mfem~mumps", when="~mumps")
        depends_on("mfem+sundials", when="+sundials")
        depends_on("mfem~sundials", when="~sundials")
        depends_on("mfem+gslib", when="+gslib")
        depends_on("mfem~gslib", when="~gslib")
        # The unit tests check that MFEM assertions throw. Spack merges the dependencies on a
        # package with the same condition, test or not, so this must be the only one on mfem
        # with the condition @0.16: alone (https://github.com/spack/spack/issues/51775)
        depends_on("mfem+exceptions", type="test")

        depends_on("mfem+libunwind", when="build_type=Debug")
        depends_on("eigen@3.5:", type="build")

    with when("@0.19:"):
        depends_on("mfem+cudss", when="+cudss")
        depends_on("cudss+mpi", when="+cudss")

    with when("+libxsmm"):
        depends_on("libxsmm@2: blas=0")
        depends_on("libxsmm+debug", when="build_type=Debug")
        depends_on("libceed+libxsmm", when="@0.14:")
        depends_on("libxsmm+shared", when="+shared")
        depends_on("libxsmm~shared", when="~shared")

    with when("@0.14:"):
        # libCEED had no release between 0.12.0 and 1.0.0, so 0.14-0.17 pin develop commits
        # matching cmake/ExternalGitTags.cmake.
        depends_on(
            "libceed@develop commit=204f3be0a8a44f14c6b90cf1319bc5c5bd195020", when="@0.14"
        )
        depends_on(
            "libceed@develop commit=95bd1e908b16e04a70015e3a9a7fddec5e9c3fc8",
            when="@0.15:0.17",
        )
        depends_on("libceed@1", when="@0.18:")
        depends_on("libceed+openmp", when="+openmp")
        depends_on("libceed~openmp", when="~openmp")
        depends_on("libceed+shared", when="+shared")
        depends_on("libceed~shared", when="~shared")

    with when("+sundials @0.14:"):
        depends_on("sundials+mpi+lapack~examples~examples-install")
        depends_on("sundials+shared", when="+shared")
        depends_on("sundials~shared", when="~shared")
        depends_on("sundials+openmp", when="+openmp")
        depends_on("sundials~openmp", when="~openmp")

    conflicts("+cuda", when="@:0.13", msg="CUDA is only supported for Palace versions after 0.13")
    conflicts("+rocm", when="@:0.13", msg="ROCm is only supported for Palace versions after 0.13")
    conflicts("+cuda+rocm", msg="PALACE_WITH_CUDA is not compatible with PALACE_WITH_HIP")
    conflicts("+cudss", when="~cuda", msg="PALACE_WITH_CUDSS requires PALACE_WITH_CUDA")
    conflicts(
        "cuda_arch=none", when="+cuda", msg="palace: Please specify a CUDA arch value / values"
    )
    conflicts(
        "amdgpu_target=none",
        when="+rocm",
        msg="palace: Please specify an AMD GPU target / targets",
    )

    with when("+cuda"):
        depends_on("magma+shared", when="+shared")
        depends_on("magma~shared", when="~shared")
        depends_on("libceed+magma", when="@0.14:")

    with when("+rocm"):
        depends_on("magma+shared", when="+shared")
        depends_on("magma~shared", when="~shared")
        depends_on("libceed+magma", when="@0.14:")

    # Palace 0.16 to 0.18 build their GPU stack as C++17, and Umpire 2026.07 requires C++20.
    depends_on("umpire@:2025.12 cxxstd=17", when="@0.16:0.18 +cuda")
    depends_on("umpire@:2025.12 cxxstd=17", when="@0.16:0.18 +rocm")
    # From 0.19 Umpire can be C++20. MFEM compiles Umpire's C++ headers, so it has to match;
    # hypre only uses Umpire's C interface.
    depends_on("mfem cxxstd=20", when="@0.19: +cuda")
    depends_on("mfem cxxstd=20", when="@0.19: +rocm")

    with when("+cuda"):
        # GPU-aware MPI. From 0.20, Palace enables it at runtime when MPI supports it, this
        # only sets hypre's default (and lets MFEM compile its GPU-aware hypre communication).
        depends_on("hypre+gpu-aware-mpi", when="@0.20:")
        for var in ["openmpi", "mpich", "mvapich-plus"]:
            depends_on("hypre+gpu-aware-mpi", when=f"@:0.19 ^[virtuals=mpi] {var}+cuda")

        # We need https://github.com/llnl/blt/pull/735, which is not available
        # in blt <= 0.7.1
        depends_on("umpire %blt@0.7.2:", when="@0.16:")

        for arch in CudaPackage.cuda_arch_values:
            cuda_variant = f"+cuda cuda_arch={arch}"

            depends_on(f"umpire{cuda_variant}", when=f"{cuda_variant} @0.16:")
            depends_on(f"hypre+umpire{cuda_variant}", when=f"{cuda_variant} @0.16:")
            depends_on(f"hypre{cuda_variant}", when=f"{cuda_variant} @:0.15")
            depends_on(f"mfem+umpire{cuda_variant}", when=f"{cuda_variant} @0.16:")
            depends_on(f"magma{cuda_variant}", when=f"{cuda_variant}")
            depends_on(f"libceed{cuda_variant}", when=f"{cuda_variant} @0.14:")
            depends_on(f"sundials{cuda_variant}", when=f"+sundials{cuda_variant} @0.14:")
            depends_on(f"slepc{cuda_variant}", when=f"+slepc{cuda_variant}")
            depends_on(f"petsc{cuda_variant}", when=f"+slepc{cuda_variant}")
            depends_on(f"superlu-dist{cuda_variant}", when=f"+superlu-dist{cuda_variant}")
            depends_on(f"strumpack{cuda_variant}", when=f"+strumpack{cuda_variant}")

    with when("+rocm"):
        # GPU-aware MPI, as for CUDA
        depends_on("hypre+gpu-aware-mpi", when="@0.20:")
        for var in ["openmpi@5:", "mpich", "mvapich-plus"]:
            depends_on("hypre+gpu-aware-mpi", when=f"@:0.19 ^[virtuals=mpi] {var}+rocm")

        for arch in ROCmPackage.amdgpu_targets:
            rocm_variant = f"+rocm amdgpu_target={arch}"
            depends_on(f"umpire{rocm_variant}", when=f"{rocm_variant} @0.16:")
            depends_on(f"hypre+umpire{rocm_variant}", when=f"{rocm_variant} @0.16:")
            depends_on(f"hypre{rocm_variant}", when=f"{rocm_variant} @:0.15")
            depends_on(f"mfem+umpire{rocm_variant}", when=f"{rocm_variant} @0.16:")
            depends_on(f"magma{rocm_variant}", when=f"{rocm_variant}")
            depends_on(f"libceed{rocm_variant}", when=f"{rocm_variant} @0.14:")
            depends_on(f"sundials{rocm_variant}", when=f"+sundials{rocm_variant} @0.14:")
            depends_on(f"slepc{rocm_variant}", when=f"+slepc{rocm_variant}")
            depends_on(f"petsc{rocm_variant}", when=f"+slepc{rocm_variant}")
            depends_on(f"superlu-dist{rocm_variant}", when=f"+superlu-dist{rocm_variant}")
            depends_on(f"strumpack{rocm_variant}", when=f"+strumpack{rocm_variant}")

    # Catch2 3.16.1 passes the EXTRA_ARGS of catch_discover_tests to the test as one argument
    # (https://github.com/catchorg/Catch2/issues/3239); widen once a release fixes it
    depends_on("catch2@3:3.16.0", type="test")

    def cmake_args(self):
        args = [
            self.define_from_variant("CMAKE_CXX_STANDARD", "cxxstd"),
            self.define_from_variant("BUILD_SHARED_LIBS", "shared"),
            self.define_from_variant("PALACE_WITH_64BIT_INT", "int64"),
            self.define_from_variant("PALACE_WITH_ARPACK", "arpack"),
            self.define_from_variant("PALACE_WITH_CUDA", "cuda"),
            self.define_from_variant("PALACE_WITH_GSLIB", "gslib"),
            self.define_from_variant("PALACE_WITH_HIP", "rocm"),
            self.define_from_variant("PALACE_WITH_LIBXSMM", "libxsmm"),
            self.define_from_variant("PALACE_WITH_MUMPS", "mumps"),
            self.define_from_variant("PALACE_WITH_CUDSS", "cudss"),
            self.define_from_variant("PALACE_WITH_PARMETIS", "parmetis"),
            self.define_from_variant("PALACE_WITH_OPENMP", "openmp"),
            self.define_from_variant("PALACE_WITH_SLEPC", "slepc"),
            self.define_from_variant("PALACE_WITH_STRUMPACK", "strumpack"),
            self.define_from_variant("PALACE_WITH_SUNDIALS", "sundials"),
            self.define_from_variant("PALACE_WITH_SUPERLU", "superlu-dist"),
            self.define_from_variant("PALACE_BUILD_WITH_COVERAGE", "coverage"),
            self.define_from_variant("PALACE_BUILD_WITH_SANITIZERS", "asan"),
            self.define_from_variant("PALACE_WITH_ENZYME", "enzyme"),
            self.define("PALACE_BUILD_EXTERNAL_DEPS", False),
            self.define("PALACE_MFEM_USE_EXCEPTIONS", self.run_tests),
            # Pin the test suite's MPI ranks and OpenMP threads so CTest's
            # PROCESSORS accounting (ranks x threads) is exact. Unit [Parallel]
            # cases stay at 2 ranks (light, fast); regression cases use ~8 CPUs
            # (fewer ranks shift tail eigenvalues past tolerance for some
            # solvers); GPU builds run single-rank.
            self.define("PALACE_TESTS_NUMPROC", 2),
            self.define(
                "PALACE_REGRESSION_NUMPROC",
                1 if self.spec.satisfies("+cuda") else (4 if self.spec.satisfies("+openmp") else 8),
            ),
            self.define("PALACE_TESTS_OMP_THREADS", 2 if self.spec.satisfies("+openmp") else 1),
        ]

        # Spack sources carry no usable git metadata for `git describe` (commit
        # fetches have no tags, mirror archives drop .git), so embed the version
        # from the spec's resolved commit. Develop specs without one fall back to
        # `git describe` on the working tree.
        if "commit" in self.spec.variants:
            commit = self.spec.variants["commit"].value
            if commit == self.versions.get(self.spec.version, {}).get("commit"):
                commit = f"v{self.spec.version}"
            args.append(self.define("PALACE_GIT_COMMIT_ID", commit))

        # Lets `palace --version` point at the full spec (`spack find /<hash>`)
        args.append(self.define("PALACE_BUILD_ID", f"Spack {self.spec.dag_hash()}"))

        if self.spec.satisfies("@0.16:"):
            args.append(self.define("MFEM_DIR", self.spec["mfem"].prefix))
            if self.spec.satisfies("+enzyme"):
                args.append(
                    self.define(
                        "ENZYME_DIR",
                        self.spec["enzyme"].prefix.lib.join("cmake").join("Enzyme"),
                    )
                )
            if self.spec.satisfies("+mumps"):
                args.append(self.define("MUMPS_DIR", self.spec["mumps"].prefix))
            if self.spec.satisfies("+cudss"):
                args.append(self.define("CUDSS_DIR", self.spec["cudss"].prefix))
            if self.spec.satisfies("+strumpack"):
                args.append(self.define("STRUMPACK_DIR", self.spec["strumpack"].prefix))
            if self.spec.satisfies("+mumps") or self.spec.satisfies("+strumpack"):
                args.append(self.define("SCALAPACK_DIR", self.spec["scalapack"].prefix))
            if self.spec.satisfies("+superlu-dist"):
                args.append(self.define("SUPERLU_DIST_DIR", self.spec["superlu-dist"].prefix))
            args.append(self.define("METIS_DIR", self.spec["metis"].prefix))
            if self.spec.satisfies("@:0.19") or self.spec.satisfies("+parmetis"):
                args.append(self.define("PARMETIS_DIR", self.spec["parmetis"].prefix))
            args.append(self.define("HYPRE_DIR", self.spec["hypre"].prefix))
        else:
            # Pass libraries down to the ExternalMFEM cmake file. Needed only
            # before 0.16 because we compile MFEM with Spack afterwards.
            hypre_packages = ["LAPACK", "BLAS"]
            if self.spec.satisfies("^hypre+umpire"):
                hypre_packages.append("Umpire")
            if self.spec.satisfies("+cuda"):
                hypre_packages.append("CUDAToolkit")

            args.append(self.define("HYPRE_REQUIRED_PACKAGES", ";".join(hypre_packages)))

            # MPI compiler wrappers are not required, but MFEM test builds need to know to link
            # against MPI libraries.
            if self.spec.satisfies("+superlu-dist"):
                superlu_packages = ["ParMETIS", "METIS", "LAPACK", "BLAS", "MPI"]
                if self.spec.satisfies("+openmp"):
                    superlu_packages.append("OpenMP")
                args.append(
                    self.define("SuperLUDist_REQUIRED_PACKAGES", ";".join(superlu_packages))
                )
            if self.spec.satisfies("+sundials"):
                sundials_packages = ["LAPACK", "BLAS", "MPI"]
                if self.spec.satisfies("+openmp"):
                    sundials_packages.append("OpenMP")
                args.append(self.define("SUNDIALS_REQUIRED_PACKAGES", ";".join(sundials_packages)))
            if self.spec.satisfies("+strumpack"):
                strumpack_packages = ["ParMETIS", "METIS", "LAPACK", "BLAS", "MPI", "MPI_Fortran"]
                if self.spec.satisfies("+openmp"):
                    strumpack_packages.append("OpenMP")
                if self.spec.satisfies("+cuda"):
                    strumpack_packages.append("CUDAToolkit")
                args.append(
                    self.define("STRUMPACK_REQUIRED_PACKAGES", ";".join(strumpack_packages))
                )

                strumpack_libs = str(self.spec["scalapack"].libs).replace(" ", ";")

                # Add OpenMP libraries - use compiler's OpenMP library
                if self.spec.satisfies("+openmp"):
                    # Get OpenMP library from compiler
                    omp_lib = self.compiler.openmp_flag
                    if omp_lib:
                        strumpack_libs += ";" + omp_lib

                # Add ButterflyPACK, ZFP, CUDA libraries...
                if self.spec.satisfies("^strumpack+butterflypack"):
                    butterflypack_libs = find_libraries(
                        "*butterflypack*",
                        self.spec["butterflypack"].prefix,
                        shared=True,
                        recursive=True,
                    )
                    if not butterflypack_libs:
                        butterflypack_libs = find_libraries(
                            "*butterflypack*",
                            self.spec["butterflypack"].prefix,
                            shared=False,
                            recursive=True,
                        )
                    if butterflypack_libs:
                        strumpack_libs += ";" + str(butterflypack_libs).replace(" ", ";")

                if self.spec.satisfies("^strumpack+zfp"):
                    zfp_libs = str(self.spec["zfp"].libs).replace(" ", ";")
                    strumpack_libs += ";" + zfp_libs

                # Add SLATE, BLASPP, LAPACKPP libraries
                for lib_name in ["slate", "lapackpp", "blaspp"]:
                    try:
                        lib = str(self.spec[lib_name].libs).replace(" ", ";")
                        strumpack_libs += ";" + lib
                    except (AttributeError, KeyError):
                        pass

                if self.spec.satisfies("+cuda"):
                    # Add specific CUDA math libraries that STRUMPACK needs
                    cuda_spec = self.spec["cuda"]
                    cuda_libs = []
                    # Add the libraries that ExternalMFEM.cmake includes
                    for lib_name in ["cublas", "cublaslt", "cusolver", "cudart"]:
                        try:
                            lib = find_libraries(
                                f"lib{lib_name}", cuda_spec.prefix, shared=True, recursive=True
                            )
                            if lib:
                                cuda_libs.extend(lib)
                        except (OSError, AttributeError):
                            pass
                    if cuda_libs:
                        strumpack_libs += ";" + ";".join(str(lib) for lib in cuda_libs)

                # Add Fortran libraries
                if "gfortran" in self.compiler.fc:
                    strumpack_libs += ";gfortran"

                args.append(self.define("STRUMPACK_REQUIRED_LIBRARIES", strumpack_libs))
            if self.spec.satisfies("+superlu-dist"):
                superlu_packages = ["ParMETIS", "METIS", "LAPACK", "BLAS", "MPI"]
                if self.spec.satisfies("+openmp"):
                    superlu_packages.append("OpenMP")
                if self.spec.satisfies("+cuda"):
                    superlu_packages.append("CUDAToolkit")
                args.append(
                    self.define("SuperLUDist_REQUIRED_PACKAGES", ";".join(superlu_packages))
                )

                superlu_libs = ""
                if self.spec.satisfies("+cuda"):
                    cuda_libs = str(self.spec["cuda"].libs).replace(" ", ";")
                    superlu_libs = cuda_libs
                if superlu_libs:
                    args.append(self.define("SuperLUDist_REQUIRED_LIBRARIES", superlu_libs))

            if self.spec.satisfies("+mumps"):
                mumps_packages = [
                    "ParMETIS",
                    "METIS",
                    "LAPACK",
                    "BLAS",
                    "MPI",
                    "MPI_Fortran",
                    "Threads",
                ]
                if self.spec.satisfies("+openmp"):
                    mumps_packages.append("OpenMP")
                args.append(self.define("MUMPS_REQUIRED_PACKAGES", ";".join(mumps_packages)))

                mumps_libs = str(self.spec["scalapack"].libs).replace(" ", ";")
                if "gfortran" in self.compiler.fc:
                    mumps_libs += ";gfortran"
                elif "ifort" in self.compiler.fc or "ifx" in self.compiler.fc:
                    mumps_libs += ";ifport;ifcore"
                args.append(self.define("MUMPS_REQUIRED_LIBRARIES", mumps_libs))

        # We guarantee that there are arch specs with conflicts above
        # Avoid CMake's default of emitting both cubin and PTX for every target.
        if self.spec.satisfies("+cuda"):
            cuda_arch = [f"{arch}-real" for arch in self.spec.variants["cuda_arch"].value]
            args.append(self.define("CMAKE_CUDA_ARCHITECTURES", ";".join(cuda_arch)))

        if self.spec.satisfies("+rocm"):
            args.append(
                self.define(
                    "CMAKE_HIP_ARCHITECTURES", ";".join(self.spec.variants["amdgpu_target"].value)
                )
            )

        # From 0.20, Palace asks MPI at runtime whether it is GPU aware
        if self.spec.satisfies("@:0.19"):
            palace_with_gpu_aware_mpi = any(
                self.spec.satisfies(f"^{var}+cuda") or self.spec.satisfies(f"^{var}+rocm")
                for var in ["openmpi", "mpich", "mvapich-plus"]
            )
            args.append(self.define("PALACE_WITH_GPU_AWARE_MPI", palace_with_gpu_aware_mpi))

        # Pass down external BLAS/LAPACK
        args.extend(
            [
                self.define("BLAS_LIBRARIES", self.spec["blas"].libs.joined(";")),
                self.define("LAPACK_LIBRARIES", self.spec["lapack"].libs.joined(";")),
            ]
        )

        if self.spec.satisfies("@:0.13"):
            # In v0.13 and prior libCEED and gslib were internally built and required the libxsmm
            # and magma build information be passed in.
            if self.spec.satisfies("+libxsmm"):
                args.append(self.define("LIBXSMM_DIR", self.spec["libxsmm"].prefix))
            if self.spec.satisfies("+cuda") or self.spec.satisfies("+rocm"):
                args.append(self.define("MAGMA_DIR", self.spec["magma"].prefix))
        else:
            # After v 0.13 gslib and libceed are built externally and
            # so the directories for these are passed explicitly.
            args.append(self.define("LIBCEED_DIR", self.spec["libceed"].prefix))
            if self.spec.satisfies("+gslib"):
                args.append(self.define("GSLIB_DIR", self.spec["gslib"].prefix))

        return args

    def build(self, spec, prefix):
        with working_dir(self.build_directory):
            if self.run_tests:
                if spec.satisfies("^mfem~exceptions"):
                    raise InstallError(
                        "Palace tests require mfem+exceptions. "
                        "Concretize with --test root, e.g. spack concretize -f --test root"
                    )
                make("palace-tests")
            else:
                make()

    def install(self, spec, prefix):
        # No install phase for Palace (always performed during build)
        pass
