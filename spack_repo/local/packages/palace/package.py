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
        # The Scotch and PT-Scotch column orderings, with the Scotch that Palace links
        depends_on("strumpack+scotch", when="@0.21:")
        depends_on("strumpack+shared", when="+shared")
        depends_on("strumpack~shared", when="~shared")
        depends_on("strumpack+openmp", when="+openmp")
        depends_on("strumpack~openmp", when="~openmp")

    # The STRUMPACK version of the superbuild, with
    # https://github.com/pghysels/STRUMPACK/pull/163 for faster distributed solves, its
    # fix https://github.com/pghysels/STRUMPACK/pull/164, the solver changes of
    # https://github.com/pghysels/STRUMPACK/pull/165 for faster distributed triangular
    # solves with a few right-hand sides, and the copies in extern/patch/STRUMPACK of the
    # source and CMake changes of https://github.com/pghysels/STRUMPACK/pull/169, which
    # allow setting the PBLAS block size (see the local strumpack package) and use these
    # solves only for the block sizes they handle, of the source changes of
    # https://github.com/pghysels/STRUMPACK/pull/171, which lower the memory of the
    # distributed solver, of the source changes of the STRUMPACK commits 3f30760d and
    # 668cd1b8 by the STRUMPACK maintainer, which fix the pivoting of the distributed BLR
    # fronts (to be removed with the next STRUMPACK release), of the source changes of
    # https://github.com/pghysels/STRUMPACK/pull/174, which add the option to store the
    # permutation of the distributed solver once per node, and of the source changes of
    # https://github.com/pghysels/STRUMPACK/pull/173, which add the option to invert the
    # triangular factors of the distributed fronts (selective inversion), with
    # https://github.com/pghysels/STRUMPACK/pull/180 for matrices with 2^31 or more
    # nonzeros, and with the copies of the source changes of
    # https://github.com/pghysels/STRUMPACK/pull/176,
    # https://github.com/pghysels/STRUMPACK/pull/177 and
    # https://github.com/pghysels/STRUMPACK/pull/178 for the selective inversion, which keep
    # the triangular factors of the fronts stored compressed, decide the inversion of the
    # two triangular factors of a front separately, and do not invert a factor U that a
    # lower bound of its condition number rejects. Kept off the `with` blocks so the Palace
    # variants are not folded into the patch condition.
    depends_on(
        "strumpack@8.1.0",
        when="@0.20:+strumpack",
        patches=[
            patch(
                "https://github.com/pghysels/STRUMPACK/commit/"
                "4b657da56db958f4e00d2396a8fbb568f5cb3c16.diff?full_index=1",
                sha256="b9a4d57b05a1790c6858f570d7a2c7fb82b7b4b6d6feaa39a364b0d56fefe092",
                when="@8.1.0",
            ),
            patch(
                "https://github.com/pghysels/STRUMPACK/commit/"
                "f94faa48ce857905ef68f2826d05d92218a66e26.diff?full_index=1",
                sha256="9e5d099fcb55b2a5630ad2fa2ac961bdccabffe3304282183eb911395da2aa4b",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "0bbc11478dd7faa1a5f89b4f52d34c1205273e1f/extern/patch/STRUMPACK/"
                "strumpack_pr165.diff",
                sha256="b5032afa23be7511413e4532c85799e2f89d7ed1a379dde23537f8aa5a116294",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "2c04dcfe57fa535eb5cfa9c6be71bf788ec6f371/extern/patch/STRUMPACK/"
                "strumpack_pr169.diff",
                sha256="4bca6102f23e111f4353f9e57dd58f61dbee95b5030d08b80591a9f4e6eb8117",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "8a1824f67bfe176f74075e9e3938fa8267c0695f/extern/patch/STRUMPACK/"
                "strumpack_pr171.diff",
                sha256="781f79e96d4ff55cc914617885d64f869ea001314841c8c30b94d5073685e71a",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "b87fe1cbf98a5dcd4850c5c967ada69e1c15dea7/extern/patch/STRUMPACK/"
                "strumpack_blr_pivoting.diff",
                sha256="2d5da6e907d735c1588c3aa2a0cfe6554cf0b950c1a3bab3db5e71c7296168c8",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "10662658723d4d16f672c9d9f50540dc8dd732c9/extern/patch/STRUMPACK/"
                "strumpack_pr174.diff",
                sha256="9637614a092f57a708ca773a28f8271f8845662e03af5af45376c8ced3b95735",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "0b00898094ba6aea3f4f4f55da5e428c6bd40eb5/extern/patch/STRUMPACK/"
                "strumpack_pr173.diff",
                sha256="b1c059fd008af16e53f036bdcc9ea14b3d33b79b3a05ad06f12175b46b2e6d06",
                when="@8.1.0",
            ),
            patch(
                "https://github.com/pghysels/STRUMPACK/commit/"
                "c5698897e9a0c38599b8935787a4333fc21452d5.diff?full_index=1",
                sha256="391a89c1b7b9bb8f974a8bb1cb81886f8ed64999be0f8b0e48197e7cc4f35c0a",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "cd74a14c07a0d30b15b6d1006fe60f557d4e9da6/extern/patch/STRUMPACK/"
                "strumpack_pr176.diff",
                sha256="03c374e4d4563605ae26f2b4d45c444ce57c600799535c40f4752b61917e2be2",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "cd74a14c07a0d30b15b6d1006fe60f557d4e9da6/extern/patch/STRUMPACK/"
                "strumpack_pr177.diff",
                sha256="b752eaf788b932e5773efef12259256c4b355abfa3190b567eb1b31933401c4b",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "cd74a14c07a0d30b15b6d1006fe60f557d4e9da6/extern/patch/STRUMPACK/"
                "strumpack_pr178.diff",
                sha256="1e521490c2875e6c64752da5705cc8452c2ec37456b1ee5e37f853b9dfa4a21c",
                when="@8.1.0",
            ),
            # LAB (pts-lab2), not for a pull request: the tree-parallel METIS ordering, the
            # PT-Scotch separator ordering patch (METIS orders the leaves), the numbering
            # of the fronts after the amalgamation of a separator tree, and statistics
            # lines with (pts-lab3) the switches of the ordering study, and (pts-lab4)
            # the setup changes, the two patches for the rows without off-diagonal
            # entries, the solve profile, the mapping limit with its statistics line, the
            # two changes of the solve, the profile of solves with several columns and the
            # statistics lines of the stored zeros and of the connected components, and
            # (pts-lab5) the small connected components below the leaves of the separator
            # tree, the switches of the proportional mapping and the solve kernels for few
            # right-hand side columns
            # (see cmake/ExternalSTRUMPACK.cmake), from the commits of this branch which
            # add the files.
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "5878ebbc47aa5555e0aa0796aa194ea5d3f8dc40/extern/patch/STRUMPACK/"
                "strumpack_metis_tree.diff",
                sha256="412521f3fabb069deb783fdb269987afc0a78454be0ef35058582b10f96a4b1b",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "9d3c13d8e358e01b06efd3db8d028723201cc0a2/extern/patch/STRUMPACK/"
                "strumpack_ptscotch_ordering.diff",
                sha256="d6bb0c66aef9517938794c2840369551ae33c653284de4f8dc61ddff89f1c985",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "5878ebbc47aa5555e0aa0796aa194ea5d3f8dc40/extern/patch/STRUMPACK/"
                "strumpack_amalgamation_order.diff",
                sha256="f0244807c9f952c736a55153ed13dcef07d69886502e716db45e50ee9f737d1e",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "e332c54eba66b1f0cd14dc4d683a52d16eab2991/extern/patch/STRUMPACK/"
                "strumpack_lab_switches.diff",
                sha256="cb00b0cf553604548a0c1d305f95afb35dd36c00f1d3bbd98efca3772915706d",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "0075d65d1d2bc049b6ca7a3f94880f115a63f1f9/extern/patch/STRUMPACK/"
                "strumpack_setup_changes.diff",
                sha256="fd1855712dc9eb94762772cbbf81b21deee106ccb806adca4a168c3b4653e951",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "eaa3c444e23c85526c9e974a231a56efbfd9ae3e/extern/patch/STRUMPACK/"
                "strumpack_metis_tree_isolated_lab.diff",
                sha256="8d95489c5dd2fcb8dc49f517cb52aecd75684ec525792c1531c870856e0884c7",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "eaa3c444e23c85526c9e974a231a56efbfd9ae3e/extern/patch/STRUMPACK/"
                "strumpack_isolated_rows_lab.diff",
                sha256="c2ae891ff2cf6ac655f0c144687eb6eb423ebe4b148bcec498a4f6bd98f3d3eb",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "8147f5168c8b62fae53564dbef0cc34882ad6cd8/extern/patch/STRUMPACK/"
                "strumpack_solve_profile.diff",
                sha256="267d237dc3c50568d80f0418ffe98fd571af27873def63f54e4d7288ac461982",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "0e4f870f21c55062141c0dd878caac1c884eca3f/extern/patch/STRUMPACK/"
                "strumpack_mapping_rule.diff",
                sha256="e9a27f28517735c4eda5ebb6ebb125cb81e04709664101009bd11ed140e83180",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "0e4f870f21c55062141c0dd878caac1c884eca3f/extern/patch/STRUMPACK/"
                "strumpack_mapping_rule_stats.diff",
                sha256="89e22dbd1d30849ea82a83f7882fccf6267fb1eb37dc84240638f85d8ac0cefe",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "3f29ec4ffa2275ead7864d906885d720bee61fff/extern/patch/STRUMPACK/"
                "strumpack_solve_fixes.diff",
                sha256="973d2c14a3bcc047175d6e01d19aaa323a7d57b1a0aaadc13ebf7af09bf2fd73",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "f99424f43d61707c4a24294ae7698cfc8036822f/extern/patch/STRUMPACK/"
                "strumpack_solve_profile_columns.diff",
                sha256="fdbe67cfadf5ff4540fbc8a3785214b505579bef0ae11290fbe64c86e96aeb72",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "cffc611a07be87a0c028d3ea3a6e05edb3a423cf/extern/patch/STRUMPACK/"
                "strumpack_lab_stats_components.diff",
                sha256="20401bce3bc1f7a51cf0b78af264eb04ab222bc6a41708bd767db975db14392d",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "88c1a3b7f79f4b440437cdf432861522dfb3fbaa/extern/patch/STRUMPACK/"
                "strumpack_forest_lab.diff",
                sha256="dce635baac4aba4947203a55e5c06858b621794e7868323aafb8ca1dd34b7c36",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "a115c0f6b1c3adf202be9af5a3221ac053061af6/extern/patch/STRUMPACK/"
                "strumpack_solve_balance_lab.diff",
                sha256="a712789eed5d1d84b929ee9319f92c02c78e30eebb923e1a5c0d99450ef094ab",
                when="@8.1.0",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "a115c0f6b1c3adf202be9af5a3221ac053061af6/extern/patch/STRUMPACK/"
                "strumpack_solve_kernels_lab.diff",
                sha256="e853d464e6ecdafa29414b069f6f73b0775a2b006367a6e9fe9c62ce1877ec9d",
                when="@8.1.0",
            ),
        ],
    )

    # The SuperLU_DIST version of the superbuild, with the copies in
    # extern/patch/superlu_dist of https://github.com/xiaoyeli/superlu_dist/pull/250,
    # https://github.com/xiaoyeli/superlu_dist/pull/251,
    # https://github.com/xiaoyeli/superlu_dist/pull/252 and
    # https://github.com/xiaoyeli/superlu_dist/pull/253 for lower communication costs in
    # the symbolic factorization, refactorizations and solves, and of
    # https://github.com/xiaoyeli/superlu_dist/pull/254,
    # https://github.com/xiaoyeli/superlu_dist/pull/255 and
    # https://github.com/xiaoyeli/superlu_dist/pull/256 for the solves with a 3D process
    # grid. Kept off the `with` blocks so the Palace variants are not folded into the patch
    # condition.
    depends_on(
        "superlu-dist@9.3.1",
        when="@0.20:+superlu-dist",
        patches=[
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "1fb75437c2a2ed7d75fdb8a055a84b523adfe9a7/extern/patch/superlu_dist/"
                "superlu_dist_pr250.diff",
                sha256="d8c22daed9ed89b982f7f12dd62db5509cc5a5a852c6f57bd10b3d7f330273ab",
                when="@9.3.1",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "1fb75437c2a2ed7d75fdb8a055a84b523adfe9a7/extern/patch/superlu_dist/"
                "superlu_dist_pr251.diff",
                sha256="fbda88f8172a04bc7bbcda7f5fb8e5e697a92d3bd26682e7693703dae03d54f6",
                when="@9.3.1",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "1fb75437c2a2ed7d75fdb8a055a84b523adfe9a7/extern/patch/superlu_dist/"
                "superlu_dist_pr252.diff",
                sha256="7b84bceb7e45333aaabdf38ce85c19d58aa20febd55bf664c4279669335a47dc",
                when="@9.3.1",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "1fb75437c2a2ed7d75fdb8a055a84b523adfe9a7/extern/patch/superlu_dist/"
                "superlu_dist_pr253.diff",
                sha256="8de4200968cfc3d8c2d5a5e60ec2c00c624dc6668d510a709dd79eb475ebfa34",
                when="@9.3.1",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "9f786de7afad77086a2a3a2bbadfe5eb324bb24b/extern/patch/superlu_dist/"
                "superlu_dist_pr254.diff",
                sha256="6e52065a7f276e3db2b1b3a1ca91b3e03131a7a65751ad988a23d3de2b12bd1f",
                when="@9.3.1",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "9f786de7afad77086a2a3a2bbadfe5eb324bb24b/extern/patch/superlu_dist/"
                "superlu_dist_pr255.diff",
                sha256="686b940b832c560d8fb703f8591cc7f39bedd78646b376142654187973b61bf7",
                when="@9.3.1",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "9f786de7afad77086a2a3a2bbadfe5eb324bb24b/extern/patch/superlu_dist/"
                "superlu_dist_pr256.diff",
                sha256="f9658bc250bfdb7add6dd7087611f63bc1779eccd60505ea97118fe4f802c17a",
                when="@9.3.1",
            ),
        ],
    )

    # As in the superbuild, https://github.com/hypre-space/hypre/pull/1650 (builds with
    # CUDA 13.5), https://github.com/hypre-space/hypre/pull/1651 (hybrid Gauss-Seidel
    # relaxation without the halo exchange of a zero initial guess), the implementation of
    # https://github.com/hypre-space/hypre/pull/1652, with fixes (multicomponent vectors in
    # hybrid Gauss-Seidel and Gaussian elimination), and the copies in extern/patch/hypre of
    # the patch for AMS with a fixed number of iterations (no residual norms with a zero
    # tolerance, and the zero flag of the initial guess used and maintained) and of the patch
    # for the AMS coarse-level agglomeration (a prototype for
    # https://github.com/hypre-space/hypre/issues/1654), which applies after it. Kept off
    # the `with` blocks so the Palace variants are not folded into the patch conditions.
    depends_on(
        "hypre",
        when="@0.20:",
        patches=[
            patch(
                "https://github.com/hypre-space/hypre/commit/"
                "ff50a2832ee666e356f785f0ae8ed3b36f66e30f.patch?full_index=1",
                sha256="1c9e7d3897a131431b1586cb5139617f2891080975b39ca260158c43460cb494",
                when="@3.2.0:3.2.1",
            ),
            patch(
                "https://github.com/hypre-space/hypre/commit/"
                "2f3d54fe8aa3169e4820eeafad4a672922ea77d6.patch?full_index=1",
                sha256="bb064764fda6d2fcf853821cfad54415a5a234bf67420a0b6fd0c6c59dbe902f",
                when="@3.2.0:3.2.1",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "3cc6475f2c247c8f35588b7bbf4f06e58e9fa499/extern/patch/hypre/"
                "hypre_multicomponent_relax.diff",
                sha256="fb6f85c347503c9b1d5de7b10caaa542816c3b33bb2af4f73ba10651a7743e2a",
                when="@3.2.0:3.2.1",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "a8da5d214eb2992c225fc601b640a097b8766e39/extern/patch/hypre/"
                "hypre_ams_fixed_iterations.diff",
                sha256="441d1709c745fc74707087511f3f1bdb2a2924e1502305586ab945f24639bb54",
                when="@3.2.0:3.2.1",
            ),
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "d67d010416475b56381e565001ad168568df15ac/extern/patch/hypre/"
                "hypre_ams_coarse_agglomeration.diff",
                sha256="e72059250253adc29275a936a0ab322b9d8f231aa72a486c8c74755dfb2f152c",
                when="@3.2.0:3.2.1",
            ),
        ],
    )

    # macOS SDK from xcrun (https://github.com/libxsmm/libxsmm/pull/1116), off the `with`
    # blocks so the Palace variants are not folded into the patch condition
    depends_on(
        "libxsmm",
        when="@develop+libxsmm",
        patches=[
            patch(
                "https://github.com/libxsmm/libxsmm/commit/"
                "94fc7c10209f20c043d08b53d3df9f9345c78339.diff?full_index=1",
                sha256="18cdac5e852c070dffee5edeb8480cee6549f36efef61c17f2a5aee3acbc4f54",
                when="@2.1.0",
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

    # Palace finds PT-Scotch with the CMake package that only its CMake build installs.
    depends_on("scotch@7.0.18:+mpi build_system=cmake", when="@0.21:")
    depends_on("scotch+shared", when="@0.21:+shared")
    depends_on("scotch~shared", when="@0.21:~shared")
    depends_on("scotch+int64", when="@0.21:+int64")
    depends_on("scotch~int64", when="@0.21:~int64")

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
            # https://github.com/mfem/mfem/pull/5353 as it is today, only for MFEM after
            # 4.10.0: the pull request from the commit of MFEM master that is merged into
            # it (dfa8f4e...bac7e22), without its CHANGELOG entry, which does not apply to
            # the CHANGELOG of MFEM master. It stands for the two patches above, since
            # MFEM master has mfem/mfem#5711 and the pull request applies the
            # DofTransformation in its delta assembly the same way (remove once the pull
            # request is merged upstream and Lookahead flags it)
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "ced75cfd261f92b7fbcb577c40704fe0fdec3802/extern/patch/mfem/"
                "mfem_pr5353_develop.diff",
                sha256="17f06d2bf113d728d95af757e4c038d77288ad881ad48f41943515548b38885e",
                when="@4.10.1:",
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
            # https://github.com/mfem/mfem/pull/5698 (narrow to @4.10.0 once
            # merged upstream and Lookahead flags it)
            patch(
                "https://github.com/mfem/mfem/commit/"
                "e38d2e051b05ba10e27eeb96dfc556ce6424c649.diff?full_index=1",
                sha256="ea248283d410f4d0cb98fff988aa34cd9d75bd57998f8d01cbbd4377139f3ea3",
                when="@4.10:",
            ),
            # https://github.com/mfem/mfem/pull/5698, two later commits of the same pull
            # request, only for MFEM after 4.10.0, where the point matrices of the
            # refinement transformations are DenseMatrixStack: the second commit declares
            # them so in NCMesh::GetRootTransforms. The first one renames the parameter of
            # that function, and the second is written against the new name (remove both
            # once the pull request is merged upstream and Lookahead flags them)
            patch(
                "https://github.com/mfem/mfem/commit/"
                "96e6cce0aa2fa8c9603251137b8fe3c5895e9a7e.diff?full_index=1",
                sha256="e75a210ce208f288e042414c792dbb7a9fcda0309f538204885cbfc4fd95c9b5",
                when="@4.10.1:",
            ),
            patch(
                "https://github.com/mfem/mfem/commit/"
                "f452170f0782e90d24cfb655eabc10c28f639c05.diff?full_index=1",
                sha256="ff02a291c5c099c3d55e4d0167338f9d76143291f5e0c842f8971f40550a6336",
                when="@4.10.1:",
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
            # https://github.com/mfem/mfem/pull/5721 (c79f309), without its CHANGELOG
            # entry (narrow to @4.10.0 once merged upstream and Lookahead flags it)
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "ced75cfd261f92b7fbcb577c40704fe0fdec3802/extern/patch/mfem/"
                "mfem_pr5721.diff",
                sha256="fab2cfd281681aa3e79f1779137ed9ffe56cd697d0d847cce1fbdecfce84c382",
                when="@4.10:",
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
            # https://github.com/mfem/mfem/pull/5780: without GPU support in hypre,
            # HypreParVector wraps the host data of hypre as MemoryType::HOST, so that the
            # debug device does not protect its pages
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "48f86fa81ed110995e8bf6eda738650673077b2c/extern/patch/mfem/"
                "mfem_pr5780.diff",
                sha256="07c7214581cb5c11a4999e7bc473a67a16ae6a400c7220e1b2d743600fdee6f4",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5436: a process without elements reads
            # the nodes of its part of a mesh
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "cf89d7a4a3b7a34010ef70afccc33c6f6a784224/extern/patch/mfem/"
                "mfem_pr5436.diff",
                sha256="5affda3dcb7f749ea6e3f19633f00ec65b469635dc1e421d2517ef0a7c05e081",
                when="@4.10.0",
            ),
            # https://github.com/mfem/mfem/pull/5791: ParMesh::PrintInfo reduces defined
            # element sizes from a process without elements
            patch(
                "https://github.com/mfem/mfem/commit/"
                "74e2b71ebf798d0e64c9be3c0792eb3759dc58a4.diff?full_index=1",
                sha256="16843fe49626ded2f85e4f883a65128c2ad218ce56e41c6974f6a9d5828e5850",
                when="@4.10.0",
            ),
        ],
    )
    # Palace develop: MFEM patches applied after the ones above.
    depends_on(
        "mfem",
        when="@develop",
        patches=[
            # https://github.com/mfem/mfem/pull/5754 (narrow to @4.10.0 once merged upstream and
            # Lookahead flags it): a conforming parallel space builds its prolongation again on
            # all processes when it is updated
            patch(
                "https://raw.githubusercontent.com/awslabs/palace/"
                "7cd9da1d2e2c77e4e272f668504f5e2f90de756a/extern/patch/mfem/"
                "mfem_pr5754.diff",
                sha256="8a5cfeaf4fa4d7f9e9fe656413096beb8bad0d6ac46558c3484a368e1695577a",
                when="@4.10:",
            ),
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
