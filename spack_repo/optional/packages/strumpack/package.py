# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

from spack_repo.local.packages.strumpack.package import Strumpack as LocalStrumpack

from spack.package import *


class Strumpack(LocalStrumpack):
    """STRUMPACK with the optional patches and the options of the superbuild."""

    # Without SLATE by default, as in the superbuild and the containers: with SLATE,
    # STRUMPACK factors and solves its distributed dense fronts with SLATE instead of
    # ScaLAPACK with the PBLAS block size set below, and SLATE requires OpenMP
    variant("slate", default=False, description="Build with SLATE support")

    # https://github.com/pghysels/STRUMPACK/pull/163 (faster distributed solves) and its fix
    # https://github.com/pghysels/STRUMPACK/pull/164
    patch(
        "https://github.com/pghysels/STRUMPACK/commit/"
        "4b657da56db958f4e00d2396a8fbb568f5cb3c16.diff?full_index=1",
        sha256="b9a4d57b05a1790c6858f570d7a2c7fb82b7b4b6d6feaa39a364b0d56fefe092",
        when="@8.1.0",
    )
    patch(
        "https://github.com/pghysels/STRUMPACK/commit/"
        "f94faa48ce857905ef68f2826d05d92218a66e26.diff?full_index=1",
        sha256="9e5d099fcb55b2a5630ad2fa2ac961bdccabffe3304282183eb911395da2aa4b",
        when="@8.1.0",
    )
    # https://github.com/pghysels/STRUMPACK/pull/165: faster distributed triangular solves
    # with a few right-hand sides
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "0bbc11478dd7faa1a5f89b4f52d34c1205273e1f/extern/patch/STRUMPACK/"
        "strumpack_pr165.diff",
        sha256="b5032afa23be7511413e4532c85799e2f89d7ed1a379dde23537f8aa5a116294",
        when="@8.1.0",
    )
    # https://github.com/pghysels/STRUMPACK/pull/169: option for the PBLAS block size, and the
    # solves of the patches above only for the block sizes they handle
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "2c04dcfe57fa535eb5cfa9c6be71bf788ec6f371/extern/patch/STRUMPACK/"
        "strumpack_pr169.diff",
        sha256="4bca6102f23e111f4353f9e57dd58f61dbee95b5030d08b80591a9f4e6eb8117",
        when="@8.1.0",
    )
    # https://github.com/pghysels/STRUMPACK/pull/171: lower memory of the distributed solver
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "8a1824f67bfe176f74075e9e3938fa8267c0695f/extern/patch/STRUMPACK/"
        "strumpack_pr171.diff",
        sha256="781f79e96d4ff55cc914617885d64f869ea001314841c8c30b94d5073685e71a",
        when="@8.1.0",
    )
    # https://github.com/pghysels/STRUMPACK/pull/174: option to store the permutation of the
    # distributed solver once per node
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "10662658723d4d16f672c9d9f50540dc8dd732c9/extern/patch/STRUMPACK/"
        "strumpack_pr174.diff",
        sha256="9637614a092f57a708ca773a28f8271f8845662e03af5af45376c8ced3b95735",
        when="@8.1.0",
    )
    # https://github.com/pghysels/STRUMPACK/pull/173: option to invert the triangular factors
    # of the distributed fronts (selective inversion)
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "0b00898094ba6aea3f4f4f55da5e428c6bd40eb5/extern/patch/STRUMPACK/"
        "strumpack_pr173.diff",
        sha256="b1c059fd008af16e53f036bdcc9ea14b3d33b79b3a05ad06f12175b46b2e6d06",
        when="@8.1.0",
    )
    # For the selective inversion: https://github.com/pghysels/STRUMPACK/pull/176 keeps the
    # triangular factors stored compressed, https://github.com/pghysels/STRUMPACK/pull/177
    # decides the inversion of the two factors of a front separately, and
    # https://github.com/pghysels/STRUMPACK/pull/178 does not invert a factor U that a lower
    # bound of its condition number rejects
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "cd74a14c07a0d30b15b6d1006fe60f557d4e9da6/extern/patch/STRUMPACK/"
        "strumpack_pr176.diff",
        sha256="03c374e4d4563605ae26f2b4d45c444ce57c600799535c40f4752b61917e2be2",
        when="@8.1.0",
    )
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "cd74a14c07a0d30b15b6d1006fe60f557d4e9da6/extern/patch/STRUMPACK/"
        "strumpack_pr177.diff",
        sha256="b752eaf788b932e5773efef12259256c4b355abfa3190b567eb1b31933401c4b",
        when="@8.1.0",
    )
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "cd74a14c07a0d30b15b6d1006fe60f557d4e9da6/extern/patch/STRUMPACK/"
        "strumpack_pr178.diff",
        sha256="1e521490c2875e6c64752da5705cc8452c2ec37456b1ee5e37f853b9dfa4a21c",
        when="@8.1.0",
    )

    def cmake_args(self):
        args = super().cmake_args()
        # The PBLAS block size of the superbuild, for builds without SLATE, which keep the
        # block size of 512 that STRUMPACK uses with it
        if self.spec.satisfies("@8.1.0: ~slate"):
            args.append(self.define("STRUMPACK_PBLAS_BLOCKSIZE", "128"))
        return args
