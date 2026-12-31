# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

from spack_repo.local.packages.superlu_dist.package import SuperluDist as LocalSuperluDist

from spack.package import *


class SuperluDist(LocalSuperluDist):
    """SuperLU_DIST with the optional patches of the superbuild."""

    # Lower communication costs in refactorizations and solves:
    # https://github.com/xiaoyeli/superlu_dist/pull/251,
    # https://github.com/xiaoyeli/superlu_dist/pull/252 and
    # https://github.com/xiaoyeli/superlu_dist/pull/253
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "5ef6ed948ed5efb23f4780bc14840c76a3cb0f22/extern/patch/superlu_dist/"
        "superlu_dist_pr251.diff",
        sha256="896317b04a15d88ed5225b0399d6c41bda4578bd8c79e0ae00704930560b769a",
        when="@9.4.0",
    )
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "5ef6ed948ed5efb23f4780bc14840c76a3cb0f22/extern/patch/superlu_dist/"
        "superlu_dist_pr252.diff",
        sha256="bdbdc75484476a0d3cff1d0fbc1691ed1985359a4693869736b60a776bdae02b",
        when="@9.4.0",
    )
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "5ef6ed948ed5efb23f4780bc14840c76a3cb0f22/extern/patch/superlu_dist/"
        "superlu_dist_pr253.diff",
        sha256="6367faa47a6b711a2c131acd4de131e01c7c7289d49b3e6fff5cb77b13174ad3",
        when="@9.4.0",
    )
