# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

from spack_repo.builtin.packages.superlu_dist.package import SuperluDist as BuiltinSuperluDist

from spack.package import *


class SuperluDist(BuiltinSuperluDist):
    """SuperLU_DIST, in this repository so that Palace can apply its patches to it, with the
    version of the superbuild."""

    version("9.4.0", tag="v9.4.0", commit="73a3deb8e0f4bdbc03a73ec4a12068da443b7a2a")

    # Without ParMETIS, keep the METIS ordering, and its default
    # (https://github.com/xiaoyeli/superlu_dist/pull/258)
    with when("@9.4.0~parmetis"):
        depends_on("metis@5:+int64", when="+int64")
        depends_on("metis@5:~int64", when="~int64")

    def cmake_args(self):
        args = super().cmake_args()
        if self.spec.satisfies("@9.4.0~parmetis"):
            args.append(self.define("TPL_ENABLE_METISLIB", True))
            args.append(self.define("TPL_METIS_LIBRARIES", self.spec["metis"].libs.joined(";")))
        return args
