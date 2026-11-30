# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

from spack_repo.builtin.packages.libxsmm.package import Libxsmm as BuiltinLibxsmm

from spack.package import *


class Libxsmm(BuiltinLibxsmm):
    """LIBXSMM, in this repository so that Palace can apply its patches to it."""
