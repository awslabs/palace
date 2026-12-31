# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

from spack_repo.builtin.packages.libxsmm.package import Libxsmm as BuiltinLibxsmm

from spack.package import *


class Libxsmm(BuiltinLibxsmm):
    """LIBXSMM with the optional patch of the superbuild."""

    # https://github.com/libxsmm/libxsmm/pull/1116: macOS SDK from xcrun
    patch(
        "https://github.com/libxsmm/libxsmm/commit/"
        "94fc7c10209f20c043d08b53d3df9f9345c78339.diff?full_index=1",
        sha256="18cdac5e852c070dffee5edeb8480cee6549f36efef61c17f2a5aee3acbc4f54",
        when="@2.1.0:2.1.1",
    )
