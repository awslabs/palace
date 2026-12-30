# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

from spack_repo.local.packages.mfem.package import Mfem as LocalMfem

from spack.package import *


class Mfem(LocalMfem):
    """MFEM with the optional patches of the superbuild, and with the ones that only MFEM after
    4.10.0 needs."""

    # https://github.com/mfem/mfem/pull/5721 (c79f309), without its CHANGELOG entry: the
    # numbering of adapted nonconforming meshes does not depend on the timing of MPI messages
    # (narrow to @4.10.0 once merged upstream and Lookahead flags it)
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "ced75cfd261f92b7fbcb577c40704fe0fdec3802/extern/patch/mfem/"
        "mfem_pr5721.diff",
        sha256="fab2cfd281681aa3e79f1779137ed9ffe56cd697d0d847cce1fbdecfce84c382",
        when="@4.10:",
    )
    # https://github.com/mfem/mfem/pull/5780: without GPU support in hypre, HypreParVector
    # wraps the host data of hypre as MemoryType::HOST, so that the debug device does not
    # protect its pages
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "48f86fa81ed110995e8bf6eda738650673077b2c/extern/patch/mfem/"
        "mfem_pr5780.diff",
        sha256="07c7214581cb5c11a4999e7bc473a67a16ae6a400c7220e1b2d743600fdee6f4",
        when="@4.10.0",
    )
    # https://github.com/mfem/mfem/pull/5791: ParMesh::PrintInfo reduces defined element sizes
    # from a process without elements
    patch(
        "https://github.com/mfem/mfem/commit/"
        "74e2b71ebf798d0e64c9be3c0792eb3759dc58a4.diff?full_index=1",
        sha256="16843fe49626ded2f85e4f883a65128c2ad218ce56e41c6974f6a9d5828e5850",
        when="@4.10.0",
    )
    # https://github.com/mfem/mfem/pull/5754 (narrow to @4.10.0 once merged upstream and
    # Lookahead flags it): a conforming parallel space builds its prolongation again on all
    # processes when it is updated
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "7cd9da1d2e2c77e4e272f668504f5e2f90de756a/extern/patch/mfem/"
        "mfem_pr5754.diff",
        sha256="8a5cfeaf4fa4d7f9e9fe656413096beb8bad0d6ac46558c3484a368e1695577a",
        when="@4.10:",
    )

    # MFEM after 4.10.0, which Lookahead builds: https://github.com/mfem/mfem/pull/5353 as it
    # is today, from the commit of MFEM master that is merged into it (dfa8f4e...bac7e22),
    # without its CHANGELOG entry, and https://github.com/mfem/mfem/pull/5698 with two later
    # commits, since the point matrices of the refinement transformations are DenseMatrixStack
    # there (remove them once merged upstream and Lookahead flags them)
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "ced75cfd261f92b7fbcb577c40704fe0fdec3802/extern/patch/mfem/"
        "mfem_pr5353_develop.diff",
        sha256="17f06d2bf113d728d95af757e4c038d77288ad881ad48f41943515548b38885e",
        when="@4.10.1:",
    )
    patch(
        "https://github.com/mfem/mfem/commit/"
        "e38d2e051b05ba10e27eeb96dfc556ce6424c649.diff?full_index=1",
        sha256="ea248283d410f4d0cb98fff988aa34cd9d75bd57998f8d01cbbd4377139f3ea3",
        when="@4.10.1:",
    )
    patch(
        "https://github.com/mfem/mfem/commit/"
        "96e6cce0aa2fa8c9603251137b8fe3c5895e9a7e.diff?full_index=1",
        sha256="e75a210ce208f288e042414c792dbb7a9fcda0309f538204885cbfc4fd95c9b5",
        when="@4.10.1:",
    )
    patch(
        "https://github.com/mfem/mfem/commit/"
        "f452170f0782e90d24cfb655eabc10c28f639c05.diff?full_index=1",
        sha256="ff02a291c5c099c3d55e4d0167338f9d76143291f5e0c842f8971f40550a6336",
        when="@4.10.1:",
    )
