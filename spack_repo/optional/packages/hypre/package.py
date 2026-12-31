# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

from spack_repo.builtin.packages.hypre.package import Hypre as BuiltinHypre

from spack.package import *


class Hypre(BuiltinHypre):
    """hypre with the optional patches of the superbuild."""

    # https://github.com/hypre-space/hypre/pull/1650: builds with CUDA 13.5
    patch(
        "https://github.com/hypre-space/hypre/commit/"
        "ff50a2832ee666e356f785f0ae8ed3b36f66e30f.patch?full_index=1",
        sha256="1c9e7d3897a131431b1586cb5139617f2891080975b39ca260158c43460cb494",
        when="@3.2.0:3.2.1",
    )
    # https://github.com/hypre-space/hypre/pull/1651: hybrid Gauss-Seidel relaxation without
    # the halo exchange of a zero initial guess
    patch(
        "https://github.com/hypre-space/hypre/commit/"
        "2f3d54fe8aa3169e4820eeafad4a672922ea77d6.patch?full_index=1",
        sha256="bb064764fda6d2fcf853821cfad54415a5a234bf67420a0b6fd0c6c59dbe902f",
        when="@3.2.0:3.2.1",
    )
    # The implementation of https://github.com/hypre-space/hypre/pull/1652, with fixes:
    # multicomponent vectors in hybrid Gauss-Seidel and Gaussian elimination
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "3cc6475f2c247c8f35588b7bbf4f06e58e9fa499/extern/patch/hypre/"
        "hypre_multicomponent_relax.diff",
        sha256="fb6f85c347503c9b1d5de7b10caaa542816c3b33bb2af4f73ba10651a7743e2a",
        when="@3.2.0:3.2.1",
    )
    # AMS with a fixed number of iterations: no residual norms with a zero tolerance, and the
    # zero flag of the initial guess used and maintained
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "a8da5d214eb2992c225fc601b640a097b8766e39/extern/patch/hypre/"
        "hypre_ams_fixed_iterations.diff",
        sha256="441d1709c745fc74707087511f3f1bdb2a2924e1502305586ab945f24639bb54",
        when="@3.2.0:3.2.1",
    )
    # AMS coarse-level agglomeration (a prototype for
    # https://github.com/hypre-space/hypre/issues/1654)
    patch(
        "https://raw.githubusercontent.com/awslabs/palace/"
        "d67d010416475b56381e565001ad168568df15ac/extern/patch/hypre/"
        "hypre_ams_coarse_agglomeration.diff",
        sha256="e72059250253adc29275a936a0ab322b9d8f231aa72a486c8c74755dfb2f152c",
        when="@3.2.0:3.2.1",
    )
