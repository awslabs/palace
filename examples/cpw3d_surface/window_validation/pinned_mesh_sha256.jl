# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# The sha256 of meshes written by this mesher BEFORE the union rules were merged (port faces, the
# region sizing at R and the local size boxes, cavities, the ends attribute, the vacuum slab levels,
# the bare plane, F3 and B11): our main a6df0bdd54's window_validation on Linux aarch64 (Amazon Linux
# 2023), julia 1.12.5, gmsh_jll 4.15.2+0, one thread (lane idv2-p10b1, the switch-off set A0). The
# tests that include this file mesh the same inputs with every union keyword absent (and, in
# test_keywords_absent.jl, given at its off value) and compare the bytes. Gmsh's region
# triangulation is not bit-identical across platforms (test_graded_sweep.jl), so the shas are
# compared on that platform only; elsewhere the tests compare counts. No sha is pinned for
# `band_mode=:gmsh`: Gmsh's own boundary-layer band is not reproducible run to run (four runs of
# the synthetic window at 0.2 / 5 um, four sha256, the same counts; lane idv2-p10b1).
#   key: (input, option set, radial um, tangential um)

const PINNED_MESH_SHA256 = Dict(
    (
        "synthetic",
        "default",
        0.2,
        5.0
    ) => "995c7c4efe91cdd86791ee66465eb6d25b0a93b606e1ba8d8c0f14f9723e2aab",
    (
        "synthetic",
        "default",
        0.05,
        1.0
    ) => "9ea63a70b8c913a9c93e3f4545a9cf4c8de6a29b4173d3acb8286022314f1cb5",
    (
        "synthetic",
        "record",
        0.2,
        5.0
    ) => "220135427971138561235c1c69b1362dcccabb24ebeca53b32e4a6eddd682862",
    (
        "synthetic",
        "record",
        0.05,
        1.0
    ) => "c41a95460eb69a2e7b92dc1aa092554fee17d0115ec93140ee61cdb314bc8cd4",
    (
        "synthetic",
        "record",
        0.05,
        5.0
    ) => "2b72a8833aa2464364e2bb4f47e1b6758e9fb68413f897c995e5827321ee9290",
    (
        "synthetic vacuum 200 / 200",
        "record",
        0.05,
        5.0
    ) => "66b0f8ef0818d122c6d614edc999f57542a2114e4de78177bb52d0f4917b47e2"
)

# The platform the shas were recorded on.
pinned_mesh_platform() = Sys.islinux() && Sys.ARCH === :aarch64
