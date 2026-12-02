# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit: the sharp limit and the profile of the surface-response library builders.

The one module of the limit forms, the exponents from the profile, the extrapolation, the
third-level check, the convergence record of spec S2.12 for 2D and 3D models and the stamps,
imported by the 2D section builder and the 3D device-cut and junction-gap builders. Python
only; Palace's compiled code does not read it. See README.md.

  profile     the five profile parameters, the substrate and the layers; refusals PROFILE
  stamps      the stamps of an entry and of its library (the schema page's field names)
  exponents   the wedge exponents from the profile and the per-type rule of a rounding
  forms       the four limit forms, the levels, the extrapolation of Q columns (2D and 3D)
  check       the third-level check, per drive and summed (the verdict by the sum)
  convergence the convergence record of S2.12, graded on SA and MS, the one retry
"""
