# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The 2D section builder of identification v2 (package P10a).

A section's content (its section model problem, smp.py) becomes its 2D thick model with the
facing plane, meshed, gated and solved with Palace, its record and the library's one limit
form through limit/. Python only (numpy, scipy, gmsh); Palace's compiled code does not read
it, and no Palace output or value changes with it.
"""
