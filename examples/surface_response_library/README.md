<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# Surface-response library builder (build time; not part of the Palace binary)

The device-cut builder of the surface-response library (design note P10b+c, lane idv2-p10b1).
It runs before any device solve, from the design's thin device mesh and its Palace
configuration. This directory holds the Python package `devcut/`:

  - `msh2.py`: a Gmsh 2.2 reader (ASCII or binary).
  - `device.py`: the device from its mesh and configuration by rule C1 (metal = PEC, Ground,
    Terminal and Ls sheets minus the exterior box; bumps; lumped-port squares; SA gaps;
    substrate and vacuum volumes), its conductors by connectivity and its ground.
  - `frame.py`, `localdev.py`: rule F1, the model's own frame (order-, position-, turn- and
    mirror-free) and the device cropped and renamed in it.
  - `cut.py`: the cut of one model problem (the box: the claim's box + 3 R + 2.68 um, R from
    the problem) and the conductor kinds (OWN, GROUND, OTHER per sheet).
  - `window.py`, `split_planes.py`: the polygon sets of the window mesher
    (`examples/cpw3d_surface/window_validation/`), pockets (rule B6), the port-local sizes
    (rule B8), the facts the gates compare against, the content measure; no lumped port is
    drawn (rule F2).

Tests (numpy, scipy and shapely on the path):

    python3 -m unittest discover -s examples/surface_response_library/tests
