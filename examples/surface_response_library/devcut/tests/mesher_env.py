# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE WINDOW MESHER'S ENVIRONMENT OF THE TESTS THAT DRIVE IT (P10BC-R121 MINOR-5): julia on the path AND the mesher
project's Manifest.toml, which git ignores: a clean extract of the repository holds none (copy the one the project was
instantiated with, as its README says). Without either, the three mesher-driving tests (test_depth.WallBoundAtADeeperRung,
test_invariance_meshes.InvarianceMeshes, test_cap_ladder.CapLadderOnTheMesher) skip, by the reason WHY."""
import os
import shutil

from devcut import mesh

MANIFEST = os.path.join(mesh.WINDOW_MESHER, "Manifest.toml")
READY = bool(shutil.which("julia")) and os.path.isfile(MANIFEST)
WHY = ("needs julia on the path and the window mesher's git-ignored Manifest.toml "
       "(examples/cpw3d_surface/window_validation/Manifest.toml: absent in a clean extract)")
