# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# THE MESH WORKER FROM ITS COMPILED IMAGE (devcut.mesh starts this one): the package DevcutMeshWorker of the window mesher's
# pinned project (examples/cpw3d_surface/window_validation/src/DevcutMeshWorker.jl: this folder's mesher.jl compiled with its
# workload; Julia compiles it at the first start after any of its files changes, then loads it). The jobs and every line the
# worker prints are mesher.jl's, with its MESHER_IMAGE line before READY.
#     julia --project=<examples/cpw3d_surface/window_validation> mesher_image.jl
using DevcutMeshWorker
DevcutMeshWorker.serve()
