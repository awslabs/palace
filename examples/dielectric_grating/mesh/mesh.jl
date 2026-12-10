# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Generate mesh (from the dielectric_grating example directory):
#   julia -e 'include("mesh/mesh.jl"); generate_grating_mesh()'
#
# Generate the mesh of the dielectric_grating_planewave regression test, with a total-field
# slab around the bar on a uniform grid (from its directory in test/data/regression/input,
# where mesh/mesh.jl is a link to this file):
#   julia -e 'include("mesh/mesh.jl"); generate_grating_mesh(
#       filename="mesh/dielectric_grating_tfsf.msh", n_x=16, n_y=4, n_z=32, n_bar_z=2,
#       tf_h=2.0)'

using Gmsh: gmsh

"""
    generate_grating_mesh(;
        filename::AbstractString = "mesh/dielectric_grating.msh",
        ...
    )

Generate a structured hex mesh for a 3D dielectric grating test case using Gmsh.

The geometry is a unit cell with period `a` in x, `b` in y, total height `2L` in z.
A dielectric bar (centered at the origin) creates a 3D grating that diffracts into
multiple orders.

# Arguments

  - `filename` - output mesh file path
  - `a` - unit cell period in x [cm]
  - `b` - unit cell period in y [cm]
  - `L` - half-height of the domain in z [cm] (total height = 2L)
  - `bar_w` - dielectric bar width in x [cm]
  - `bar_d` - dielectric bar depth in y [cm]
  - `bar_h` - dielectric bar height in z [cm]
  - `n_x` - number of elements across the x period
  - `n_y` - number of elements across the y period
  - `n_z` - number of elements across the z height (excluding bar)
  - `n_bar_z` - number of elements through the bar in z
  - `tf_h` - height of a total-field slab around the bar in z [cm] for a plane wave
    excitation, with its own volume attribute (none if zero)
  - `order` - polynomial order of the mesh elements
  - `verbose` - Gmsh verbosity level
  - `gui` - if true, open the Gmsh GUI after meshing

# Attributes

  - Volume 1: vacuum, Volume 2: dielectric bar, Volume 3: vacuum of the total-field slab
    (with `tf_h > 0`)
  - Boundary 1,2: x periodic pair
  - Boundary 3,4: y periodic pair
  - Boundary 5: port 1 (z = -L), Boundary 6: port 2 (z = +L)

Units: cm (Palace L0 = 1e-2 for cm → m conversion).
"""
function generate_grating_mesh(;
    filename::AbstractString="mesh/dielectric_grating.msh",
    a::Real=4.0,
    b::Real=1.0,
    L::Real=4.0,
    bar_w::Real=2.0,
    bar_d::Real=0.5,
    bar_h::Real=0.5,
    n_x::Integer=8,
    n_y::Integer=12,
    n_z::Integer=14,
    n_bar_z::Integer=4,
    tf_h::Real=0.0,
    order::Integer=1,
    verbose::Integer=5,
    gui::Bool=false
)
    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity", verbose)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)

    if "grating" in gmsh.model.list()
        gmsh.model.setCurrent("grating")
        gmsh.model.remove()
    end
    gmsh.model.add("grating")

    geo = gmsh.model.geo

    # Block boundaries: 4 positions in each direction (3 strips each), 6 in z (5 strips) with
    # a total-field slab
    xs = [0.0, (a - bar_w) / 2.0, (a + bar_w) / 2.0, a]
    ys = [0.0, (b - bar_d) / 2.0, (b + bar_d) / 2.0, b]
    zs =
        (tf_h > 0) ? [-L, -tf_h / 2.0, -bar_h / 2.0, bar_h / 2.0, tf_h / 2.0, L] :
        [-L, -bar_h / 2.0, bar_h / 2.0, L]
    nzp = length(zs)  # number of z planes
    iz_bar = (tf_h > 0) ? 3 : 2

    # Element counts per segment
    nxs = [
        max(1, round(Int, n_x * (xs[2] - xs[1]) / a)),
        max(1, round(Int, n_x * (xs[3] - xs[2]) / a)),
        max(1, round(Int, n_x * (xs[4] - xs[3]) / a))
    ]
    nys = [
        max(1, round(Int, n_y * (ys[2] - ys[1]) / b)),
        max(1, round(Int, n_y * (ys[3] - ys[2]) / b)),
        max(1, round(Int, n_y * (ys[4] - ys[3]) / b))
    ]
    nzs = [
        (iz == iz_bar) ? max(1, n_bar_z) :
        max(1, round(Int, n_z * (zs[iz + 1] - zs[iz]) / (2 * L))) for iz = 1:(nzp - 1)
    ]

    # --- Points: 4 × 4 × nzp ---
    pts = Dict{Tuple{Int, Int, Int}, Int}()
    for (iz, z) in enumerate(zs), (iy, y) in enumerate(ys), (ix, x) in enumerate(xs)
        pts[(ix, iy, iz)] = geo.addPoint(x, y, z)
    end

    # --- Lines ---
    lines_x = Dict{Tuple{Int, Int, Int}, Int}()
    for iz = 1:nzp, iy = 1:4, ix = 1:3
        lines_x[(ix, iy, iz)] = geo.addLine(pts[(ix, iy, iz)], pts[(ix + 1, iy, iz)])
    end

    lines_y = Dict{Tuple{Int, Int, Int}, Int}()
    for iz = 1:nzp, iy = 1:3, ix = 1:4
        lines_y[(ix, iy, iz)] = geo.addLine(pts[(ix, iy, iz)], pts[(ix, iy + 1, iz)])
    end

    lines_z = Dict{Tuple{Int, Int, Int}, Int}()
    for iz = 1:(nzp - 1), iy = 1:4, ix = 1:4
        lines_z[(ix, iy, iz)] = geo.addLine(pts[(ix, iy, iz)], pts[(ix, iy, iz + 1)])
    end

    function make_surface(l1, l2, l3, l4)
        cl = geo.addCurveLoop([l1, l2, l3, l4])
        return geo.addPlaneSurface([cl])
    end

    # --- Unique surfaces ---
    # Surface normals (right-hand rule on curve loop):
    #   surfs_x: +x    surfs_y: -y    surfs_z: +z

    # X-faces: 4 × 3 × (nzp - 1)
    surfs_x = Dict{Tuple{Int, Int, Int}, Int}()
    for ix = 1:4, iy = 1:3, iz = 1:(nzp - 1)
        surfs_x[(ix, iy, iz)] = make_surface(
            lines_y[(ix, iy, iz)],
            lines_z[(ix, iy + 1, iz)],
            -lines_y[(ix, iy, iz + 1)],
            -lines_z[(ix, iy, iz)]
        )
    end

    # Y-faces: 3 × 4 × (nzp - 1)
    surfs_y = Dict{Tuple{Int, Int, Int}, Int}()
    for ix = 1:3, iy = 1:4, iz = 1:(nzp - 1)
        surfs_y[(ix, iy, iz)] = make_surface(
            lines_x[(ix, iy, iz)],
            lines_z[(ix + 1, iy, iz)],
            -lines_x[(ix, iy, iz + 1)],
            -lines_z[(ix, iy, iz)]
        )
    end

    # Z-faces: 3 × 3 × nzp
    surfs_z = Dict{Tuple{Int, Int, Int}, Int}()
    for ix = 1:3, iy = 1:3, iz = 1:nzp
        surfs_z[(ix, iy, iz)] = make_surface(
            lines_x[(ix, iy, iz)],
            lines_y[(ix + 1, iy, iz)],
            -lines_x[(ix, iy + 1, iz)],
            -lines_y[(ix, iy, iz)]
        )
    end

    # --- 9 (nzp - 1) volumes from shared surfaces ---
    # Outward normals for volume (ix, iy, iz):
    #   left  (x[ix]):    need -x → negate surfs_x (natural +x)
    #   right (x[ix+1]):  need +x → keep
    #   front (y[iy]):    need -y → surfs_y is -y, keep
    #   back  (y[iy+1]):  need +y → negate surfs_y
    #   bottom (z[iz]):   need -z → negate surfs_z (natural +z)
    #   top    (z[iz+1]): need +z → keep
    volumes = Dict{Tuple{Int, Int, Int}, Int}()
    for ix = 1:3, iy = 1:3, iz = 1:(nzp - 1)
        sl = geo.addSurfaceLoop([
            -surfs_x[(ix, iy, iz)],
            surfs_x[(ix + 1, iy, iz)],
            surfs_y[(ix, iy, iz)],
            -surfs_y[(ix, iy + 1, iz)],
            -surfs_z[(ix, iy, iz)],
            surfs_z[(ix, iy, iz + 1)]
        ])
        volumes[(ix, iy, iz)] = geo.addVolume([sl])
    end

    geo.synchronize()

    # --- Physical groups ---
    is_bar(ix, iy, iz) = (ix == 2 && iy == 2 && iz == iz_bar)
    is_tf(iz) = (tf_h > 0 && 2 <= iz <= nzp - 2)
    vac_vols = [
        volumes[(ix, iy, iz)] for ix = 1:3 for iy = 1:3 for
        iz = 1:(nzp - 1) if !is_bar(ix, iy, iz) && !is_tf(iz)
    ]
    gmsh.model.addPhysicalGroup(3, vac_vols, 1, "vacuum")
    gmsh.model.addPhysicalGroup(3, [volumes[(2, 2, iz_bar)]], 2, "dielectric_bar")
    if tf_h > 0
        tf_vols = [
            volumes[(ix, iy, iz)] for ix = 1:3 for iy = 1:3 for
            iz = 1:(nzp - 1) if !is_bar(ix, iy, iz) && is_tf(iz)
        ]
        gmsh.model.addPhysicalGroup(3, tf_vols, 3, "total_field")
    end

    gmsh.model.addPhysicalGroup(
        2,
        [surfs_x[(1, iy, iz)] for iy = 1:3 for iz = 1:(nzp - 1)],
        1,
        "x_min"
    )
    gmsh.model.addPhysicalGroup(
        2,
        [surfs_x[(4, iy, iz)] for iy = 1:3 for iz = 1:(nzp - 1)],
        2,
        "x_max"
    )
    gmsh.model.addPhysicalGroup(
        2,
        [surfs_y[(ix, 1, iz)] for ix = 1:3 for iz = 1:(nzp - 1)],
        3,
        "y_min"
    )
    gmsh.model.addPhysicalGroup(
        2,
        [surfs_y[(ix, 4, iz)] for ix = 1:3 for iz = 1:(nzp - 1)],
        4,
        "y_max"
    )
    gmsh.model.addPhysicalGroup(
        2,
        [surfs_z[(ix, iy, 1)] for ix = 1:3 for iy = 1:3],
        5,
        "port1"
    )
    gmsh.model.addPhysicalGroup(
        2,
        [surfs_z[(ix, iy, nzp)] for ix = 1:3 for iy = 1:3],
        6,
        "port2"
    )

    # --- Transfinite constraints ---
    for iz = 1:nzp, iy = 1:4
        for (ix, nx) in enumerate(nxs)
            gmsh.model.mesh.setTransfiniteCurve(lines_x[(ix, iy, iz)], nx + 1)
        end
    end
    for iz = 1:nzp, ix = 1:4
        for (iy, ny) in enumerate(nys)
            gmsh.model.mesh.setTransfiniteCurve(lines_y[(ix, iy, iz)], ny + 1)
        end
    end
    for iy = 1:4, ix = 1:4
        for (iz, nz) in enumerate(nzs)
            gmsh.model.mesh.setTransfiniteCurve(lines_z[(ix, iy, iz)], nz + 1)
        end
    end

    for d in (surfs_x, surfs_y, surfs_z)
        for (_, s) in d
            gmsh.model.mesh.setTransfiniteSurface(s)
            gmsh.model.mesh.setRecombine(2, s)
        end
    end

    for (_, vol) in volumes
        gmsh.model.mesh.setTransfiniteVolume(vol)
    end

    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.setOrder(order)

    # Set up Gmsh periodic mesh matching (optional — enables running without explicit
    # Translation vectors in Palace config).
    # x-periodicity: x_max surfaces are periodic copies of x_min
    xmin_surfs = [surfs_x[(1, iy, iz)] for iy = 1:3 for iz = 1:(nzp - 1)]
    xmax_surfs = [surfs_x[(4, iy, iz)] for iy = 1:3 for iz = 1:(nzp - 1)]
    gmsh.model.mesh.setPeriodic(
        2,
        xmax_surfs,
        xmin_surfs,
        [1, 0, 0, a, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
    )
    # y-periodicity: y_max surfaces are periodic copies of y_min
    ymin_surfs = [surfs_y[(ix, 1, iz)] for ix = 1:3 for iz = 1:(nzp - 1)]
    ymax_surfs = [surfs_y[(ix, 4, iz)] for ix = 1:3 for iz = 1:(nzp - 1)]
    gmsh.model.mesh.setPeriodic(
        2,
        ymax_surfs,
        ymin_surfs,
        [1, 0, 0, 0, 0, 1, 0, b, 0, 0, 1, 0, 0, 0, 0, 1]
    )

    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(filename)

    if gui
        gmsh.fltk.run()
    end

    gmsh.finalize()
    return nothing
end
