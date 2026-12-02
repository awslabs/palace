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
    substrate and vacuum volumes), its conductors by connectivity and its ground (the largest
    connected metal piece by area under every configuration: P10BC-R36).
  - `frame.py`, `localdev.py`: rule F1, the model's own frame (order-, position-, turn- and
    mirror-free) and the device cropped and renamed in it.
  - `cut.py`: the cut of one model problem (the box: the claim's box + 3 R + 2.68 um, R from
    the problem) and the conductor kinds (OWN, GROUND, OTHER per sheet). OWN is the device's
    metal under the problem's own pieces; a problem whose own conductor or ground disagrees
    with the device is refused (`kinds.json` 'refused'): the build makes it a NUMBER
    (NOT-BUILT, cause CONDUCTORS), nothing meshed.
  - `window.py`, `split_planes.py`: the polygon sets of the window mesher
    (`examples/cpw3d_surface/window_validation/`), pockets (rule B6), the port-local sizes
    (rule B8), the facts the gates compare against, the content measure; no lumped port is
    drawn (rule F2).
  - `recipe.py`: the mesh recipe of record as named constants (no variable changes it), rule
    B4, the one retry (the half recipe, only when every failed gate is G4 or G7; `gapgrade`
    in its place where P10c's trigger holds), the levels, another profile refused by name.
  - `jgap.py` (P10c): the junction-gap class of a cut (two conductors of one plane less than
    0.25 R apart, or a lumped-port square inside the cut, whatever the port's R, L or C: a
    port's kind belongs to the run's configuration, not to the model, ruling P10BC-R23) and
    the trigger of the
    `gapgrade` retry (the base numbers + rule B11, the window mesher's `gap_stations`), bounded
    by the class: every failed gate is G4 and every ray of a failing plane lies in a gap of the
    class. A model of the class is flagged K 160 and, once built, carries the departure
    `D-jgap-1` in its build record.
  - `mesh.py`, `mesher.jl`, `join.py`: one Julia worker meshes the thick leg with the window
    mesher and the thin leg with `surface_response_identification/mesh_thin_window.jl`; a
    two-plane cut's per-plane thick meshes are joined with the same pinned Gmsh.
  - `gates.py`, `conductors.py`: the gates G1-G8 (G7 at 1.12 R; the 0.5-R figure printed only;
    G6 probes at 0.9 and 1.1 of the film and of the over-etch depth, and G2 / G3 read the walls'
    height against the profile within 1e-6 um, so a film or trench off the profile fails).
  - `build.py`, `records.py`: one model's build (base, retry, levels asked), a model that does
    not build as a NUMBER (reason, kind, cause chain, sizes), the build record with its stamps
    (threads, platform, versions against `python-lock.txt`), the mesh manifest and the recheck.
    A mesh worker whose Gmsh is not the lock file's `gmsh==` is refused by name (cause GMSH).
  - `drive.py` (P10b-2): THE DRIVE SET of a built cut on its r leg's thick mesh: the wall trace
    mesh (the mesh's own wall, wound out of the domain), the conductor groups numbered by the
    schema page's rule G2 from the cut's metal (never from a label or a number), a lift for every
    group but the reference, K wall modes (a fixed start vector and sign: a rebuild repeats them),
    CHECK and CHECK2, the K sentence with its inputs (ruling P10BC-R7; never a default), and the
    page's refusals (an island, a wall component with no sheet contact: NOT-BUILT CONDUCTORS).
  - `configure.py` (P10b-2): the Palace configuration of a model's legs (Order 4, MUMPS, the
    sources as PrescribedPotential, the owned-cell energies by ownership slot at EdgeDistances R)
    and its ownership file; the paths the run reads are inputs; its record lib/legs.json.
  - `traces.py` (P10b-2): THE TRACE TOOL (`python -m devcut.traces BASIS OUTDIR`): a model's wall
    traces byte for byte from its basis in entry.npz form (the stage and the proof of the job
    driver); `TRACES-OK` or `REFUSED-INPUT`.
  - `legread.py`, `entrycheck.py`, `entry.py` (P10b-2): THE ENTRY WRITER (`python -m devcut.entry
    --problem P --plan-row ROW --legs LEGS --basis B --target T`): a solved leg's tables read, the
    stored entry of the schema page (entry.json, entry.npz, records/), its served Q through
    limit/, NOT-BUILT with one cause, read back by the page's checks before its rename; never
    replaces a stored entry; the index is the job driver's.
  - `buildlist.py` (P10b-2): the build list for the job driver (one row a leg, the estimate).

THE JULIA ENVIRONMENT (once, in a fresh clone, before any build or test that meshes): the window
mesher's `Project.toml` pins Gmsh exactly (`[compat]` gmsh_jll, Gmsh, OCCT_jll, JSON; its
Manifest.toml is not tracked), so the environment is resolved from it:

    julia --project=examples/cpw3d_surface/window_validation -e 'using Pkg; Pkg.instantiate()'

BUILDING ONE MODEL (until P10b-2's command), from `examples/surface_response_library` with the
Julia environment instantiated and `julia` on the path:

    from devcut import build, cut, device, localdev, msh2
    dev = localdev.Device(device.read_device(msh2.read("chip.msh"), config))  # or Device("dev.npz")
    cut.cut_problem(dev, P, "m1", "m1")   # -> m1/device.npz, row.json, frame.json, kinds.json
    rec = build.build_model("m1", P["R"], P["kind"], [0.1, 0.05, 90.0, 0.0, 0.0], levels=("cr2",))

`config` is the chip's Palace configuration (a dict). `P` is the model problem: `kind`, `R`
(um), the frame inputs `O` (2), `chord` (2 x 2), `A` and `B` (the pieces' ends, n x 2) and `lab`
(n; 4 x sheet (0 own, 1 facing) + kind (0 SERVED, 1 OWN, 2 GROUND, 3 OTHER); a piece has its
metal on its left), the claim polylines `S`, the plane `z0`, `own` (the own conductor) and
`ground` (a list), conductors in the device's numbering. The build writes `m1/build.json`
(built, or a NUMBER with its cause) and the meshes under `m1/mesh/w0000/`.

Rule F1-ZERO: every number the cut writes leaves it with one canonical zero (`jsonio.py`'s
`canonical_zero`, used by the JSON writer and by F1's snap), so a problem moved, turned,
mirrored or renumbered writes the same bytes and the same meshes.

Tests (in `devcut/tests/`, the layout of a builder subpackage that
`scripts/check-identificationv2-builders` reads; numpy, scipy and shapely on the path;
`test_invariance_meshes.py` also meshes, with Julia and the window mesher's environment, about
6 minutes on one core; it is skipped when `julia` is not on the path):

    python3 -m unittest discover -s examples/surface_response_library/devcut/tests \
        -t examples/surface_response_library

LINE LENGTH (an exception, ruling P10BC-R27): the lines of `devcut/*.py` run up to 155 columns,
while `limit/` and the repository keep 92; one reflow commit to 92 columns follows when the
builder's parallel lanes (P10b-2, P10b-3) have joined main (a reflow now would touch every line
they edit).
