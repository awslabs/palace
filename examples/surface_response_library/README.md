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
    mirror-free; correctly rounded operations only, so the product's twin FrameF1 gives the
    same bits on any host: P6-R78) and the device cropped and renamed in it.
  - `cut.py`: the cut of one model problem (the box: the claim's box + 3 R + 2.68 um, R from
    the problem) and the conductor kinds (OWN, GROUND, OTHER per sheet). OWN is the device's
    metal under the problem's own pieces; a problem whose own conductor or ground disagrees
    with the device is refused (`kinds.json` 'refused'): the build makes it a NUMBER
    (NOT-BUILT, cause CONDUCTORS), nothing meshed. A cut whose box leaves the device is CLIPPED
    at the device's plan box (P10BC-R43): the frame re-chosen device-aligned (`frame.clip_frame`),
    the clip record in `frame.json` (each side's plane and the device's own condition there,
    `device.side_conditions`: natural or ground, any other `CLIP-BC`: NOT-BUILT, nothing meshed).
  - `clip.py`: the clip face after a passing gate: the thick mesh's triangles on a clipped side
    re-tagged 11461 (natural) or 11462 (ground, joined to the legs' Ground) in place, ASCII or
    binary; no trace, drive or edge there; its pieces leave the ownership's last slot.
  - `window.py`, `split_planes.py`: the polygon sets of the window mesher
    (`examples/cpw3d_surface/window_validation/`), pockets (rule B6), the port-local sizes
    (rule B8), the facts the gates compare against, the content measure; no lumped port is
    drawn (rule F2).
  - `recipe.py`: the mesh recipe of record as named constants (no variable changes it), rule
    B4, the one retry (the half recipe, only when every failed gate is G4 or G7; `gapgrade`
    in its place where P10c's trigger holds), the levels, another profile refused by name.
  - `jgap.py` (P10c): the junction-gap class of a cut (two conductors of one plane less than
    0.25 R apart, on the cut's metal alone: the port clause is withdrawn, P10BC-R41) and the
    trigger of the `gapgrade` retry (the base numbers + rule B11, the window mesher's
    `gap_stations`), bounded by the class: every failed gate is G4 and every ray of a failing
    plane lies in a gap of the class. A model of the class, once built,
    carries the departure `D-jgap-1` in its build record. THE CLASS'S ONE RECIPE (NL-R12 to
    R15, amended by P10BC-R78): today's rows WITH RULE B11 ON AT EVERY LEVEL (the band's stations
    graded from the B8 zones: without it the B8 sizes do not bind inside the band at level r) and
    the gap's size gap / 4 at every level, so the gap is meshed at most at gap / 4 (at a finer
    level the band may be finer; the gap's measured floor edge is recorded at each level); a gap
    below one cell at r refused `GAP-BAND`; THE GAP CHECK LEG (`gapcheck`: the base level, B11 on,
    with the gap's size halved, solved once; ON A SAMPLE, P10BC-R80 (2): the narrowest-gap class
    model of each chip and every eighth class model in build order, the step `gapsample` over a
    chip's models and the plan step's `--gap-sample`; the others carry the record with the cause
    NOT SAMPLED): its relative change a Type in records/convergence.json, SA or MS
    beyond 0.5 % NOT-BUILT (CONVERGENCE), MA recorded (an indicator, not a bound); MA's named
    uncertainty of about 7 %; the third level `cr4` over the cell cap G8 not built (CAP).
  - `mesh.py`, `mesher.jl`, `join.py`: one Julia worker meshes the thick leg with the window
    mesher and the thin leg with `surface_response_identification/mesh_thin_window.jl`; a
    two-plane cut's per-plane thick meshes are joined with the same pinned Gmsh. In the far
    recipe the own plane's thick mesh takes each owned end inside a metal curve as a station
    (the cut's cure, `far_law.jl`), but an end within r / tan(w / 2) of an end point of its
    curve (w the narrower of the curve's two side wedges there whose neighbouring curve is metal;
    r the first row of the attempt the level is made from, one answer an end at every level of a
    model) would fold the band's first row: it makes
    no station and is listed unmatched with that end point (`build.json` `far.cure`
    `unmatched_ends`, key `vertex`). A STATED LIMIT, in three forms: an end just outside that bound
    (1.0006 times it, beside a 90-degree end point), where the band's first-row quad is nearly a
    triangle, an end a fraction of a nanometre beside a vertex ladder's rung, or an end a few
    nanometres from a sharp end point (5.456 nm from a 6.82-degree end point, 9.16 times the bound),
    leaves an element that G1 refuses; such a model stays NOT-BUILT by name (in a two-chip plan of
    2,125 models: 5, two of the first form, one of the second, two of the third; 0.0167 % of its
    weight). A FURTHER
    STATED LIMIT: the cure takes no bound at a curve's end on the window wall; where the wall meets
    the curve at theta < 90 degrees on the band's side, an end at s <= r / tan(theta) from that end
    folds the band's first row too and the band mesher refuses the model by its own words (NO-MESH);
    that plan holds no such end. A NOTE, NO CURE IN THIS RECIPE: at a narrow crossing the far mesh's
    vertex spacing can leave an owner's deepest contact short of the contact rule's edge margin (0.9
    to 32 nm short of 0.088 um), and the product answers that owner GROUP-UNMAPPED (on that plan's
    release 169 owners, at most 0.01 % of a source's near-edge energy). The join's
    cavity is meshed by Delaunay with Gmsh's and Netgen's optimizers; on a few geometries (both
    planes' metal outlines identical in plan, a bump clipped by the cut's box) Gmsh 4.15.2's
    Netgen optimizer dies by SIGSEGV on zero-volume slivers of exactly coplanar nodes. The join's
    child then runs once more in a fresh process. The child marks the cavity's volume mesh
    generation (`join-TAG.cavity-mark`, written just before it and removed right after); when
    both deaths by SIGSEGV left the mark, the geometry crashes the cavity's mesher and the model
    has ONE join way, the advancing front: `build.py` clears the window and builds the model
    again, every level, retry, check level and gap check leg joined by the front from the start
    (`join_way` 'front' in each join's record; `front_decided_by`, `joined_by_front` and
    `joined_after_signal` in build.json; P10BC-R181, R185). Two SIGSEGV of which one left no
    mark, every other death (but the front's marked crash: the seed way below), and any refusal
    after a SIGSEGV, by the front or at a seed, is JOIN-FAULT;
    before each child the record and joined mesh of an earlier child are removed. A later Gmsh
    that meshes those cavities never reaches the front. Where the front's own child dies by
    SIGSEGV leaving the mark, the model takes a third way, the seed way: the window is cleared
    and the model built again with every join by the first way at Gmsh's `Mesh.RandomSeed` 2, set
    for the cavity's generation alone (then 3, only after seed 2's build ended so; then
    JOIN-FAULT); `join_way` 'first-seed', `join_seed` on every join, `seed_decided_by` in
    build.json. A build is never given another seed after any check or gate of it has failed; a
    seed re-makes only a build whose every failure was a crash of the cavity mesher: the front
    decided by two such crashes of the first way (not by a refused cavity mesh or boundary
    recovery) and nothing of the build failed before the front's crash (each rung of a ladder is
    its own build; the far form's first try takes no seed). A crash that does not repeat can make
    the way (the front or a seed) differ between two builds of one plan; each stored model is
    valid and records its way.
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
    CHECK and CHECK2, K = THE ONE MODE COUNT (`recipe.MODE_COUNT` 160 for every 3D model and
    every section, its cause `MODE_COUNT_CAUSE` UNDECIDED: P10BC-R85 (3), P6-R54; the K sentence of
    P10BC-R7 decides nothing), the inputs the wall reads (refused by name, never defaulted), and the
    page's refusals (an island, a wall component with no sheet contact: NOT-BUILT CONDUCTORS).
  - THE RECIPE OF A 3D MODEL (P10BC-R85, ME-R41, decision 2535; `recipe.py`, version
    `p10b-recipe-11`; a version-2 build `p10b-recipe-12`): THE DEPTH: every plane a model holds keeps 3 R + the pad beyond it (4.41 R
    at R = 1.9 um, the model's lateral cut; was 10 R + the pad); where the graded sweep refuses
    that depth (its box-face refusal) the model is meshed again at the next rung of the fixed
    ladder `DEPTH_LADDER_R` (3.0 to 10.0 R by 0.5 R), the depth kept and the refused rungs in
    build.json's `depth`, their count in the `table` step. THE WALL BOUND (the outcome: no wall
    triangle edge along z above `WALL_DZ_MAX_R` = 1 R): every thick mesh's master z levels are
    subdivided to at most the bound and, P10BC-R91, the graded sweep's WALL COLUMNS (the region
    nodes on the box wall) take a z list within it while the interior columns keep their ladder
    (the window mesher's keyword `z_interval_max_um`, off by default), and, P10BC-R92 and R93, the
    join of a two-plane model gives each cavity wall strip a polyline on the gap midpoint at the
    nodes of the side with more there (a tie: the lower; `strip_sides` in the join's record), keeps
    that side's half and re-triangulates the other (devcut/join.py `half_strip`; only when the
    bound is given); THE CAP LADDER (P10BC-R98, R100): the bound holds for BOTH extents of
    every wall triangle, so every thick mesh's region plan size max is c_k x the bound
    (c_k = 2^(-k/2), k = 1, 2, 3: `WALL_CAP_LADDER_K`, basis SEARCH; the window mesher's keyword
    `region_size_max_um`), from k = 1, the next rung only when the gate's in-plane reading fails,
    inside the depth ladder (build.json's `wall_cap`: the rung, the three extents per mesh, the
    rungs refused; all refused: NOT-BUILT, MESH-GATE, cause WALL-EXTENT); the gate
    `WALL-EXTENT` reads from every thick mesh both extents of every wall triangle (along z, and
    the larger along x or y; lateral and top / bottom faces; above the bound, margin 1e-6
    relative: the attempt fails by that word) and build.json's `sizes` carry the three extents
    (z, axis_xy, any direction) and the failed readings. THE ONE MODE COUNT: 160 for every 3D model and every
    section. Sections take the one count and NO count check (P10BC-R87 (a): twice the count sits
    near the rank of a section's wall; no truncation indicator for sections). THE COUNT CHECK
    (3D only; P10BC-R85 (4), R87): the step `countsample` over a chip's models in build order
    samples the first BUILT model of each kind and every 64th built model; the configure step's
    `--count-sample` gives a sampled model a second drive set at `COUNT_CHECK_K` = 320 modes
    (`drive-countcheck/`, its traces `traces-countcheck/`) and the leg `thick-countcheck` on
    level r's mesh, planned by ITS OWN ROW of the node table (`buildlist.COUNT_CHECK_ROW`:
    80,000 B an unknown from one K-320 leg, PROVISIONAL) on ONE node, its class forced in the
    build list's 19th column; a sampled model that does not fit is not solved at 320 (cause
    SIZE, counted by the step). records/convergence.json `count_check`: per Type on the owned
    slots the share of that leg's response-form trace in modes 160-319 and CHECK / CHECK2
    served at 160 (the rows' prefix) and at 320, both from that leg; INFORMATION, NO BAR; a model
    not sampled, too large, or whose leg did not end DONE carries the cause; the entry stored at
    160 is unchanged. Without `--count-sample` no count check is made (the rebuild passes it).
    THE VERSION MOVE OF THE BUILDERS' BATCH BEFORE THE REBUILD (P10BC-R183, one move: `p10b-recipe-11`,
    a version-2 build `p10b-recipe-12`): the join's second way (above); a check sample's
    records/convergence.json `check_sample.order_record` (S2.12's summed probe of Orders 3, 4, 5 at
    level r, h_move against Order 4 at r / 2: delta, r, b_conv, h_move; information, no gate: the
    entry's convergence stays null, the NOT-MADE reason says 'order legs on the check sample only')
    and `third_level_check[T].pair_limits`; a forced check sample whose extra legs cannot run passes,
    at the samples step, to the next model of its kind (samples.json `check_pass`); build.json's
    `stamps.rule_version`; records/build.json `linear_solver` (each leg's TotalIts and TotalSolves,
    a flag where the iterations exceed the solves).
  - `configure.py` (P10b-2): the Palace configuration of a model's legs (Order 4, MUMPS or STRUMPACK
    by `recipe.LINEAR_SOLVER_3D`, the
    sources as PrescribedPotential, the owned-cell energies by ownership slot at EdgeDistances R)
    and its ownership file; the paths the run reads are inputs; its record lib/legs.json. The
    owned slot is the problem's slot-0 rows mapped into the build frame, SPLIT AT EVERY COVERED
    MEMBER'S MAPPED END (P10BC-R60, the page's S1: one sub-slot per owner set; legs.json names
    each member's sub-slots); a problem with no owned rows has the claim as its one owned slot.
    The file's slots PARTITION the claim plane's edges (P10BC-R57): an edge on the owned pieces
    within gate G6b's 1 nm (`gates.MOVE_TOL`) leaves the last slot; an owned piece off the edges,
    or a last-slot piece on an owned piece, writes no file: the model is NOT-BUILT OWNERSHIP, its
    record stored with slots 0 / 0 and no basis (P10BC-R67).
  - `traces.py` (P10b-2): THE TRACE TOOL (`python -m devcut.traces BASIS OUTDIR`): a model's wall
    traces byte for byte from its basis in entry.npz form (the stage and the proof of the job
    driver); `TRACES-OK` or `REFUSED-INPUT`.
  - `legread.py`, `entrycheck.py`, `entry.py` (P10b-2): THE ENTRY WRITER (`python -m devcut.entry
    --problem P --plan-row ROW --legs LEGS --basis B --target T`): a solved leg's tables read, the
    stored entry of the schema page (entry.json, entry.npz, records/), its served Q through
    limit/, NOT-BUILT with one cause, read back by the page's checks before its rename; never
    replaces a stored entry; the index is the job driver's. A NOT-BUILT entry's box is the wall's,
    else the drive set refusal's, else the window's domain; its levels the legs', else build.json's
    meshed levels; a model refused before any mesh keeps the empty forms (named for the page). An
    entry of the junction-gap class carries the flag `JUNCTION-GAP` (page draft 7d, SCH-R53; every
    other entry `[]`): a reader of page 7c3 refuses it (FIELD-TYPE) until the readers hold 7d.
  - `cellread.py`, `cellref.py` (item B2; page 7e's F8; design note v2 with its errata E1-E11):
    A VERSION-2 BUILD (`recipe.ENTRY_VERSION` = 2, THE ONE DEFAULT of both families since P10BC-R142:
    `keys.plan3d`, `configure`, `sections2d.buildlist`, `node_build` and `build` read it; each takes
    `--entry-version 1` for a version-1 build, whose configurations and entries are as before byte for byte) keys its corner-level legs
    (`CELL_KEY_LEVELS` all | finest; never a gap check or count check leg) with
    `Solver.Electrostatic.CellMatrix` on the leg's own ownership file (group 1, every owned
    sub-slot); the entry then holds F8's arrays of ONE LEG, the finest stored level (E11): D, DC,
    DX, DB (|DC at rule level 3 - at level 2|), VC, VM from the leg's cell-response-matrix.csv and
    cell-volume.csv (m^3 x 1e18 = um^3, m x 1e6 = um; a section's area x 1 um), EC from the same
    leg's domain matrix, and VR, MR, THE COMPUTED REFERENCE (`cellref`: the routine's cell from the
    Signature rows with the film removed, on a lattice of the entry's box, stratified at its last
    level); the stamp `cell`; the K record's box from the plan row (`problem.frame_M`, `frame_O`,
    `K_box`: keys/problem3d under `--entry-version 2`); K_cause ONE-COUNT. The gate G-CELL (an owned
    row within R of the box: no array, the surface responses kept); the writer prints the state the
    page's R12 gives (D-READ, D-ABSENT, D-REFUSED <cause>), never a refusal of the entry. Recipe
    `p10b-recipe-12`; a section `p10a-2.2.0`, the 2D key on straight sections only (a curved one stays
    a version-1 entry, `sections2d.build.CELL_ON_CURVED`).
  - `buildlist.py` (P10b-2): the build list for the job driver (one row a leg, the estimate). A
    leg's NODES BY THE NODE TABLE (S-R6 (2), S-R8): its H1 unknowns at Order 4 from its thick
    mesh's counts (gate G8's `thick_counts`), the smallest n with N m(n) / n <= 3/4 of a node
    (m = 73, 73, 92 kB: one node to 16.4 M unknowns, two to 32.8 M, three to 39.0 M; above, a
    MEASUREMENT-LEG on 4 nodes, a second REFUSED-TABLE); `NODE_TABLE` is the documented default and
    the plan step's `--node-table FILE` (the run harness's table, the same form) replaces it.
    THE SOLVER (P10BC-R106 (1), AM-R5): `recipe.LINEAR_SOLVER_3D` is ONE setting of the 3D legs:
    "MUMPS" (default; every configuration as before, byte for byte) or "STRUMPACK" (Type STRUMPACK
    with the explicit `ColumnOrdering` PTScotch, nothing else of the block changed: an image without
    that support stops at its first factorisation). Each leg's record in lib/legs.json names its
    `solver` (and its linear-solver `tol` and `block_solve_size`, as its configuration writes them);
    the plan takes `NODE_TABLES[solver]` (STRUMPACK, decision 2595: 42.0 / 48.5 / 92 kB, one
    node to 28.48 M, two to 49.3 M, above it a MEASUREMENT-LEG; the small classes 32.5 kB to 9.19 M on
    48 ranks and 37.5 kB to 15.94 M on 96; measured on 28 legs of 12 models; was 68 / 66 kB, 17.59 /
    36.2 M). THESE LIMITS HOLD FOR LEGS BUILT ON AN IMAGE OF THIS CODE OR LATER, which holds all three:
    Palace's linear solver released after the electrostatic source loop, the Cholesky fronts of
    STRUMPACK chosen by the problem type (decision 2598) and the block solve; on an older image the
    spike after the solves sets the peak. A
    leg that still exceeds its class is stopped by the run harness's memory watch and re-made once,
    one class up (read live at real size). The plan refuses a `--node-table` file of
    another solver (a file without a `solver` word is MUMPS's: SOLVER-TABLE). Sections stay on MUMPS.
    The recipe version does not move with it: the entry's records keep each leg's resolved
    configuration (`records/legs/<level>/<leg>/postpro/palace_config_resolved.json`).
    THE KRYLOV WRAPPER (BS2-R3): `recipe.KSP_TYPE_3D` = FGMRES (was CG) in the block of every 3D
    leg under both solvers (levels, element-order legs, count check, gap check): the exact
    factorisation converges in one application, applied once a source instead of three times
    (measured on three legs: Palace's total time -21.0, -23.4 and -16.1 %, every stored matrix
    within 3e-14 of its largest entry). Where it would not converge in one, FGMRES iterates to `Tol`
    (`recipe.LINEAR_TOL_3D`, below; 1e-10 when this was measured) on the l2 residual (recurrence
    estimate) relative to ||b||_2, CG on the B-norm; with an
    inexact preconditioner both give the same accuracy order on a desktop test (STRUMPACK-MP 7.0e-10
    vs 5.8e-10, BoomerAMG 3.8e-9 vs 4.0e-9); a leg iterating many times holds 16 B an unknown an
    iteration (records/build.json `linear_solver` flags it). It moves with the builders' batch in
    one recipe move (`p10b-recipe-11`, a version-2 build `p10b-recipe-12`; `constants()` records
    `ksp_type_3d`). Sections keep their CG block.
    THE BLOCK SOLVE (AC-R2): `recipe.BLOCK_SOLVE_SIZE_3D` = 54 as `Solver.Electrostatic.BlockSolveSize`
    of every 3D leg (the same legs): after the first source, 54 sources' right-hand sides a call of
    the factorisation, each solution the initial guess of that source's own FGMRES solve (measured
    at real size on five legs: a further 9 to 12 % of a leg, the stored numbers within 3.8e-14 of
    their largest entry, 9 to 15 % more memory). The recipe version does not move; `constants()`
    records `block_solve_size_3d`. An image without the key refuses such a leg at load (the schema):
    the key needs an image of main that has it. Sections have no such key.
    THE TOLERANCE (MINORS-OWED 219): `recipe.LINEAR_TOL_3D` = 1e-12 (was 1e-10) as `Solver.Linear.Tol`
    of every 3D leg (the same legs), so that the entry writer's check rows (bar 1e-9), which compare
    two solves of one state, have a margin over the legs' accuracy: free where one application of
    the factorisation reaches it (measured: every stored table equal to the byte, the same
    iterations); elsewhere one more application. The recipe version does not move (a stored number
    moves only where one application leaves more: within 1e-9 of the table's largest entry);
    `constants()` records `linear_tol_3d`. Sections keep their own 1e-12.
    THE TWO NUMBERS OF A LEG: `limit_min` (column 4) is the upper law's (`leg_minutes`, x 3, at least
    30 min); `est_min` (column 10), the minutes by which the run harness fills a job, is the upper
    minutes too (`leg_minutes`, to 0.1 min), as before. THE FILL, OFF BY DEFAULT (`plan --fill`,
    `prepare --fill`): `est_min` the legs' median instead (`fill_minutes`, `FILL_LAW`: k_s N^p, N the
    leg's unknowns, to 0.01 min; a term for the sources, a second node and Order 3 / 5 bought nothing
    in or out of sample), measured by `devcut.leglaw` on the 4,371 legs of the ended library build:
    STRUMPACK, recipe p10b-recipe-14, r8g.48xlarge at 192 ranks a node with the harness's classes, one
    image. Asked, it is written only where the plan's own rows name that solver, recipe and node class
    (`fill_rows`), else the upper minutes; the plan step's line ends `EST-MIN FILL: ...` or `EST-MIN
    UPPER: <why>` and `prepare.json` keeps it (`est_min`). The list cannot see the image: on a slower
    one every leg runs longer than its fill. TURN IT ON ONLY WITH A HARNESS WHOSE RE-MAKE OF A CUT LEG
    IS LIMITED BY THE LEG'S OWN LIMIT: where that re-make is limited from `est_min`, that build's legs
    run 2.5 times slower leave 16 of its 2,078 models not stored under the fill, none under the upper
    minutes (up to 4 times). On the measured walls the fill makes 466 jobs where 1,127 ran, none cut.
    RE-FIT from a build's own legs: `python3 -m devcut.leglaw LEGS.tsv` (columns `ranks_per_node nodes
    unknowns sources order wall_s reader_factor`); a change of `FILL_LAW` in the code (its two numbers
    and what it names) adopts it. A build's records keep `est_min` in `plan_row.legs[].list_est_min`
    (and the harness's class-scaled `est_min`): a planning number, in no key or recorded hash. MUMPS
    has no row.
  - `build_library.py` (P10b-2): THE COMMAND, one step a call (below).

THE JULIA ENVIRONMENT (once, in a fresh clone or extract, before any build or test that meshes):
the window mesher's `Project.toml` pins Gmsh exactly (`[compat]` gmsh_jll, Gmsh, OCCT_jll,
JSON), and the library roll builds with ONE Manifest of it: copy that pinned Manifest in at
the git-ignored path `examples/cpw3d_surface/window_validation/Manifest.toml` (sha256
`889d19f9303d687740c8ae093f5e3b18da18910ed7c403470080406d1b4341b1`, the one the library roll's
`BUILD.json` `source.manifest` names and checks), check its sha256, then install exactly it:

    julia --project=examples/cpw3d_surface/window_validation -e 'using Pkg; Pkg.instantiate()'

Without the Manifest, `Pkg.instantiate()` resolves a new one (other versions of the unpinned
packages): never build library entries from such an environment.

THE MESH WORKER'S IMAGE (once an extract, after the Manifest): the project is the package
`DevcutMeshWorker` (`src/DevcutMeshWorker.jl`: `devcut/mesher.jl` and the meshers it includes,
compiled with a workload on a synthetic cut); every model's worker process loads its compiled
code (`devcut/mesher_image.jl`; ready in about 1 s) instead of compiling the mesher afresh:

    julia --project=examples/cpw3d_surface/window_validation -e 'using DevcutMeshWorker'

about 250 s on one core (about 330 s where the depot has none of the project's dependencies
compiled); 41 MB in the depot's `compiled/v1.12/DevcutMeshWorker` (the first entry of
`JULIA_DEPOT_PATH`), once, not a model. `JULIA_DEPOT_PATH`, if set, ends with a colon
(`DEPOT:` or `DEPOT:$HOME/.julia:`): the empty last entry stands for the depots of Julia's own
installation, which hold the standard libraries' compiled code; without it Julia compiles those
libraries again into the first depot (measured: 4 packages compiled there instead of 1). Julia
compiles the image again after any change of its files
or of Julia; without this step the first worker compiles it (the others wait on Julia's lock).
A worker whose image names a file that differs from the disk's is refused (MESHER-IMAGE-STALE).
The image is native code of the processor that compiled it: on another processor Julia compiles
its own, whose meshes are shown equal there before a library is built with them.

BUILDING A LIBRARY ENTRY: THE COMMAND (from `examples/surface_response_library`, the Julia
environment instantiated, `julia` on the path, the lock file's Python with numpy, scipy, shapely).
One model problem goes through the steps below, one call a step; each step prints one line
`<STEP> <OK|NUMBER|REFUSED> <model> <detail>`. NUMBER: the model ends there, its cause in its
records (a result, exit 0; the entry writer stores it NOT-BUILT). REFUSED: an input the step
refuses (exit 2); a step never overwrites its own output: a re-make is a new model directory.
No step calls the cluster: the job driver submits the legs, stores, proves and releases (P10BC-R14).

INPUTS. The chip's thin device mesh (Gmsh 2.2) and its Palace configuration (JSON); the model
problem (version 2, the schema page's A of draft 7b, read strictly, written by the identification;
version 1, the device-cut lane's files, read only under `--test` for the lanes' assets, its key the
file's sha256): `kind`, `R` (um), the frame
inputs `O`, `chord`, the pieces `A`, `B`, `lab` (4 x sheet + kind: 0 SERVED, 1 OWN, 2 GROUND,
3 OTHER; a piece has its metal on its left), `cond`, the claim polylines `S`, the plane `z0`, `own`,
`ground`, the `profile` (another than the recipe's is refused by name); the corner levels to build
(none: r only; `cr2`: r and r/2); the paths where the run reads its meshes, traces and ownership
file. The reference metal is the device's largest connected metal piece (P10BC-R36); conductor
numbers are names only: the groups are numbered from the metal (the schema page's G2).

THE STEPS (`python -m devcut.build_library <step> ...`; DIR the model directory):

    device    --mesh CHIP.msh2 --config CHIP.json --out DEVICE.npz       # once a chip
    mesh      --device DEVICE.npz --problem P.json --model DIR [--levels cr2]
    # (the count, gap and check samples: drawn once a plan directory from the plan alone, `samples` below; a model's
    # extract of them is what --count-sample, --gap-sample and --check-sample read: `prepare` writes it)
    mesh      --device DEVICE.npz --problem P.json --model DIR2 --levels cr2,cr4 --check-sample CHECK.json --first DIR
    # (a sampled model's second build: its first build's r and r / 2 meshes proven equal by sha256, else CHECK-SAMPLE-MESH;
    # CHECK-SAMPLE-FRONT, A STATED LIMIT, where its own check level decided the model's one join way (build.json
    # front_decided_by) and every differing mesh is of a level that way joined again (joined_by_front): the first build
    # is planned and the check is not made;
    # the third level cr4 over the cell cap (G8 alone) not built, CAP, else by its gates: never the model's cause)
    configure --model DIR --problem P.json [--run-dir RUN] [--run-mesh-dir MESHDIR] [--count-sample SAMPLE.json]
    traces    --model DIR
    plan      --model DIR --problem P.json --prefix NAME [--form NONE] [--check-sample CHECK.json [--second DIR2]]
    # (P10BC-R104 (3): with the sample, DIR/check-sample-plan.json: a second build's legs and causes, else NOT SAMPLED;
    # a sampled model whose second mesh step was refused: its first build DIR with --second DIR2, the cause its refusal's
    # word: CHECK-SAMPLE-MESH or CHECK-SAMPLE-FRONT)
      (the job driver solves the legs of DIR/build-list.tsv and gives each its end word)
    entry     --problem P.json --plan-row ROW --legs LEGS --basis DIR/drive/basis.npz --target T
    recheck   --model DIR                                               # after the runs
    table     DIR [DIR ...] [--out MODELS.tsv]

`mesh`: the frame, the cut, the kinds, the mesh, the gates, the one retry, the levels. `configure`:
the drive set (a lift a group but the reference, the one count of wall modes, CHECK, CHECK2) and
every passing leg's Palace configuration. `plan`: the build list (20 columns: the driver's 17 and,
18th, the leg's H1 unknowns at its Order, which the run harness's class plan reads to give the leg
its instance class; the layout column is the builder's own; the 19th, on a count check leg's row
only (empty on the others), the class `r8g.48xlarge:1:192` it must run on, P10BC-R87 (c); the 20th,
`sample` (P10BC-R102, R104 (1)), one word a row: `count` the count check's leg, `gap` the gap check's
leg, `level3` every row of the third corner level's leg (`thick-r4`), `-` the corner levels r and
r / 2; `order` an element-order leg of the check sample (`thick-order3`, `thick-order5`: Order
p - 1 and p + 1 on level r's mesh, the r leg's drive set and traces, no cut-cell key; planned at
their own Order's unknowns, Order 3 by the legs' solver's table, Order 5 by its provisional row on
two nodes at least, to the sizes measured legs held (24,460,933 unknowns on two, 31,871,244 on three); a second build's third level `thick-r4` by the node table alone, P10BC-R117;
a leg no node count holds is not made, SIZE, never a measurement leg); the harness keeps a model with a row not `-` whole) and the entry's name without its serial; one level is served as NONE, two or three by a form limit/ offers
(`--form`). `entry`: the entry writer (`devcut.entry`), one line `ENTRY <STORED|NOT-BUILT|
REFUSED-EXISTS|REFUSED-INPUT> <name> <npz sha256|->`; the target is `<store>/<name>/b<NNNN>`.
With the plan step's check-sample record (P10BC-R104 (3)) the entry's `records/convergence.json`
holds `check_sample`: for a sampled model's second build its third level (read for the product's
own three-level check, `third_level_check`, never a stored level: the stored arrays are its two
levels') and its order legs (per Type the relative change of level r's value against the Order-p
leg, the owned slots summed and per slot); information, no bar; a leg not made or not ended is
named by its cause (SIZE, LEG:<end word>, CAP) and the entry is stored all the same; a model not
sampled: NOT SAMPLED.

THE REBUILD'S PATH: EVERY COMMAND IN ORDER (P10BC-R155 (5); the page a person or the job driver follows; each command
reads only what its row names; `python -m` from `examples/surface_response_library`):

| # | command | reads | writes |
|---|---|---|---|
| 1 | `keys.poolpreflight --set LABEL DIR [--set ...] --out PRE` | each chip's product preflight | PRE: one preflight of the chips + POOL.json |
| 2 | `keys.plan3d --preflight PRE --out D [--store S]` | PRE (a store's seeds) | D: problems/, rows/ (each naming its representative's `owner`), build-list.tsv, plan-record.json, plan-run.json, POOL.json copied |
| 3 | `devcut.build_library device --mesh CHIP.msh2 --config CHIP.json --out DEV.npz` | a chip's thin mesh and configuration | DEV.npz, once a chip |
| 4 | `devcut.build_library samples --plan-dir D --device [LABEL=]DEV [...] [--solver X] [--workers W]` | D; each set's device, bound by its mesh digest | D/samples.json, once: each model's set, class and gap (its cut, no mesh); the count, gap and check samples |
| 5 | `devcut.build_library index-template --out F [--test]` | the code's stamps: the recipe, the profile, limit/, the rule version | F: the store's empty index (the driver's index_template) |
| 6 | `devcut.build_library prepare --plan-dir D --rank K --model-dir M --run-dir S [--solver X] [--fill] [--device-root DIR]` | D: rank K's row, samples.json, the device (with `--device-root`, a plan made on another host: DIR/<the recorded file name>, bound by the sha256 samples.json records; the recorded path is not read) | M (new): the builds, configurations, traces; M/build-list.tsv (21 columns) or M/not-built.tsv (one row); M/prepare.json (its est_min: FILL or UPPER and why) |
| 7 | the job driver | every M's rows; BUILD.json (plan_dir D, index_template F) | the legs' runs; `devcut.build_library entry` a model, into the store |
| 8 | `sections2d.planfile --set LABEL STATIONS RECORD [--set ...] --out PLAN.json [--nproc N]` | each chip's section stations and records | the pooled section plan |
| 9 | `sections2d.buildlist --set ... --plan PLAN.json --out SECTIONS.tsv` | the same sets; the plan | the section list (its entry column names the version) |
| 10 | `sections2d.node_build ROW.json --store S --work W --launcher L --palace P --image NAME:SHA256 --np 4` | one list row | the section's entry in the store |

The defaults are the recipe's (`devcut/recipe.py`): entry version 2, the corner levels `CORNER_LEVELS` (cr2: r and r / 2;
a check-sampled model adds cr4 in M/check-second), the form `LIMIT_FORM` (THEORY), the 3D solver MUMPS (the rebuild's
build image runs STRUMPACK: give `--solver STRUMPACK` to `samples` and to `prepare` alike: another is refused, SOLVER).
`prepare` reads no other model's folder: its rows are a function of D, K and the options, byte for byte at a re-run. Its
last line, exit 0: `PREPARED <model> rows=<n>` or `NOT-BUILT <model> <CAUSE> <DETAIL>` (the closed lists: `prepare
--causes`); a refused input (an existing M, the samples of another plan or solver) exits 2, a fault of the environment
(the mesher gone, a timeout, an exception in a build) exits 3 or 1: never a NOT-BUILT line, never a stored entry.

THE PLAN PHASE'S STEPS (rows 1-4, 8, 9) end with one line a launcher reads, `STEP <name> END rc=<n> done=<k> total=<n>
wall=<s>` (`keys/stepend.py`), after their own line; rc 0 only with their files written whole. `samples --workers W`
makes each model's cut and each forced sample's builds in W worker processes and keeps them by rank: samples.json is the
same for any W. MEMORY (ask by the resident-size sum of the step's processes: the count a launcher's memory watch stops a
job by): samples = a parent of 0.1-0.3 GB + W workers, each holding the devices of every set it has met (the two chips'
1.7 + 2.4 GB at most) and, while a forced build runs, its Julia mesher (1.2-1.7 GB): measured 10.3 GB at W 3 and 22.2 GB
at W 8 on a 49-model slice of the two chips' plan (their whole plan: 22.9 GB at W 8); ask 0.3 + 4.1 W + 1.7 min(W, kinds)
GB. `planfile --nproc N` = the one-process peak P + N spawned workers of w each (the store's pages and trees, no forked
copy): the first chip's whole plan P 5.4 GB, w 1.4 GB: 11.1 GB at N 4, 16.7 GB at N 8. A stopped
`samples` leaves D/samples.json.resume and a stopped `planfile` leaves PLAN.json.resume/: the same command started again
makes only what they lack (a resume record of other inputs or code is refused by name: a person removes it); each is
removed once its file is whole. Both print a progress line every minute on stderr (done of total, rate, expected end; in
the forced pass eta_known, the end of the FITs known so far). A worker that dies (a signal, the memory killer) ends the
step by name within seconds: FAILED WORKER-DIED with the work its record keeps, rc 1 (`keys/workers.py`); a full disk:
FAILED DISK-FULL, rc 2. Each worker leads a process group of its own with the mesher and join processes it starts: the
step's end kills those groups, and a worker ends its group when the step's process ends (a parent-death signal), so no
process of the step outlives it; a stop signal ends a step the same way, with its word and its END line (below). A
SIGCHLD that the step inherits ignored (a launcher's) is set to its default when its workers are made, so that an ended
worker keeps its process id until the step waits for it and the step's end signals only its own. A unit
that hangs hangs its step (no limit a unit, as before): the launcher's own time limit stops it. At W 1 the units run in
the step's own process: a stop ends the mesher it was running before the step ends; a SIGKILL of that process alone
leaves the mesher to end by itself (its input closed); a launcher that kills the step's whole process group, or every
process it started, leaves nothing. A stop that comes once the step's file is renamed is ignored (the step ends as it
would have, rc 0), and so is any stop from the END line to the command's exit: its exit code is its END line's rc (the
step's main called from Python sets the caller's handlers back after END); a step killed between that rename and its
record's removal is ended by the same command again (rc 0,
the record removed, when the record's binding is that command's). What a launcher sees:

| sent to the step | its last lines | exit code |
| --- | --- | --- |
| SIGTERM (a launcher's stop) | `STOPPED SIGTERM`, `END rc=143` | 143 |
| SIGINT (Ctrl-C; a job that ignores SIGINT, as a background job does, keeps ignoring it) | `STOPPED SIGINT`, `END rc=130` | 130 |
| SIGHUP (its terminal closed; under nohup ignored) | `STOPPED SIGHUP`, `END rc=129` | 129 |
| SIGKILL of the step's process | no END line (a step with no END line was killed); its workers end their groups; the record kept: the same command continues; the samples step's scratch folder (samples-<id> under --scratch, default the system's temporary directory) is left: a person removes it (no later start does) | 137 |
| SIGKILL of a worker | `FAILED WORKER-DIED` with the work its record keeps, `END rc=1` | 1 |

After a stop that lands while a worker starts, a traceback of that worker may follow the END line: the END line and
the exit code are the step's result (read the END line by its prefix, not as the output's last line).

THE ENTRY STEP'S TWO JSON FILES (the job driver writes them; until it is installed, write them by
hand from `build-list.tsv` and the harness's run directories: the path with no job driver):

    ROW  {"legs": [{"name": "<leg run name>", "config": "DIR/lib/thick-r/config.json", "level": 0}],
          "limit_form": "NONE", "trace_manifest": "DIR/traces/trace-manifest.tsv", "supersedes": null,
          "rank": 12, "problem": {"readings": [...], "frames": [{"O": [x, y], "M": [[..], [..]]}], "K": 80,
                                "K_cause": "NONE", "K_grow": 0.0}}
    LEGS [{"leg": "<leg run name>", "dir": "<run dir>/fetched", "end_word": "DONE", "node_h": 0.12}]

One ROW leg a build-list row (coarse level first); `rank` and `problem` are the plan's (P6's plan
record: its exact bytes; the readings' digest must be the problem file's `key_digest`, its K record
the problem file's); a `box_of` is refused (BOX: this builder builds no entry for a box); a rank
missing or null is RANK, a boolean or a non-integer FIELD-TYPE. One LEGS
row a solved leg: its fetched directory (the harness's `inputs.json` beside it binds the leg to
the model's mesh, traces and ownership file), its end word (DONE, else NOT-BUILT LEG) and its node-h.
The model folder is bound to its problem (P10BC-R58): the mesh step records the problem file's
sha256 and key digest in `build.json` (`problem_file`), and the writer refuses PROBLEM-MODEL when
the problem given is not that one or a ROW leg's configuration is not of the folder; a folder
meshed before that record is read only under `--test`.
A problem file of version 1 (the lanes') is refused (VERSION) unless `--test`, whose entry is
stamped converted and goes only into a test library (an index with `Test: true`).

RECORDS (in DIR): `device.npz`, `row.json`, `frame.json`, `kinds.json` (the cut); `build.json`
(stamps, recipe, gates, attempts, levels, sizes, every mesh's sha256, a NUMBER's cause, the problem
file's sha256 and key digest);
`mesh/w0000/` (the thick meshes the run reads; the others kept as sha256); `drive/drive.json` and
`drive/basis.npz` (or `drive/refused.json`); `lib/ownership.csv`, `lib/<leg>/config.json`,
`lib/legs.json`; `traces/` with `trace-manifest.tsv`; `build-list.tsv`; `recheck.json`. The stored
entry (entry.json, entry.npz, records/) is the schema page's; the index is the job driver's.

THE NO-HAND TABLE (`table`): the models by the page's kind; how many built with no hand step, how
many of them on the one retry, and every other model by the first step that ended it with its
cause: CUT CONDUCTORS, STAMP PROFILE or GMSH, MESH MESH-GATE <gates>, DRIVE CONDUCTORS:NO-CONTACT
or NO-SHEET-CONTACT, CONFIGURE MESH-GATE:configure:NO-SA, CONFIGURE NOT-BUILT OWNERSHIP. No model
is repaired by hand.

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
