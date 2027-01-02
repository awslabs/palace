<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# Changelog

> Note: *Palace* is under active initial development, pre-v1.0. Functionality and interfaces
> may change rapidly as development progresses.

The format of this changelog is based on
[Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to
[Semantic Versioning](https://semver.org/). Configuration files follow
[Schema Versioning](https://docs.snowplow.io/docs/pipeline-components-and-non-pipeline-components/iglu/common-architecture/schemaver/).

See the [developer notes on schema versioning](https://awslabs.github.io/palace/dev/developer/notes/#Schema-versioning) for how versions are bumped.

## In progress

#### Interface Changes

  - WITH `"StoredModelPlacing": "ByEnergy"`, A ROW PRINTS ITS ESTIMATE ONLY WHERE AT LEAST
    25 EFFECTIVE OWNERS WERE DRAWN ON IT (texts and the statement's fields; no value
    changes): a type's total or a target row reads one of three cases: `none on this row`
    where no owner not placed holds its region (its energy loses exactly 0); `estimate D/U
    +- 5s/U of the row's energy` where n = (D/s)^2, the effective number of sampled owners
    on it, is at least 25: AN ESTIMATE, NOT A BOUND, which can miss where an owner not drawn
    carries a large share of the loss (the 25 is Cochran's rule, n > 25 G1^2, for owners of
    equal corrections drawn at one p; with unequal corrections n counts only the drawn
    owners and does not meet the rule); else `not estimated by the sample` with n (rounded
    down to one decimal), the thin energy not placed as a share of the row's energy and of
    its near-edge energy (at most 1e-4 by the rule), and that the loss is its correction, not
    bounded by it.
    `palace.json`'s `Placing` keeps its keys: `EstimatedBySample` true only for an estimate;
    `Estimate` and `Spread` 0 where none is on the row and null where not estimated. The
    field's log line counts the target rows not estimated. With the key absent or `"All"`
    nothing changes.

  - THE FOURTH SYNC WITH PALACE MAIN (cad0236faf, the merge of PR 1130): what it changes for
    the surface-participation correction. (1) PT-Scotch partitions the meshes (PR 1130): the
    outputs of a run on more than one process move at solver accuracy. (2) A uniform driven
    sweep with several excitations solves the excitations of a frequency before the next one
    (PR 1397): the rows of `surface-participation.csv` and the fields of identification v2
    follow that order, with the same values under the default `"ConductorConsistency":
    {"Exclusion": "PerExcitation"}` (the developer `"Sticky"` exclusion follows the solve
    order). (3) A self-consistent correction of an
    eigenmode problem (parked, `"Developer"`) is refused unless
    `config["Solver"]["Linear"]["DivFreeMaxIts"]` is 0: the divergence-free projection takes
    the mass of the problem (PR 1340), so the corrected solve has none of its own. (4) The
    STRUMPACK patch `strumpack_cholesky_fronts.diff` is re-cut over the selective inversion
    patches of PR 1359 (a front factored by Cholesky is not inverted, as before). Our two
    older tags which upstream now uses read "this branch's schema". SchemaVer 11-0-0
  - KEYS AND HASHES IN THE CSV OUTPUT TABLES WRITTEN AS WORDS: every cell of a key or hash
    column writes a full SHA-256 digest as `sha256:` followed by its 64 hexadecimal digits
    (several keys of one cell joined by `+`, each so; `-`, `MIXED` and the other words as
    before): `key hash` of `surface-response-uncovered-energy-by-key.csv`, `stored key` of
    `surface-response-owners.csv`, `key` of `surface-response-maxwell-runs.csv`, and
    `DeviceKeyHash` / `ServedKeyHash` of `surface-response-impedance-features.csv` and
    `surface-response-impedance-rule-features.csv`. A bare digest can read as a number:
    pandas' `read_csv` crashes on one such as `314e1592...` (digits, `e`, an exponent that
    overflows), quoted or not, and reads others as wrong numbers. Every other output is
    unchanged; `palace.json` and the records keep the bare digests. A reader that joins a
    table's key to them strips the prefix. `scripts/check-csv-text-cells` reports any
    column of a run's CSV tables that mixes numbers and words, holds a word that begins
    like a number (a cell is a number only when it is finite with an exponent of at most
    3 digits), or mixes words with the words pandas reads as missing or non-finite (`nan`,
    `inf`, `NA`, `None`, ...); every line is read, a `#` line too.

  - A DEFAULT CHANGED: `"StoredModelPlacing"` NOW DEFAULTS TO `"ByEnergy"` (IT WAS `"All"`):
    a response-correction block of identification v2 that names no key places its stored
    3D models by the solved field (the rule below), on the electrostatic, eigenmode and
    driven routes alike; `"All"` stays selectable and places every stored model as before.
    A field with fewer than 4,096 3D owners places every one: its values and tables are
    `"All"`'s, with one more log line. Where the rule acts, a run that names no key reads
    its words (the information cells and statements of the rows and types, `palace.json`'s
    `Placing` block, the field's log line), its owners not placed read raw under
    `NOT-PLACED-LOW-ENERGY`, and its corrected values leave out their corrections. Write
    `"StoredModelPlacing": "All"` for the previous behaviour. A run without identification
    v2, and a `PreflightOnly` run, are unchanged. SchemaVer 10-0-0

  - THE STORED 3D MODELS OF IDENTIFICATION v2 PLACED BY THE SOLVED FIELD, ASKED BY THE KEY:
    with `"StoredModelPlacing": "ByEnergy"`, after the solve, each field (each source) keeps
    the 3D owners holding the largest shares of its own thin near-edge energy until those
    left out hold at most 1e-4 of each type's and each box's, and places a hashed sample of
    the rest drawn by size; an owner neither kept nor sampled reads raw under
    `NOT-PLACED-LOW-ENERGY` (counted in `ByCause`, `RawByWord` and the coverage share). Each
    field prints, per type and target row, the sample's estimate of what the owners not
    placed would have added, `D +- 5 s` (`palace.json` `Placing`; the `information` of
    `surface-participation.csv`; the log); a row where an owner not placed holds its region
    and no sampled owner has a term prints that it is not estimated by the sample and its
    thin share not placed. A field with fewer than 4,096 3D owners places every one. The new
    key `"StoredModelPlacing"` of the response-correction block: `"All"` (the default until
    schema version 10-0-0, see A DEFAULT CHANGED above; every stored model placed, as
    before) or `"ByEnergy"` (the rule above). SchemaVer 9-1-0

  - THE DRIVEN POINTS IDENTIFICATION v2 CORRECTS, BY NAME: the new key
    `"CorrectedFrequencies"` of `Solver.SurfaceResponseCorrection` lists the sample
    frequencies (GHz) of a driven sweep corrected after the solve, matched as
    `Solver.Driven.Save` is (of an adaptive sweep, its post-processed points); absent,
    every post-processed point is corrected, as before. A point not named is not served:
    its rows of `surface-participation.csv` keep their raw `p` and `Q` and read NaN in
    their corrected columns, with the reason
    `frequency not corrected (CorrectedFrequencies)` and the summary `DO-NOT-USE`;
    `palace.json`'s `V2Serving` counts them (`NotCorrected`) and lists each in `Fields`
    with `Corrected: false`; the log names them. A named point's outputs are those of a
    run that corrects every point. Refused by name on an eigenmode or boundary-mode run,
    in the electrostatic block, and at load where the run holds no new route; on an
    electrostatic, magnetostatic or transient run the whole `SurfaceResponseCorrection`
    block is refused already, and an empty list by the configuration schema.
    SchemaVer 9-2-0

  - THE WORDS OF A ROW WHERE `"StoredModelPlacing": "ByEnergy"` ACTED (texts; no number
    changes): a row's information in `surface-participation.csv` reads
    `3D models not placed: estimate D/U +- 5s/U of the row's energy` (U the row's
    corrected energy), and a row not estimated by the sample gives its thin energy not
    placed as a share of the row's energy; the docs say that the row's participation over
    E_cons also moves by E_cons's own share, which no line estimates, and which records of
    `surface-response-owners.csv` are served and how they sum to a corrected Type total.
    A driven sweep's post-processed point whose frequency is not the sample of the index
    it hands the choice of `"CorrectedFrequencies"` stops by name on every rank; the key's
    refusal at load where the run holds no new route is named in every rank's stop.
  - WITH `"StoredModelPlacing": "ByEnergy"` EVERY TARGET ROW IS COVERED AS A TOTAL IS
    (values change only where the rule acts; `"All"` and the key absent unchanged): a
    field also keeps, for each unboxed target entry, the owners holding most of the row's
    own thin near-edge energy until those left out hold at most 1e-4 of it (no count), so
    that a small feature whose owners hold a few millionths of their type's energy is no
    longer left to the sample; every owner booked before is booked, the sample drawn as
    before over the owners the types' and the boxes' lines leave. The field's log line
    reads `the target entries' own lines keep N owners, M of them beyond the Types' and the
    boxes' lines` (it read `would keep N owners, M of them not placed`).

  - THE CHOLESKY FRONTS OF STRUMPACK, CHOSEN BY THE PROBLEM TYPE (rulings CF-R1, CF-R2,
    CF-R11): for the symmetric positive definite matrix of an electrostatic or transient
    problem, STRUMPACK factors its dense fronts by Cholesky (`F11 = L L^H`, one triangular
    solve and a symmetric update: about half the operations of LU) and stores L once (no
    `F12`, no pivots); its matrix equilibration, which would make the matrix unsymmetric, is
    skipped. There is no key: as for its selective inversion, the problem type decides, when
    no `"STRUMPACKCompressionType"` is set and STRUMPACK is a CPU build with the patch. The
    other problem types keep the LU fronts: the curl-curl matrix of a magnetostatic problem
    is only semi-definite, and the shifted preconditioner matrix of an eigenmode or driven
    problem gains nothing. A front whose pivot block is not positive definite is factored by
    LU (the answer stays right) and the log says how many; with `"Verbose"` 2 or more it
    also says when every front was factored by Cholesky. Electrostatic results with
    STRUMPACK, and transient results with the fixed-step integrators, move at round-off;
    with the adaptive integrators (ARKODE, CVODE) the step control amplifies the round-off
    change and transient results move within the integrator's tolerance (up to 3e-4 of a
    table's largest entry, the step count by under one percent), as they already do between
    one and two processes with LU. STRUMPACK may be built with or without OpenMP (the
    patch gives its OpenMP triangular solves the transposed cases that the Cholesky fronts
    use, in tasks). A new STRUMPACK patch of the superbuild and the Spack package
    (`strumpack_cholesky_fronts.diff`). The key `"Solver"`/`"Linear"`/`"STRUMPACKCholesky"`
    of SchemaVer 8-6-0 is removed. SchemaVer 9-0-0

  - THE BLOCK SOLVE OF THE ELECTROSTATIC SOURCES (ruling AC-R1, AC-R2): a new key
    `"Solver"`/`"Electrostatic"`/`"BlockSolveSize"` (absent or 0 by default: without it no
    new code runs and every output is unchanged). With n > 0, the first source is solved as
    before; then the right-hand sides of n sources at a time are solved by one application
    of the sparse direct solver (`drivers/electrostaticblocksolve.hpp`), and each source's
    block solution is the initial guess of its own Krylov solve: FGMRES tests it with one
    operator application (0 iterations when it holds) and iterates on when it does not, so
    every source keeps its own solve, count and printed lines; the log gains one line a
    block. Values move at round-off. Requires STRUMPACK or MUMPS (SuperLU is refused: MFEM's
    solver keeps the number of right-hand sides of its first solve), `"MGMaxLevels"` 1, `"KSPType"` FGMRES (or GMRES with `"PCSide"` Right) and `"InitialGuess"` true;
    refused with a `"ResponseArchive"` mode and with a `"ResponseCorrection"`.
    SchemaVer 8-5-0
  - THE TENTH SYNC WITH PALACE MAIN (438d6e65f3, the merge of #1308; decision 2544): upstream's
    plane-wave excitations (#1212), eigenmode Im{f} and Q from the energy balance (#1320), the
    MinQ search limit and the eigen AMR tolerances (#1205), MFEM's conformal tet marking
    (#1232), STRUMPACK selective inversion in the non-driven coarse solvers (#1300), the GMRES
    orthogonalization "Default" (#1246), and anchors and a saved basis for adaptive sweeps
    (#1157, #1294) join the product. NEW REFUSAL: a plane wave (`Domains.PlaneWave`) is
    refused at load with the correction or its interface keys, as a PML is. Our corrected
    eigenproblem keeps the eigenvalue's Im{f} and Q, and takes the grown subspace and its
    tolerance of #1205 as the raw solve does.
    SchemaVer 8-4-0
  - THE CUT-CELL MATRIX OF THE ENERGY-CONSISTENT TOTAL (ruling P7-R55, decision 2525; part
    A): a new key `"Solver"`/`"Electrostatic"`/`"CellMatrix"` (absent by default: without
    it no new code runs and every output is unchanged) writes, beside
    `domain-response-matrix.csv`, for each owned slot at the cut-cell rule's levels 2 and 3,
    `cell-response-matrix.csv` (one half of the integral over the cell of eps grad phi_i .
    grad phi_j over every prescribed-potential source) and `cell-volume.csv` (the cell's
    meshed volume, or area in 2D, and centroid). The cell of a slot: the points within the
    radius of the Signature rows of an ownership group (3D) or of inline point `"Sites"`
    (2D) whose nearest segment belongs to the slot. The rule
    (`palace/models/cutcellrule.hpp`, one routine for the builders' legs and, later, the
    device run): red sub-elements (the octahedron split along its shortest diagonal, ties by
    coordinates), the field's order-(2p - 2) rule on each, the indicator at the rule's
    points, sub-elements proved inside or outside by the distance's Lipschitz bound taken
    whole (a curved element's radius bounded by the Bernstein form of its Jacobian).
    Requires `"ResponseMatrix"`; refused in a response-archive mode, for a group with
    Boundary rows, and for a 2D site with no boundary node within 1e-9 of the radius.
    SchemaVer 8-3-0
  - THE CUT-CELL MATRIX IN AN AXISYMMETRIC RUN (ruling P7-R62; part A2): with
    `"Model"`/`"Axisymmetric"` every point of the cut-cell rule carries the revolution
    measure 2 pi r, as Palace's own domain integrals, in the builders' output and in the
    device-side energies: `cell-response-matrix.csv` is then in J of the whole revolution
    (the cell holding the whole mesh gives `domain-response-matrix.csv`), `cell-volume.csv`
    holds the revolved cell's volume (m^3) and its mean (r, z). Planar 2D and 3D runs are
    unchanged.
  - A CURVED MESH UNDER ADAPTIVE ROUNDS IS NAMED AT LOAD (spec S1.76, decision 2426 (b)):
    when the mesh geometry is curved (nodes of order 2 or higher, `"Model"`/
    `"RemoveCurvature"` not set), the surface-response correction of an electrostatic,
    eigenmode or driven problem is configured and `"Refinement"`/`"MaxIts"` is above 0,
    every run that loads the mesh (the solve, `"PreflightOnly"` and
    `--surface-response-preflight`, `--mesh-statistics`) prints three lines once on the root
    after the mesh block: the rounds put new nodes on the curved metal edges, away from the
    edges the correction identified on the first mesh, so the corrected participations can
    change between rounds for that reason alone; set `"RemoveCurvature": true` or refine
    the starting mesh instead. A `"BoundaryMode"` problem (its correction identifies each
    round's mesh again) prints no line. A log line only: no output file, `palace.json` key,
    schema change, stop or value changes; the developer switch `"IdentificationV2"` plays
    no part. New: `SurfaceResponseCurvedMeshLine` in `palace/driver.hpp`, tested in
    `test/unit/test-driver.cpp`.

  - THE REMEDY OF ROW (b) AT LOAD NAMES THE CASE OF A MATERIAL THAT IS NEITHER (the closing
    check of the words lane, MINOR-1): when the load check stops a run because no configured
    material can be the library's substrate and it names a material that is neither vacuum
    nor the substrate (vacuum beside 3.9 against an 11.45 library, say), the `-> STOP` line
    now reads the remedy of that case (`if it is the air, set its permittivity to exactly
    1.0; if it is a dielectric, use a library made for it`) instead of `set each entry above
    to the library's value, ...`, which, followed literally, turned a real dielectric into
    the substrate. Row (b) with vacuum only and every other row keep their words.

  - IDENTIFICATION v2 STARTS BEHIND ONE DEVELOPER SWITCH: a response-correction block
    accepts `"IdentificationV2": true` together with `"Developer": true` (refused by name
    without it; default `false`). No stage of the new geometry identification exists yet:
    with the switch on, each three-dimensional identification pass prints one line
    `IDENTIFICATION v2: ...` (an in-memory adaptive run passes the seam once, on the
    starting mesh) and the identification of record runs unchanged, so every
    output, `palace.json` and the `DEVELOPER OPTIONS` line included, is the one with it off;
    the resolved configuration echoes the key only where it is given. For a designer
    nothing changes. New for developers: `palace/utils/npyarray.hpp` reads and writes NumPy
    `.npy` / `.npz` files bit for bit (the test bridge of the new identification), and
    `scripts/check-identificationv2-switch` checks that the switch is read in one place and
    that its seam sits just before the identification of record.
    SchemaVer 8-2-0
  - IDENTIFICATION v2, PACKAGE P1 (in progress; decision 2443), behind the same switch:
    THE EXACT NODE FILTER of the metal-edge chains (`identv2::KeptNodes`,
    `palace/models/identificationv2filter.cpp`), compiled with floating-point contraction
    off for its unit alone and checked bit for bit by a unit case; and THE ARRAY CORE of the
    edge stage (`identv2::ClassifyBoundaryTriangles`, `identificationv2edges.cpp`, the same
    option): the weld, the merge, the common subdivision and the edge classes of the
    boundary triangles, with positions as the only order. With the switch on, THE ROOT
    ASSEMBLY runs at each three-dimensional identification pass
    (`identificationv2mesh.cpp`): every rank sends its boundary triangles and its untagged
    material-interface faces to the root, which classifies the edges of the whole mesh and
    prints five `IDENTIFICATION v2:` lines (the gathered triangles and bytes, the root's
    current memory before the stage and the process high-water mark of its memory before
    and after it, named so in the line and in `stage.json`, the tolerance, the sub-edges by
    class) and THE CHAIN BUILDER's line
    (`identificationv2chains.cpp`, contraction off: whole chains of the S and P edges, ends
    at contacts and junctions, loops with a provisional start, every chain through the exact
    filter with its fixed nodes), THE PERIMETER TABLE (lengths by class in mesh units) and
    THE TWO LOAD-TIME LINES of the new identification (the mesh file's coordinate quantum
    against the filter's tolerance; the chain nodes within a factor 4 of it); nothing else is
    changed by it. The mesh load keeps two numbers of the file's coordinates for it in every
    run, with no output. FOUR NAMED STOPS with the switch on: a periodic mesh (its nodes a
    discontinuous space) and a mesh whose metal, port or truncation boundary holds
    quadrilateral faces are refused (`IDENTIFICATION v2 REFUSED`; the identification of
    record serves them with the switch off), and the run stops by name
    where the crack displacement reaches a quarter of the new identification's weld
    tolerance or where a chain's metal side flips at a node the filter removes; the line
    printed with the switch on now ends `a named stop of version 2 ends the run`, and the
    schema's description of the switch and the developer roadmap page describe the stage,
    its dump and its named stops. THE DUMP FOR
    THE TEST BRIDGE: with the switch on the root writes each pass's chains, kept nodes,
    classified edges and the records of the UNDECIDED edges as NumPy files, with the
    perimeter table and the load-time lines as JSON, under
    `postpro/diagnostics/identification-v2/iteration<k>/` (developer only; the scripts that
    compare such dumps and renumber a mesh are in `test/identificationv2/battery/`). With
    the switch off nothing of it runs and every output is unchanged. The metal attribute set of
    the metal-edge extraction is now one function, `MetalBoundaryConditionsByAttribute`
    (unchanged). For a designer nothing changes.
  - IDENTIFICATION v2, PACKAGE P7 (the application of stored responses; in progress; decision
    2478): THE SURFACE-RESPONSE POINT LOCATOR MOVED, with no change of behaviour, out of
    `surfaceresponseoperator.cpp` into `palace/models/surfaceresponselocator.hpp` /
    `.cpp` (`ElementBox`, `ElementPointLocator`, `DistributedPointLocator`, their exchange
    helpers and `ResolveMaxwellLineCoverage`; the class bodies stay inline in the header,
    as the operator's unit compiled them before), so that the new identification's
    application can locate its walls with them; a unit case checks the moved classes and
    `LocateDistributedPoints` / `FindMaxwellSegmentIntersections` against answers recorded
    before the move, bit for bit. Every output is unchanged. THE ARRAY CORE of the application
    (`palace/models/identificationv2application.hpp` / `.cpp`, standard C++ only, compiled
    with contraction off as P1's array units; reached by unit tests only): a stored entry as
    arrays (a window's or corner cut's wall triangles, or a section's closed polyline; its
    contact groups, drive rows and responses), the at-load checks (a refused entry is named,
    reason STAMP), the gauge's mass products, the L2 projection of a wall load with the
    contacts at their conductors' potentials in the reference conductor's gauge (the reference
    and lift parts subtracted at the vertices; no mass inverse), the energies
    per owned slot, and a corner member's sub-slots (their cover chained along the member's
    stretch by geometry, no stored order read; reason SLOTS when more than 2 t of the stretch
    is uncovered or a sub-slot reaches more than 2 t beyond an end); its test reads three stored entries of end-to-end round 6 (`test/data/identificationv2/p7/`).
  - IDENTIFICATION v2, PACKAGE P7, THE MAXWELL PART (in progress; decision 2487, rulings
    P7M-R1..R12): THE ARRAY CORE OF THE MAXWELL FEED (`palace/models/identificationv2maxwell.hpp`
    / `.cpp`, standard C++ only, compiled with contraction off; reached by unit tests only:
    every output is unchanged): at load, a stored wall's edges and edge owners, the
    closed-form Whitney edge mass (its gradients by cross products: accurate on thin
    triangles), its components with one root each, the sheet contacts by
    the stored sheet flag, the normal segments of a far-face-only conductor, and the wall
    stiffness factored once (an envelope Cholesky in a reverse Cuthill-McKee order); an
    entry with a component that holds no sheet contact, or one not anchored by the
    order-free rule (a sheet contact of the reference conductor, or of a conductor that has
    one on a component holding the reference conductor's; far-face contacts anchor nothing
    until measured: one named constant), or a wall that is not a surface (a duplicated
    triangle, an edge held by three triangles, a vertex in no triangle), is refused (reason
    STAMP); per field, both parts,
    the edge integrals summed from
    their partials in an order that does not depend on their arrival, the least-squares
    potential, the conductor potentials, the spread, the residual, the closure, the
    imaginary share and the consistency reading and spreads over the field's largest
    conductor potential difference (information: nothing acts on it here; none when that
    difference is 0). THE MEDIAN FORM's array
    part (ruling P7M-R1): the 7-point rule's points on each stored triangle's medians, their
    two stations, the weights made at load, a triangle's three complex loads from the field's
    integrals along its medians, the owner's load for the electrostatic core's projection
    (with the contacts at the conductor potentials) and the energies of both parts; on a
    gradient it equals the electrostatic 7-point form.
  - IDENTIFICATION v2, PACKAGE P7, THE STORE READER (commit p7-3; ruling P7-R3; the shared
    schema page of record, draft 6b, decision 2488; reached by unit tests only): the index
    `process-library.json` (Version 4, the Test flag) and per build `entry.json` and
    `entry.npz` in `palace/models/identificationv2field.hpp` / `.cpp`, every check of the
    page's section R in its order, each refusal by the page's name, then the array core's
    at-load checks (which now name their failed check); records are never opened. A wall
    component with no sheet contact is refused at load for every kind of run, one that no sheet
    contact anchors (of group 0, or of a group with a sheet contact beside one of group 0) for a
    Maxwell field only (rulings P7-R30, P7-R31, SCH-R29). `palace::npy` gains
    `ReadNpzMembers`, `ParseNpyHeader`, `Int32Values` and `UInt8Values`, and its reading
    throws `std::runtime_error` in every build. THE BINARY64 DEVELOPER DUMP per owner and
    field. Its test reads a test library of six builds (`test/data/identificationv2/p7/store/`).
  - IDENTIFICATION v2, PACKAGE P7, THE MESH SIDE (commit p7-4a; design note 19.2-19.9; reached
    by unit tests only): placements from a developer list; the owner blocks cut by the stored
    triangle count alone; the entries a rank holds, read once; the placed walls' vertices
    located in the device mesh, a vertex in no cell served within DELTA_OUT = 0.01 R by the
    nearest boundary face's cell (a property of the mesh, not of the partition), else the
    placement to the fallback (DRIVE); the device fields at the vertices returned to the owner
    rank by key; each stored group's potential read by position at its placed sheet contacts
    (rulings P7-R33, P7-R35), the entry CONDUCTORS above the 2 % spread; the owners' dump
    records gathered on the root (`identificationv2placement.cpp`, compiled as the operator's
    unit). Its tests (T-RANK (a), (c)) run at every rank count, partition and a renumbered mesh.
  - IDENTIFICATION v2, PACKAGE P7, THE RULED PROJECTION FORM (commit p7-4b; rulings P7-R11,
    P7-R12; design note 19.4, 19.8, 19.9; reached by unit tests only): the device field
    projected onto a placed stored wall by one 7-point rule a stored triangle (the Maxwell
    core's constants), each rule point held by exactly one device cell: the decision point
    x + 2 tau n (tau = 1e-5 R) tested against each cell's faces by an exact orientation on a
    2^-40 lattice in 128-bit integers, a tie decided by the symbolically perturbed point (n,
    e1, e2), a nonconforming slave face read on its master's plane; the triangles walked from
    their vertices' cells off a crack (a triangle lying in a crack from its centroid) through
    conforming, ghost and nonconforming master / slave faces, never across a crack or the
    domain's wall; a point in no cell evaluated by the nearest boundary cell within DELTA_OUT,
    beyond a Natural truncation plane at its mirror image, else counted to DRIVE; one partial
    a triangle and rank to the owner (its points' loads when it holds part of the triangle),
    every point's load added in rule order: b in the vertex form of the array core,
    bit-equal at every rank count given the same point values
    (`identificationv2walk.cpp` contraction off; `identificationv2walkmesh.cpp` compiled as the
    operator's unit). Its tests (T-QUAD (q1)-(q5), T-RANK (c), the mirror) run at every rank
    count, partition and a renumbered mesh. Every vertex the walk reads (its cells, its crack
    test, the extended reference) comes from the mesh's nodes where it has Nodes, as the
    meshes Palace loads do (a local vertex by `mesh::GetVertexCoordinates`, a face-neighbour
    cell's corners from the Nodes' exchanged face-neighbour data; ruling P7-R47): the same
    bits on every rank; a walked item keeps neither its geometry nor a nearest-face record
    (only a point beyond a boundary face has one) and is freed once its results are taken;
    the tests run also on meshes with Nodes and after a parallel nonconforming refinement.
    A mesh with discontinuous (periodic) Nodes stops the extended reference by name; a
    placement read through a reflected reading frame is tested (ruling P7-R58).
  - IDENTIFICATION v2, PACKAGE P7, THE SECTIONS AT THEIR STATIONS (commit p7-5; design note
    7.1, 7.3, 7.4, 7.5, 19.6; rulings P7-R4, P7-R5, P7-R33, P7-R58; reached by unit tests
    only): a section owner's stretch of a developer list (its build, the device's edge
    polyline and its span, the metal and substrate sides, each stored group's reading points)
    cut at the current mesh's nodes on it (read from the nodes), p + 1 Gauss-Legendre
    stations on each sub-interval and p + 2 beside as the quadrature indicator; at each
    station the stored 2D wall placed in the plane normal to the edge and cut into straight
    sub-segments at its turns and contact-run ends; each sub-segment walked through the
    device cells (the walk's mesh tables, moved unchanged into
    `identificationv2walkmeshtables.hpp`) and clipped exactly on the walk's lattice (one
    crossing value for the two cells of a face, a slave face on its master's plane, ties by
    the perturbed sign); the field read at p + 1 points a piece and interpolated to the
    Gauss points of every wall segment's part (exact for affine cells); the K-vector by the
    array core's projection, the groups' potentials by position; the owner's station sums
    over the stations not clipped (a station whose wall leaves the device by more than
    DELTA_OUT is CLIPPED, counted, left out: ruling BR-R1 (2a)); a binary64 dump. Bit-equal
    at every rank count and partition, with and without Nodes (`identificationv2stations.cpp`
    contraction off; `identificationv2stationwalk.cpp` compiled as the walk's unit). Its
    fixtures are two synthetic section entries made by the section builder of this tree
    (`test/identificationv2/p7s/make_sections.py`).
  - IDENTIFICATION v2, PACKAGE P7, THE STORE READER FOR THE LOOKUP (ruling P6-R24 (a), (c);
    reached by unit tests only): a JSON-only read of a build (`StoreReadOptions::json_only`: the
    schema page's R1, R2 and R10, no archive opened) and a candidate's sheet-contact rows
    (`ReadSheetContacts`: index, x y z in the build frame and group of each SHEET contact, after
    the page's R3 to R5 on its archive).
  - IDENTIFICATION v2, PACKAGE P7, THE READER ON THE SCHEMA PAGE OF RECORD (commit p7-4d;
    draft 7c2, decision 2509; rulings P7-R38, SCH-R40, SCH-R48; reached by unit tests only):
    the entry's rank (both families, null for an entry built for a box), substrate side,
    problem record and its frames, the K record's domain, K-RECORD, a BUILT section's
    convergence record, the NOT-BUILT forms of SCH-R45 (no box, no level, the slots from
    `entry.json` alone) and OWNERSHIP; the cross terms `QX` (read, not used), a section's `C`
    and `QC` (its CHECK), the moments of an OBLIQUE section entry built for a box (SYMMETRY);
    TOPOLOGY; a group with far-face contacts only; BOX and RANK (R11, also in the JSON-only
    read); the index's ranks by key. The product computes no key digest (SCH-R31). The test
    stores are written by the page's reference tool (`test/identificationv2/p7store/`). The
    placement (page H2): each owner's candidates in rank, the first BUILT one read whole and
    not refused serving (a refused candidate passed over: P7-R36; none: NOT-BUILT or STAMP);
    the frame composed from the reading pair (M_p = M_r^T M_m, O_p = O_m - O_r M_p), the
    mirror in z by the two substrate sides, a normal carried as a vector. `palace::npy` gains
    `ReadNpzMemberHeader` (one stored member's NPY header from the ZIP end record, the central
    directory and its local header alone): an owner block's work reads T's headers only, not
    every used archive whole (on 200 archives of 3.4 MB: 4.3 s to 0.005 s).
    Its fix round (rulings P7-R45, P7-R46, P7-R50): both archive reads compare a member's local
    header (its signature and name) with its central-directory entry (a disagreement: CRC, as
    the reference tool); a candidate built for a box, or a row that is not its key's served
    build, is passed over by name; ranks and reading indices are 64-bit integers (beyond:
    FIELD-TYPE); the second pass reads a boundary face's vertices from the mesh nodes.
  - IDENTIFICATION v2, PACKAGE P7, THE READER'S VERSION-2 READ (commit p7-8b; schema page 7e
    of record, F8 and R12; rulings P7-R63, P7-R64; reached by unit tests only): a version-2
    entry's cell stamp (strict; FIELD-TYPE), its cell arrays (`D`, `DC`, `DX`, `DB`, `VC`, `VR`,
    `VM`, `MR` per owned sub-slot, `EC`, a section box entry's `DM0`, `DM1`: the member set and
    shapes of R3) and the check R12 in the page's fixed order (G-CELL, IDENTITY, PSD, SHARE,
    LEVEL, CELL): the cell form's state D-READ, D-ABSENT or D-REFUSED with one cause, never a
    refusal of the entry (its surface responses read as before); `StoredBuild::cell` hands
    the arrays on in D-READ only (`identificationv2cellread.hpp`). A 3D entry flagged
    JUNCTION-GAP is read and the flag handed on (`StoredBuild::junction_gap`; before:
    FIELD-TYPE). THE ONE OTHER VERSION-1 OUTCOME THAT MOVES (draft 7d, SCH-R51 (6)): X1's empty
    form (no box) holding a level is refused LEVELS (before: read).
  - IDENTIFICATION v2, PACKAGE P2 (in progress; decisions 2474, 2477), its shared first
    part, on no path yet: THE GUARD of the class statement (`identificationv2guard.cpp`:
    round 19h's rule of a decision, a per-site guard raised by first-order factors carried
    through the statement, `identificationv2firstorder.cpp`), its shared kernels
    (`identificationv2kernels.cpp`, with the plane and layer rules of a chain and the layers
    a chain off the planes meets), the
    constants as one table (`identificationv2statementconstants.hpp`) and one generated
    site table per pinned file (`identificationv2sites*.hpp`, written by
    `test/identificationv2/statement/gen_sites.py`; `scripts/check-identificationv2-sites`
    checks that each decision sits in one place). These units are compiled with
    floating-point contraction off and checked bit for bit by a unit case. The types that
    cross between the statement's two stages and to the value-provider map are declared
    (`identificationv2statement.hpp`, `identificationv2fold.hpp`), and P1's edge stage keeps
    the triangles the fold decision floods (switch on only). The statement's dump layout
    (`identificationv2statementdump.cpp`), a developer bridge for the suite
    (`test/identificationv2/statement/bridge.cpp`, not installed), the test-only exchange of
    the statement's structs with NumPy arrays and the tools that dump the pinned file's
    per-chain readings are in place. The shared sums start from numpy's identity 0.0 and
    their numpy order is numpy's sum over all values; the maximum and minimum of two values
    follow numpy's signed zeros; each is checked against numpy's own results over sizes.
    Nothing calls them yet: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P2, STAGE A OF THE CLASS STATEMENT (in progress; on no path
    yet): the reading polyline of a chain (`identificationv2polyline.cpp`: the collapse of a
    run of short chords, a collapsed 180-degree turn read on the side of its raw turning as
    round 19h rules, the fold flag S-FOLD, the straight-run grid, the MC1 record) and its
    reading (`identificationv2reading.cpp`: vertices, the 20-40-degree node groups, the
    curve reading, the concentration's cores and runs, S-JOIN; `StageA`), the pinned file's
    (`classify_r10a_h.py`) one for one, every decision through the guard with its
    first-order factor. Nothing calls them yet: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P2, STAGE B OF THE CLASS STATEMENT (worker B): from stage A's
    reading atoms to the per-chain interface P3 reads and the reading
    at points, as round 19h's pinned file computes them (`identificationv2members.cpp`,
    `-cells.cpp`, `-windows.cpp`, `-read.cpp`, with stage B's own internal header
    `identificationv2stageb.hpp`): the sub-clusters and their keys, the compound pass, the
    closing rule, the merge band, the owned extents, the cells, the section density, the
    members' templates and reasons, the loop window and `read()`, every decision through
    the guard with its first-order factor. Fed the pinned file's own stage-A arrays through
    the developer bridge it equals the file's per-chain readings and the statement's
    per-point goldens. `Read` refuses a guard of another domain than the classification's.
    With the developer switch `"IdentificationV2"` on, the statement now runs after P1's edge
    stage on the root (`identificationv2statementstage.cpp`: the chains read at 1.9 / R in
    their planes, their context within D R + gL) and writes its dump beside P1's
    (`identificationv2statementdump.cpp`), with one named stop, a library radius other than
    1.9 um (P1's files of the pass are written before it); a chain off the z planes is read
    in its own plane's frame (the fold page's
    `FrameOffZPlane`), its context the kept nodes of the layers it meets. The chains read
    with the metal on their right are counted in the stage's console block and
    in `stage.json` (`StatementChainsMetalOnRight`). The fold decision runs first (the next
    entry's `DecideFolds`, in place on the root's classification once P1's files are made,
    then `RebuildChainsAfterFolds`): the statement reads the chains after it; the fold's
    per-edge readings, with their kind and class after, join the dump, and its perimeter
    table after the fold is `fold_perimeter.json`, in the form of P1's `perimeter.json`
    with the rows F and F_box; `stage.json` gains `FoldSeconds`, the fold's edge counts
    and that file's sha256. With the switch off every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P2, THE FOLD DECISION (worker A):
    `DecideFolds` reads every UNDECIDED edge (on the metal triangles) and every
    DIEL-UNDECIDED edge (on the interface surface) SMOOTH or a fold by the class statement on
    its normal section, as version 2.1 of the fold-pin lane's page pins it (the flood and
    the cut on P1's common subdivision, the fan at a node on the plane, the straightest
    continuation at a branching point with ties walked, the frame and the sense by the
    guard); the classes after (a facet edge, F, F_box, DIEL) and the perimeter;
    `RebuildChainsAfterFolds`; the frame of a chain off the z planes
    (`identificationv2foldframe.hpp`); the fold's own site table, generated from the pinned
    file. The seam calls them with the developer switch on (the entry above); with it off
    every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3 (in progress; decisions 2474, 2477), the value-provider
    map's arm table, on no path yet: the rule lane's measured arm table (`arms_r18.json`)
    is a repository file (`palace/models/identificationv2_arms_r18.json`) embedded at build
    byte for byte (`cmake/EmbedIdentificationV2Arms.cmake`) and read into a typed table
    (`identificationv2armtable.cpp`): the classes with their effective arms and tails, the
    facing domain, the brackets, window classes, class edges and the mesh-dependent region,
    as the pinned provider file reads them. Its sha256 is checked against the statement's
    at first use (a named stop), and a table holding a rule that is not ported is refused by
    name. Nothing calls it yet: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's arms, cut, pieces and read, on no
    path yet (`identificationv2arms.cpp`, `identificationv2provider.cpp`): the class of a
    vertex or fillet, a member's arms and tails, the proportional cut between neighbours,
    the loop model, the pieces of a chain and, per point, its provider, the provider's
    corner, the pieces holding it, the own tail and the unmeasured arm, as the pinned
    provider file computes them, every decision through the guard at its generated site
    (`identificationv2sitesprovider.hpp`). The statement's three calls reach the map through
    one interface. Nothing calls it yet: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's risks, variants and bands, on
    no path yet: a member's flip risks, the arms another mesh may give it, a merge pair's
    union, the envelope (the longest variant arm provides), and the provider bands of a
    merge pair, of a free concentration or vertex source where a member may appear, and of
    the variants, with their sources, as the pinned provider file computes them (its builtin
    sum and its iteration of a set of members as CPython takes them). Nothing calls it yet:
    every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's context read, on no path yet:
    the corner rows of a layer's chains on a grid, the context flag of a section point
    facing another conductor's corner with its class, the facing model's provision inside
    its proven domain, and the band where that provision moves (moved gaps and reaches, the
    tangent turned, the uncertain corners, the domain's edge), as the pinned provider file
    reads them; the grid compares only the corners that can flag a point. Nothing calls it
    yet: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's offsets, mesh-dependent flag
    and needle check, on no path yet: the own-section stretch beside a corner that faces
    another conductor's corner is flagged and not served by the facing model, a member in
    the table's mesh-dependent region is flagged and banded, and an input chain that turns
    back on itself at a node is named for a stop, as the pinned provider file reads them;
    only the corners that can pass the offset test are compared. Nothing calls it yet:
    every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's spans, point status and
    layers, on no path yet: the span each member provides beyond its corner, the status
    letter of every point (plain, proven, bracketed, not yet proven, flagged, window) as
    the proof programme's tools label it, and the map read per metal sheet of a flip chip:
    a corner on the other sheet is not read, and a chain that leaves its sheet reads the
    sheets it meets. Nothing calls it yet: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's tests check the error factor
    that widens each guarded decision: the guard's test record (shared commit S6) carries
    each call's factor and compared value, and at every factor-taking place the map's
    calls equal the pinned file's bit for bit. Tests only: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's tests gain a canary of three
    chains that a build with contracted floating-point arithmetic breaks, and a whole chip
    is compared with its metal sheets found by the product's own layer rule from the
    chains' nodes. Tests only: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's tests reach the four
    factor-taking decisions that no shipped table reaches (the mesh-dependent flag's single
    form, a facing domain of a rounded corner) by hand tables at their raised bounds, with
    the pinned file's answers. Tests only: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's everyday tests gain two chains
    of the bd set that meet the six factor-taking decisions only the full sets met before,
    and a chip's metal sheets are compared as a partition of its chains, also for the chains
    in a permuted order. Tests only: every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map runs at the seam behind the
    developer switch `"IdentificationV2"`: after the class statement, on the root, it maps
    every chain the statement read (in its metal sheet, with the statement's own functions
    and frames), prints three lines and writes its 37 named files beside the statement's.
    A chain that turns back on itself, and the fold page's own form checks, stop the run
    by name on every process after the edge stage's files. With the switch off nothing
    changes.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's everyday tests run the seam's
    own stage (the statement's own functions, its sheets, its dump files) on the stored
    samples and on two loops of one member each, against the reference map. Tests only:
    every output is unchanged.
  - IDENTIFICATION v2, PACKAGE P3, the value-provider map's everyday tests pin the point
    status at the ties of its label's two roundings (a 15-degree bin at 7.5, 22.5 and 37.5
    degrees; a whole degree at 29.5, 30.5, 44.5 and 67.5 degrees) to the reference's
    rounding, half to even. Tests only: every output is unchanged.
  - IDENTIFICATION v2, ROUND 19i OF THE RULES (packages P2 and P3, and P1's owed items),
    behind the developer switch `"IdentificationV2"`: every floating-point sum of the class
    statement and of the value-provider map is correctly rounded (one sum rule for a sum,
    each prefix of a running sum, a matrix product's entries and a mean), so no reading
    depends on the order of its terms; a loop reads alike from every start (the map unrolls
    its members in their circular order); a node that does not turn is not a node; a needle
    or a nanometre strip end does not read as a fold; the error factors of the coded
    decisions take both ends of a chord and the grid's placement. The map's point-status
    label is the arm class of each member in chain order (no rounded angle: the 15-degree
    bin and the whole degree leave); the two table forms no shipped table reaches are
    refused by name (`TABLE-UNSUPPORTED`). The run prints the count of chords below R / 32
    once; when it is not 0 a CHECK line names the chains (a fold can hide there only with
    nanometre node noise). The edge stage: the field `conductor` is `metal_attribute` (a
    sub-edge's smallest metal attribute); ports take no part in the identification (a chip
    is read from its mesh and material surfaces alone); a face turning by less than 2e-4 rad
    reads flat; a chain's direction takes its plane from the statement's plane rule; a
    merged face keeps its dropped copies' metal attributes; a loop's start is a labelling
    convention no reading depends on. With the switch off nothing changes, except one note
    of the library check at load: in an electrostatic, eigenmode or driven run with the
    surface-response keys, a boundary listed only as `Superconductor` or as a `FluxLoop`
    film is named as a sheet *Palace* applies in magnetostatic runs only, not metal in this
    run, with what to declare instead (a log line; no value, file or stop changes).
  - IDENTIFICATION v2, THE RULE VERSION MOVES TO `"10a-19i"` (the class statement 10a under
    round 19i's rules; rulings RV-R1, RV-R2): the product's constant with the list of the
    rule files beside it (the version check's recorded exception is removed), the builders'
    constants (`devcut/entry.py`, `keys/problem3d.py`; the sections' library takes
    devcut's) and the schema page's draft 7f with its reference tool r13. A Version-4
    library index of `"10a"` now stops a run at load (`rule version`); a stored entry
    stamped `"10a"` under an index of `"10a-19i"` is refused `STAMP`; the builders' entry
    steps (3D and sections) refuse by the word `RULE-VERSION` to write into a store whose
    index carries another rule version, the sections' writer a library of another one, and
    the 3D plan's store reader (`keys/problem3d.py` `read_store`) an index of another rule
    version, or of none, before any seed is read; the check
    `scripts/check-identificationv2-ruleversion` ties the version to its rule files by a
    table. The test stores moved by their stamp and the digests that follow alone: p6 and
    p6v2 re-made by their generators with moved tool copies, p7 by its generator with the
    scrub's alias step, p7s by one scripted stamp step (it is not reproducible by its
    generator today). No library is built yet: with the switch off nothing changes.
  - IDENTIFICATION v2, PACKAGE P6, THE SHARED FIRST COMMIT S0 (in progress; rulings P6-R40,
    R41; its errata E1, E2): THE ARRAY CORE OF THE LOOKUP
    (`palace/models/identificationv2problems.hpp` / `.cpp`, standard C++ only, compiled with
    contraction off; reached by unit tests only: every output is unchanged): the 3D model
    problem and the section problem as arrays (the readings, the K record's fields, the
    reading pair, the StationSMP columns), and THE DISTANCE between two of them, EVERY
    COMPARISON DECIDED EXACTLY (a binary64 filter with its error bound, inside it exact
    expansion arithmetic): K4 in 3D by subdivision with the finder's numbers, its 2D reading
    with the section builder's curvature and wall clauses, the images' parities and last the
    narrow-feature clause (decision 2513); GROUND merged into OTHER (the reference's role a
    test-only setting). ITS PYTHON TWIN `examples/surface_response_library/keys/`
    (`pairs.py`: the same distance decided exactly by fractions; `pairset.py`: the planted
    pairs and the pair files; `key13b_arrays.py`: the reference's problems as arrays) and
    THE SHARED PAIR SET `test/data/identificationv2/keys/pairs3d.npz`, `pairs2d.npz`
    (planted ties, the reference's synthetic test pairs, the fifteen clause vectors,
    synthetic layouts turned, mirrored and moved; no pair drawn from a chip: rulings
    P6-R43, R44) that the unit test `test-identificationv2problems.cpp` and `keys/tests`
    re-decide byte for byte (a chip-drawn set kept outside the tree is re-decided when
    `PALACE_IDV2_KEYS_CHIP_PAIRS` names it). Its fix session (ruling P6-R45): a halving whose
    rounded midpoint equals an end is refused by name as input in both twins (it never
    ended before); 53-bit near-ties at exactly t and one float either side in the pair set;
    unit cases on the error-free product against the fused form and on the distance clause
    at those ties; the kind codes stated beside `Problem3D::kind` and in `pairs.KINDS`.
  - IDENTIFICATION v2, PACKAGE P6, THE NARROW-FEATURE CLAUSE ON A 3D KEY (rulings P6-R51,
    R52, R56, R58, R59; the sibling of decision 2513's 2D clause; reached by unit tests
    only: every output is unchanged): `Within3D`'s last clause compares the two layouts on
    the cut line through every test point of a served piece, both ways, between edges that
    face each other within the width's angle (acos(176 / 177) a gap, acos(53 / 54) a strip):
    a width below D = 176 t (53 t) agrees within 177 : 176 (54 : 53), or the pair is refused
    (`kNarrowContent`, `kGapRel`, `kStripRel`); its second term, the closest approach of the
    served pieces to another conductor (one squared distance a key), is tested by the same D
    and 177 : 176 (`kApproachRel`). Every sign exact (the filter, then the expansions, on
    inputs x 2^31; a coordinate or t beyond 2^90 is refused as input). Its Python twin
    `keys/pairs.py` `narrow3d` (fractions), its planted pairs in `keys/pairset.py` (hand
    cases with their eight plane-symmetric images, 53-bit near-ties at D and at the bound, a
    width and an approach exactly D, the fresh review's edges and three of its generated
    pairs, ruling P6-R69); the 3D pair file re-made by the recipe (1,677 pairs).
  - IDENTIFICATION v2, THE EXACT PAIR PREDICATE MADE CHEAPER (package S-A of the speed-ups;
    rulings SP-R2, SP-R3; no decision and no cause changes: every output is unchanged): the
    expansions of `identificationv2problems.cpp` keep up to 64 terms in place (the 65th moves
    them all to the heap, so no length is cut; the longest on two chips' cover pairs is 42)
    and grow in place, term for term as before (`test-identificationv2expansions.cpp`: a
    million seeded operations equal to the former heap form bit for bit); and a sign the
    filter cannot decide is first evaluated once in plain binary64 with a certified
    exact-value flag (every operation's error term from `TwoSum` or `TwoProduct` is 0, or a
    factor is an exact 0): a flagged value is the exact value and gives the sign; otherwise
    the expansions decide as before (the unit case: a product inexact by one unit in the
    last place is never flagged; a million seeded draws, every flagged value exact).
  - IDENTIFICATION v2, THE DEVICE STAGE MADE CHEAPER (package S-B of the speed-ups; rulings
    SP-R2, SP-R5; no decision changes: the dumps of the twins and the two chips are the same
    bytes but the seconds and memory): the section claims' band contents are read once
    (`RunSectionTest`; the stage's second, identical read is removed); the provider map's
    free sources once per chain (`MapStretches` holds them; a recording sink still sees one
    call per stretch); the station files' SHA-256 (every array's, the mesh's, the
    identification digest) by the CPU's SHA-2 instructions where a GCC build for
    little-endian aarch64 Linux runs on a CPU that has them, else by `palace::Sha256Hex`;
    the choice is the CPU's capability only (`identificationv2sha256.cpp`; the same digest
    at every length 0 to 4,096 from 16 starts). The owed minors of these files: a station
    check finding that names no row (a size, a CSR's offsets, the n_cells sum) or rows that
    hold no claim (a claim below 0 or not an id, a sub-stretch row with no station) flags
    every claim STATION-CHECK and says so in the stage's line; a narrow width's d_min that
    is not finite is a named stop; `check_stations.py` refuses flags and findings that
    disagree (two plants under `--plant`); the expansions' margin: the
    chips' cover pairs reach 42 of the 64 inline terms, the clause review's generated pairs
    59 and a near-boundary `SegmentWithin` 71 (past 64: the heap, exact).
  - IDENTIFICATION v2, THE FOLD, THE STATEMENT AND THE PROVIDER MAP MADE CHEAPER (package
    S-C of the speed-ups; rulings SP-R8, SP-R9; no decision changes: the dumps of the twins
    and the two chips are the same bytes but the seconds and memory): the one sum rule's
    exact sum skips its zero items and answers by the partials of the others where every
    item is finite and no partial can overflow (there the correctly rounded sum is one
    number), else by the routine of round 19i, kept whole (`FsumPartials`,
    `CumsumCrPartials`); `FHatAt`'s four vectors are made once a `FHat` call; `Read`'s two
    chain-level parts (`ReadBandsOf`) are made once a chain for the provider map's member
    risks (`ReadWithBands`; a guard with a sink reads as before); the provider's in-frame
    place of a point is the statement's own projection (`FrameAlong`); `Read`'s members and
    the provider's intervals read only the points of their windows (`PointWindows`: the
    points sorted once a call; the window [a - m, b + m] with the margin `WindowMargin`, at
    least twice the reach of any write; a guard with a sink, a point or a key that is not
    finite reads every point; `InsideOf`).
  - IDENTIFICATION v2, PACKAGE P6, THE 3D PLAN OF A LIBRARY BUILD IN PYTHON (the Python
    half of commit a3; rulings P6-R48, R49; Python only, no compiled file: every output is
    unchanged): `examples/surface_response_library/keys/problem3d.py` reads the preflight's
    3D problems in their one file form (`preflight.json`, `problems3d.npz` = the pair
    files' arrays plus the owner, weight, sheet and THE K RECORD as an input, `owners.npz`)
    and writes a representative's problem file and plan row; `cover3d.py` covers the owners
    at t - t / 8 (the product's finder as necessary conditions, `pairs.within3d` deciding,
    the mode count a one-sided relation, a store's BUILT representatives as seeds), free of
    the members' order and of the number of processes; `plan3d.py` (`python -m
    keys.plan3d`) assigns every member by the matching rule at t (the first in rank),
    records its reading (the placed box nearest its own box, exactly) and writes the
    problem files, the plan rows, `build-list.tsv` and `plan-record.json`. A store's key met
    again (ruling P6-R63): a stored NOT-BUILT build of the plan's recipe version is not
    listed again (its members answer NOT-BUILT, counted by cause); of another recipe
    version it is listed again at its rank, superseding it; a stored build short of the
    member's mode count, a store without the plan's recipe version and a member within t of
    no model are refused by name. The reading among placements equal within the
    placement's own rounding bound is the canonical one (the smaller reading indices); the
    preflight reader refuses each form the plan cannot rely on at the read, by name.
  - IDENTIFICATION v2, PACKAGE P6, LANE P6b, THE LIBRARY'S SEAM (in progress; design note
    14.3, 10.2; rulings P6-R12, P6-R47): `identv2::RouteLibrary`, the second seam, is called
    before `ReadProcessLibrary` by the check at load and the two- and three-dimensional
    matching. WITH THE DEVELOPER SWITCH OFF IT READS NOTHING: every output is unchanged (a
    Version-4 index is refused with today's words). With `"IdentificationV2": true` and a
    Version-4 index (the store of identification v2) the check at load reads the index by
    the store reader and adds four STOP rows by name (`MatchingTolerance` 0.02, the rule
    version `10a`, `MetalLaw` PEC with `CrackForm` NONE, `CurvatureTolerance` null); the
    two-dimensional matching refuses it by name, and the three-dimensional one stops by
    name until its lookup is wired. `scripts/check-identificationv2-switch` checks the
    second seam's place and count. THE LIBRARY (commit b2; on no path yet: unit cases only):
    `identv2::ReadLibrary` reads, of every key a Version-4 index serves, its one served build
    by the store reader's JSON-only read: the key data, the product's K record (a stored K
    above it counted K-RAISED, never refused) and the representative's problem, a 3D entry's
    in THE INNER FORM OF ITS READINGS fixed in `identificationv2library.hpp` (the schema
    page's Z2 (3)), a section's from its SMP as `keys/pairs.py` reads it (its discrete part
    in Python's own JSON bytes); a refused entry serves nobody and never stops the run. Its
    test library `test/data/identificationv2/p6/` is synthetic (hand-made problems written
    by the schema tool of record through `test/identificationv2/p6store/make_store.py`).
    THE LOOKUP (commit b3; on no path yet: unit cases only): `identv2::LibraryLookup`
    finds, for a 3D owner or a station, the served builds that serve it by the design
    note's sentence M, in stored rank: within t by the pair predicate (through its
    interface), BUILT and not refused, every group of a 3D candidate located at its placed
    contacts on the plane they lie on, and the entry's recorded mode count at least the
    product's one count (`kModeCount` 160, ruling ME-R41: vacuous when the library holds
    it); each candidate with its reading (the placed box nearest the member's own, every
    comparison exact; READING-NO-BOX without one), its placement and the entry built for
    each declared box; else the reason by name (NO-MODEL, NOT-BUILT, STAMP, WALL, K-SHORT,
    GROUP-UNMAPPED, SHEET-SIDE, TRUNC-COND, OWN-COUNT).
    THE HAND-OVER (commit b4; on no path yet: unit cases only): `identv2::LookupRun` looks
    every owner and station of a run up on the root, joins each stretch's adjacent cells of
    equal answer into runs, hands every 3D owner its stations' runs and its WEDGE nodes
    (convex kept nodes and chain ends of its span, decided exactly), counts owners and
    length per family, kind and reason, and writes one summary line (the input refusals
    printed even when none). Under the new identification `GeometryFailurePolicy` governs
    the lookup's input refusals alone (ruling P6-R55: `RecordRaw` records each, the owner
    RAW, INPUT-REFUSED; `FailClosed` one named stop after the lookup) and `UnmatchedPolicy`
    `Error` stops after the lookup when an owner or station is RAW. `BroadcastHandOver`
    packs the answers once and broadcasts them, or tells every rank the root's stop; the
    dump's arrays are the same bytes at every process count.
    THE FIX ROUND OF THE FIRST REVIEW (b1, b2): of a key with two builds only its served
    build is read (pinned by the test library); an unsigned integer beyond 64 bits in a
    problem's arrays and a 3D entry's frame not of the page's form (`FrameFormOk`, now the
    reader's exported test) are refused FIELD-TYPE, the entry alone.
    THE FIX ROUND OF THE SECOND REVIEW (b3, b4): each station carries its claim kind and
    claim; the runs are keyed by (claim kind, stretch); a 3D owner's tier-3 runs are those of
    its own claim-kind-1 stretches, and such a station is counted only when its owner is at
    tier 3. The WEDGE test takes the chain's metal side (`ExactSideSign`); a kept chain node
    outside the exact predicates' domain is an input refusal of its owner (the value printed
    exactly); only `LookupInputError` is INPUT-REFUSED, a candidate's unreadable archive
    passes on to the next candidate (ZIP); the could-change count stops at a station's first
    WALL; the reading among placements within the certified rounding bound B of the nearest
    takes the canonical first (P6-R63); the dump gains the placements, group maps and
    sub-causes; the policy default is main's; a second synthetic store with BUILT and WALL
    archives (hand-made walls) runs the library, the lookup and the hand-over in one case.
    THE VERSION-2 READ OF A LIBRARY (page 7e; rulings P6-R67, P6-R68; switch on only): a key
    twice in one JSON object of the index or an entry is refused (FIELD-TYPE); the index may
    hold `ModeCount` (an integer from 1 to 255), and a library of another count than the
    product's one (160) stops the run at load by the row "mode count"; an index without it
    is a version-1 library, read as before. `entry_version` 1 or 2: version 2 holds `cell`
    (its interior is the full read's), K and its record's K equal to `ModeCount`, K_cause
    ONE-COUNT, and, in a 3D problem, the K record's box (`frame_M`, `frame_O`, `K_box`,
    `K_grow`) with the page's K-BOX check in its fixed order (STAMP, MODE-COUNT, K-RECORD,
    K-BOX, STAMP-CLASS). A version-2 entry's `KRecord` is filled from the file, its corners
    in the schema tool's order, and the lookup's reading uses its stored box (never
    READING-NO-BOX). A third synthetic battery, written by the page's tool of record, holds
    every plant a JSON-only read can see: the product's word equals the tool's on each.
  - IDENTIFICATION v2, PACKAGE P6, LANE P6a, THE PROBLEMS (in progress; design note 7.5,
    7.6 (a), (f); rulings ME-R41, P6-R76, P6-R78; on no path yet: unit cases only): RULE F1,
    THE FRAME OF A MODEL PROBLEM, MADE EXACT IN BOTH TWINS (`devcut/frame.py` and the
    product's `identv2::FrameF1`): no trigonometric or library sum; each direction folded
    by an exact quarter turn and binned by its pseudo-angle (8192 bins centred on the
    common directions, a mirror image in the mirrored bin exactly), the axis the normalised length-weighted sum of the unit directions,
    every sum correctly rounded (`identv2::CrSum`, `frame.crsum`), every tie by a stated
    rule: plan and run give the same frame, bit for bit, on any host; an input outside the
    rule's domain (a coordinate 0 or of magnitude 1e-100 to 1e100 um, R within it) is
    refused, FRAME-DOMAIN, alike in both twins. `identv2::KRecordOf`,
    a 3D owner's K record: the builder's box about its claim in that frame (grown by 3 R +
    2.68 um and 1.9 um, unclipped; its Python twin `frame.k_box`, which the fixture's maker
    and the plan's tool call), its corners in the stated order, the one mode count (K
    160, cause UNDECIDED; `FileKCause`). The builders' recipes move to `p10b-recipe-9` and
    `p10b-recipe-10` (the cut's frame; the frame's numbers and its domain now pinned with
    them). The identification's exact units are compiled with contraction off (IntelLLVM
    also with `-fp-model=precise`); a compiler with no known such option (other than GNU,
    Clang, AppleClang and IntelLLVM) is refused at configuration. A shared synthetic fixture
    (`test/data/identificationv2/frame/`) is read bit for bit by the unit cases and the
    builder's Python test; the eight plane images give one box. `identv2::ProblemOf`, the 3D
    problem of a cut as package P5 hands it (note 3.3, 3.4; ruling P6-R81): its kept pieces
    with their depths, its readings (a corner's chord frame and its mirror about its
    member's point; a window's frames about its claim's principal axis, in a closed form
    with correctly rounded sums, and about every segment's direction when the moment is
    isotropic), per reading the 25 probes' occupancy on the whole sheets
    (`identv2::SheetOf`, `identv2::ReadProbe`: each chain's own metal side, the tie in R)
    and the K record; no problem, by a counted cause, for three or more own conductors, a
    loop model (no kind holds one yet) or a degenerate claim. A synthetic fixture
    (`test/data/identificationv2/problems/`: base 13's problem on planted cuts of P5's
    split layouts) is read by the unit cases. `identv2::SheetSideOf`, the substrate side of
    an owner's sheet read on the sheet's faces inside the owner's cut (ruling P6-R82: the
    larger permittivity by the device stage's one comparison, `identv2::LowerSide`, now
    defined in its header; faces disagreeing inside the cut leave that owner raw,
    SHEET-SIDE), and `identv2::FormOwnerProblem`, a 3D owner's cut formed or left raw by
    its first cause (STATION-CHECK, OWN-COUNT, LOOP-KIND, S-DEGENERATE, SHEET-SIDE), counted.
    `identv2::StationSmpOf`, a station's section model problem made by the run itself
    (rulings P6-R76, P6-R83): the twin of the sections builder's fold (which stations get a
    problem, by the same words in the same order: the claim's STATION-CHECK first, then
    NOT-SECTION, WEIGHT-0, TRUNC-COND, WALL-CURVED, WALL-SIDE, the wall causes and the
    reading's refusals by field) and of its canonical SMP and bytes (compact JSON, floats by
    repr: `PythonJsonDumps` gains its `compact` form); a shared synthetic fixture
    (`test/data/identificationv2/stationsmp/`: a planted station list holding every word and
    every adjacent pair of the order) is read by the unit cases and the builder's suite.
    THE FRAME'S SIGN (P6-R87): a station's frame is right-handed and orthonormal with n_z
    +e_z or -e_z (erratum E1 makes it -e_z on a chain walked metal-right); the section is read
    with the effective side, the record's substrate side times the sign of n_z (+1 read
    mirrored), in the sections builder's reader (`sections2d/stations.py` frame_tests,
    effective_side, canonical_heights) and in the run's twin (FRAME-NZ for any other frame,
    after STATION-CHECK; `StationSmp.effective_side`); a +e_z station reads as before; the
    fixture holds every word and member walked both ways.
    THE REVIEW'S FIX ROUND (P6-R89): nothing a design holds stops a run: a reading
    coordinate of a designer's cos / sin round-off (non-zero, below 2^-100 R) is written
    +0.0 in both twins (`ProblemOf`, the plan's `keys/key13b_arrays.py`), one still outside
    the domain leaves its owner raw, DOMAIN, counted after S-DEGENERATE; a cell end not
    finite is refused by its field in both twins before any cast (`REFUSED:s_lo`,
    `REFUSED:s_hi`); a curvature beyond the reader's domain is counted; every input list is
    checked once a call. The fixtures hold the thresholds (the near ring, GAMMA_MAX, a floor
    and a far end at one quantum, a facing sheet at the box, the probe tie, a piece of 1e-9
    R, the window's isotropy and frame rounding); IntelLLVM gets `-fp-model=precise` first.
  - IDENTIFICATION v2, PACKAGE P6, LANE P6a, THE PREFLIGHT (in progress; design note 11.1;
    rulings P6-R93, P6-R94, P6-R96 to P6-R99): the seam takes the library's process as its
    index states it (`identv2::LibraryProcess`: the matching radius and the five numbers of
    Fabrication AS READ, and its LengthUnit), and every radius it writes is that literal
    (1.9, never formed from R); R is derived from it (`identv2::PassRadiusOf`: without a
    library 1.9 um is read as the decimal 1.9e-6 m, the R of before, bit for bit). The
    configuration file's sha256 is taken where its bytes are read (`PreprocessFile`,
    `IoData::Parse`; `IoData::config_sha256`). `npy::FormatNpzFiles` writes a stored .npz
    (numpy's form; no ZIP64: a member, an offset or the archive at 4 GiB, or 65,535
    members, is refused by name). With the developer switch on, the seam forms every 3D
    owner's problem after the split stage (`identv2::PreflightAtSeam`: the substrate side
    read on the own sheet's faces inside the owner's cut, by the split stage's own plan
    distance; a corner's kind by its sub-clusters; the owned length, the owner's spans, as
    the weight of both families and a corner's turn run as its owned stretch, its class arms
    staying in the cut's stretch: ruling P6-R117; THE OWNED ROWS: a problem states owned rows
    only where its own stretch is not its claim, so a corner states one Signature row of slot
    0 (group 1, conductor 1, role code 1, the index's radius literal) a segment of its turn
    run in that run's order and a window, which owns its whole claim, states none: rulings
    P6-R120, P6-R121) and
    writes `<Output>/identification-v2-preflight/` (`preflight.json`, `problems3d.npz`,
    `owners.npz`, in the form `keys/problem3d.py` reads) and a station record beside the
    station file; owners left raw are counted by cause in one line (a cut whose z is no
    layer's, a film off the z planes, is one such cause, OFF-LAYER, never a stop: ruling
    P6-R118). A PreflightOnly run
    with no profile in micrometres in the library index, or whose files exceed the form,
    stops by name; any other run prints the line. Nothing is served or applied. On a mesh
    cracked along its metal (`Model.CrackInternalBoundaryElements`) a sheet's side is read
    from the crack's two copies of one kept triangle joined into one face of two volumes
    (`identv2::JoinCrackCopies`, ruling P6-R104; counted in the line), each copy's normal by
    the exact turn test; a problem's input that is not finite is refused by name.
  - IDENTIFICATION v2, PACKAGE P6, LANE P6a, THE WIRING OF THE LOOKUP (in progress; design
    note 7.8, 7.9, 13.3, 14.3; rulings P6-R101, P6-R102): with the developer switch on, a
    Version-4 library (the store) no longer stops before the seam: its process is read from
    the store's index as stated, the seam's stages and the preflight run, the 3D owners of
    tiers 2, 3 and 5 are handed to the lookup in owner-list order with their rows (those the
    preflight left without a problem, and tier 4, stay raw and are counted: a ledger checked
    and printed), the store is read once on the root and the lookup's answers are broadcast
    to every rank, and the hand-over is dumped in the pass's `handover/` with the owner rows
    and each candidate's owned stretch in its build frame. NOTHING IS APPLIED: a PreflightOnly
    run ends as one on a Version-3 library of no model does (its census not evaluated, by one
    named whole-run refusal; the same exit status under either GeometryFailurePolicy: ruling
    P6-R107); any other run stops by name after the dump (that stop leaves with
    package P7's wiring of the application). The stations are looked up too (ruling
    P6-R103): every station of the device stage's list that the section builder's fold
    makes a member (its problem made by the run itself, with the process as the index
    states it and its sheet's side in the station record) is handed, in row order; every
    other is raw by the fold's word and counted (a cell left out splits its stretch's run),
    with a ledger checked and printed. A mesh not in micrometres (MESH-UNIT) or an index
    without the whole process (NO-PROCESS) leaves every station raw, said in one line on
    every pass and in the whole-run record (ruling P6-R113); today such a mesh stops
    earlier (the check at load's radius and length-unit rows, or the statement stage's
    radius stop): identification v2 needs a mesh in micrometres (ruling P6-R124). The check
    after the mesh of the dielectrics at the corrected metal against the library's
    SubstratePermittivity (a foreign dielectric stops the run) runs on this route too, with
    the index's fields, before the identification, a PreflightOnly run included (ruling
    P6-R113). The answers and their owner rows are on every rank after the hand-over; a
    stop of the preflight or the wiring is told after package P4's stage, which it no
    longer skips. An owner the split stage formed no cut for is raw (NO-CUT), and a cause
    the wiring does not name is counted as OTHER, never under another cause (P6-R118); an
    owner row the split stage marks OFF_PLANE or METAL_SIDE_UNDECIDED is raw by that word on
    every tier handed (OFF-PLANE first), and so are the stations of a section home whose
    owner row carries one (ruling P6-R123). A fate the wiring does not name is OTHER on
    every tier handed; the owned length is at least 1 pm, one number for the weight and the
    hand-over's length; a rank's read of the Version-4 index after the mesh refused, by a
    returned refusal or a thrown one, stops every rank by name; the lookup's line says the
    handed stations it reads but does not count (claim kind 1, on no tier-3 owner's
    stretch) (ruling P6-R124). The
    hand-over's WEDGE nodes read each span of an owner by the one whole-loop rule (ruling
    P4-R43 (2)): a WHOLE_LOOP row's other spans no longer take their whole chains. A corner
    cut finds its corner member by its own key (its member on its owner row's chain), never
    by position: a member the split stage forms no cut for (on an OFF-PLANE or undecided
    chain, or of an owner with a side word) leaves its owner without a problem, counted by
    its word, the other members unshifted; only a cut naming no member stops (ruling
    P6-R126). A formed problem's side is checked to be its faces' side; the owner cells and
    the preflight read the whole-loop rule by one function. The claim-kind-1 stations on
    the stretch of a 3D owner raw by a side word or by STATION-CHECK stay handed and are
    counted as not counted, as on any 3D owner's stretch; the owner is counted raw as a
    whole, so no energy leaves the account. The stations on the stretch of an owner raw by
    METAL-SIDE-UNDECIDED are never served by a section (a side that cannot be stated cannot
    orient a section); for OFF-PLANE and STATION-CHECK owners a station is served by a
    section only by the fallback rule of the order of serving, when the wiring lane rules
    it (rulings P6-R127, P7-R73).
  - IDENTIFICATION v2, THE ADAPTIVE ROUNDS AND THE SETTLED TEST (lane idv2-census, in
    progress; rulings CN-R5, CN-R8, CN-R9): an electrostatic run with a Version-4 library
    and adaptive rounds (`Model.Refinement.MaxIts` above 0) no longer stops by name: a
    Version-4 route caches no response geometry, so every adaptive level re-makes its whole
    route on its own mesh (the identification, the lookup, the hand-over and the serving
    after the solve) and prints its table, coverage line and ledgers; an eigenmode or
    driven run with adaptive rounds keeps its named stop. The settled test of the new route
    (`palace/models/identificationv2resolution.{hpp,cpp}`: the working definition D1w on
    both columns, the served set's held record, the walls guard, its constants named
    once with their bases, all interim) now gives the words of every row of the new route at
    every level (`JoinParticipationLevel`): `RESOLVED-INTERIM` (summary `CHECK`) when both
    columns moved by less than 1 percent per doubling of the unknowns since the latest level
    with at least 1.2 times fewer unknowns holding the same served set, or a changed one
    whose bound's term added to the move stays below 1 % (`SERVED-SET-HELD`), with the
    walls refined; else `MARGINAL` (`CHECK`) with its reason; a run on one mesh reads
    `MARGINAL` with 'resolution not evaluated: one mesh; run adaptive rounds'; a boxed
    target row (ruling CN-R23) is read by the same test on its own values and its own
    history against the whole run's served set, its information cell naming its m90_wall as
    its Type's over the whole device (its summary stays at most `CHECK` by the box rule); a
    target with a reason not to be evaluated stays `NOT-EVALUATED` (`DO-NOT-USE`).
    THE WALLS CENSUS (ruling
    CN-R11; `identificationv2wallscensus.{hpp,cpp}`): at every level each served record's
    walls are read once (a 3D placement's placed wall vertices, a section run's station
    knots; h the largest longest edge of the leaves holding a point, the lower median a
    piece, over R; a stage line gives its seconds); a row's m90_wall is the served-energy
    weighted 90 % quantile of its source's records of its Type, `NaN` (`WALLS-NOT-READ`)
    where a record with energy has none. THE SERVED SET'S HELD RECORD (rulings CN-R19,
    CN-R20): a level's served set is its owner records (id, row, tier, cause, word) and per
    stretch the union of its served runs' intervals (no run partition, run index or model
    answer), held in the table's history (one a level and field part, released once older
    than the row's anchor, and at once by a row the test does not read: ruling CN-R39); two
    levels hold the same set when every interval end agrees
    within 1e-6 R (in the hand-over's unit); where the set changed, its bound (ruling
    CN-R42: the changed pieces' own records, `|served| + |thin|` of the row's Type: the owner
    records entering or leaving whole and the runs of both levels overlapping a piece that
    entered or left, longer than 1e-6 R) over the row's corrected energy, a doubling, is
    added to the row's move against the same bar (no constant of its own): the term alone or
    the sum not below it reads `OWNERS-CHANGED`, else the row may settle and reads
    `SERVED-SET-HELD`, both terms printed (not a bound, ruling CN-R46: where a serving change
    keeps the owner keys and the unions, for pieces within 1e-6 R, and for E_cons's move with
    the changed pieces' cell mismatch); an `OWNERS-CHANGED` row names the section length
    that entered and left and keeps its move; a boxed row's term is the whole run's bound
    over the box's own value (ruling CN-R43: a stated limit; it can only hold a box
    `MARGINAL`): a re-cut far from a box can keep a small box from settling (one 4.6 um re-cut
    elsewhere read 426 % a doubling on a box that holds little of a source's energy);
    a repeated owner key in a record is a logic error; a level or an anchor without unknowns
    reads `NO-VALUE`; both columns' moves are printed when they differ;
    the route's digest is `palace.json`'s record only, no condition. `palace.json` gains
    `SurfaceResponse.V2Serving.Resolution` (the constants, their bases, the tag, the route
    digest). Switch-off outputs unchanged. The settled test's `Provenance` string and the new
    route's code comments name no lane (ruling CN-R59).
  - IDENTIFICATION v2, THE RESOLUTION WORD OF EIGENMODE AND DRIVEN RUNS (lane idv2-census,
    step two; in progress; rulings CN-R31, CN-R32, CN-R37, CN-R38): A CHANGE OF THE MAXWELL
    OUTPUTS: since
    the join of the Maxwell serving, an eigenmode or driven run of the new route on one mesh
    reads its rows `MARGINAL` with the sentence `resolution not evaluated: one mesh; run
    adaptive rounds`, summary `CHECK` (they read `NOT-EVALUATED`, `DO-NOT-USE`): decision
    2580's rule for every run of the new route on one mesh. A row of the new route whose
    served set was not read at its level or at its anchor (an empty digest) reads `MOVING:
    SERVED-SET-NOT-READ` and never settles. EIGENMODE AND DRIVEN RUNS OF THE NEW ROUTE UNDER
    ADAPTIVE ROUNDS (the stop lifted in its own commit, E-11; the Maxwell form's geometry
    cache lifted after it, E-16): the route is made again on
    every level's mesh; each field's rows carry the route's digest, the field's own held
    served-set record, its walls' `m90_wall` (the walls census runs in the Maxwell serving)
    and, for a mode, its lumped ports' |EPR| in the join's fingerprint; the settled test reads
    every row at every level against its own chain: a mode by the table's join, then, on the
    new route only, a mode the rule left unjoined joins the one previous mode no mode joined
    when its fingerprint passes with that one alone, both ways (a crossing of two distinct
    modes is followed; a mode passing with two stays `MOVING: UNMATCHED`; LIMITS: an entering
    and a leaving mode whose fingerprints pass with each other alone are joined at any
    frequency, and the rule joins one mode a level at any frequency: such a join reads a jump
    unless the frequency, both values and the served sets all agree); a driven sample by its
    point and frequency. An eigenmode row of the new route settles only if its mode's
    frequency also moved by less than the same 1 % a doubling since the anchor (read first,
    else `MOVING: FREQUENCY`); on a window's eigenmode run at Order 1 (levels 2 -> 3) three
    modes moved 4.78 / 3.34 / 2.96 % a doubling: their rows would read `MOVING: FREQUENCY`
    (computed from that run's frequencies), no word
    changes (all `MARGINAL`). A followed join is printed as followed, with the rule's reason;
    each field prints one line of its rows' readings (the fingerprint's ports, the walls' m90
    by Type, the served set's digest). The old route's joins are unchanged. Cases of the
    narrow re-check (ruling CN-R46): the frequency read against the anchor at the bar, the
    served set's term added to the larger column's move per doubling, and today's
    conservative word for a row read after a level it was not read (a later item). Switch-off
    outputs unchanged.
  - IDENTIFICATION v2, THE SETTLED TEST'S WORD ON THE SERVED ROUTES: a row of the
    Version-4 route reads `DO-NOT-USE` by the route's own rule only where its resolution was
    not read; a row whose resolution was read reads by the bars (`RESOLVED-INTERIM` and
    `MARGINAL` read `CHECK`). Eigenmode and driven runs on a Version-4 library are no longer
    refused at load for adaptive rounds: each level makes its route again and each mode or
    driven field is read by the same settled test (its own served set, walls and anchor; a
    mode followed by its fingerprint with the lumped ports' |EPR|). A Maxwell batch's rows
    carry their settled test's records. The image bar of a sample on its element (1e-10 x
    the element's scale + 64 ulps) is one function, `ElementPointLocator::ImageOffAndBar`,
    for the locators and the serving. Where the served set changed, its term weighs a served
    section run of two pieces of places or more by its changed pieces alone, counted
    cautiously (a piece takes the whole station sums of every sub-interval it overlaps and its
    run's thin energy by that share; the changed pieces of one run at most the run's whole
    weight), not by the whole run. The count is cautious: a row near the bar can read
    `MARGINAL` where an exact count would read `RESOLVED-INTERIM`, never the reverse.
    Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE SERVING'S SAMPLE ON ITS ELEMENT: THE IMAGE DECIDES (lane
    idv2-census, named edits E-21, E-21a, E-21b, E-21c; rulings CN-R48, CN-R50, CN-R51):
    a sample of a target interface is a point of its boundary element when the image of
    the reference point that MFEM's inverse map returns lies within the existing bar
    (1e-10 x the element's scale + 64 ulps of the sample), whatever flag the map returns;
    it no longer stops on the flag `Unknown` alone (an adaptive level's tiny boundary
    triangle far from the origin: scale 1.5e-5, image 2e-16 off, Newton's reference
    tolerance not reachable). Beyond the bar the named stop stands, on every rank. A
    sample so accepted with a flag other than `Inside` is counted in TWO NAMED COUNTS by the
    flag (ruling CN-R55): `Outside`, outside its element by design (the nodes of the cut
    cells' signed decomposition of a circular segment, where the element's own polynomial
    is read extended), and `Unknown`, with an unconverged inverse map accepted by the image
    (rare; the one a gate watches): each serving of the new route (electrostatic and
    Maxwell) prints both on one stage line, summed over the ranks, and writes `palace.json`
    `SurfaceResponse.V2Serving.SamplesOutsideElementByDesign` and
    `SurfaceResponse.V2Serving.SamplesUnconvergedAcceptedByImage` (a Maxwell run: the sums
    over its batches, E-21c); the counts are reset at every serving.
    Values unchanged where the flag was `Inside` or `Outside`; switch-off and old-route
    outputs unchanged.
  - IDENTIFICATION v2, PACKAGE P7, THE WIRING (lane idv2-wire, in progress; rulings WR-R1,
    WR-R2): with the switch on and a Version-4 library the seam now HOLDS what it hands on:
    the hand-over and its owners' rows on every rank, the index's build names, and on the
    root the wiring's root and the owner cells' input, for the serving after the solve; the
    log names the hand-over's bytes a rank. Its interface (the serving plan, the per-owner
    record, the totals of a field part) is declared in `identificationv2serving.hpp`. Nothing
    is applied yet: a full run still stops by name after the dumps; every output of a run is
    unchanged.
  - IDENTIFICATION v2, THE WIRING, the serving plan (lane idv2-wire, W2): a full run with a
    Version-4 library makes the serving plan on the root before its named stop: each handed
    owner by the order of serving (a stored 3D model; its own station runs where its model
    was planned and not built; else raw by the lookup's word), each served candidate's member
    placement and mapped own stretch, each station run's stretch with the reader's effective
    side (ruling P7-R70), and the plan's ledgers of owners, length and stations, printed as
    one line; a ledger that does not close stops the run by name on every rank. PreflightOnly
    runs and every output file are unchanged.
  - IDENTIFICATION v2, THE MAXWELL FORM OF THE WIRING (lane idv2-wire-mx, in progress;
    rulings WM-R1, WM-R2): the placed walls' walk can keep the cells each placed triangle
    visited on each rank (`WalkSettings::record_visits`, off by default), where the line
    pieces of an eigenmode or driven field are to be clipped; with it off the walk is
    unchanged bit for bit. No run sets it yet: every output of a run is unchanged. The
    line pieces (`identificationv2maxwelllines.hpp`): each visited cell clips a placed
    triangle's three edges (each decided on a chord 2 tau inside its triangle, so that an
    edge on a crack is read on its triangle's side) and three medians (cut at their
    stations), with floor(p / 2) + 1 Gauss points a piece; the pieces go to their owner in
    one order at every rank count, where each segment's tiling is checked. The field read
    (`identificationv2maxwellserving.hpp`): each piece's integral of E.dl, both parts of a
    mode or a driven solution from one evaluation of the cell's basis a point, goes to its
    owner; there each placed wall reads the field's potential by the Maxwell array core,
    then its amplitudes and energies per part, with the field's
    largest conductor potential difference taken over every rank. No run calls it yet.
    R2.3's feet (`identificationv2maxwellfeet.hpp`): a wall component that meets a
    conductor only on its far face reads it, for a Maxwell field, through the line integral
    from the contact to its foot on the nearer sheet plane (z0, or the facing sheet's, read
    from the wall's sheet contacts), walked in the device by a general segment flood
    (`identificationv2segmentflood.hpp`, the station walk's, shown equal to it bit for
    bit); a foot that does not lie on the device's metal, or lies farther than the
    library's metal thickness from its contact, is no anchor and is counted. A Maxwell run
    no longer refuses such a wall at load. No run calls it yet: every output is unchanged.
    The sections (`identificationv2maxwellsections.hpp`): a station run served by its
    section model reads a Maxwell field through the line integral of E.dl along each
    station's closed wall (its misclosure spread by arc length), each station with its own
    conductor potentials, then the section's own load and array core; the sections' pass
    takes an optional integrand (`SectionIntegrand`; without one its arithmetic is
    unchanged bit for bit); a run whose contacts depart by more than 2 % of the field's
    largest conductor potential difference (the 3D pass's and the sections') is
    CONDUCTORS. No run calls it yet: every output is unchanged. The whole field
    (`identificationv2maxwelltotals.hpp`): from the served records on, a Maxwell field's
    two parts are one whole field, combined with Palace's time-average weight 1/2 (its
    records, its class table, its sample densities, its cell integrand eps |E|^2 of both
    parts), so that the serving's own ledgers, device cells and totals run on it
    unchanged; the cell rule integrates a Nedelec field's eps |E|^2 exactly on an affine
    element (its element order + 1; a potential's rule unchanged). No run calls it yet:
    every output is unchanged. A Maxwell run's serving (`ServeMaxwellEnergies`) reads the
    fields' two parts in the stored models' pass and in the sections' pass, then the
    sections' reading against the field's largest conductor potential difference. No run
    calls it yet: every output is unchanged. A Maxwell run's serving after the solve
    (`identificationv2maxwellsolve.hpp`, `ServeMaxwellSolvedRun`): the electrostatic
    serving after the solve in the form of whole Maxwell fields (the fields' two parts in
    volts per mesh unit, Palace's time-averaged electric and interface energies), per field
    the totals, the rows, the ledgers' identities, the device cells' energies on the
    Nedelec space, the energy-consistent total and MA's numbers, with the sections' scale,
    the stored models' largest conductor potential difference and the feet that are no
    anchor. No run calls it yet: every output is unchanged. EIGENMODE AND DRIVEN RUNS ON A
    VERSION-4 LIBRARY with `"IdentificationV2": true` (developer) now end with the table
    (`identificationv2maxwellrun.hpp`): the run is the raw run (the solve, the frequencies,
    the ports' quality factors and energy participations are unchanged); an eigenmode run
    serves every converged mode once after its mode loop, a driven run each post-processed
    field alone (an adaptive sweep's expanded field at each output frequency); each field's
    rows carry p corrected over the energy-consistent total and over the raw total, the
    lines name the totals, the ledgers, the coverage, the sections' scale and the feet, and
    palace.json holds `SurfaceResponse.V2Serving`. Such a run asking for a self-consistent
    or fixed-flux correction stops by name. Runs without the switch, and electrostatic runs,
    are unchanged. Each field's reading line and its `V2Serving` entry count the served
    owners whose near-edge cell holds a point of a lumped, wave or Floquet port, an absorbing
    face or an impedance face with Rs or Cs (`PORT-IN-CELL`, information: those owners stay
    served). A Maxwell field's 3D stored-model owners now carry their cell energy a^T D a (the
    energy-consistent total's stored side) and their energies a sub-slot (the rows' units),
    as the electrostatic serving forms them. THE CONTACT RUNS (rulings WM-R12, WM-R13;
    `identificationv2contactruns.hpp`, one definition for both routes): a stored model's
    contact at its wall is read only where its length along the wall exceeds twice the
    matching tolerance (a section's metal interval by its width, a 3D wall's piece of SHEET
    contacts by its edges); a narrower one (CONTACT-SLIVER, counted) is not read. A
    section's group potential under a Maxwell field is the mean over its readable runs of
    each run's reading at its knots on its own sheet plane, the device's metal, never over
    the stored film's thickness (before: the mean over all its contact knots, a sliver's
    among them); a 3D wall's sliver pieces leave its pools and anchor nothing. Per station
    and field the readable runs of one group must share one potential: a run's reading
    departing from its group's by more than 2 % (interim, a derived bar) of the wall's
    largest |phi - V_ref| makes the owner
    CONDUCTORS at that field, in both Maxwell reads; each field's line counts them.
    THE DEVICE CELLS' RULES ONCE A GEOMETRY (rulings WM-R20, WM-R21; the electrostatic
    route's WR-R34): a Maxwell run's device cells' cut-cell rules are formed once and
    applied to every mode or driven sample whose cells are the same, every value bit for
    bit as before; a stage line counts the fields and the rules formed.
    THE PER-RUN TABLE (rulings WM-R23, WM-R24; Developer, the new route only): a Maxwell
    run writes `postpro/surface-response-maxwell-runs.csv`, one row a section run and
    field: the run and its key (claim kind, stretch, s_lo, s_hi), the entry by its index
    key and list, the cause as decided (DEFECT, CONTACT, READING, served or the run's word),
    the reading, the contact departure, the wall's scale, the misclosure, the stored
    groups' pieces against the device's conductors at the run's stations (TIED) and the
    thin energies. Information only: no value changes.
    THE READING ON THE SHEET-PLANE KNOTS (ruling WM-R25; VALUE-CHANGING on the new route):
    a section's reading bar (P7M-R6) reads each readable contact run at its knots on its
    sheet's plane only, never along the stored film's thickness, where the device has no
    metal: runs refused by the film-height drop alone are now served (they were raw, none
    served wrongly); a departure between a group's runs or a loop remainder still refuses.
    The per-run table names a DEFECT's sub-cause (NOT-ANCHORED, NO-READABLE-RUN,
    NOT-FINITE).
    THE BOXED ROWS OF A MAXWELL RUN (ruling WM-R27; the electrostatic route's WR-R31, R37,
    R38 joined): a boxed target entry's row for every mode and driven field, its line and
    coverage in palace.json's BoxedRows per field, its column in the per-owner file.
    THE WALK'S EXTRA SEGMENTS (ruling WM-R28; a named edit of the wiring's station walk): a
    section integrand may give per station extra segments (a wall knot to a foot) that the
    same walk walks and never loads, their pieces told before the station's read; without
    them the walk is bit-equal.
    THE SECTION FOOT (ruling WM-R33; value-changing where a section group has no readable
    contact run): such a group is read at the electrostatic route's point of it on the
    device's metal (SectionGroupFramePoints, called) by the field's line integral along its
    sheet's plane from the wall's on-plane points at x = +a and -a: its potential the two
    paths' mean; paths that differ by more than 2 % of the wall's scale (complex modulus)
    refuse the run with the cause FOOT; a group without an interval wider than 2 t stays
    NO-READABLE-RUN. The per-run table gains the foot's difference, group, point and paths.
    THE MAP'S ROWS ONLY ON THE MAXWELL ROUTE (ruling WM-R35; the wiring's WR-R50 joined): a
    3D placement's contact rows that the lookup's map did not read are masked out of its
    Maxwell gauge, group potentials, spread and contact runs; palace.json's Reading gains
    ContactUnreadRows3D and ContactUnreadPlacements3D. Value-changing where a placement
    holds such rows.
    THE SECTIONS' PLACES NOT READ ON THE MAXWELL ROUTE (ruling WM-R37; the wiring's WR-R53
    and WR-R54 joined): a section run's readable contact run at a place of its stretch that
    the lookup did not read is taken out before the Maxwell reading (group potentials,
    departures, the contact check); a group left with no readable run takes the section
    foot by the rule above. palace.json's Reading gains ContactUnreadRunsSections,
    ContactUnreadPlacesSections and ContactBlindGroupsSections. Value-changing where a
    stretch holds such a place.
    THE FIX ROUND OF THE TWO REVIEWS (rulings WM-R57 to WM-R60): the route's words name
    surface-Q.csv's p and Q and a synthesized circuit's interface matrices as the thin
    run's; the reference says what the reading's 2 % bar checks (one pattern of conductor
    potentials on the wall, not R against the wavelength) and lists V2Serving's keys with
    their units. A defect of the batch's record on the root is told on every rank; L5 (the
    serving's density integral against Palace's raw interface energy) is checked on
    Palace's own energies against a round-off bar of 1e-9 (a named stop beyond it); the
    per-run table writes a comma of a text cell as ';' and a run with no record at a field
    as NOT-USED. THE QUASI-STATIC PREMISE SHOWN (information, no bar): each record carries
    its residual (a stored model's read: its loop residual over both parts; a section run:
    its misclosure over its walls' own scale) and departure (its reading over the owner's
    own wall scale, both parts at once; the groups' spread is the complex modulus, free of
    a mode's phase); per field the log's premise line and palace.json's Reading give kR
    and the served owners' largest of each and the Im share; the per-owner file of a
    Maxwell run lists frequency, excitation, residual and departure; the per-run table
    lists reading_own, misclosure_own and the wall length its pieces leave uncovered;
    per field palace.json's Reading.ServedShareReadingOwnBeyondBar gives, by Type, the
    served energy's share in owners whose reading over their own wall scale passes 2 %
    (served at the run's scale; information, an open question).
    MEMORY AND COST: a read's per-vertex potentials and a station's per-knot vectors are
    emptied once read (the bytes the reads hold at the pass's end are printed); PORT-IN-CELL
    is counted and the cells' class table formed and sent a field at a time; an eigenmode
    run's modes and a driven run's fields
    (uniform or adaptive, every excitation) are served in batches of at most 16 held
    fields (a memory cap; each batch prints its bytes), not one batch a driven field; a run
    with no converged mode serves nothing and says so.
    REFUSED AT LOAD (before the mesh) for an eigenmode or driven run holding the route: the
    old route's keys given (Magnetic, ConductorConsistency, TraceCoupling,
    MortarOversampling, SolveTol, AllowElectricOnlyFallback; by name, whatever their
    value), a parked mode, adaptive rounds and FluxRecovery on a target interface.
    A RANK WITHOUT A DOMAIN ATTRIBUTE (ruling WM-R66): kR's refractive index is formed over
    each rank's own elements and one collective maximum (it read the rank's own material
    table by every attribute of the mesh, and a rank holding no element of one attribute
    stopped with std::out_of_range at the first Maxwell batch); the root's lines, rows and
    record files of a batch and the shape of a walked chunk now stop every rank by name.
    THE SECOND FIX ROUND (ruling WM-R67): the refusal at load names every old-route key
    given; the reads' bytes line counts the inner vectors and says "at least"; each batch
    prints L5's bar with the run's term count. THE PREMISE NUMBERS OF A 3D OWNER are joined
    to its record by the OwnerList row on both sides (the reads carried the row, the
    records were looked up by the hand-over's index: another owner's numbers or none); a
    record without numbers is NaN in `surface-response-owners.csv`, and the served share
    beyond the bar is over every served record. A BATCH BOUNDARY CHANGES NO OUTPUT: each
    field of a batch reads only its own section runs (an owner's runs at the fields where
    it falls back: they entered every field's A_max, per-run rows and contact counts of
    the batch), and the per-owner file lists a batch's records by source. THE JOIN OF MAIN
    (the wiring): a section run kept whole reads each station at its own piece's places
    not read; a group without a readable contact run keeps its foot at its widest
    interval's point; the per-owner file of a Maxwell run carries main's canonical owner,
    stored entry and box columns (it stopped at its end without them). A record read on a
    wall without an own scale has no premise numbers (NaN; counted unread).
  - IDENTIFICATION v2, THE WIRING, the stored models' energies (lane idv2-wire, W3a;
    `identificationv2servingenergies.hpp`): on a rank's block of served owners, each
    owner's first candidate in rank whose archive passes is taken, its frame checked against
    the lookup's, its sub-slots assigned on its mapped own stretch; the placed walls are
    located, walked and projected in chunks of at most 1,000,000 stored triangles, all field
    parts at once; the run-time words DRIVE, SLOTS and CONDUCTORS send an owner to its
    fallback. A walked chunk is handed to a second consumer (the Maxwell form's), a field
    part may be a Maxwell field's whole field, and a Maxwell run's owner none of whose
    candidates anchors the field (NO-SHARED-GROUP) goes to its own station runs, counted
    apart. No run reaches it yet; every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the records and the sections' group points (lane
    idv2-wire, W3c; ruling WR-R5): one record a served owner and field part, its energies by
    Type in the order of record (a Type the served model does not store stops the run by
    name), gathered on the root in the canonical order (the owners, then the section homes'
    runs) whatever the ranks; a served section reads each stored group's potential at the
    midpoint of the group's widest metal interval of the entry's own section problem, placed
    at every station of the run, and reads GROUPS (raw, counted) where no point lies surely
    on the device's metal. No run reaches it yet; every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the serving's driver (lane idv2-wire, W3d; ruling WR-R6):
    after the solve the root's placements go to their ranks by their stored work, each rank
    reads the library's index once and serves its block; the owners sent to their own
    sections by DRIVE, SLOTS, NO-SHARED-GROUP or CONDUCTORS (at that field part only) are
    collected on the root, and a second pass serves the section homes' runs, the runs of the
    owners whose model is not built and those owners' runs, each by the first of its
    sections that is built and accepted; every record is gathered in the canonical order.
    A word that decides raw or served reads the same at every rank count. No run reaches it
    yet; every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the covers (lane idv2-wire, W4a; ruling P7-R72): the
    sub-slots' assignment also returns the union of their spans along the owner's stretch
    (the intervals its uncovered length already reads), the serving keeps it per polyline
    and gathers on the root, per owner served by its stored model, the taken candidate and
    its covered intervals; a point's foot on its owner (the owner given) by the owner
    cells' own foot rule; a foot mapped into the build frame is IN where a covered interval
    holds it, else the owner's OWN-STRETCH. No run reaches it yet; every output file is
    unchanged.
  - IDENTIFICATION v2, THE WIRING, the samples' classes and energies (lane idv2-wire, W4b):
    the owner cells are cut again after the solve from the held input, as the seam's own
    stage cuts them; a class table made on the root from the plan and the served records
    and broadcast; each sample's class at each field part from its foot on its owner: IN
    (a stored model's cell) or OWN-STRETCH, the run holding the foot (a section home's or
    the owner's own), WEDGE, or raw by its word; per field part one exact ledger of the
    classes' areas and of the weights times a density the caller gives. No run reaches it
    yet; every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the second consumer's hooks (lane idv2-wire; ruling
    WR-R7): the walked chunk's consumer is called after the chunk's own records are set and
    once more after the last chunk, with the held entries and the block's records, which it
    may change before the fallback set is formed; the serving takes the number of field
    parts where its scalar fields are empty; the section pass hands its runs, stations, held
    sections and applications to a second consumer before their records are formed. The
    electrostatic serving is unchanged; every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the totals (lane idv2-wire, W4c; rulings WR-R2, WR-R9):
    a section's sub-interval that holds a clipped station is left out of its run's sums as
    a whole, in both station sets, and the surface cells whose foot lies in it keep their
    thin energy, counted STATION-CLIPPED; a run's cause and word have one definition for
    the plan and the totals; per field part and Type, over the unboxed target entries, the
    corrected interface energy by the replacement form (the raw one with nothing served,
    bit for bit), the near-edge energy by cause and by word, each record's thin energy, and
    the cell ledgers' identities (the classes' areas against the owner cells' per entry;
    the energies against the raw one, not read where an element carries no samples). No
    run reaches it yet; every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the per-entry rows (lane idv2-wire, W4d; ruling WR-R9):
    a served model's energy is kept per sub-slot and a section run's per sub-interval, each
    surface sample is given its unit, and per field part every target entry gets its row:
    with one unboxed entry of a Type the Type's total; with several the served energy
    shared by the thin energy of each unit (a record without units by its own), the rows
    that took a share of a unit lying in two entries counted with that share, the rows'
    sum checked against the total; a boxed entry NOT-EVALUATED. No run reaches it yet;
    every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the energy-consistent total's stored side and its sum
    (lane idv2-wire, W5a; rulings WR-R2 Q6, WR-R4 (4), decision 2572): the cut-cell rule's
    device caller for the cells of one partition (one segment set, the wanted slots, the
    integrand a parameter; each element built only for the slots a grid finds near it, the
    value of the one-cell form bit for bit); the served records' cell form energy a^T D a
    over the assigned sub-slots or a run's stations where the build's cell form is read,
    else its pieces counted by the cell state's word; E_cons = E_raw - SUM over the served
    pieces with D of [E_dev - a^T D a] as one exact sum and the covered share. The cell
    read's unit leaves the exact list (its decisions are tolerance tests). No run reaches
    it yet; every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the device cells and their energies (lane idv2-wire,
    W5b; contract 3.3, ruling WR-R2 Q5 (A)): the device's own claim-plane segments (the
    owner cells' set that partitions the surfaces) cut where a sample's class may change
    (the runs' ends and raw sub-intervals, a stored model's cover ends), each piece classed
    at its midpoint as the surfaces' samples are; per field part the served records' slots,
    a wedge node's point site where its own class differs from a neighbour's (its wedge
    region keeps the node's class; one at an owner boundary counted); the cut-cell rule's
    energies of those cells on the served records (the value, its bar, the part with D).
    A raw owner's relabelling is one definition for the cut and the cells. No run reaches
    it yet; every output file is unchanged. The section pass of the serving takes its own
    fields and the station walk's section integrand (ruling WR-R10; the walk's integrand
    taken from the Maxwell lane as it is): today's arithmetic by default. Also taken from
    that lane (ruling WR-R11): the cut-cell rule integrates a vector-valued element's field
    at its order + 1, and the class table accepts a whole field's records.
  - IDENTIFICATION v2, THE WIRING, the run's serving after the solve (lane idv2-wire, W6a;
    contract 1 S8-S11): one driver from the route the seam holds and the solved fields
    (potentials in volts; Palace's energies and the interface density with its joule) to,
    per excitation, the totals, the per-entry rows, the ledgers' identities, the device
    cells' energies and the energy-consistent total, and MA's numbers of what was served
    (ruling WR-R12: a served build's stored MA tail bound against a named 2 percent bar and
    its r_bar; the share beyond it, the share with no record, the mean and largest bound).
    No run reaches it yet; every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the electrostatic run's inputs and rows (lane idv2-wire,
    W6b-1; rulings WR-R2 Q1, WR-R12): the coverage status of a cell from its shares is one
    function (today's cells call it unchanged); the participation table holds the new
    route's fields (the column 'p corrected over the raw total', on that route's table only;
    the flags MA-LIBRARY-UNCONVERGED and ECONS-PARTIAL; the sentence that the route's
    resolution is not evaluated yet); the run's inputs from Palace's solve (the surface
    density is Palace's interface coefficient at E = -Grad V, formed once a part on every
    rank) and the rows of a source. No run reaches it yet; every output file is unchanged.
  - IDENTIFICATION v2, THE WIRING, the electrostatic run on the new route (lane idv2-wire,
    W6b-2; contract 6; rulings WR-R12, WR-R14): with the switch on and a Version-4 library
    a full electrostatic run without adaptive rounds no longer stops after the lookup: the
    operator takes the raw form at construction, the run solves, and after the source loop
    the held route is served once over every source; surface-participation.csv gets the
    rows (p corrected over the energy-consistent total, the new column over the raw total,
    the coverage word from the near-edge energy and its raw part, every row DO-NOT-USE
    until the new route's resolution census exists), the run prints per source the totals,
    the ledgers' and the rows' lines and per Type the coverage line, palace.json gets
    SurfaceResponse.V2Serving, and PatchEnergy writes surface-response-owners.csv.
    An eigenmode or driven full run and one with adaptive rounds stop by name after the
    lookup; a PreflightOnly run's census record is reworded. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE WIRING, a section run raw as a whole (lane idv2-wire, the
    end-to-end case; ruling WR-R9): a served section run whose every sub-interval holds a
    clipped station no longer stops the run as if its section stored no response of a Type:
    its served energies are 0 a Type and its whole length is raw, counted by STATION-CLIPPED.
    A section storing no response of a served Type still stops. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE WIRING, the surface density at a sample outside its element
    (lane idv2-wire, the end-to-end case): the owner cells' signed parts have samples
    outside their boundary element, on its plane; the new route's density now reads the
    element's own field there (the decomposition is exact for it) instead of stopping the
    run; a sample off the element's plane, or a map that does not converge, still stops.
    Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE WIRING, the stored 3D models' wall load in the stored wall's
    measure (lane idv2-wire, the end-to-end case): the walk integrates the device's
    potential over the placed wall in the mesh's length unit, the stored gauge and wall
    basis are in um; the load is now scaled to um^2 before its projection. Before, a run
    whose mesh unit is not 1 um (every Palace run: the mesh is nondimensional) served
    amplitudes too small by the square of the length scale and energies by its fourth
    power. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE WIRING, the runs' arclengths in the owner cells' unit (lane
    idv2-wire, the end-to-end case): the hand-over writes a run's [s_lo, s_hi) in the
    station file's length unit, the owner cells' feet are in the identification's; the
    cells' class table now holds each run in the owner cells' unit, and the classifier and
    the device cells read it. Before, on a mesh whose file unit is not the identification's,
    a few runs at the chains' starts took every sample and device cell: the other served
    runs added their served energy without subtracting their thin energy. Switch-off
    outputs unchanged.
  - IDENTIFICATION v2, THE WIRING, the surface density's plane bar (lane idv2-wire, the
    end-to-end case): a sample is a point of its element's plane within 1e-10 of the
    element's scale plus 64 ulps of its coordinates; the bar without the ulps stopped a run
    on a sliver far from the origin of a nondimensional mesh. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE WIRING, a served record without a target region (lane
    idv2-wire, the end-to-end case): one predicate for the totals U_T and the per-entry
    rows: a served record whose net thin energy and net area over a Type's unboxed entries
    are both exactly 0 (signed copies of one region cancelling) enters neither; before, the
    rows stopped on it while U_T silently gained its served energy. Switch-off outputs
    unchanged.
  - IDENTIFICATION v2, THE WIRING, the energy-consistent total's guard (lane idv2-wire,
    ruling WR-R17 (3)): a served record read with its cell form (D-READ) whose device cells
    were not evaluated adds nothing to E_cons and is counted under D-NOT-EVALUATED (the
    total then reads ECONS-PARTIAL); before, its stored cell energy was added against a
    device energy of 0 that had not been formed. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE WIRING, the guard counts pieces only (lane idv2-wire, the
    end-to-end case): a D-READ record with neither a device cell nor a stored cell energy
    (every station of its run left out: raw as a whole by its run's word) holds no piece
    and is not counted under D-NOT-EVALUATED; the twins' all-clipped runs had made the
    rows read ECONS-PARTIAL with nothing missing. Switch-off outputs unchanged.
  - IDENTIFICATION v2, A STORED SECTION SERVED MIRRORED ACROSS ITS SHEET (lane idv2-wire,
    ruling WR-R22): a section is stored canonical (its own substrate at y < 0, the facing
    sheet at y = +g); its frame's up at a member station is now the normal of the member's
    own sheet away from the member's own substrate (`SectionStationSz`, one definition for
    the station walk, the group points and the hand-over's section s_z), never decided by
    the entry's side. Before, an entry built on a sheet with its substrate above (side +1)
    was placed with its substrate in the device's gap: in main's station walk since the P7
    package, where only the dumps ran (no product value was wrong); no case saw it because
    every case's expected frame was written by the same rule. A served section station
    whose frame would place its substrate off the member's side stops the serving
    (SECTION-FRAME). Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE SECTION LOOKUP SPREAD OVER THE RANKS (lane idv2-wire, ruling
    WR-R25 (A)): the stations' answers (`FindStation`) were made on the root alone, every
    station against every stored section of its bucket: a chip's 2.3 M stations against
    14,392 sections did not end within 90 minutes. `SpreadStationAnswers` broadcasts the
    lookup's section entries once from the root (each one's problem and the rows
    `FindStation` reads), answers the stations in contiguous blocks in their order, one a
    rank, and gathers the answers on the root, where the runs, the 3D lookup and the
    hand-over are formed as before: the hand-over is the same to the byte at any process
    count; a rank's failure is a named stop told on every rank. The wiring prints a line of
    stage times (the store read; the section lookup with its stations, representatives,
    buckets and pairs tested; the 3D lookup and the runs). Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE INDEX INSIDE A SECTION BUCKET (lane idv2-wire, ruling WR-R25
    (B)): a station is tested by `Within2D` only against the representatives of its bucket
    that the index's windows find (`LibraryLookup::SectionCandidates`), by two necessary
    conditions of the end clause (`SectionEnds`): an end of the station at depth has an
    end of the representative of its side and label within t R (the two ends nearest the
    edge, intersected); a station with no end at depth but its served edge is met only by
    representatives whose ends at depth lie at |x| > a - 2 t R. Representatives whose
    problem fails its own checks are always tested. The same representatives are found
    within t and refused in the same order as by the plain scan, so every answer is
    unchanged. Switch-off outputs unchanged.
  - IDENTIFICATION v2, STAGE TIMES OF THE SERVING (lane idv2-wire, ruling WR-R25 (A)): a
    full electrostatic run with a Version-4 library prints the serving plan's seconds and
    those of the serving after the solve and of each of its stages (the stored models, the
    fallback set, the section pass, the canonical gather, the covers, the surface cells
    cut, the cells' ledgers, the device cells' energies per part), each with the root's
    high water. The device cells' cut-cell rules are formed once a geometry (one tree for
    all the owned slots of an element; kept and applied to every field part whose cells
    are the same), their counts and seconds in their stage line (rulings WR-R33, WR-R34);
    every value bit for bit as before. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE BOXED ROWS (lane idv2-wire, rulings WR-R31, WR-R37, WR-R38): a
    boxed target entry of a full electrostatic run with a Version-4 library is evaluated by
    the rule of the rows between entries, whether or not the run has unboxed entries: the
    box's raw thin energy, less each served record's thin near-edge energy inside the box
    (the box's own copies, the region of the raw row), plus each served unit's energy by
    its share in the box, formed from ONE quadrature: the samples of the unit's Type's
    whole (every target face of the Type once) that lie in the box over all of them, so a
    share lies in [0, 1] (a guard stops otherwise); the box's copies are not used for the
    share, their quadrature differing from the whole's where the box's planes cut an
    element. A unit across the box's edge is crossing: counted, with the served energy it
    carries; the box's and its complement's corrections sum to the Type's whole correction
    (a line; a stop above its bar); the box's coverage is its own raw share. The per-owner
    file gains one column a boxed entry (each record's thin energy inside the box).
    Unboxed runs and switch-off outputs unchanged.
  - IDENTIFICATION v2, THE DEVICE CELLS' RULES KEPT ACROSS PARTS (lane idv2-wire, ruling
    WR-R41): when the device cells of an electrostatic part differ from those of the part
    whose rules are held, on the same space, each element whose near segments (bit for
    bit, in their order) and owned slots (up to an order-kept relabelling) are the held
    rules' keeps its rules and the others are built: the rules and every value bit for bit
    those of a fresh build; the rules' stage line counts the elements kept; the rules are
    freed after the last part. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE STORE READ OVER THE RANKS (lane idv2-wire, ruling WR-R41): a
    full electrostatic run with a Version-4 library reads its entries' files over the
    ranks (each rank a block of the index's served builds: entry.json's bytes and whether
    entry.npz exists) and the root reads the library from those bytes, with every check as
    before; a block a rank could not read is read by the root. Its stage line gives the
    files' seconds and the blocks received. Every value and output bit for bit as before;
    switch-off outputs unchanged.
  - IDENTIFICATION v2, THE 3D LOOKUP'S CONTACTS OVER THE RANKS AND THE MEMORY BY STAGE (lane
    idv2-wire, ruling WR-R41): the candidates' SHEET contacts of the 3D entries the lookup
    offers are read over the ranks (each rank a block, parsed from the entry.json bytes the
    store read holds) and taken by the root's lookup once each; a build a rank could not
    read is read by the root. The 3D lookup's stage line splits its seconds (the contacts
    read over the ranks, the owners' Find3D, the contacts read on the root with their
    archives' bytes, the WEDGE nodes); every serving stage line and the 3D lookup's give
    the memory over the ranks (current and high water: the largest rank and the sum).
    Every value and output bit for bit as before; switch-off outputs unchanged.
  - IDENTIFICATION v2, A POINT READ ON THE METAL IS A POINT THE MAP READ (lane idv2-wire,
    ruling WR-R50; VALUE-CHANGING on the new route): the lookup's group map records, per
    3D candidate, the SHEET contact rows it did not read (off the device's metal, or nearer
    its edge than the matching tolerance and the overetch depth) and the hand-over carries
    them; the serving's group potentials (the gauge and the spread check, P7-R7) and the
    contact pieces read none of them. Such rows read the gap field near the metal's edge,
    which grows as a finer mesh or a higher order resolves it, so a served owner could turn
    CONDUCTORS from one adaptive level to the next; they no longer bias the group's mean.
    The rows not read are counted in palace.json (ContactUnreadRows3D and
    ContactUnreadPlacements3D beside the contact counts) and listed per candidate in the
    hand-over's dump. No bar changes. Switch-off outputs unchanged.
  - IDENTIFICATION v2, NO GROUP POINT BEYOND ITS PIECE (lane idv2-wire, ruling WR-R53;
    VALUE-CHANGING on the new route): a section run's group whose widest interval is
    half-open (its metal runs to the section's side) and not wider than twice the matching
    tolerance has no point on the device's metal that the match guarantees: its point,
    2 t inside the closed end, lay beyond the piece and the wall's side. Such a group is
    now not read and its run is raw by the existing word GROUPS, as a closed interval that
    narrow already was (59 of the rebuild's 22,545 stored sections hold such a group).
    Switch-off outputs unchanged.
  - IDENTIFICATION v2, A SECTION'S CONTACT PLACES NOT READ, MADE WHERE THE GEOMETRY IS
    MATCHED (lane idv2-wire, ruling WR-R54): the lookup records, per section candidate,
    the contact places of the stored section (a sheet and a side of the wall where a
    stored interval reaches that side) that the station's own device cross-section does
    not hold: there the device's metal ends inside the wall, nearer the side than the
    matching tolerance, where the match compares no end, so a stored contact read there
    would read the gap field beside the metal's edge. The places are part of the answer
    (a run splits where they change), the hand-over carries them and its dump lists each
    by key (run_unread_places.npy: stretch, s_lo, s_hi, entry, sheet, side). Switch-off
    outputs unchanged.
  - IDENTIFICATION v2, THE SECTION RUNS READ NO CONTACT AT A PLACE NOT READ (lane
    idv2-wire, ruling WR-R54; VALUE-CHANGING on the new route): the serving hands the
    served build's places not read to the sections at their stations, and the contact
    check of a section run (the departure of a group's runs from their mean, WR-R27)
    leaves out every contact run at such a place; the group's potential is still read at
    its group point, and no bar changes. On the census lane's level meshes 5 and 6 of the
    pocket twin every section run's departure above a quarter of the bar came from one
    such contact, read off the device's metal beside its edge; it grew as the mesh was
    refined, so runs turned raw CONDUCTORS from one level to the next. palace.json counts
    the contact runs and the places left out and the (run, group) pairs left with no
    place read, where the check is blind (ContactUnreadRunsSections,
    ContactUnreadPlacesSections, ContactBlindGroupsSections beside the contact counts).
    Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE STORED ENTRIES HELD BY ENTRY, NOT BY EVERY RANK THAT TRIES THEM
    (lane idv2-wire, ruling WR-R58): the stored models' placements and the section runs go
    to their ranks ordered by their first candidate's row in the store index, then in the
    same work blocks as before, so the items of one entry lie on the consecutive ranks
    their work spans. The builds held summed over the ranks are then at most the distinct
    first candidates plus the ranks, plus the further candidates a rank reads, instead of
    growing as ranks times entries (a chip at 192 ranks held each 3D model 14 times and
    each section 10 times). The two stage lines print the builds held summed over the
    ranks beside the distinct builds. Served numbers unchanged. Switch-off outputs
    unchanged.
  - IDENTIFICATION v2, A WINDOW'S STRETCH IN TWO PIECES IS ONE CHAIN FOR ITS SUB-SLOTS
    (lane idv2-wire, ruling WR-R61; VALUE-CHANGING on the new route): the cut hands a
    window's stretch one polyline a split piece; where its claim spans two pieces of one
    chain, the stored sub-slot (one chain over both) was assigned to each piece alone and
    ran past that piece's end by the other's length, so the owner read SLOTS and went raw
    (1,229 stored-model owners of a chip at its first excitation, 16 % of its near-edge SA
    energy). The candidate's mapped stretch now joins a piece whose last point is another's
    first (within 1e-12 of the stretch's length, the rule of a run's end at a node); pieces
    that do not meet stay apart; the rule's bound of twice the matching tolerance at an end
    is unchanged. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE STORE INDEX HELD ON THE ROOT ALONE (lane idv2-wire, ruling
    WR-R58): the serving read the whole Version-4 index on every rank; the root now reads
    it, and each rank gets the index's header and the rows of the builds its block may
    read (with each box entry's parent, by the box_of of its entry.json) and their keys'
    refusals: every build reads as from the whole index (a case over the 165 planted
    faults). The stage lines print the index rows held. Outputs unchanged.
  - IDENTIFICATION v2, THE NEAREST SEGMENT OF A CUT CELL BY A TREE (lane idv2-wire, ruling
    WR-R58): above 64 segments a cell keeps a tree of their boxes, and the nearest distance
    and foot slot of a rule's sample are found by descending it, with a round-off margin:
    the same distance to the bit and the same foot as the scan of every segment (a case on
    random, tied and far points). Outputs unchanged.
  - IDENTIFICATION v2, A SECTION STATION'S LOAD DROPPED ONCE ITS K-VECTOR IS FORMED (lane
    idv2-wire, ruling WR-R58): the walk kept every station's load to the end of the
    section pass; it has no reader after its K-vector and energies are formed, and is
    emptied there. Outputs unchanged.
  - IDENTIFICATION v2, THE FREED MEMORY GIVEN BACK (lane idv2-wire, ruling WR-R58): after
    the stored models' held builds and after the section pass's held sections and runs
    (now dropped once their records are formed), the heap's free pages are given back to
    the system (glibc's malloc_trim); the stage lines print the bytes given back. Outputs
    unchanged.
  - IDENTIFICATION v2, A CONDUCTOR AT TWO PRESCRIBED POTENTIALS IS NAMED (lane idv2-wire,
    ruling WR-R66 (4)): an electrostatic run on the new route prints one line naming the
    device's connected conductors whose boundary attributes (their faces' and the merged
    copies') are listed under two or more of PEC / Ground, a Terminal, a PrescribedPotential
    or its terminal attributes, and palace.json counts and lists them
    (SurfaceResponse.V2Serving.TwoPotentialConductors: the conductor, its name in um, its
    words and attributes). Such a conductor is held at 1 V and 0 V at once (a terminal
    configuration made by attribute must hold one potential a connected conductor); the
    stored models' contact check refuses its owners as CONDUCTORS. Never a stop. Switch-off
    outputs unchanged.
  - IDENTIFICATION v2, A NOT-BUILT OWNER WITHOUT A RUN OF ITS OWN IS RAW IN THE PLAN (lane
    idv2-wire, ruling WR-R61 (ii)): a 3D owner whose model is NOT-BUILT and whose stations
    were all left unhanded (NOT-SECTION) holds no run, so no section can serve it: the
    serving plan's line and counts now book it raw by its word NOT-BUILT, not under
    'sections NOT-BUILT'. Its cells read NOT-BUILT in the coverage line as before; no energy
    moves. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE PER-OWNER FILE NAMES ITS RECORDS BY KEY (lane idv2-wire, rulings
    WR-R47 (2), WR-R42): `surface-response-owners.csv` replaces its column 'owner' by two
    named columns, 'owner h (hand-over index)' and 'owner c (canonical index)' (the axis of
    the owner cells' arrays; -1 for a section home's run, keyed by its run), and gains per
    boxed target entry the column 'served in box <index> (J)': the record's served energy
    given to that box, so that a boxed row reads by hand as its raw energy minus the
    records' thin energy in the box plus their served energy in it. Switch-off outputs
    unchanged.
  - IDENTIFICATION v2, THE PER-OWNER FILE NAMES THE STORED ENTRY OF EACH RECORD (lane
    idv2-wire, ruling WR-R47 (2)): `surface-response-owners.csv` gains the columns 'stored
    list' (Entries3D or Sections), 'stored key' and 'stored build': the entry of the store
    that served the record, from the index the run read ('-' where the record is not
    served). No value moves. Switch-off outputs unchanged.
  - IDENTIFICATION v2, A 3D STRETCH OF AN OWNER RAW BY A SIDE WORD IS RAW IN THE STATION
    LEDGER (lane idv2-wire, MINORS 150): the stations of a 3D owner's stretch whose owner
    row carries OFF-PLANE or METAL-SIDE-UNDECIDED are no longer handed to the lookup (they
    were handed and left uncounted); they are counted raw by that word in the station
    ledger, as a section home's are (ruling P6-R123). No station of the twins or the chips
    is of this kind. Switch-off outputs unchanged.
  - IDENTIFICATION v2, RAW-SIDE IS A WORD OF THE OWNER CELLS' LEDGER (lane idv2-wire,
    MINORS 147): the cells of an owner the split stage leaves raw by a side word (OFF-PLANE,
    METAL-SIDE-UNDECIDED) are booked under their own label RAW-SIDE, not under
    RAW-STATION-CHECK: the owner cells' line reads 'raw owners <n> RAW-STATION-CHECK, <m>
    RAW-SIDE (...)', the dump's JSON counts 'RAW-SIDE owners' (the key 'RAW-STATION-CHECK
    owners by the split stage's side words' is gone) and lists RAW-SIDE among its face
    columns and crossing causes, `OwnerCells.face.npy` gains that column before the owners'
    sum (11 columns), and the coverage line names the word. No energy moves.
  - IDENTIFICATION v2, THE SERVING NEVER READS AN OWNER'S KEY END APART (lane idv2-wire,
    MINORS 144): stated at the cell classifier and pinned by a case (the canonical key's
    direction and metal side flipped together leave every class and energy bit for bit).
    Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE WALK'S EXTRA SEGMENTS (lane idv2-wire; the Maxwell route's named
    edit of the station walk, ruling WM-R28, taken byte for byte): a section integrand may
    give per station extra segments in the stored section's coordinates (it is given the
    stretch's places the lookup did not read, ruling WM-R37) that the same walk walks and
    never loads, their pieces told before the station's read; without them the walk is
    bit-equal (the electrostatic route gives none). Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE IMAGE DECIDES IN THE LOCATORS AND THE EXTENDED REFERENCES (lane
    idv2-wire, ruling WR-R81; E-21's rule and bar): on a cell that is not a linear simplex,
    the new route's locators (the walk, the stations' and the walls' vertex location) find
    a point whose inverse map did not converge when the returned reference point lies inside
    the cell by its geometry's check AND its image within 1e-10 x the cell's scale + 64 ulps
    of the point (before: the flag alone dropped it); ExtendedReference on such a cell keeps
    its reference point when its image is within that bar, else the serving stops by name
    on every rank at its section pass. The points so accepted are counted: one stage line
    and `palace.json` `SurfaceResponse.V2Serving.PointsUnconvergedAcceptedByImage`. The old
    route's locator is unchanged by construction (the option is the new route's alone); on
    linear tetrahedra nothing moves. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE SERVING ROUTE DOCUMENTED (lane idv2-wire, W8): the reference gains
    the section 'Identification v2: serving a Version-4 library (electrostatic)' (the
    developer route and its DO-NOT-USE rows; the corrected participation over the
    energy-consistent total at fixed trace; the sentence for designers, a terminal
    configuration made by attribute must hold one potential a connected conductor; the
    order of serving and its run-time fallbacks; the totals and their formulas; the
    coverage line and the ledgers; the device cells; the per-record file's columns and
    axes; the stage and memory lines; the samples and points accepted by their image) and
    the guide a paragraph for designers. The switch-on line printed at the seam now says that
    an electrostatic run with a Version-4 library also serves the route's own corrected
    surface participations (p corrected = U_T / E_cons at fixed trace; DO-NOT-USE rows).
    Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE STORE READ STOPS ON A ROW REFUSED AT THE READ; THE BUILD NAMES ON
    THE ROOT (lane idv2-wire, the fix round of the three reviews: rulings WR-R75, WR-R77):
    a row of the checked index whose entry is refused when the wiring reads it (a file
    missing or changed since the index was written) now stops the run by name on every rank
    (the count of such rows and the first one's build, check and problem) instead of
    vanishing from the lookup unseen; the index's build names are held on the root alone
    (the serving plan, their one reader, runs there); a failure of the index rows a rank
    holds is told on every rank before the next collective; one constant for half the SMP
    quantum (5e-7 um, the value of both former names); the serving's stops and comments name
    no lane. No value moves on a store whose entries are what its index says. Switch-off
    outputs unchanged.
  - IDENTIFICATION v2, THE CONTACT RULE'S ONE ROUND-OFF BAR (lane idv2-wire, rulings WR-R77
    (i), WR-R83): on the electrostatic route a group's spread and a contact run's departure
    are both read over the drive (the excitation's largest |phi|) and refused (CONDUCTORS)
    beyond one bar, the square root of the unit round-off (about 1.5e-8): every point read
    lies on prescribed metal, so a reading departs from its conductor's potential only by
    round-off, while a true mismatch is a difference of prescribed potentials. The former
    2 % bars (of the wall's largest |phi - V_0|, and of the drive with a 1e-3 floor) leave
    this route; the Maxwell route keeps its own. `palace.json` prints both checks' margins:
    `SpreadLargestPassing` and `SpreadSmallestRefused` beside the departure's, which are now
    over the drive. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE LOOKUP'S CASES OF THE FIX ROUND (lane idv2-wire, ruling WR-R75,
    review A's minors 1, 3, 5 and 8): the section index against the plain scan of its
    bucket on 4,351 drawn and adversarial representatives and 5,294 stations, and mode
    (ii)'s bound a - 2t (`test-identificationv2lookupscan.cpp`); the spread over the ranks
    compares the refused pairs of input-refused sections; the station walk's comparison
    reads the amplitudes (a served station's load is emptied once they are formed). The
    section lookup's stage line prints the section entries' bytes sent to every rank. No
    value moves; switch-off outputs unchanged.
  - IDENTIFICATION v2, THE SECTION-FRAME GUARD MADE REAL (lane idv2-wire, ruling WR-R75,
    review A's minor 6): on the root, before the run's lookup is handed on, every stored
    section with a facing sheet that a station's candidate would place is checked against
    the device's own facing sheet: its height up the z axis from the station's sheet, placed
    by the candidate's s_z, is the device's within the matching tolerance t (the lookup's
    own gap bar), or the run stops by name (SECTION-FRAME) on every rank. The former guard,
    formed from the frame it checked, is removed. No value moves; switch-off outputs
    unchanged.
  - IDENTIFICATION v2, THE SERVING'S PIECES AND PLACEMENTS (lane idv2-wire, ruling WR-R77
    (iii), (iv) and m7): two pieces of an owner's stretch are one chain where one's last
    point equals the other's first exactly (the cut hands both the same point; no length
    tolerance); a served record carries its piece count (a placement's sub-slots, a run's
    one where a sub-interval of it is kept), and the served pieces whose device cells were
    not evaluated are counted by it, never read off a stored energy that is zero; the
    placements reach their ranks in one bucketing pass. Switch-off outputs unchanged.
  - IDENTIFICATION v2, DO-NOT-USE BY THE ROUTE'S OWN RULE (lane idv2-wire, ruling WR-R78,
    review C's minor 1): every row of the version-4 route reads DO-NOT-USE by its own
    clause until the route's resolution census exists, not by the absence of that census's
    input. No word moves; switch-off outputs unchanged.
  - IDENTIFICATION v2, MODEL-MALFORMED AND THE ROOT'S STOPS (lane idv2-wire, rulings
    WR-R77 m6 and m7, WR-R78 m4, WR-R86): a taken stored model the product cannot use (its
    wall's sheet flags not one a vertex, or no stored response of a Type) refuses its
    placement to the owner's own station runs under the new run-time fallback
    MODEL-MALFORMED (on the coverage line, in `palace.json`'s `ByCause` and the per-owner
    file), never a stop: the library holds a model the product cannot use, a builders
    defect. The rows and the per-owner file formed on the root after the serving's last
    collective tell a failure on every rank by name. The section pass's stage line prints
    its bytes held on every rank. A compile-time check keeps every cause named. Switch-off
    outputs unchanged.
  - IDENTIFICATION v2, A BOX'S SHARE NEVER STOPS A RUN (lane idv2-wire, ruling WR-R78,
    review C's major 1): the owner cells' samples are signed, so a served unit's share of a
    box can fall outside [0, 1] where the box's plane splits a leaf from its negated
    samples; such a share is booked clipped to the nearer end and counted with its served
    energy on the rows line and in `palace.json`'s `BoxedRows` (`ClippedShares`,
    `ClippedServed`), never a stop; the box's line still closes. Switch-off outputs
    unchanged.
  - IDENTIFICATION v2, THE MAXWELL LANE'S NAMED EDITS E-22 AND E-23 TAKEN (lane idv2-wire,
    rulings WM-R60, WR-R87, WR-R88): the causes' names in one table of the header for either
    route, holding the ninth, MODEL-MALFORMED; the per-owner file's writer with an optional
    frequency and excitation a source (a Maxwell run's; an electrostatic run's file is
    byte-equal), beside the collective writer of the electrostatic route. Switch-off
    outputs unchanged.
  - IDENTIFICATION v2, A SECTION RUN KEPT WHOLE WHERE ONLY ITS PLACES NOT READ CHANGE (lane
    idv2-wire, ruling WR-R75, review A's major 2): the hand-over no longer splits a run of
    equal answers where the contact places the lookup did not read change (a split moved
    served numbers through the per-run sliver and sub-interval rules); the run carries its
    pieces of places (`StationRun::places_s`, `places`), mapped from the cells' arclength to
    the stretch's (`SectionStretch::places_xi`), and each station of the walk reads its own
    piece's places (`UnreadPlacesAt`); the counts of places, runs and blind groups are
    summed over the pieces; the dump's `run_unread_places.npy` names each piece's span.
    Switch-off outputs unchanged.
  - IDENTIFICATION v2, A SECTION GROUP READ AT EVERY INTERVAL (lane idv2-wire, ruling
    WR-R77, review B's major 1): a served section's group was read at its widest interval
    alone, so a device holding another conductor at one of the group's other intervals
    (a partition the match cannot tell) was served unseen; `SectionGroupFramePoints` now
    gives a point at every interval of the group with a guaranteed point on the device's
    metal (the rules of a point unchanged), placed at every station, and the group's spread
    over them is its check (CONDUCTORS where they differ). Switch-off outputs unchanged.
  - IDENTIFICATION v2, A RECORD'S THIN ON AN ALL-BOXED TYPE (lane idv2-wire, ruling WR-R78,
    review C's minor 2): a Type whose every target entry is boxed formed no thin energy of
    its records, so the per-record file's thin columns and palace.json's MA block read 0;
    such a record's thin is now its Type's whole's energy of it (`ThinFromWhole`), and that
    Type's U_T still reads "no entry". Served and corrected values unchanged. Switch-off
    outputs unchanged.
  - IDENTIFICATION v2, THE PER-OWNER FILE SAYS WHICH TYPES A RECORD HOLDS (lane idv2-wire,
    ruling WR-R77, review B's minor 4): a served record with target area but exactly 0 thin
    energy (a region at 0 field) entered U_T unseen; surface-response-owners.csv now has
    `holds_SA`, `holds_MS`, `holds_MA` (1 or 0: the totals' one predicate,
    `HoldsTargetRegion`, over the Type's unboxed entries, else its whole); and review B's
    minor 5: palace.json's counts of the section runs' places not read carry their energy
    beside them, `ContactUnreadServedShareSections` (per Type, the served energy of the
    runs holding any over that of every served record, `UnreadRunsServedShare`). Values
    unchanged. Switch-off outputs unchanged.
  - IDENTIFICATION v2, THE BOXED ROWS: ONE PASS A TYPE AND THE TWO QUADRATURES' GAP (lane
    idv2-wire, ruling WR-R78, review C's minors 3 and 5): the boxed rows of a Type are
    formed in one pass over the labels of its whole and boxes (`BoxRowsOf`; before: every
    label of the whole walked once a box); each boxed row now says how far its two
    quadratures apart are: `QuadratureGap` in `palace.json`'s `BoxedRows` (J: the served
    energy the row gives the box by the whole's own samples, its share, less the same with
    every share from the box's copies instead, `CopiesBoxServed`), and the rows line prints
    the largest over a box's value. Values unchanged. Switch-off outputs unchanged. With
    review C's minor 6, four cases for its four surviving mutants: a rebuild of the cells'
    rules where a near segment keeps its first point with another direction, and under
    another tie tolerance; two Types on one boxed face (each box's share its own Type's
    whole alone); two parts with one segment list and another wanted list.
  - IDENTIFICATION v2, THE SERVING ROUTE'S DOCS AFTER THE FIX ROUND (lane idv2-wire, W8's
    second half; rulings WR-R75, WR-R77, WR-R78, WR-R86, WR-R89, WR-R90): the reference's
    section on serving a Version-4 library gains the contact check's one round-off bar and
    its margins, a section group read at every interval, the named limit of a stored model
    with a facing sheet (it serves only where the device's facing distance equals the
    stored one to round-off), the places not read and their served share, the two stops of
    the library (a row refused at the read, SECTION-FRAME), MODEL-MALFORMED and what a
    designer does, GROUP-UNMAPPED for a designer, the exact joins and the piece count, the
    boxed rows' clipped shares and their two quadratures' gap, and the per-record file's
    holds columns. No code changes.
  - IDENTIFICATION v2, THE NARROW RE-CHECK'S MINORS (lane idv2-wire, ruling WR-R95): a
    MODEL-MALFORMED model is told with its reason on the rank that takes it; the run-time
    fallbacks that send a 3D owner to its own station runs are one named rule
    (`OwnRunsAtEveryPart`) with its case; a compile-time check ties the causes' count to
    their last value; cases for a section group's spread at the round-off bar and for a
    row refused at the store read at its call site; the reference says what the unread
    places' share bounds (no summary word reads it) and that the 3D contact check is
    implied by the spread check, and words the bar as 2^-26. No value moves; switch-off
    outputs unchanged.
  - IDENTIFICATION v2, PACKAGE P5, THE WINDOW SPLIT AND THE CAPS (in progress; design note
    version 5, rulings P5-R1..R29; on no path yet: its commits 1 to 5 run on recorded inputs
    in unit tests only, the seam's call is commit 6): `identificationv2split.hpp` holds the
    package's typed lists (the recorded form of P3b's claims, conductors, kept device, items,
    section homes and its one metal query; the cut problem; THE ONE OWNER LIST with the bit
    WHOLE_LOOP) and its constants; `identificationv2split.cpp` (an array unit, contraction
    off) the stretches and the TRUNC_COND runs, the regions within one layer, and the capped
    cut of a stretch at its claim bounds and P2's A10 start, slivers never dropped; the joins
    of short pieces under the caps with the order-free rule for short - long - short (the
    shorter joins, within tau neither) and the one-round merge of a region's units by unique
    mutual nearness; the region template test (a region that is one TURN member of P2's
    reading with nothing but its context within 3 R: no END, C, F, W or dielectric edge, no
    truncation patch, no face but a parallel metal plane, whose gap it reads); the content
    cap (the metal edge length within 3 R of a group in 3D, each sub-edge counted once; a
    group over 60 R has each piece's zero claim measured, then ONE halving and re-merge, and
    what stays over is served raw by its content) and the split of the non-section claims
    from the stretches to the capped groups. The split's recorder (base 13's frozen reference
    on 30 random dense layouts of its caps test, no port declared) and its fixtures: the unit
    test reads them through the npy bridge and equals the reference's non-section owners;
    the split bridge serves the C++ owners to the reference's own caps test.
    `identificationv2cut.cpp` (an array unit, contraction off): the cut of a window and of
    a corner member at MODEL_CUT_R by one call of the metal query (the kept edges of the own
    and the facing sheet, each named by the device conductor of the metal under it; OWN of
    one or two conductors, three refused; the junction gap of two conductors of one sheet
    closer than 0.25 R; other-conductor metal of the facing sheet by an edge or by area; the
    outer faces in the cut with their class, LEAVES-DEVICE) and THE ONE OWNER LIST (the
    section homes copied bit for bit; the split's owners and the raw TRUNC-COND runs with
    every end at a claim end taken as handed and every own end converted once to the kept
    arclength, so the spans partition every chain). The recorder adds the section homes and
    the reference's cuts; the unit test equals them. The review's follow-up: the cut's cases
    pin the gather's 0.1 R band for the junction gap and for W1, the facing layer alone for
    W1 by area, the facing sheet gathered in plan, the corner cut's owner, the reasons of a
    window across a loop's start and the owner list of a loop without anchors from every
    start; the conversion refuses a position outside its chain; the cut problem holds the
    factor to um, set at the seam. No output, key,
    schema or value changes with the switch on or off.
  - IDENTIFICATION v2, PACKAGE P5, THE SPLIT STAGE AT THE SEAM (commit 6; rulings P5-R32,
    R33; switch on only): after P3b's device stage, on the root, from P1's chains, P2's
    reading, P3's map and layers and P3b's lists (now P3b's own types), the split, THE ONE
    OWNER LIST and the cut problems of every window and corner member
    (`identificationv2splitstage.cpp`); one summary line and, in the pass's directory, the
    owner list, the cut problems and a manifest (`split.json`), its seconds in `stage.json`.
    An owner holding a claim of P3b's station check carries the bits STATION_CHECK /
    OPEN_FACE and is RAW as a whole (counted with its length beyond the flagged claims). A
    count formed in double out of its type is a named stop of every process. Nothing is
    served by the stage yet; with the switch off no line of it runs.
  - IDENTIFICATION v2, PACKAGE P5, THE CLAIMS AN OWNER HOLDS (ruling P5-R34; switch on
    only): a claim is held by a window when its spans cover more of it than the
    identification's resolution (a claim no longer than that by the span holding its
    midpoint); a window that only touches a claim at a loop's start no longer holds it, so
    a flagged claim there leaves no neighbour raw. The reason of every owner is unchanged.
  - IDENTIFICATION v2, PACKAGE P5, THE CUT HOLDS THE METAL ON ITS LEFT (rulings P5-R38,
    R40; switch on only): the split stage reads the statement's metal side of each chain;
    the cut of a chain read with the metal on its right takes its pieces and its served
    polylines end to start, so every cut problem holds the metal on the left whatever the
    walk (counted on the stage's line and in `split.json`: 0 where the walk already holds
    it). P4's owner cells read P5's list in its own unit, the kept arclength, and no longer
    the reading arclength (its count CHAIN-END-ULP reads 0).
  - IDENTIFICATION v2, PACKAGE P5, THE PLAN SIDE DECIDED BY THE PIECES (rulings P5-R41,
    R42; switch on only; amends the entry above): the split stage no longer takes the
    statement's flag as the cut's side; a chain in a plane z = const is metal-left or
    metal-right only when every raw piece that decides agrees; a chain with pieces of both
    sides or none that decides is UNDECIDED and its owners are raw by the word
    METAL-SIDE-UNDECIDED; a chain off the z planes has no 3D problem: its windows and corner
    members are raw by the word OFF-PLANE. A cut that would gather a piece of an undecided
    chain, or whose plan region holds off-plane metal, is not formed and its owner is raw by
    that word. Both words are `OwnerList.flags` bits 5 and 6, counted with their length on
    the stage's line and in `split.json`; P4 reads them as raw (booked RAW-STATION-CHECK,
    counted apart on its line).
  - IDENTIFICATION v2, PACKAGE P4 (the owner of a point and the integration over owner
    cells; in progress; decision 2516; design note version 7, rulings P4-R1..R32): THE ARRAY
    CORE (`palace/models/identificationv2ownercells.hpp` / `.cpp`, standard C++ only,
    compiled with contraction off; reached by unit tests only: every output is unchanged):
    the owner records read from P5's owner list (its flag bit WHOLE_LOOP), THE LOAD CHECK
    of the owners' spans (bit-for-bit meetings, an exact length sum against the edge's
    length: the named stop `OWNER-LIST-PARTITION`), the exact order-free accumulator (one
    binary scale, integer limbs, rounded once), THE CANONICAL KEY in one function (free of
    numbering; a full tie the named stop `CANONICAL-KEY-TIE`), the owner segments with
    their candidate grid, the exact orientation sign of a kept node, and THE OWNER OF A
    POINT with its foot (kind, stored arclength, turn sign) and the foot's station cell (a
    kept node by its integer, a loop by the non-negative remainder). THE EXACT LEAF CUT AT
    ONE SITE (`palace/models/identificationv2ownercellscut.hpp` / `.cpp`): a leaf of a flat
    face split by a piece's owner walls or a node's wedge cells (one pass, shared cut
    points; a leaf lying in a wall whole to its + side as a tie area) and by the edge
    region's boundary (a strip, or a disk as its chord polygon plus circular segments),
    and the piece rules handed in by the caller (a triangle rule of the density's degree;
    a circular segment as its sector in polar coordinates minus a triangle). THE EXACT LEAF
    CUT AT TWO SITES: both sites' walls first, then their medial wall (two points' bisector;
    a node and its own piece at the piece's normal; two lines clipped by each line first,
    then the bisector of their unsigned distances; a point and another line THE PARABOLA,
    cut exactly as a chord polygon plus parabolic segments, or within the tolerance of the
    line its degenerate form beyond the line's near end), a leaf in a medial plane whole to
    the smaller owner as a tie area, the two sites in a fixed order. THE CERTIFIED
    SUBDIVISION OF ONE ELEMENT (`palace/models/identificationv2ownercellssubdivision.hpp` /
    `.cpp`): a flat triangle, or a flat quadrilateral's two triangles (a curved element is a
    named stop), split into leaves at their edge midpoints until each is outside N, of one
    owner, in a wall, cut exactly at its at most two active sites (the dominance rule) or at
    a kept node's fan, or uncertified at the floor 1e-3 R (its area and the Bernstein bound
    of its energy counted in no owner); the point owner's tie of a node lying on another
    piece's line now follows the cut (rulings P4-R34..R38). A developer bridge mode,
    `palace-idv2-bridge ownercells`. REGION VALUES AS RESTRICTIONS
    (`palace/models/identificationv2ownercellsboxes.hpp` / `.cpp`): a box (an axis box and / or
    segment cells, half-open) clips copies of the cut parts, each component exactly (chord
    polygon, circular and parabolic segments), so that the whole is summed on unchanged parts
    and boxes tiling a face sum to it; exact sums per box, owner and density; the straddling
    owners and the length of owned edge near a box face; a section station's class against
    each box face, its in-box fraction's linear pieces and the value from their moments; the
    station list's load check (the named stop `STATION-CELL-SPAN`); a station's foot cell.
    A face lying in a box's plane goes whole by the half-open rule, its curved segments with
    its chord; the owned edge near a box face is read by the Euclidean distance to the
    faces, a joint of two adjacent cells being no face (ruling P4-R40).
  - IDENTIFICATION v2, PACKAGE P4, THE OWNER CELLS' STAGE AT THE SEAM (commit 5; rulings
    P4-R41, R42; switch on only): after P5's split stage, on every process
    (`identificationv2ownercellsmesh.cpp`): P5's owner list checked and keyed on the root,
    its owner segments broadcast, every local face of the configured target interfaces cut
    into exact owner cells (a Region's box on copies), the areas summed exactly over the
    processes (the same bits at every process count); one summary line and, in the pass's
    directory, the owner table, the segments, the areas per entry and owner, the tie pairs,
    the box-crossing owners with their causes and a manifest (`owner-cells.json`), its
    seconds in `stage.json`. An element the cut cannot treat (a curved one) and an owner
    P5 marks raw are counted by cause, never a stop. Nothing is served by the stage yet.
    P5's list is read as the split stage writes it (ruling P4-R43: a chain end within the
    identification tolerance is the chain's own; the whole-loop flag is a row's fact; a
    list defect makes its chain's owners raw, counted). The cut keeps every area (rulings
    P4-R44, R45): a kept node with no candidate owner segment of its own is not active, and
    every exact cut is checked against its leaf's area (else the leaf is split, and at the
    floor counted uncertified by its cause). A face whose frame is not finite is counted
    raw by its own cause (DEGENERATE-TARGET-ELEMENT, ruling P4-R46), a fault on one process
    is told on every process before the next exchange, and a box's copies book their area
    so that the ledger closes on the box rows too.
  - IDENTIFICATION v2, PACKAGE P3b (in progress; decisions 2493, 2494): the recorder of the
    reference's claims, section test and stations for the package's unit and chip gates
    (`test/identificationv2/sections/record_sections.py`, not run by CTest): the full set of
    reasons of every claim, the taper pieces and their neighbours, the claims beside an
    outer face of the class that is not imaged, the relation by the device's metal, the
    conductors of a mesh, and on a chip the stations of every stretch, the side of every
    wall station and the length the two stretch readings differ by; the types of every
    list the package hands (`palace/models/identificationv2p3btypes.hpp`: claims, reasons,
    conductors, kept device, items, the metal-in-box query, section homes, stations with
    the vacuum side of a wall segment, sub-stretches with the kept-node index of an event at
    a kept node) and a check of that header against the design note's tables and the
    supervisor's errata (`check_p3b_types.py`); the device's metal and its conductors
    (`palace/models/identificationv2conductors.{hpp,cpp}`: one table from a boundary's
    kind and law to its metal class, a Superconductor or FluxLoop listing read as the
    solve applies it (refused alone, ignored beside an applied kind, with a printed note),
    a metal sheet's Ls in SI, the exterior as faces, the connected pieces through shared
    sub-edges with the exterior included) with the shared fixture of 25 small meshes
    (`test/data/identificationv2/metal/`, made by `make_metal_fixture.py`); the recorder of
    both chips' stations in the package's file form, with the dielectric faces' traces as
    the wall segments (`record_stations.py`), and the check of a complete station record
    (`check_stations.py`); the layer of every kept triangle, the one index over the kept
    triangles and its plan-box query of the metal, with the kept segments in the box
    (`palace/models/identificationv2kept.{hpp,cpp}`); the class of every outer face by the
    run's word for it (a conductor, open, or neither: no image) and the refusal of one face
    carried as two attributes of different materials; the kept polyline's arclength, the
    runs of every chain's curve from the statement's reading, and the edge items and the
    face items (the outer faces' planar patches with their class, the metal and dielectric
    faces beside an edge) of the claims' contexts, and the interval along every kept
    segment where each item part lies within its reach, in closed form, and the images of
    the items in the outer faces' planes by the faces' class (odd at a conductor, even at
    an open face, none at any other: there the face's own patch stands in, flagged), and the
    census of the outer faces by plane and class with its one printed line
    (`palace/models/identificationv2items.{hpp,cpp}`); the own line of the claims' sweep
    (the local curve along a chain within the reach, whether a part of the own chain
    outside it counts, and the points where that changes) and the sweep that cuts every
    kept segment where its context can change and makes the claims, each a maximal stretch
    of one chain with one run of its curve and one set of items and images, compared exactly,
    a stretch of round-off length taking a neighbour's context or split at its exact
    half-length between the two, and the cut of claims at given points
    (`palace/models/identificationv2claims.{hpp,cpp}`); the first half of the section test:
    the reading of every edge item of a claim's context along the edge (its offset in the
    plane normal to the edge, smoothed, and its slope at stations every R/8, each station
    within, beyond or near the slope limit), the cut of a claim around its stations beyond
    the limit, the other reasons a claim is no section (its own bend, an end or another
    bend in its context, an outer face not imaged, a metal or dielectric face sloped beyond
    the limit along it) and the test's two passes, the cut's parts tested again, the band
    content of a section claim (the edge parts beyond its context within the drive reach,
    invariant along it or counted as varying), the flags of a section beside a claim cut
    for its taper and of a claim near an outer face whose condition v1 cannot carry, and
    the list of claims handed on, and the section content of each section claim (its
    edge items' offsets and heights in the content quantum under one canonical sign, a
    facing line's metal side and whether it is the claim's own conductor, an image's
    parity, the band, and the faces parallel to the sheet within the drive reach, which
    `palace/models/identificationv2items.{hpp,cpp}` now also finds), and the homes, the
    runs of touching section claims of one content handed on as one list
    (`palace/models/identificationv2sections.{hpp,cpp}`); and the first part of the
    stations: the straight pieces of a stretch, the events where its content changes, the
    sub-stretches between them, the metal on a station's normal line with the exact rate of
    every interval end, and the number of equal cells the station rule asks
    (`palace/models/identificationv2stationlist.{hpp,cpp}`), and the two station lists built
    from them: a station at the middle of each cell of every section home and of every
    claim that is not a section, with its frame, the metal of its own and facing sheets,
    the images on its normal plane and its claim's flags; and their files, one NumPy array
    a field with a header naming each array's type, shape and digest; and the check of a
    complete station record, which refuses a broken list by its field and first station;
    and the traces of the dielectric walls in a station's plane, and the walls' faces with
    the side of their lower permittivity, and a sub-stretch's walls with the rates of their
    ends, carried into the station lists with the bit of a curved wall; and the narrow widths
    at the owned edge (a gap and a strip), whose own tolerance makes a sub-stretch's cells
    denser where such a width varies; a wall face lies on the device's outline only along
    one side of it, and the check allows one round-off slack throughout. THE STAGE that
    composes them on the root after the provider map, from the edge stage's one gather of
    the boundary triangles (kept for it), the statement and the map's layers, with the
    claims' ends and every station's curvature read through the statement's own map
    (`palace/models/identificationv2devicestage.{hpp,cpp}`); the kept segment of a reading
    is the statement's own function (the copy removed).
    With the developer switch of identification v2 on, the stage runs at the seam after
    the provider map: its printed lines, its lists and its station files (`stations/`,
    lengths in mesh units, the length of one mesh unit in metres in their header) in the
    pass's diagnostics directory, with the seconds of each of its parts; an error inside the
    provider map, its files or this stage stops every process by name once the earlier
    stages' files are written. After an adaptive round the stage can compare its inputs
    with the start's and keep the start's lists when they are equal (a function, not yet
    called by a run). A two-sided boundary triangle of the edge stage is packed wound out
    of its first material as an untagged material-interface face is, so a wall face on a
    tagged interface (the interface elements Palace adds by default) reads its lower
    permittivity's side. With the switch off every output is unchanged. A station's narrow
    width that is zero to the stage's own rounding (within the exact filter's tolerance)
    closes as a width that closes does, and a cell count beyond what its 32-bit field holds
    is a named stop of every process (before, a windowed mesh crashed the run there).
    A finding of the station check is printed and written in the station files' header, and
    is not a stop: the claims it names are flagged to be served raw and counted by cause
    (on a windowed mesh the metal can end on the window's open cut inside a station's box).
  - THE NINTH SYNC WITH PALACE MAIN (4a0c6bd493, the merge of #1274; decision 2433): FOR A
    DESIGNER OF THE SURFACE-PARTICIPATION PRODUCT NOTHING CHANGES in the outputs: the
    corrected participations, every table of the product and every word of
    `surface-participation.csv` are as before (the interface coefficient of our recovered
    flux, components and batched amplitudes is carried into #1156's evaluation sides and
    reproduces our main's values bit for bit). Upstream's own new interface outputs (#1156:
    `rom-interface-<idx>-C.csv` and the participations printed by adaptive circuit
    synthesis) are the plain interface energy of an entry: equal to the raw numerator of
    `surface-Q.csv` only for an entry without `"FluxRecovery"`, `"Ownership"`,
    `"OwnershipQuadratureOrder"` or `"Region"` (`"EdgeDistances"` alone leaves it plain),
    never a corrected participation.
    NEW REFUSAL: PML regions (#1048) are refused at load with `SurfaceResponseCorrection`,
    `Electrostatic.ResponseCorrection` or the `"LocalizeEdgeEnergy"`, `"EdgeDistances"`,
    `"FluxRecovery"`, `"Ownership"`, `"OwnershipQuadratureOrder"`, `"Region"` keys of a
    `Dielectric` entry, as a frequency-dependent permittivity is. A run with processes that
    hold no element (#1276) no longer stops in the product's point location nor hangs in
    the electrostatic coverage re-measurement. Multi-process solves on a fixed mesh move at
    round-off; an adaptive run may end on a slightly different final mesh (values then
    agree to the 4th-5th digit), and one case of ours converges up to 0.75 % slower in its
    last-level solves, from upstream's #1306 (shown by a control). STRUMPACK maps its
    elimination tree by factor size (#1306) and the dependencies are hypre 3.2.1, MUMPS
    5.9.2.0, PETSc and SLEPc 3.26.1 (#1274). With fewer converged modes than requested
    (upstream #1048) our tables carry the converged modes only; the count is in the log's
    warning, not in `surface-participation.csv`.
    SchemaVer 8-1-0
  - THE WORDS OF `surface-participation.csv` TELL THE TRUTH: each row reads ONE SUMMARY
    WORD in a new column `summary` (after `p corrected (fixed-trace)`), in this order:
    `NOT-TARGET`; `NOT-COMPUTED` in `"PreflightOnly"`; `DO-NOT-USE` when the value is raw
    where a correction is due (metal law or target not served), `UNDER-RESOLVED` or
    `NOT-EVALUATED`, not a number, or marked by `"MarkNotApplied"`; `OK` for an `SA` or `MS`
    value that is `RESOLVED` (or `RESOLVED-UNTESTED`) with coverage `OK`, no failed Maxwell
    gate and no tolerated library mismatch, and not a box (`region`) value while the bars'
    region scope is untested; `CHECK` otherwise (`NO-BARS`, every `MA` value:
    `MA not certified`; every box value under the built-in bars: no box value has read `OK`
    on the benchmark, and a box's census reads its own patches, optimistic on junction
    boxes). On the benchmark's 188 graded `SA` / `MS` cells: `OK` 98 within 5 %
    of thick and 1 beyond, `CHECK` 27 / 12, `DO-NOT-USE` 6 / 44; electrostatic and driven
    `Type` cells read `OK`, no eigenmode or box cell yet; a 5 % word only (44 of 99 within
    2 %), no chip.
    The columns `regime` and `confidence` are REMOVED (their gates failed on every served row
    and did not rank the error; the developer tables keep them unchanged). `flags` holds bad
    words only, now with the failed Maxwell gates of the value (`kR <v> above 0.1`,
    `loop residual <v> above 0.05`, `loop fraction <v> above 0.01`,
    `library distance <v> above 0.8`, `boundary law not verified`; the log names them in a
    Warning); a new column
    `information` (after `flags`) holds `Ls sheet served as PEC`, the two `S` words,
    `R/rho <v> above 0.25` and `MA not certified`. The trace-closure Warning of every solve
    becomes one information line per run (the gap between two closures, information, not a
    verdict). `palace.json` `SurfaceResponse.Coverage.Flagged` no longer lists a cell whose
    only flag is `NO-RANGE`, and the end-of-run `NO-RANGE` count prints only when a range
    file is loaded. `"Coverage": {"ValidatedRegime"}` is a parked developer option (refused
    by name without `"Developer": true`; no range file is shipped). No value, solve,
    marking or library changes. (this branch's schema 8-0-0)
  - THE CHECK OF A CONFIGURATION AGAINST ITS RESPONSE LIBRARY RUNS ONCE, AT LOAD, before
    the mesh is read, in the solve form and in `"PreflightOnly"`, and prints ONE message
    with every mismatch (quantity, the entry by its `Index`, `Type` and attributes, both
    values, the relative mismatch, its estimated effect, the tolerance, the action): a
    designer's chip learns a permittivity slip in seconds where it learned one entry per
    run after the mesh load (33 minutes on a designers' flip chip). ONE RULE: a mismatch is
    tolerated while its estimated effect on a corrected value stays within 1 % (factors
    times the relative mismatch: 1 for a layer's permittivity and thickness, the substrate's
    measured on two designs' windows; per target interface its layer mismatches add and the
    largest substrate one is added; reference.md gives the factors and where they were
    measured); inside, one warning; beyond, the run stops, with NO OVERRIDE
    (`"Developer": true` does not relax it).
    CHANGED ACTIONS: a layer `Thickness` or `Permittivity` that differs from the library's
    `InterfaceLayers` by less than the rule allows (1 %; the designers' 11.47 against
    a library's 11.45: 0.175 %) WARNS where it stopped the run; a substrate permittivity next
    to the corrected metal beyond the rule (about 0.5 % alone) STOPS the run after the mesh
    where it only warned, and at load when no configured material other than vacuum could
    pass beside the layer mismatches. NEW: `Fabrication.LengthUnit`, when the library states
    it (`um`, `µm`, `μm`, `micron`, `nm`, `mm`, `cm`, `m`), must name `Model.L0`.
    Unchanged in action, now at load and all listed: `MatchingRadius` against the largest
    `EdgeDistances`, a missing `InterfaceLayers` entry, the library file and `Version`, a
    parked metal law without the developer switch, `TargetInterfaces`.
    Every configured material that would stop the run after the mesh if it touched the
    corrected metal is NAMED at load (with its value and mismatch), and the load verdict then
    reads "TOLERATED unless" it touches the metal. An effect of exactly 1 % is within the
    rule. THE AIR MUST BE EXACTLY VACUUM (Palace's own test, as for the vacuum side of `MA`
    and `SA` interfaces, whose raw values are otherwise zero): with an `MA` or `SA` target
    and no vacuum material the run stops at load; a material nearer to 1 than to the
    library's substrate that is not vacuum (air entered as 1.0006) is never judged as a
    substrate slip: named at load, it stops the run after the mesh if it touches the metal.
    With any corrected target (`MA` included: a metal edge with no substrate is not what the
    library was built for) and no material of the substrate class (not vacuum and nearer to
    the library's substrate than to 1) the run stops at load, naming each material
    that is neither with its value: a substrate of 3.9 against a library made for 11.45, or
    one entered as vacuum, stops in seconds (reference.md: the decision table at load).
    A tolerated mismatch is named in the outputs: the flags word `library mismatch tolerated` on every affected row of `surface-participation.csv` and
    `SurfaceResponse.LibraryMismatch` in `palace.json`; without a mismatch nothing is added.
  - The length-weighted census (the PREFLIGHT line, `SurfaceResponse.Resolution.Preflight`:
    `EdgeLength`, `LengthM90`, the shares, the coarse-cells flag and the word) weighs each
    patch's length and knots by its model weight (verified positive): an interpolated
    feature's two or three members counted its edge two or three times (a designers' flip
    chip: 3.927 m of census length against 2.776
    m once per edge). Patch counts are unchanged; the energy-weighted census already
    weighed them.
  - ONE resolution verdict: the PREFLIGHT word (the log's PREFLIGHT line before each
    level's solve, `Status` of `SurfaceResponse.Resolution.Preflight` in `palace.json`, the
    `resolution` of a `"PreflightOnly"` run's `surface-participation.csv`) is the
    per-iteration table's word, by its rule and its verdict data, on the census weighted
    by length (edge patches by cell length, spatial patches as edge patches with as many
    knots), with no convergence evaluated: `MARGINAL`, `UNDER-RESOLVED`, `NO-BARS` or
    `NOT-EVALUATED`, never `RESOLVED`, as the table prints it at a first iteration. The
    share-rule words of the census bars are retired from the PREFLIGHT (`EdgeStatus` and
    `SpatialStatus` are removed; the shares stay as numbers); `LengthM90` (``h/R``) is
    added; a `"PreflightOnly"` row reads the bare word (no `PREFLIGHT ` label). The words
    of a solved level and the energy-weighted census are unchanged. The word can read
    better than the table's later word (a short, coarse, energy-carrying stretch such as a
    junction lead); hence a FLAG: where a cell of a row's census is coarser than twice
    the bar, the PREFLIGHT line gives the share of the length beyond it and the largest
    ``h/R``, `palace.json` `Preflight[]` records `UnderResolvedLengthShare` and `LargestM`
    on every row, and the `"PreflightOnly"` rows of that `Type` add the flags word
    `cells beyond twice the bar: may read UNDER-RESOLVED after the solve`. Without the
    flag no cell is beyond twice the bar (``h/R`` read by the census's bin centre, as the
    table's ``m_{90}``), so the table's energy-weighted ``m_{90}`` cannot exceed it on
    that mesh whatever the field: a pre-solve `MARGINAL` without the flag cannot become
    `UNDER-RESOLVED` after the solve.
  - `surface-participation.csv` gains one column, `S corner+cluster share (fraction)`: the
    share of a row's within-R corrected energy served by corner and spatial-cluster models
    (whose trace map onto 16-knot rings is an open item); `flags` adds
    `S >= 5% on corner and cluster models` at 5 % or more and `S over 10% on cluster models`
    above 10 % on cluster models. No value changes.
  - Purely inductive `Impedance` sheets are served by the perfect-conductor library models
    by default: `"ImpedanceMetalRule"` of `Solver.SurfaceResponseCorrection` defaults to
    `"Apply"` (was `"Off"`; the electrostatic block's default stays `"Off"`). A sheet with
    `Rs` = `Cs` = 0 and a configured `Ls` at or below `"ImpedanceMetalMaxInductance"`
    (default 9e-14 H/sq, the validated bound; validated at the designers' 4.5e-14 H/sq in
    driven and eigenmode runs, cracked and uncracked) is corrected; the run prints this
    regime in one line (it replaces the line "experimental and not validated") and
    `surface-participation.csv` flags the rows `Ls sheet served as PEC`. On a run with an
    `Impedance` boundary, a sheet above the bound, with `Rs` or `Cs`, or a metal of another
    law is not served by the perfect-conductor models: its values stay raw unless the
    library holds a model of its own law, one line names it with the bound, its rows are
    flagged `metal law not served: raw there`, and `"UnmatchedPolicy"` decides as before. A
    run without an `Impedance` boundary runs exactly as `"Off"`, also under an explicit
    `"Apply"` (which printed its lines and wrote its record there before): a metal of
    another law there (a `Conductivity` metal alone) is named only by the law-caused
    warning, as under `"Off"`. `"Record"`,
    `"ImpedanceMetalFilmOverrides"` and an `"ImpedanceMetalMaxInductance"` above 9e-14
    H/sq need `"Developer": true`. The
    bound compares the configured `Ls` (H/sq as written), inclusive: a sheet at exactly the
    bound was refused for about 6 % of characteristic lengths (the scaled `Ls` times its
    scale landed one unit in the last place above it), and the recorded served `Ls` values
    are the configured numbers. (this branch's schema 7-0-0)
  - Synchronized with *Palace* 0.20.0. The surface-response outputs follow its time-averaged
    energy convention ([PR 937](https://github.com/awslabs/palace/pull/937)): an energy of a
    complex (frequency-domain) field is the time average, one half of the Hermitian form,
    applied once by the owner of each energy, as for *Palace*'s own energies. What changes
    for a designer, by solver:
      + eigenmode and boundary mode: every energy in J of the surface-response outputs
        halves, exactly when the field is unchanged, as `domain-E.csv`: `E_norm`, `E_surf`
        and `W within-R raw` of `surface-Q-corrected.csv`; `E_out`, `E_ann` and the local
        energies of `surface-Q-edge.csv` and `surface-Q-edge-local.csv`; the "(J)" columns
        of the `surface-response-*-energy.csv` tables (model, model-raw, patch, exclusion,
        uncovered and its by-key and by-feature forms, loop-remainder, conductor-consistency,
        domain-boundary, spatial-cluster-priority), of the near-edge energy budget, of the
        coverage, resolution, loop-fit (the loop weight and the withheld domain correction),
        magnetic and impedance-candidate tables; and the "(J)" values of `SurfaceResponse` in
        `palace.json`.
      + port-driven (lumped or wave ports): the same energies do not change, up to the solver
        tolerance (the ports deliver 1 W of time-averaged incident power, so the fields scale
        by sqrt(2) and the energies by 2 x 1/2); the linear quantities scale by sqrt(2): the
        device traces and loop scales (V), the Ls-law gate normalizations and leg values (V),
        and the conductor-consistency `Amplitude` and `Normalization`.
      + driven by a surface current or through Floquet ports: the energies halve.
      + electrostatic: nothing changes.
      + the participations (`p_surf`, `p_out`, ...), Q, shares, fractions, correction
        factors, residuals, statuses and verdicts do not change (ratios of like energies),
        nor does the fabrication-process library (static responses, stored unchanged).
  - A frequency-dependent material `"Permittivity"` (*Palace* 0.20.0) is refused with the
    surface-response correction and with the interface keys it builds on
    (`"EdgeDistances"`, `"LocalizeEdgeEnergy"` and `"SaveLocalEdgeEnergy"`,
    `"FluxRecovery"`, the ownership keys and `"Region"`), for every problem type, with a
    message naming the key.
  - The response-corrected adaptive driven sweep (the parked self-consistent path, with
    `"Developer": true` and `"CorrectionMode"` `"SelfConsistent"` or `"Both"`) follows
    *Palace*'s certification of the PROM and its sample refinement (its samples are solved
    from zero, as *Palace*'s, not from the previous corrected field: values move within the
    corrected solve's `"SolveTol"`); every output file of the
    surface-response product is written through *Palace*'s checked writers (a failed
    write aborts).
  - Every internal design is written by a neutral design label (`DESIGN-A` to `DESIGN-M`,
    compact `designa` and the like) in the contents and the paths of the tracked files;
    no logic changes. The embedded verdict data's `"Provenance"` text changes with it, and
    so the verdict block's `"Sha256"` in the outputs. The tests and tools that read records
    kept outside the repository under a design's own name find it through the private pair
    file named by `SPR_LANE_NAMES` (`examples/lane_names.py`).

#### New Features

  - THE FIXTURE FIX3D-A, A SYNTHETIC DEVICE SERVED BY THE BUILDERS' OWN ENTRIES: a pad in a
    pocket of the ground plane, two ground fingers, a round hole and a port face (no chip
    data), its thin mesh, configuration and a store of the builders' own entries at a TEST RECIPE defined in its generator
    (`test/identificationv2/fix3d/`; not in the builders' recipe table: one corner level, Order
    2, a coarser first row and wall bound, the product's one mode count, SYNTHETIC interface
    layers): the pocket's corner and the finger roots' window BUILT, the finger ends' window
    NOT-BUILT, the straight section (`test/data/identificationv2/fix3d/`, 11,741,894 B with its
    MANIFEST.tsv). New unit cases (`test-identificationv2fix3d.cpp`): the product's plan of the
    device against the store, the store read with every check and a planted byte of each pinned
    file refused by name, the bytes against MANIFEST.tsv, and the load check refusing the store
    for the public single-transmon library's layers. No Palace code or output changes.

  - THE STORED MODELS' STAGE AND THE DRIVER ON THE FIXTURE FIX3D-A (tests only): new unit
    cases (`test-identificationv2fix3dstage.cpp`, `test-identificationv2fix3drun.cpp`,
    `test-identificationv2fix3dmaxwell.cpp`) on the device's route against its store: the
    rounds with a real placement (the pocket's corner and the finger roots' window, eight
    places) at triangle budgets the stage's own argument sets, every served record equal to
    the bit across budgets and to one rank's serving; the key's pass by energy (every owner
    kept under the product's constants on this small device; under constants that let the
    line act and a density that empties one placement's region, that placement read raw and
    counted, the other seven equal to the bit; with a second region emptied further, one
    owner sampled and the estimate equal to its hand sum with its sign); the section runs at every rank
    count equal to the bit; the per-part block on two parts of distinct contact readings and
    records; the window stored NOT-BUILT read raw and counted, never a stop; a build re-made
    while the stage holds it stopping the run at the served builds' second read, by name;
    and the driver end to end, electrostatic, eigenmode (a 20 nH lumped port) and driven (a
    50-ohm port at 5 GHz), every table against a kept reference
    (`test/data/identificationv2/fix3d/expected-*/`, 126,562 B; the fixture with them
    11,868,456 B) at a bound per table (in the Maxwell runs' and owners' tables, per column
    class) read from eight runs of one binary. The plan case pins the mesh's triangles by attribute and
    its two conductors. No Palace code or output changes.

  - THE DEVICE-CUT BUILDERS' FOLLOW-UP (ruling P10BC-R70; lane idv2-p10f): THE PROBE OF A
    PIECE IS TAKEN WHERE THE MODEL IS (P10BC-R69): the metal of a problem's edge piece is
    probed at the midpoint of its part inside the cut's local device (and, for a served piece,
    inside the problem's owned span), never at the midpoint of a whole kept segment that leaves
    the cut; a piece with no part in the cut is not probed and is counted in the cut's record.
    All 64 junction-gap owner windows of both chips now pass the cut (9 before). THE ENTRY
    WRITER AND ITS CHECK FOLLOW THE SCHEMA PAGE OF RECORD, DRAFT 7c3 (decision 2514; P10BC-R62, R67): the two
    CHECK drives are F4's sequences over every basis row, a lift row weighed 0 or 1 (SCH-R49:
    Palace holds a source's terminals at exactly 1 V; each check holds at 1 V the
    lift groups it weighs 1) (a cut of more than 256 rows is
    NOT-BUILT, chain `drive:CHECK-ROWS`); the cross terms `QX_s<i>_<T>` are read from each leg's
    table and stored; the check reads C bit for bit and every cross term within F4's bar; an
    OWNERSHIP refusal is stored as its NOT-BUILT record (slots 0 / 0, no basis); SLOTS is read
    from `entry.json` alone; the recipe version is `p10b-recipe-2`. THE OWNED SLOT IS SPLIT AT ITS
    MEMBERS' ENDS (P10BC-R60): the configure step maps the problem's owned slot 0 into the build
    frame and writes one sub-slot per owner set of its members' mapped stretches, every sub-slot
    under the partition check. THE BUILDERS READ NO PORT (P10BC-R41, decision 2493): the
    junction-gap class, its retry trigger and K come from the cut's metal alone; no lumped-port
    square, gap axis or port note enters the cut's facts or a record. K IS DECIDED ONCE BY THE
    PRODUCT (P10BC-R42): the drive set is made with the problem record's K (the builder's own
    sentence its check, the larger kept); a K the cut's wall cannot carry is refused by name
    (NOT-BUILT, chain `drive:K-RECORD`), never cut down. THE RECIPE'S NUMBERS ARE PINNED by a
    unit test (the vertex zone's size among them); the window setback is named OPEN (ME-R23),
    unchanged. MA'S THIRD-LEVEL CHECK BY THE TWO-TERM FORM (NL-R8): with the profile's two
    singular lines (the top corner, 1/3; the triple line) the limit package's check solves the
    two-term limit through three levels and reports the stored two-level value's bias (never a
    verdict); SA and MS unchanged. THE ROW LAW OF THE REBUILD (NL-R7): every attempt and corner
    level of a cut outside the junction-gap class meshes NESTED ROWS (row ends at r 2^(k-1)) with
    the vertex ladder held at the passing attempt's r (the window mesher's keywords `row_law` and
    `vertex_ladder_um`, carried in the worker's job line and in every attempt and level record);
    the junction-gap class keeps today's rows while its recipe is open; every other 3D mesh
    changes; the recipe version is `p10b-recipe-3`. THE JUNCTION-GAP CLASS'S RECIPE IS OPEN
    (NL-R9): its gap size field is an option of the recipe, `scaled` (P10BC-R48, JG-R15: gap / 4
    at r, halved a level) or `fixed` (the level-r size at every level), neither the default; under
    either a gap whose size at r falls below r is refused by name (NOT-BUILT, MESH-GATE,
    `GAP-BAND`) and the ray-independent count across each gap is recorded; a build list of record
    holding a model of the class is refused (`JGAP-OPEN`) until the class is ruled. The recheck
    re-makes every mesh at all its recorded keywords (the row law and its ladder, the vertex zones,
    the capped cell width, the gap field): before, it re-made them at today's law. THE FIX
    SESSION (P10BC-R73): the partition check also refuses owned rows that overlap without being
    identical (NOT-BUILT, OWNERSHIP; a reversed duplicate row is kept once, as an identical one);
    the builders check runs the window mesher's Julia tests when julia is found and names them
    as skipped when it is not. The two-term MA check is a library form with no product caller
    yet: the sections' third-level check and the 3D one wire it in the builders' second
    follow-up (P10BC-R72). No Palace code, output or schema changes.

  - THE BUILDERS' SECOND FOLLOW-UP, SECOND PART (P10BC-R80 to R82; lane idv2-p10i): THE SECTION
    PLAN DECIDES WITHIN TOLERANCE THROUGH `keys/pairs.within2d` (decision 2513): the exact
    duplicates' fold, every ball, a member's check and the run-time choice are the lookup's one
    exact predicate (K4 in 2D, the curvature and wall clauses, the narrow-feature clause of
    erratum E1 as coded there), with the role of `cover_ref.ROLE`; the plan's own float tests
    are removed and its k-d tree is a prefilter. THE GAP CHECK LEG ON A SAMPLE (P10BC-R80 (2)):
    the step `gapsample` plans the leg for the narrowest-gap class model of a chip and every
    eighth class model in build order (`plan --gap-sample`); the others are stored with the
    gap check's cause `NOT SAMPLED`; without a sample the leg stays planned. THE LEGS'
    ESTIMATOR RUNS WITHOUT ITS MULTIGRID (EstimatorMG false, P10BC-R80 (3)); the recipe
    version is `p10b-recipe-5`. A 3D ENTRY OF THE JUNCTION-GAP CLASS CARRIES THE FLAG
    `JUNCTION-GAP` (page draft 7d, SCH-R53; a reader of page 7c3 refuses it until the readers
    hold 7d). The review's minors of the first part (MINORS-OWED rows 19, 21, 22, 25, 26): the
    node table's default named a copy of the harness's, a recipe comment without a chip
    measurement, the gap check's record at its own box size, the producer fixture's generator
    named once (re-made: 49 of 51 files byte-equal). No Palace code or output changes; class entries
    carry page draft 7d's flag, refused by 7c3 readers until they hold 7d.

  - THE BUILDERS' SECOND FOLLOW-UP, PART 2, ITEM B3: THE RECIPE OF A 3D MODEL (P10BC-R85 to R87,
    decision 2535; lane idv2-p10i). THE DEPTH: every plane a model holds keeps 3 R + the pad beyond
    it (4.41 R at R = 1.9 um) in place of 10 R + the pad; where the graded sweep refuses that depth
    the model is meshed again at the next rung of a fixed ladder (3.0 to 10.0 R by 0.5 R), recorded
    in build.json `depth` and counted by the `table` step. THE WALL BOUND: every thick mesh's master
    z levels subdivided to at most 1 R (the window mesher's new keyword `z_interval_max_um`, off by
    default: the mesh as before byte for byte) and, P10BC-R91, in the graded sweep's wall columns (the
    region nodes on the box wall take a z list within the bound; interior columns keep their ladder)
    and, P10BC-R92 and R93, in the JOIN of a two-plane model (each cavity wall strip at the gap
    midpoint gets a polyline on z_m at the nodes of ONE side, the side with more there, a tie the
    lower, recorded per facet in the join's `strip_sides`; that side's half is kept, the other half
    re-triangulated between its own row and the polyline, in place of one triangulation that spanned
    both intervals at z_m: 1.47 R on the first chip's two-plane models; the union of the two sides'
    nodes, R92's first form, made needles of 3.6 nm and a tangled cavity; only when the bound is
    given, else the join as before byte for byte),
    checked on every model by the new mesh gate `WALL-Z` (the longest wall edge along z read from the
    thick mesh; above the bound NOT-BUILT); the walls' longest edges recorded in build.json. ONE MODE
    COUNT, 160, for every 3D model and every
    section (`devcut.recipe.MODE_COUNT`; K_cause UNDECIDED, P6-R54); the K sentence leaves the
    decision path, and with it its tests (80 or 160 by its triggers, its re-read on recorded inputs,
    a record above a built 80, the store check's K-RECORD plant): they test a rule that decides
    nothing now; the one count's tests replace them. The build list's 18th column is each leg's H1
    unknowns (T16-R4 (3): the run harness's class plan reads it). THE COUNT CHECK (3D only, P10BC-R87):
    the step `countsample` samples the first built model of each kind and every 64th in build order;
    a sampled model is solved once more on level r's mesh at 320 modes (its own drive set, traces
    and leg, planned by its own PROVISIONAL node-table row on one node, its class forced in the build
    list's 19th column; a leg that does not fit: cause SIZE); records/convergence.json `count_check`
    holds per Type the trace share above 160 and CHECK / CHECK2 served at 160 and 320 (information,
    no bar); the entry stored at 160 is unchanged. The review's minors of part 2
    (MINORS-OWED rows 37 to 41). Recipe versions `p10b-recipe-6` (3D) and `p10a-2.1.0` (sections).
    The section store and its reference reader pin the schema page of record at draft 7e (installed
    after 7c3; `sections2d.store.PAGE_SHA256`, the reference copy of its tool re-made from the
    installed tool); entries stay version 1 (K 160, cause UNDECIDED), which 7e reads as before.
    No Palace code or output changes.

  - THE BUILDERS' SECOND FOLLOW-UP, PART 2, ITEM B3'S IN-PLANE BOUND (P10BC-R98, R100): the one wall
    bound (1 R) holds for BOTH extents of every wall triangle of a 3D model's thick mesh. The gate
    `WALL-Z` is renamed `WALL-EXTENT` and reads along z and the larger extent along x or y (lateral
    and top / bottom faces; `failed_extents` names the reading). THE CAP LADDER: every thick mesh's
    region plan size max is min(30 um, c_k x the bound), c_k = 2^(-k/2), k = 1, 2, 3 (basis SEARCH),
    the window mesher's new keyword `region_size_max_um` (NaN, the default: the mesh as before byte
    for byte; the worker's 15th token); a build starts at k = 1 and goes to the next rung only when
    the gate's in-plane reading fails, inside the depth ladder; build.json's `wall_cap` records the
    rung, the three extents and the refused rungs; every rung refused: NOT-BUILT, MESH-GATE, cause
    WALL-EXTENT. The mesh bytes move: recipe `p10b-recipe-7` (version 1) and `p10b-recipe-8`
    (version 2); sections unchanged. No Palace code or output changes.

  - THE 3D LEGS' SOLVER SETTING (P10BC-R106 (1), AM-R5): `devcut.recipe.LINEAR_SOLVER_3D`, read by
    the device-cut builder's configuration: "MUMPS" (the default; every configuration as before byte
    for byte) or "STRUMPACK" (Type STRUMPACK with the explicit `ColumnOrdering` "PTScotch", nothing
    else of the linear block changed). Each leg's record names its solver; the plan step takes the
    node table of that solver (a second, PROVISIONAL table for STRUMPACK) and refuses a node table
    file of another solver. Sections stay on MUMPS. No Palace code or output changes.

  - THE CHECK SAMPLE OF THE REBUILD, ITS DRAW (P10BC-R104 (3), R106 (2); decisions 2496, 2544 (1)):
    the device-cut builder's step `checksample` draws 32 built 3D models pooled over the chips: the
    first built model of each kind, the rest over (chip, kind) in proportion by largest remainder,
    each stratum's share by a seeded permutation; every listed model gets its row and cause (NOT
    SAMPLED, NOT-BUILT) and its first build's thick meshes by sha256. The sampled models' third
    corner level and element-order legs follow. No Palace code or output changes.

  - THE CHECK SAMPLE'S THIRD CORNER LEVEL (P10BC-R104 (3); B5 (a)): the device-cut builder's mesh
    step with `--check-sample` and `--first` builds a sampled model again with `--levels cr2,cr4`
    into a new folder, refused before anything is cut unless the sample holds the model sampled, the
    levels are its first build's with cr4 added and the problem file is the one it was meshed from;
    after the build its first build's thick meshes are proven equal by sha256 (build.json
    `check_sample`; else CHECK-SAMPLE-MESH). The third level over the cell cap (G8 alone) is not
    built, reason CAP (NL-R15, as for the class); failing another gate, not built by its gates;
    neither ends the model nor moves its depth. Every other build as before byte for byte. No Palace
    code or output changes.

  - THE CHECK SAMPLE'S ELEMENT-ORDER LEGS (P10BC-R104 (3); B5 (b)): a sampled model's second build
    gets the legs `thick-order3` and `thick-order5` (Order p - 1 and p + 1 on level r's mesh, the r
    leg's drive set and traces, no cut-cell key; its third level's leg carries no key either: the
    stored levels alone do); the plan step plans them at their own Order's H1 unknowns, Order 3 by
    the node table of the legs' solver, Order 5 by a PROVISIONAL row (81,000 B an unknown on two
    nodes, 87,000 on three, the largest measured Order-5 legs rounded up; never one node: not
    measured), and drops a leg no node count holds (SIZE). With `--check-sample` the plan step
    records the check sample in `check-sample-plan.json` (a second build's legs and causes; a model
    not sampled: NOT SAMPLED) and refuses a sampled model's first build. No Palace code or output
    changes.

  - THE CHECK SAMPLE'S RECORD (P10BC-R104 (3); B5 (c)): the device-cut builder's entry writer reads
    the plan step's check-sample record into `records/convergence.json` `check_sample`: a sampled
    model's third level is read for the product's own three-level check (`third_level_check`; not
    read: `third_level_reason` CAP, NOT-BUILT:<gates> or LEG:<end word>) and is never a stored
    level (the library's one form; the stored arrays are its two levels', byte for byte); its
    element-order legs give per Type the relative change of level r's value against the Order-p leg
    (owned slots summed and per slot); information, no bar; a leg not made or not ended is named by
    its cause and the entry is stored all the same; a model not sampled carries NOT SAMPLED. No
    Palace code or output changes.

  - THE ENTRY'S RECIPE IS THE CODE'S (P10BC-R109, MINORS-OWED 68): the device-cut builder's plan and
    entry steps refuse a model whose build.json was meshed under another recipe than the builder's
    (RECIPE), so that no model meshed before a recipe move is stored under a recipe whose meshes it
    lacks. No Palace code or output changes.

  - B2'S REVIEW MINORS (P10BC-R109, MINORS-OWED 69-72): the writers' own checks name a non-finite
    cell array (`devcut.cellread.cell_state`: IDENTITY; the section writer's `check_arrays`: the F8
    member set, MEMBER-MISSING / MEMBER-EXTRA, and NONFINITE); a version-2 section's cell record
    names the section condition's basis (`section_condition`: the device side's, the plan's reach
    K6, 2.414 R); the window mesher's wall-bound test discriminates 'added to every band stack'; the
    plan step's docstring names the 20 columns. No Palace code or output changes.

  - A TETRAHEDRON'S PLANE SECTION IS ORDER-FREE (P10BC-R114): the device-cut builder's window step
    reads where a tetrahedron's edge crosses a slice plane from the edge's lower end
    (`devcut.window.plane_crossings`, used by the pocket slice and the die slice), so an edge shared
    by two tetrahedra gives one point whatever their vertex orders. Read from each tetrahedron's own
    first vertex, two sections met along a slit of round-off width whose mitre seal GEOS returned
    invalid: a real window was refused by a raw TopologyException. The window step's files of 200
    other members of two devices are byte for byte as before. No Palace code or output changes.

  - ONE METAL PIECE CARRYING TWO LABELS IS ONE CONDUCTOR (P10BC-R114 item 2; a test only): a test of
    the device-cut builder pins that a connected metal piece whose triangles carry two attributes
    touching is one conductor of the device reader (`devcut.device.components`), so the cut's
    junction-gap class is not taken where only the labels are 0 um apart. No code or output changes.

  - THE CHECK SAMPLE'S REVIEW FIXES (P10BC-R117): a second build's third level `thick-r4` is planned
    by the node table alone, SIZE above it (not made, recorded, the entry stored), never a 4-node
    measurement leg; an Order-5 leg takes two nodes to 24,460,933 H1 unknowns and three to 31,871,244
    (the sizes measured legs held), SIZE above; the draw breaks a tie by the stratum's first appearance
    (its forced model included; the drawn 32 of the lists of record unchanged) and its rule states that
    the set is a function of the whole list's order; an order leg whose resolved `Solver.Order` is not
    its planned Order is `LEG:ORDER`; the plan step's `--second` plans a sampled model whose second mesh
    step was refused with cause `CHECK-SAMPLE-MESH`; the section writer checks its arrays before it
    writes `entry.npz` (a missing cell array: `MEMBER-MISSING`). No Palace code or output changes.

  - ONE DEFINITION OF THE DEVICE'S METAL IN THE PRODUCT AND THE BUILDERS (P10BC-R118): the device-cut
    builder reads a device's metal by the product's one table (`devcut.device.boundary_materials`):
    `PrescribedPotential` is metal; `Conductivity`, an `Impedance` that is not an Ls sheet and
    `RationalImpedance` are refused by name, and a `Superconductor` or `FluxLoop` listing alone as the
    product refuses it (a face on the mesh's box is no metal and no stop); `WavePortPEC` is not metal.
    The exterior is a set of faces on the box and a conductor is a connected metal piece, the exterior
    included (`devcut.device.components`, also for a closed shell's one conductor). A test reads every
    case of `test/data/identificationv2/metal/`. A window or corner cut whose geometry library raises is
    NOT-BUILT with the cause `CUT-GEOMETRY` and the exception's first line; the metal is never repaired.
    No Palace code or output changes.

  - THE BUILDERS BEFORE THE ONE LIBRARY REBUILD (P10BC-R133, R134): a cavity's rings are canonical as
    the plane polygons are; a plane or cavity polygon that is not valid although the geometry library
    raised nowhere is NOT-BUILT `CUT-GEOMETRY` before anything is written; the pocket's slice moves off
    the mesh's node levels as the die's does. A curved (axisymmetric) section is a version-2 entry: its
    leg's cut-cell key is written in the (r, z) half-plane and its cell arrays are stored per um of the
    own edge (`A_eq = V / (2 pi r_e)`, the cell's mean in the section frame). The matching radius is the
    profile's literal `limit.profile.MATCHING_RADIUS_UM` (1.9 um): a problem of either version or a
    store index with another R is refused by the word `MATCHING-RADIUS` (no snap). The plan's estimate
    of a leg's wall is the leg law measured on today's images, an upper estimate; an Order-5 leg runs on
    one node up to 9,513,466 unknowns. The three mesher-driving tests skip by name without the mesher's
    git-ignored `Manifest.toml`. No Palace code or output changes.

  - THE BUILDERS' FIX ROUND (P10BC-R139): the cut's validity check before writing covers the die
    footprints and the bump footprints too (an invalid one is NOT-BUILT `CUT-GEOMETRY`, nothing
    written); the canonical polygons sort by the whole ring (two polygons touching at their common
    smallest vertex give one byte form); a raw 2D section reading whose R is not the profile's literal
    is refused `MATCHING-RADIUS` before the quantisation (no snap). No Palace code or output changes.

  - THE BUILDERS' SESSION BN (P10BC-R142, R145 to R150): entry version 2 is the default of both
    builder families from `devcut.recipe.ENTRY_VERSION` alone (`keys.plan3d`, `configure`,
    `sections2d.buildlist`, `node_build`, `build`; `--entry-version 1` builds version 1 as before);
    configure follows its plan row's version and refuses a contradicting option (`K-BOX`,
    `ENTRY-VERSION`); the section node command refuses a row of the other version (`ENTRY-VERSION`).
    ONE PLAN OF SEVERAL CHIPS: `sections2d.planfile --set LABEL STATIONS RECORD` (a common problem one
    model; ranks free of the order of the sets; one set alone as before) and `keys.poolpreflight
    --set LABEL DIR`. The 3D legs' solver by `configure --solver` (default MUMPS), the build list's
    21st column. The 3D plan's store reader reads version-2 entries; a version-2 row of a one-count
    plan names `ONE-COUNT`, the stored problem is the row's bytes. No Palace code or output changes.

  - THE BUILDERS' SESSION BO (P10BC-R155, R157, R159): the rebuild's builders' commands. `samples --plan-dir D
    --device [LABEL=]DEV` draws once a plan directory, from the plan alone, the count sample by (kind,
    junction-gap class), the gap sample per set and the check sample of 32 (`countsample`, `gapsample`,
    `checksample` go); `prepare --plan-dir D --rank K --model-dir M --run-dir S` takes one model through
    every step before a leg (last line `PREPARED` or `NOT-BUILT CAUSE DETAIL` from closed lists; a fault
    exits nonzero); `index-template --out F` writes the store's index from the entries' own stamps. A
    pooled plan's row names its representative's owner and the plan holds `POOL.json`; a never-configured
    model's NOT-BUILT entry takes its plan row's version; an owned row off the cut's claim is refused
    (`OWNED-S`); the STRUMPACK leg estimate's factors re-fit; the section's estimate by kind at the 99th
    percentile of 485 measured sections; a re-made section on another platform whose leg mesh has another
    element count reads `HOST-MESH`; configure names the entry version and its source, `prepare` refuses a
    plan row of another version than the recipe's; a pooled list refuses swapped sets and the pool one
    preflight given twice. No Palace code or output changes.
  - THE BUILDERS' SESSION BO, ITS FIX ROUND (P10BC-R165, R166): a fault is never a `NOT-BUILT` line. A
    mesh worker's job is done only on its own `DONE` line (an output that ends without it: `WORKER-DIED`;
    a `DONE` without its mesh record too); a failed leg whose text is a Julia exception of another type or
    an out-of-memory or disk text is `MESHER-FAULT`; the mesher's own report on the geometry is run once
    more in a fresh worker and stands only when the second record is the same (`NO-MESH`), else
    `MESH-UNREPEATED`; a join process that fails or records another exception than its checks' or
    Gmsh's is `JOIN-FAULT`; all three are `prepare`'s faults (exit 3), as an OSError outside the named
    input checks is; the clip's own refusal alone is `CLIP-NO-FACE`. A cut refusal's detail is its
    sub-cause (`PIECE-NO-METAL`, `PIECE-TWO-METALS`,
    `LABEL-SPLIT`, `LABEL-MERGED`, `OWN-COUNT`). STRUMPACK's two-node factor holds on two nodes only. The
    section's estimate follows the legs' key `SaveLocalEdgeEnergy` false: the 99th percentiles x 0.50,
    curved 440, straight 330, narrow 310 s (PROVISIONAL: a desktop ratio). The
    preflight reader names an owned row's role code (1 Signature, 0 Boundary) and refuses another row's
    form (`ROWS`). No Palace code or output changes.
  - THE BUILDERS' SESSION BO, ITS SECOND FIX ROUND (P10BC-R169b, R170): a mesh file absent after the
    mesher's (and the join's) ok record is the fault `MESH-LOST`, never read by the gates as `NO-MESH`;
    a `NO-MESH` stands only on the mesher's own failure record twice, the same both times; a gate record
    lost after a `G7`, a `G1` or a `WALL-EXTENT` the gates wrote is a fault, never the end of the rule's
    retry or of the cap ladder. `prepare` exits 2 (`PREPARE REFUSED`) for a typed refusal of the plan's
    own inputs wherever raised, and 3 (`PREPARE FAULT`) for a KeyError, a ValueError, an OSError or a
    traces refusal of the builders' own basis once the model folder exists. No Palace code or output
    changes.
  - THE TWO-PLANE JOIN'S SECOND WAY (P10BC-R181): on a few cavities (both planes' metal outlines
    identical in plan, a bump clipped by the cut's box) Gmsh 4.15.2's Netgen optimizer dies by
    SIGSEGV on zero-volume slivers of exactly coplanar nodes, every time, so such a model had no
    entry. The device-cut builder now runs a join child that died by SIGSEGV once more in a fresh
    process; a second SIGSEGV on the same inputs makes the join by its second way, the cavity by the
    advancing front from the start (`devcut.join --cavity-front`), recorded as `join_way`
    `front-after-signal` with the first way's return codes, and `joined_after_signal` in build.json.
    Every other death, and any refusal after a SIGSEGV, stays the fault `JOIN-FAULT`; every mesh the
    first way makes is unchanged, the recipe version too; a later Gmsh that meshes those cavities
    never reaches the second way. No Palace code or output changes.
  - THE BUILDERS' BATCH BEFORE THE REBUILD (P10BC-R183; ONE recipe move with the join's second way
    above: `p10b-recipe-11`, a version-2 build `p10b-recipe-12`): a check sample's entry stores its
    order record in the builders' own form (`check_sample.order_record`: S2.12's delta, r, b_conv and
    h_move of Orders 3, 4, 5 at level r) and its third level's pair limits in records/convergence.json,
    as information (the entry's convergence stays null; the NOT-MADE reason names where the order legs
    are); the samples step passes a forced check sample whose extra legs cannot run (the third level
    over the cell cap, an order leg or a count check no node count holds) to the next model of its
    kind by rank, recorded in samples.json (`check_pass`); build.json carries the rule version the
    builders ran with (`stamps.rule_version`); the entry records each leg's linear-solver iterations
    and solves and a flag where they exceed the solves (records/build.json `linear_solver`). A model
    prepared under `p10b-recipe-9` is refused (RECIPE) and prepared again. No Palace code or output
    changes.
  - THE 3D LEGS' BLOCK SOLVE (AC-R2): every 3D leg of the device-cut builder now names
    `Solver.Electrostatic.BlockSolveSize` 54 (`devcut.recipe.BLOCK_SOLVE_SIZE_3D`; the key of
    `drivers/electrostaticblocksolve`): measured at real size on five legs as a further 9 to 12 % of
    a leg on top of FGMRES, with the stored numbers within 3.8e-14 of their largest entry and 9 to
    15 % more memory. The size is written into MUMPS legs too; its gain and memory were measured on
    STRUMPACK legs only. The recipe version does not move; the build record names the size
    (`block_solve_size_3d`); an image without the key refuses such a leg at load. Sections unchanged.
  - THE 3D LEGS' LINEAR-SOLVER TOLERANCE 1e-12 (MINORS-OWED 219, decision 2595): every 3D leg of
    the device-cut builder now names `Solver.Linear.Tol` 1e-12, was 1e-10
    (`devcut.recipe.LINEAR_TOL_3D`), so that the entry writer's check rows (bar 1e-9 of the check
    energy), which compare two solves of one state, have a margin over the legs' own accuracy. It
    costs nothing where one application of the factorisation reaches 1e-12 (measured: every stored
    table equal to the byte, the same iterations). The recipe version does not move: a stored number
    moves only on a leg where one application leaves more, by the former solve's error (within 1e-9
    of the table's largest entry). The build record names it (`linear_tol_3d`), and each leg's record
    in `lib/legs.json` names its `tol` and `block_solve_size` beside its `solver`. Sections unchanged.
  - THE BUILD LIST'S STRUMPACK CLASS LIMITS RE-MEASURED (decision 2595): `devcut.buildlist`
    `NODE_TABLE_STRUMPACK` 42.0 / 48.5 kB an unknown on one / two nodes (to 28.48 / 49.3 M; was 68 / 66
    kB, to 17.59 / 36.2 M; three nodes unchanged, so a leg above 49.3 M is a MEASUREMENT-LEG) and
    `SMALL_CLASSES_STRUMPACK` 32.5 / 37.5 kB (48 / 96 ranks: to 9.19 / 15.94 M), measured on 28 legs of
    12 models (the largest typical level at the top of a class x 1.10). THEY HOLD FOR LEGS BUILT ON AN
    IMAGE OF THIS CODE OR LATER, which holds the linear solver released after the electrostatic source
    loop, the Cholesky fronts of STRUMPACK chosen by the problem type (decision 2598) and the block
    solve; a leg that still exceeds its class
    is stopped by the run harness's memory watch and re-made once, one class up. The plan's minutes (the
    leg law) are not re-fitted here.
  - THE 3D LEGS' KRYLOV WRAPPER (BS2-R3): every 3D leg of the device-cut builder now names KSPType
    FGMRES (`devcut.recipe.KSP_TYPE_3D`, was CG) for both solvers, so that the exact factorisation
    is applied once a source instead of three times, measured on three legs as -21.0, -23.4 and
    -16.1 % of Palace's total time with every stored matrix within 3e-14 of its largest entry, in
    the same recipe move as the builders' batch above (`p10b-recipe-11`, version 2 `p10b-recipe-12`;
    sections unchanged). No Palace code change; the stored tables move at round-off only (<= 2.7e-14
    of the largest entry).
  - THE BATCH'S FIX ROUND (P10BC-R185; inside the batch's one recipe move), ONE JOIN WAY A MODEL:
    where a level's join child dies by SIGSEGV twice inside the cavity's volume mesh generation (the
    child's mark `join-TAG.cavity-mark` left by both deaths), the device-cut builder clears the
    model's window and builds it again with EVERY join by the advancing front (the base, its retry,
    the levels, the check sample's third level, the gap check leg): no stored ladder mixes two cavity
    meshers; build.json `front_decided_by` names the level and its children's codes, each join has
    `join_way` `front` (it replaces `front-after-signal` above). Two SIGSEGV of which one left no mark
    are `JOIN-FAULT`, as any death or refusal of the front; before each join child the record and
    joined mesh of an earlier child are removed. The batch exists as two tips, the CG tip and the
    FGMRES tip (the 3D legs' `KSPType`), which name the same recipe versions `p10b-recipe-11` / `-12`
    for different leg settings: only ONE of them is ever merged; the other's setting, if ever wanted
    later, is a new recipe move. No Palace code or output changes.
  - THE TWO-PLANE JOIN FOR TWO GEOMETRIES THE REBUILD REFUSED (lane builders-fix, ruling BF-R1;
    inside the recipe versions `p10b-recipe-11` / `-12`: no model that builds changes): (1) A WALL
    STRIP IN PIECES: a bump that crosses a box wall leaves that wall's vacuum strip in two pieces;
    the join now walks every loop of a strip (`devcut.join.walk_loops`; the first is the one loop of
    before, node for node) and meshes each piece (`strip_pieces`); a loop inside another is refused
    by name. (2) A CAVITY MESH THAT IS NOT THE CAVITY'S: where Gmsh's Delaunay (with its Netgen
    pass) makes overlapping tetrahedra, loses a boundary face or makes none, the join's own checks
    (`cavity_check`: the same as its final ones) refuse the first way as `CavityInvalid`, and the
    device-cut builder joins the model's EVERY level by the advancing front (P10BC-R185 (1), ONE WAY
    A MODEL; build.json `front_decided_by` with `first_way_invalid`); under the front a refusal
    stays `JOIN-FAULT`. No bar, gate or recipe constant moves. No Palace code or output changes.
  - THE FRAME'S CANONICAL FORM WITH H4 (MINORS-OWED 178; lane builders-fix): the entry writer refused a
    frame within about 1.35e-6 rad of a quarter turn (C3 set its cosine or sine to exactly +-1 while
    the partner stayed, and M M^T left the identity by more than 1e-12): 17 prepared frames and one
    plan row of the rebuild. `devcut.entrycheck.canon_frame` is now the one form of the plan row's
    frames (`keys.problem3d.frames_record`) and of the entry's frame (`devcut.entry.canon_m`): where
    C3 alone breaks H4 for a turn, the partners of each +-1 are set to 0 (the signed permutation,
    exact); every other frame is unchanged to the bit (the frames that pass today, among them 54
    stored entries with a +-1 and a partner up to 9.7e-7). The writer's checks are unchanged. No
    Palace code or output changes.
  - THE WALL BOUND AT A SHALLOW WALL END (MINORS-OWED 162 (a); lane builders-fix, package 2; inside
    the recipe versions `p10b-recipe-11` / `-12`: no model that builds changes): in the graded sweep
    only the base line and the top line of a band column span the box, so an end column running
    along the box wall (scale 1 / sin(theta)) put ONE far wall cell of h_K / sin(theta) on the wall:
    at a metal edge leaving the wall at 7-19 degrees 1.0-5.3 R against the wall bound 1 R at every
    rung of the cap ladder (NOT-BUILT `MESH-GATE WALL-EXTENT`). The builder now walks the cap ladder
    whole as before and, ONLY where every rung is refused in plane, walks it again from its first rung
    with the window mesher's new keyword `wall_end_extent_um` (the gate's bound; the mesh worker's
    16th job token; ruling BF-R14: every model that builds today is meshed as today by construction),
    which caps such an end column (structured_band.jl `cap_wall_end_extent!`) to the most rows whose
    far cell and band cell lie within the bound along x and y, only where the far cell or the band's
    top edge from it to the neighbouring column's top, read on the coordinates as the mesh file holds
    them, exceeds the gate's own bar (bound x (1 + its margin 1e-6)); the build record names the retry
    (`wall_cap.retry`), the band record the capped columns (absent otherwise). No bar, gate or recipe
    constant moves. No Palace code or output changes.
  - THE REVIEW OF THE TWO-PLANE JOIN AND THE FRAME FORM, FIVE FOLLOW-UPS (lane builders-fix, ruling
    BF-R5; no model that builds changes): the join's relative volume bar is ONE named constant
    (`devcut.join.VOLUME_REL_BAR`, 1e-9) for the first way's check and the final one, with a case of
    an overlap between it and 1e-5; the frame's canonical form, where it acts, is the signed
    permutation of each row's largest entry (also exact when C3 sets only one diagonal to +-1: every
    stored frame unchanged to the bit); a first way whose Delaunay refuses the cavity's boundary
    recovery (P10BC-R51) now decides the model's front like an invalid cavity mesh
    (`join.DelaunayRefused`, build.json `front_decided_by.first_way_delaunay_refusal`: one way a
    model; no stored model took that path); the recheck lists a level whose first way it decides
    against as differ with its words; the words of such a front read 'made a cavity mesh the join's
    checks refuse'. No Palace code or output changes.
  - THE SAME MESHER FAILURE, THE SAME WORD ON EVERY ROUTE (rulings BF-R12, BF-R18 (a); lane
    builders-fix, package 3; no model that builds changes): a leg the mesher's own record reports
    failed (the same text twice, in two worker processes) ends its attempt or corner level NOT-BUILT
    `MESH-GATE NO-MESH` on every route: an attempt of the junction-gap class no longer reads its gap
    count (N2) from a thick mesh the record says was never made (a prepare fault before:
    `BUILD-ERROR`, a missing `thick-base.json`), and a corner level reads the thin leg's record before
    the gates (a `GATE-ERROR` before); an exception in a corner level, its retry or the gap check leg
    is recorded in the build record as the base's is (`BUILD-ERROR`, still a fault: before, the
    prepare ended without its build record); a host's `OSError` or `MemoryError` there stays the
    host's (re-raised: the prepare's `OSERROR` fault, as before). No Palace code or output changes.
  - THE CLOSED CONDUCTOR SHELL WHATEVER ITS EXTENT (ruling BF-R4 (2); lane builders-fix, package 3;
    no model that builds changes): G6's exemption of a closed one-conductor shell (P10BC-R22) followed
    the flood only inside a search region about the box, so a large bump shell of the device meshed
    inside as vacuum and clipped by the box was refused (NOT-BUILT `MESH-GATE G6`). The cut now
    follows each component of its crop whatever its extent (the crop doubled while the component is
    open only at its rim) and records the components' plan footprints; the gate exempts a shell
    beyond the search region only where its footprint clipped to the final box equals the model's
    bump footprints there within G6b's bar (`MOVE_TOL`). Every exemption of today stands. No Palace
    code or output changes.
  - THE WALL-ROW RETRY (ruling BF-R19 (1); lane builders-fix, package 3; no model that builds
    changes): where the window mesher refuses a model's base attempt twice with one of the band's two
    sentences (a band column of a metal edge at the box wall that does not fit: the edge's vertex off
    the wall lies within one first row r of it), the window is placed again with rule B2r's walls
    also moved off every metal edge that crosses a wall within that attempt's r (the recipe's own r;
    B2r's 0.1-um moves) and the cap ladder is walked again from its first rung; the build record
    names the retry (`wall_row_retry`: the sentence, r, the walls' moves). No Palace code or output
    changes.
  - A DEPTH REFUSAL MET IN A RETRY IS NAMED ON ITS ROW (BF-R20, review MINOR-2; lane builders-fix,
    package 3; no model that builds changes): where the graded sweep refuses the depth in the wall-end
    cap retry or the wall-row retry, the depth ladder's row of that rung carries `retry` (the record
    keys of the retries) with `wall_end_extent_um` or `wall_row_um`; the next depth walks main's ladder
    first as before. No Palace code or output changes.
  - THE WALL-ROW RETRY READS THE POCKET RINGS (ruling BF-R22 (1); lane builders-fix, package 3; no
    model that builds changes): rule B2r places the walls on the metal and the pockets (B6) are read
    after, in the placed box, so no wall rule saw a pocket's outline; inside the wall-row retry only,
    the row conflict is also read on the pockets' footprints of each box tried (B6's own reading).
    No Palace code or output changes.
  - THE WALL-ROW RETRY'S ROW TEST AT A VERTEX IS THE MESHER'S OWN COLUMN (ruling BF-R22 (2); lane
    builders-fix, package 3; no model that builds changes): inside the retry only, a crossing edge's
    vertex off the wall is also a conflict where a row-1 node of the window mesher's own column there
    (the mitre r / cos(turn / 2) along the two normals' bisector, or the fan of r beyond the fan
    threshold) lies beyond the wall; the mesher's constants and lines are read by a test from its
    source. No Palace code or output changes.
  - THE WALL-ROW RETRY READS THE METAL AFTER THE SLIVER CUT (ruling BF-R22 (3); lane builders-fix,
    package 3; no model that builds changes): the window applies rule B7 (slits filled, slivers cut)
    after the walls are placed, so the wall rule never saw a vertex B7 leaves near a wall; inside the
    retry only, the wall rule reads each conductor's metal after B7, as the window writes it. No
    Palace code or output changes.
  - THE POCKET REFUSALS BY NAME (ruling BF-R19 (3); lane builders-fix, package 3; no model that
    builds changes): rule B6 models a box's pockets as one vertical prism of vacuum of the deepest
    depth, under an up-facing plane, from the vacuum tetrahedra alone. The three cases it cannot model
    now end the model NOT-BUILT `MESH-GATE` with their own word, not as a wrong model or a later gate's
    refusal, read once on the window's final box after B6's reading (`pockets()` stays a pure reading;
    the wall-row retry reads it alone): `POCKET-DEPTHS` (two pieces of a plane's footprint, read on a
    plane of two or more pieces, whose floors AS SEEN INSIDE THE BOX, each the deepest node of the box's
    vacuum face-connected inside the box to the piece's slice, differ by more than `POCKET_SLICE_UM`: a
    refusal is safe and a wrong model is not, so a deeper part outside the box is not read and a step
    inside the box is refused; a piece with no such vacuum within `POCKET_SEARCH_UM`, or narrower than
    gate G6's `POCKET_WALL_TOL`, is not read; NAMED LIMIT: a second pocket's tilted wall clipped by the
    box into a strip wider than `POCKET_WALL_TOL` is refused by name), `POCKET-FILLED` (another
    material at a plane's slice: a filled pocket or a layer; bar 1e-6 um2) and `POCKET-DOWN` (vacuum just
    above a down-facing plane where its die is at rule B13's far slice, beyond B13's allowance of a
    vertical side: also an undercut die side beyond `DIE_SLOPE_UM` per um). Constants borrowed, with
    their basis: `POCKET_SLICE_UM` 0.06 um (B6's slice, under the 0.05-um overetch; as a depth
    tolerance: NONE), `POCKET_SEARCH_UM` 100 um (B1's deepest keep), 1e-6 um2 (B6's piece bar: NONE),
    `POCKET_WALL_TOL` 0.25 um (gate G6's prism deviation: the device's pocket wall slopes by up to 0.25
    um), 1e-12 um2 (the floors' hit test: NONE, numerical),
    `DIE_SLICE_UM` and `DIE_SLOPE_UM` (B13's). No new constant. No Palace code or output changes.
  - A FREE-STANDING METAL PLANE IS READ AS WHAT IT IS (no model that builds changes): the
    device-cut builder's device step read every level of flat metal triangles as a plane with a
    substrate side and ended `DEVICE REFUSED` (a minimum over an empty set) on a device whose air
    bridges' tops touch no substrate. A level none of whose own flat metal triangles has a vertex in
    a substrate tetrahedron is now a free-standing metal plane, saved apart as `free_planes_json` (its
    z, its triangles, their area; at any count of triangles) and only on a device that has one, so
    the saved device of every other device is unchanged; it is not one of the planes (`planes_json`),
    whose readers mean a plane with a substrate side. A substrate-touched level of fewer than ten
    flat triangles is still not read (the existing count rule, named). No Palace code or output
    changes.
  - FREE-STANDING METAL IN A MODEL'S BOX ENDS THE MODEL BY NAME (no model that builds changes): a
    model holds metal on its planes only. The window now reads, once on its final box at its depth
    rung, the pieces of metal that hold a free-plane triangle (a bridge's top with its legs): one
    of their triangles meeting the box's open interior ends the model NOT-BUILT `MESH-GATE`
    `FREE-METAL`, the rung in its words (at R = 1.9 um a top 10 um above the plane lies above the
    box at the rungs 3 R and 3.5 R, 8.38 and 9.33 um, and inside it from 4 R, 10.28 um; a leg inside
    the box's plan is inside at every rung). A claim on a free-standing plane ends NOT-BUILT
    `MESH-GATE` `FREE-PLANE` at the cut, its frame kept and nothing else cut. Their places are served
    as the product serves an unbuilt model's. Only a bridge with a FLAT top is read: a top that is
    not flat is no free plane, and a box holding it is built without it. Straight edges under a
    bridge are served as plain straight edges: the bridge lies above the sections' box and above
    the 3D box at the rungs 3 R and 3.5 R. No Palace code or output changes.
  - A FRONT BUILD THAT CRASHES IS BUILT ONCE MORE AT A SEED (no model that builds changes): the
    device-cut builder's two-plane join meshes its cavity by Gmsh's Delaunay and, where that way
    crashes twice inside the cavity's mesher or its mesh is refused, builds the model again with
    every join by the advancing front; a front build that died by a crash inside the cavity's mesher
    (the cavity mark left) ended the model `JOIN-FAULT`. Where nothing but such crashes went wrong in
    the build (its front decided by two such crashes of the first way, not by a refused cavity mesh,
    and no check or gate of the build failed before the front's crash), the model is now built once
    more in a fresh worker with every join by the first way at Gmsh's `Mesh.RandomSeed` 2 and, if
    that build too ends by such a crash with nothing failed before it, at 3 (`mesh.SEED_WAY_SEEDS`:
    the next two seeds after Gmsh's default; no other basis); then `JOIN-FAULT` as before. The seed
    is set for the cavity's mesh generation alone; every check and gate is the front build's. A
    build is never given another seed after any check or gate of it has failed; a seed re-makes only
    a build whose every failure was a crash of the cavity mesher. Each rung of the depth, cap and
    wall ladders is its own build (a rung's refusal moves the ladder as before). Not inside the far
    form's first try (its crash takes the net as before).
    `build.json` names the way and seed of every join (`join_seed`, null when none is set; `join_way`
    `first-seed` with `seed_way_rc`) and the crashes that decided it (`seed_decided_by`;
    `joined_after_signal` names the seed way, `first-seed`, never the front's 2); the set's table
    counts the models built by the seed way beside its depth line; the recheck re-joins such a model
    at its seed. No Palace code or output changes.
  - THE PLAN STEPS OF A LIBRARY BUILD RESUMABLE, PARALLEL AND TELLING (every output file is
    byte-equal to before for the same inputs): `devcut.build_library samples` takes `--workers W`:
    each model's cut and each forced sample's builds are units of its row and device alone, made by
    W forked workers (each loading a set's device when it first needs one) and kept by rank, so
    `samples.json` is the same for any W and any order of completion; the units made are kept in
    `samples.json.resume` until the file is written, so a stopped step started again makes only the
    rest (a resume record of another plan, device, solver, recipe or code is refused,
    `SAMPLES-RESUME`). `sections2d.planfile` keeps its weight pass's jobs and its greedy's state in
    `<out>.resume` (refused for other inputs, `PLAN-RESUME`, and so is a folder there that holds
    work without its binding; the binding is removed last); its `--nproc` workers are spawned and
    read a store of the sections instead of a forked copy of the parent. A worker that dies (a
    signal, the memory killer) ends the step by name, `WORKER-DIED`, within seconds, the work made
    before it kept for the restart; each worker leads a process group of its own with the mesher
    and join processes it starts, killed with it, and ends when the step's process ends, so no
    process of a step outlives it (a `SIGCHLD` that the step inherits ignored is set to its default,
    so a dead worker's id stays the step's until it is waited for); `SIGTERM`, `SIGINT` and `SIGHUP`
    end a step the same way
    (`STOPPED <signal>`, then its END line, rc 143, 130 and 129; a signal the launcher's job ignores
    stays ignored, and a stop once the file is renamed, or after the END line, is ignored: the exit
    code is the END line's rc); a step killed between that rename
    and its record's removal is ended by the same command (rc 0); a full
    disk is `DISK-FULL`, and a failed write leaves no temporary file. Both print a progress line
    every minute on stderr. Every step of
    the plan phase (`device`, `keys.poolpreflight`, `keys.plan3d`, `samples`, `sections2d.planfile`,
    `sections2d.buildlist`) ends with one line `STEP <name> END rc=<n> done=<k> total=<n> wall=<s>`
    after its own line. No Palace code or output changes.

  - THE FAR RECIPE `p10b-recipe-13` (version-2 name `-14`) beside today's `p10b-recipe-11` / `-12`,
    which stays the default and whose meshes do not change: a plan builds it only when its
    `samples.json` names it (`samples --recipe`). THE CUT'S CURE: the mesh step writes both ends of
    every owned segment (the claim's where the problem gives no owned rows: `slot-ends.json`); every
    thick mesh job carries the far form and the ends (the job's 17th and 18th tokens) and the own
    plane's mesh takes each end inside a metal curve as a station (`far_law.jl`), an end within
    3 q / sqrt 2 of the curve, q = 1e-6 um the snap's quantum (the bound of the end's and the
    edge's roundings: `CURE_TOL_UM`). THE FAR FORM of a cut
    is one function of data read before the base attempt, `recipe.far_form` (the cut's junction-gap
    class and whether it holds a facing sheet), by one table `recipe.FAR_FORM_TABLE`:
    the class and a cut whose facing sheet holds an edge take `faced-sheet`, any other cut `law`.
    One table a recipe version: `build.json` records it and the entry writer refuses a far build of
    another table (RECIPE). `law` grades the stations along the metal edges with the distance from the
    served neighbourhood or the wall (slope 1/2, under the recipe's caps; a subset of the cured
    stations, no end dropped) and coarsens a faced sheet's rows by powers of two; `faced-sheet` coarsens
    the faced sheet alone, its column size capped at a quarter of its narrowest gap (`mesher.jl
    far_plane_sizes`). THE NET: the far form is tried once, at the first depth and cap rungs (no retry
    of the base, a level or the gap check leg; no wall-end walk or wall-row retry; a join decided by the
    front stays the model's own); a model it does not build is built by today's far mesh with the cure
    through today's whole ladder (`build.far_first_try`). `build.json` `far` records the form asked and
    built, `net`, the first try's cause and summary, and the cure's count over the build's meshes
    (`cure`: the ends matched and unmatched with their distance, the shortest interval); the mesh step
    prints one `FAR` line (`cure m/n`). THE FAR CHECK on the plan's check sample: a model built in its
    far form takes one more mesh in its second build, the passing attempt's numbers by today's far mesh
    with the cure (`build.far_check_leg`; its readings kept beside the build's sizes), leg
    `thick-farcheck`, the build list's word `far`; the entry reads the change of level r's wall trace
    and of each lift against it (bar `GAP_CHECK_BARS` on SA and MS, MA recorded): a miss is NOT-BUILT,
    cause `CONVERGENCE`, chain `farcheck:<Type>:<change>`; the plan's optional `far-net.json` names the
    ranks the prepare builds again by today's far mesh with the cure (`build.json` far: net
    `post-solve`). No Palace code or output changes.

  - THE BUILD LIST'S 20th COLUMN `sample` (P10BC-R102, R104 (1)): one word a leg row of the device-cut
    builder's build list, read by the run harness (a model with a row not `-` keeps its full records
    whole): `count` the count check's leg, `gap` the gap check's leg, `level3` every row of the third
    corner level's leg (`thick-r4`), `-` the corner levels r and r / 2 of the stored limit; `order` (an
    element-order leg) on no row of a 3D build. Column 19 is written empty on the rows that force no class; columns
    1 to 19 keep their content. No Palace code or output changes.

  - THE SECTIONS BUILDER AT SCALE (design sec-scale 3, B1-B7; ruling SS-R5 (2)): `python -m
    sections2d.buildlist` writes the sections' build list (one row a plan representative in rank
    order, 17 columns, `sample` `-` on every row, the SMPs beside it) from the plan file that
    `python -m sections2d.planfile` writes from a chip's station file and record (ruling P10S-R3:
    the fold, one `plan.plan` call; the list's OK line names it by its sha256); `python -m
    sections2d.node_build ROW.json` claims, builds, writes and releases one row, safe side by side
    on one store, its last line `ENTRY <word> ...` and return code 0 | 1 | 2 | 3; a run in which
    Palace never wrote its record, whatever the launcher's return code, is the vehicle's cause
    LAUNCH (status NOT-RUN, never stored; ruling P10S-R4); the
    build's trace manifest is carried in the entry's proof and the trace tool (`python -m
    sections2d.store traces`) places a curved section as built (before: 0 of 162 curved traces
    equal); the build record names the image, the launch form and the CPU part;
    `sections2d.equality` compares two builds across hosts; the writer names an R9 refusal that
    the inputs' written digits cannot decide `CHECK-FLOOR` (rulings P10S-R2, R4: every failing
    reading at its floor; the bound of the served identity through the limit's weights, at the
    digits each leg's own response table holds; the bar unchanged, nothing stored). No Palace
    code or output changes.

  - THE BUILDERS' SECOND FOLLOW-UP, PART 2, ITEM B3'S REVIEW FIXES (P10BC-R97, R99): the graded
    sweep's band stacks take the levels the wall bound adds to the region's top stack, so the band's
    wall columns meet the bound at the depth ladder's deeper rungs (rung 3.0: the mesh as before);
    the build record names the levels added; a wall with no tagged triangle fails the wall gate;
    every depth rung refused ends NOT-BUILT by DEPTH; a section built off the one count is refused
    K-COUNT. No Palace code or output changes.

  - THE BUILDERS' SECOND FOLLOW-UP, PART 2, ITEM B2: THE CELL ARRAYS AND THE VERSION-2 ENTRY (page
    of record draft 7e's F8; P7-R55 to R57): behind `configure --entry-version 2` (the default stays
    1: configurations and entries as before byte for byte) the corner-level legs carry the cut-cell
    key `Solver.Electrostatic.CellMatrix` on their own ownership file, and the entry writer stores
    the arrays of the finest stored level's leg (`devcut.cellread`: D, DC, DX, DB, VC, VM, EC), the
    computed reference VR, MR (`devcut.cellref`), the cell stamp, the gate G-CELL, the K record's
    box from the version-2 plan row (`keys.problem3d` under `--entry-version 2`) and K_cause
    ONE-COUNT; a straight section of a version-2 library likewise (a curved one stays version 1).
    Recipes `p10b-recipe-8` and `p10a-2.2.0`. No Palace code or output changes.

  - THE BUILDERS' SECOND FOLLOW-UP, FIRST PART (P10BC-R72, R74; lane idv2-p10h): THE SECTION
    READER IS TESTED ON THE PRODUCER'S OWN BYTES (P10AE-R47, decision 2524): a fixture written
    by package P3b's recorder on a synthetic layout (`sections2d/tests/fixtures/producer-synth/`,
    its generator beside it) pins the relation, claim kind, flag and wall bits, the curvature
    (finite and NaN), the PEC metal law and the absence of image rows against the layout, not
    against the reader's constants (the producer writes no Ls sheet and no image row: those
    paths meet no producer file). MA'S TWO-TERM CHECK IS WIRED (NL-R8 (b)): the sections'
    THEORY+CHECK build
    and the device-cut entry writer at three levels pass the profile's two lines to the
    third-level check and store its whole record in records/convergence.json
    (`third_level_check`; REPORTED, it fails no entry). THE JUNCTION-GAP CLASS'S RECIPE IS RULED
    (NL-R12 to R16, amended by P10BC-R78; recipe `p10b-recipe-4`): today's rows with rule B11 on at
    every level (without it the gap boxes' sizes do not bind inside the band at level r) and the
    gap's size gap / 4 at every level (the `scaled` option removed; the gap's measured floor edge
    recorded at each level), a gap check leg on every entry of the class (the base level, B11 on, with
    the gap's size halved: its change a Type in records/convergence.json, SA or MS beyond 0.5 %
    NOT-BUILT, CONVERGENCE; MA recorded), MA's named uncertainty of about 7 %, the third level over
    the cell cap not built (CAP); the refusal `JGAP-OPEN` is lifted. The class is ONE boolean of
    build.json (`junction_gap_class`), the entry writer's only reading of it (P10BC-R75: page 7d's
    3D flag `JUNCTION-GAP` is set from it in the second part). A CUT THAT LEAVES THE DEVICE IS
    CLIPPED AT THE DEVICE'S PLAN BOX (P10BC-R43, the blind-route lane's clip ported): the frame
    re-chosen device-aligned, the clip face carrying the device's own condition there (natural:
    attribute 11461; ground: 11462, in the legs' Ground; any other `CLIP-BC`, not built, stored as
    `MESH-GATE`), no trace, drive or edge on it, its pieces out of the ownership's last slot (the
    member's cell keeps its wedge up to the wall); a cut inside the device is unchanged. THE NODE
    TABLE SETS A LEG'S NODES (S-R6 (2), S-R8): the build list counts a leg's H1 unknowns at Order
    4 from its thick mesh (gate G8's `thick_counts`) and takes the smallest n with N m(n) / n <= 3/4
    of a node (73, 73, 92 kB an unknown); `--node-table FILE` replaces the documented default.
    THE LEGS' ESTIMATOR TOLERANCE IS 1.0 (P10BC-R76, decision 2521; was 0.5): the error estimator's
    seconds halve and the owned energies stay within 9.2e-13 (the build-cost lane's three models);
    EstimatorMaxIts and EstimatorMG as they were; the section builder's 2D legs already use 1.0.
    No Palace code, output or schema changes.

  - THE DEVICE-CUT BUILDER'S ROBUSTNESS (P10b-3, ruling P10BC-R20; lane idv2-p10b3): each
    fix is one stated rule, set on the models that failed and tested on held-out draws: the
    band collision reads no crossing from round-off; a plane's substrate and bump only where
    the device has that plane's die (`DieFootprint`); a union keeps every piece or stops; a
    conductor is the metal, its number a name; the ground is the cut's metal on the rule
    piece; a vertex size zone where G7 alone fails; a port square's gap axis in the record;
    the capped column cell width where G1 alone fails; G6 exempts probes inside a closed
    one-conductor PEC shell of the cut's final box (P10BC-R22); the junction-gap retry on a
    corner level's own G4 record; a relative model folder joined (P10BC-R49); the advancing
    front, once, where Delaunay refuses a sound cavity's boundary (P10BC-R51). Each
    re-meshed model that built before builds byte for byte, except where the union guard
    restores a piece the old union dropped (one of 83: m949). No Palace code, output or
    schema changes.

  - THE DEVICE-CUT BUILDER'S ENTRY WRITER USES THE SCHEMA PAGE'S NAMES AND NOT-BUILT FORMS (ruling
    P10BC-R59; lane idv2-p10b2): a boolean or non-integer rank is FIELD-TYPE, a K record above the
    drive set's K is K-RECORD, an ownership file whose groups differ is SEGMENTS; a NOT-BUILT entry
    stores its box as three numbers (the window's domain when no wall was made) and its levels from
    build.json's meshed levels; a model refused before any mesh keeps the empty forms, accepted by
    the writer's check on a NOT-BUILT entry only. No Palace code, output or schema changes.

  - THE DEVICE-CUT BUILDER'S MODEL FOLDER IS BOUND TO ITS PROBLEM (ruling P10BC-R58; lane
    idv2-p10b2): the mesh step records the problem file's sha256 and key digest in build.json; the
    entry writer refuses REFUSED-INPUT PROBLEM-MODEL when the problem given is not the one the
    folder was meshed from or a plan row leg is of another folder (a problem given with another
    model's whole folder was stored under the wrong key). A folder meshed before the record is
    read only under the TEST option. No Palace code, output or schema changes.

  - THE DEVICE-CUT BUILDER'S OWNERSHIP FILE PARTITIONS THE CLAIM PLANE'S EDGES (ruling P10BC-R57,
    decision 2502; lane idv2-p10b2): the last slot drops an edge the claim covers within gate G6b's
    1 nm (it took 1e-6 um, so a claim 1.5e-6 um off its edge's line left the edge in the last
    slot, overlapping the owned slot); a check before the file is written refuses a claim off the
    plane's edges or a last-slot piece on an owned piece: the model is NOT-BUILT OWNERSHIP and no
    entry is stored. The lane's 29 stored entries carry no overlap. No Palace code, output or
    schema changes.

  - THE DEVICE-CUT ENTRY WRITER READS EVERY DIELECTRIC ENTRY OF A LEG AGAINST THE STAMP (lane
    idv2-p10b2, closing round C4: two real models of batch 1 built by the command from problem
    files of the schema page's form, stored and read back, their arrays byte-equal to the
    version-1 builds; the code review's planted inputs re-run on one of them): one slot's layer
    off the stamp, the others kept, was stored; it is now REFUSED-INPUT LAYERS. No Palace code,
    output or schema changes.

  - THE DEVICE-CUT ENTRY WRITER AND ITS CHECK FOLLOW THE SCHEMA PAGE OF RECORD, DRAFT 7b
    (decision 2498; ruling P10BC-R53; lane idv2-p10b2, closing round C3): a problem file of
    version 1 is refused (REFUSED-INPUT VERSION) unless `--test`, whose entry is stamped converted
    and goes only into a test library; version 2 is read strictly by the page's A (no port field,
    six kinds); the plan row gives the rank and the plan's problem record, whose readings' digest
    is asserted against the key (KEY) and whose K record against the problem file's; the stored K
    is the larger of the record's and the builder's K sentence, the drive set is built with it and
    the check (product, builder, AGREE or DISAGREE) is recorded and printed (`K-CHECK`); a wall
    failing the wall checks is stored NOT-BUILT without its basis; an entry for a box is refused
    (BOX: a named gap). `devcut/entrycheck.py` gains draft 7b's fields, a boolean never an integer,
    TOPOLOGY, the far-face-only group, K-RECORD, KEY, BOX, RANK and the store check INDEX-ORDER.
    The entries stored before stay of draft 6b's form. No Palace code, output or schema changes.

  - THE DEVICE-CUT ENTRY WRITER'S CLOSING FIXES (ruling P10BC-R54; lane idv2-p10b2, closing round
    C2): the served column (Q_ij, never Q_total_ij) and every end word but DONE (FAILED, LIMIT,
    CUT, CANCELED, NOT-RUN, any other) are tested; the stored K is re-read from the drive set's
    recorded inputs by the one K sentence (`drive.k_of_inputs`; a mismatch REFUSED-INPUT
    K-SENTENCE); a refused drive set keeps the K and the box it computed (`drive/refused.json`) and
    the entry stores them, never a default (none computed and no record: NO-K); a leg without its
    node-h is refused (LEG-NODE-H); every exception of the writer ends in one `ENTRY REFUSED-INPUT`
    line; the builder's source sha256 covers `limit/`; the modes' sign fix is tested; the README
    gives the entry step's JSON forms and the path with no job driver. No Palace code, output or
    schema changes.

  - THE DEVICE-CUT ENTRY WRITER BINDS EVERY INPUT TO ITS MODEL (ruling P10BC-R52; lane
    idv2-p10b2, closing round C1): each leg by the harness's record of its run's inputs (the mesh
    build.json records for the leg's tag, every trace as the plan row's manifest, the model's
    ownership file), the basis by the wall sha256 and counts the drive set records, and a BUILT
    entry only with its trace manifest and the traces its stored archive re-makes; each failure
    REFUSED-INPUT by name (LEG-INPUTS, LEG-MESH, LEG-TRACES, LEG-OWNERSHIP, BASIS-WALL,
    TRACE-MANIFEST, TRACES). No Palace code, output or schema changes.

  - THE DEVICE-CUT BUILDER'S COMMAND AND GUIDE (design note P10b+c 9.3, 11; lane idv2-p10b2,
    commit 7 of P10b): `python -m devcut.build_library device | mesh | configure | traces | plan |
    entry | recheck | table` takes one model problem (the schema page's version 2, or the lanes'
    version 1) from the chip's thin mesh and configuration to the files the job driver solves and
    the entry writer stores, one step a call, each with one line and its records; `table` prints
    the no-hand table by kind and cause. The README is the guide. The entry writer refuses a
    version-2 problem whose kind is not one of the page's seven. No Palace code, output or schema
    changes.

  - THE DEVICE-CUT BUILDER'S ENTRY WRITER AND TRACE TOOL (design note P10b+c 7.4, 8.2; the
    schema page draft 6b; rulings P10BC-R14, R34, R38, SCH-R28, SCH-R29; lane idv2-p10b2, commit
    6 of P10b): `devcut/traces.py` re-makes a model's wall traces byte for byte from its basis;
    `devcut/legread.py` reads a solved leg; `devcut/entry.py` writes the stored entry (entry.json,
    entry.npz, records/) with its served Q through `limit/`, NOT-BUILT with one cause, and reads
    it back by the page's checks (`devcut/entrycheck.py`) before its rename; `devcut/buildlist.py`
    writes the job driver's build list. The drive set records each wall component's anchor by
    the page's order-free rule; a model whose mesh holds no substrate-air surface is stored
    NOT-BUILT (NO-SA, ruling P10BC-R39). No Palace code, output or schema changes.

  - THE DEVICE'S REFERENCE METAL FROM THE METAL ALONE (ruling P10BC-R36; lane idv2-p10b2):
    `devcut/device.py` takes the reference conductor as the device's largest connected metal
    piece by area under every configuration (a tie refused, GROUND-TIE); the configuration's
    Ground block is no longer an input, its pieces are recorded as information. On both chips
    the device arrays are unchanged. No Palace code, output or schema changes.

  - THE DEVICE-CUT BUILDER'S DRIVE SET AND LEG CONFIGURATIONS (design note P10b+c 7.1-7.3;
    rulings P10BC-R7, R33, R34; lane idv2-p10b2, commit 5 of P10b): `devcut/drive.py` makes a
    built cut's drive set on its r leg's wall (groups by the schema page's rule G2 from the
    metal, a lift for every group but the reference, K wall modes repeatable to the bit, CHECK
    and CHECK2, the K sentence with its inputs, never a default; an island or a wall component
    with no sheet contact is NOT-BUILT CONDUCTORS); `devcut/configure.py` writes each leg's
    Palace configuration and the ownership file. On the device-cut lane's models: 66 of 72 leg
    configurations byte-equal, the other 6 differ only by K 80 -> 160 under the sentence (two
    of them TWICE members the lane defaulted to 80). No Palace code, output or schema changes.

  - THE JUNCTION-GAP RECIPE (P10c; design note P10b+c section 5, ruling P10BC-R4; lane
    idv2-p10b1, commit 4 of P10b): `devcut/jgap.py` reads the junction-gap class on each cut
    (two conductors of one plane less than 0.25 R apart, or a lumped-port square inside the
    cut, whatever the port's R, L or C: ruling P10BC-R23) and the retry trigger bounded by it
    (every failed gate is G4 and every ray
    of a failing plane lies in a gap of the class); where it holds the one retry is `gapgrade`
    (the base numbers + rule B11, the window mesher's `gap_stations`) in place of the half.
    The build record carries the class with its inputs, the K-160 flag of the class and the
    named departure `D-jgap-1` on every built model of the class. On the 97 kept assets of
    the builder lanes the trigger selects the same retries as the offline one; every one of
    the 22 base G4 failures among them lies in a port square where the sentence also holds
    (the code review's reading: with the ports removed the sentence alone holds 22 of 22), so
    the class's bound on the trigger is not tested by any asset. No Palace
    code, output or schema changes.
  - THE DEVICE-CUT BUILDER WRITES ONE CANONICAL ZERO (rule F1-ZERO, ruling P10BC-R17; lane
    idv2-p10b1, commit 3b of P10b): every number the cut writes (frame, row, the polygon
    sets of every plane with their pockets and zones, chip, facts, the cut's device
    coordinates) leaves it as +0.0, never -0.0, so that a problem moved, turned, mirrored or
    renumbered writes the same bytes and the same thin and thick meshes (a new meshing test).
    A defect inherited from the offline builders: on their 72 model cuts 23 carried a
    negative zero; the meshes of 12 change in bytes with equal tetrahedra counts and gate
    verdicts (equal as numbers on the 3 compared). No Palace code, output or schema changes.
  - THE DEVICE-CUT BUILDER'S RECIPE, GATES, RETRY AND LEVELS (design note P10b+c section 4,
    decision 2477; lane idv2-p10b1, commit 3 of P10b): `devcut/` meshes a cut model by the
    recipe of record held as named constants (no environment variable changes it; another
    profile is refused by name), gates both legs by G1-G8 (G7 at 1.12 R, the 0.5-R figure
    printed only), makes the one automatic retry by rule (the half recipe, only when every
    failed gate is G4 or G7), meshes the corner levels asked, ends a model that does not build
    as a NUMBER (reason, kind, cause chain, sizes), and writes a build record with its stamps
    (`python-lock.txt`), a mesh manifest and a byte-for-byte recheck. The thin window mesher
    takes the builders' `Cavities` and `LocalSizes` keys (absent: the meshes of before byte
    for byte). No Palace code, output or schema changes.
  - THE DEVICE-CUT BUILDER'S CUT (design note P10b+c sections 2-3, decision 2477; lane
    idv2-p10b1, commit 2 of P10b): a new build-time package
    `examples/surface_response_library/devcut/` (Python 3, numpy, scipy, shapely) reads a
    device from its mesh and its Palace configuration by rule (no file per design), cuts one
    model problem in its own frame (rule F1), with R from the problem and the cut's micron
    constants kept, kinds its conductors (a ground the cut severs stays one conductor), and
    writes the window mesher's polygon sets, pockets and facts with no lumped port drawn
    (rule F2). The device-cut lane's 72 model cuts are reproduced byte for byte. No Palace
    code, output or schema changes.
  - THE WINDOW MESHER TAKES THE LIBRARY BUILDERS' RULES BEHIND KEYWORDS (design note P10b+c
    section 4.6, decision 2477; lane idv2-p10b1, commit 1 of P10b): the lineage's mesher-v3
    to v6 rules (cavities, the ends attribute, vacuum slab levels, the bare plane, port faces,
    rule B8's size boxes, the size at R) and the device-cut builders' F3
    (`vertex_column_z_ratio`, `vertex_ladder_um`) and B11 (`gap_stations`) merged into
    `examples/cpw3d_surface/window_validation/`. Every keyword absent writes the meshes of
    before byte for byte (`test_keywords_absent.jl` against sha256 pinned from main's mesher
    on Linux aarch64); a plane with no metal is now accepted. No Palace code, output or
    schema changes.
  - THE SHARP LIMIT AND THE PROFILE OF THE LIBRARY BUILDERS (identification v2, package
    P10e; rulings P10AE-R1..R15): a Python module `examples/surface_response_library/limit/`
    that the 2D section and 3D device-cut builders import: the five profile parameters, the
    substrate and the layers validated in the corner coupon's ranges; a profile a builder
    does not draw, and a flip chip whose chips differ, refused by name (`PROFILE`); the
    stamps of an entry and of its library (an entry stamped otherwise, or handed exponents
    other than its profile's own: `STAMP`); the
    singular exponents from the profile (the wedge solver on the sidewall angle and the
    substrate; each interface type takes its slowest point; a rounded point leaves the
    list, no radius rounds the triple line); the four limit forms of a library (`NONE`,
    `FAMILY-TAIL`, `THEORY`, `THEORY+CHECK`: one per library, an entry of another form
    refused, `STAMP`) and the extrapolation of the Q columns of 2D and 3D models, Palace's
    `surface-response-matrix.csv` included; the third-level check of S2.7 per drive and
    summed, the verdict by the summed form; the convergence record of S2.12 (orders p - 1,
    p, p + 1 at the finest corner level and the h / 2 step), its refusal and one automatic
    retry taken on SA and MS (MA recorded and stamped, never refused alone), then
    `CONVERGENCE`. See `examples/surface_response_library/limit/README.md`.
    `scripts/check-identificationv2-builders` runs the tests of every builder subpackage
    (`PYTHON` with numpy and scipy). Palace's compiled code does not read these files: no
    output and no value changes.
  - THE 2D SECTION BUILDER WITH A FACING PLANE (identification v2, package P10a; rulings
    P10AE-R1..R32): a Python subpackage `examples/surface_response_library/sections2d/`.
    `smp.py`: the section model problem (smp-1 read as stored; smp-2 adds the own edge's
    curvature `kappa` and the dielectric steps `walls`, each written only when not
    default), its canonical form and its name (the sha256, made by this tool only; a
    reading without its R, profile, layers or substrate permittivity is refused by name:
    no default); a profile the builder does not draw is refused `PROFILE`, a flip chip
    whose chips differ `PROFILE`, a dielectric step `WALL`; the named state
    `CLIPPED-BOX`. `mesh2d.py`, `gates2d.py`: the
    thick and thin meshes with the facing plane (gmsh's built-in kernel on an explicit
    graph of lines and circle arcs: one problem, one mesh, byte for byte; the profile drawn:
    the film's face and the etched wall at the sidewall angle, the top and trench corners
    rounded by arcs meshed at min(h, radius / 8); a profile its films and gaps cannot hold
    refused `PROFILE`) and the gates G1-G8 with the depth probes at +-t/8 and +-oe/8 about
    each plane and the profile's probes beside its sloped faces and fillets (a failed gate:
    `GATE-Gn`); `drive.py`:
    the wall, its trace knots and the drive set (lifts, K wall modes by S1.60's rule, the
    projection of a device drive); `config2d.py`, `palace_run.py`, `build.py`: the Palace
    configuration, the run (a run ended by a signal re-run once, else `SIGNAL-TWICE`), the
    legs at the corner levels with orders p - 1 and p + 1 at the finest (the convergence
    record of limit/), the one automatic retry at half the levels and growth, the served Q
    under the library's one limit form and the stamps, into a build's work directory (its
    record names the Palace binary that ran, by its sha256 and GitTag, and the platform; a
    failed solve keeps its configuration and logs among the build's records).
    `store.py`: the build written to the store as the ruled schema page makes it
    (decisions 2484, 2486, 2488, 2498; the page at draft 7b, sha256 2ea4fe1e...): one
    entry.json and one
    uncompressed entry.npz (the basis as rows, the served Q per type in J per 1-um
    slice), records/ (each record gzip'd with a manifest of its uncompressed and stored
    sha256; a non-finite number of a JSON record written null, the count stated in it),
    the station's record copied from the product's station file (the own sheet's substrate
    side, the product's K, K_cause and K_grow in the stored SMP; without it, or with a
    K_grow not finite or below 0, the write is refused `SHEET-SIDE` or `K-RECORD`; the
    stored K at least the record's, the builder's
    own beside it as a check), no entry built for a box (refused `BOX`), a rank an integer,
    a build serial, NOT-BUILT and WALL builds (a WALL in the NOT-BUILT form: the basis
    only, no response), the writer's checks of the levels (positive, strictly
    decreasing: `LEVELS`) and of the not_built field (filled exactly when NOT-BUILT:
    `FIELD-TYPE`), the atomic `.partial` + rename (a writer that fails removes its
    `.partial` and says `REFUSED-INPUT`), the dispatch lock by sha (tested again once
    taken; a lock with no owner is stale after 60 s), the trace tool, the builder's
    source hash (its own files and limit/'s); the index is left to the job driver's one
    index writer (ruling P10AE-R17), which marks each key's served build (SCH-R22) and
    lists again a stored build that no row names (`store.index_row`).
    `axisym.py`: the curved section (the identification's `kappa`): the (r, z) half-plane
    of a body of revolution solved by Palace's `Model.Axisymmetric`, the own edge at
    r = 1 / |kappa| (both sheets planes, a facing interval an annulus), the response per
    unit length of the edge; where the axis lies inside the box the box is cut at it
    (natural there; `CLIPPED-BOX`): a build whose box reaches its curvature axis is refused
    by the store by name, nothing stored (P10AE-R23, R25).
    `stations.py`: the plan's stations, READ, never placed (P10AE-R26..R29): the
    identification's typed station list (schema `p3b-stations-1`, every field required)
    and, until that code lands, base 13's records under `base13-sr1` (the fields it holds
    only, the others listed); an inconsistent station is refused by its field and counted;
    a station of weight zero is no member; byte-equal problems folded by sha (P10AE-R38: a
    problem takes its largest K with that K's cause, both substrate sides as a set, and the
    stations whose record differs are counted by field; P10AE-R40, R41: the canonical frame
    has the own substrate at h < 0, a station whose record's substrate side is +1 read
    mirrored by one function, no record of the side refused `SHEET-SIDE`, a facing sheet
    in the own substrate refused by name).
    `cover_ref.py`: the section cover of record, ported (the model key K4 read in 2D and
    round 13's greedy: a representative serves only what lies within t of it).
    `plan.py`: the library's build plan, a bounded cover of built representatives (one
    k-d tree query a ball, no ball or pair list held; the curvature within t at the box
    wall; built representatives first, in their ranks; one that did not build re-covered
    before the fallback, at most three times; the run-time choice the first within t).
    THE DIELECTRIC WALL (P10AE-R4, R30): a vertical substrate step of either sheet in the
    ring beyond D (`walls`: the sheet, x_w, the pocket's side, the depth) is drawn (the
    pocket's vacuum in the air region; a floor at the box edge is the box wall) and gated
    (G6's probes either side of the step and its floor); a step the mesher cannot draw is
    refused `WALL`; the plan keys the steps (the same per sheet and side with one depth,
    every x_w within t); the station list's wall segments become steps with the pocket's
    side as their own field. THE NEAR RING IS SERVED (P10AE-R34): the comparison N1' (the
    2D wall section against the device's own cross-section at a near parallel rim, like
    for like) passed on DESIGN-C and DESIGN-B2 (SA and MS within 0.08 %, a rim moved
    by 0.05 um missed by 4.4-9.7 %): a section whose every step lies at |x_w| < 2.7 R is
    built and served; a step in the far ring is refused `WALL` at build, stored as the
    state `WALL`, skipped by the plan (`smp.walls_served`). A station's step is served
    only where every end's |dx_w / ds| is at most the section-validity bound
    `smp.GAMMA_MAX` = 0.071, the statement's taper cut (P10AE-R36: the dielectric row's
    `rate`; above it or with none: held, counted); a step on the facing sheet, or whose
    floor lies inside the box, is held `WALL` until a comparison of that form passes
    (P10AE-R37).
    See `examples/surface_response_library/sections2d/README.md`.
    Palace's compiled code does not
    read these files: no output and no value changes.
  - THE 2D SECTION BUILDER READS THE PRODUCER'S STATION FILES (identification v2, package
    P10a, the sections follow-up; rulings P10AE-R41 (c), R42): `sections2d/stations.py` reads
    LIST StationList and LIST SubStretches as package P3b writes them (its note 12.9 with the
    errata E2, E5, E6, E7: the header listing every array with its dtype, shape and sha256,
    one `<list>.<name>.npy` a field; the metal intervals of both sheets in one list, the rates
    of every content end per sub-stretch, the dielectric traces of walls and floors with the
    vacuum's side); a station on a TRUNC-COND claim or with a curved wall trace, or whose
    trace side is undecided, is skipped by name (`TRUNC-COND`, `WALL-CURVED`, `WALL-SIDE`).
    THE STATION RECORD (the own sheet's substrate side, K, K_cause, K_grow) is read beside the
    station file by `stations.read_record` (the lookup stage's form; a station on a sheet of
    no side refused `SHEET-SIDE`). Palace's compiled code does not read these files.
  - THE 2D SECTION BUILDER'S CHECK DRIVES (the shared schema page of record, draft 7c2, with
    ruling SCH-R49 on its F4): every build drives CHECK and CHECK2 as Palace's Index 1 and 2,
    each one source combining every basis row by `drive.check_weights` (a mode row by the
    page's two dense formulas, a lift row by 0 or 1, since Palace holds a source's terminals
    at exactly 1 V); `entry.npz` of a BUILT section gains `QC_s0_<T>`, `QX_s0_<T>` (the
    cross terms) and `C`, checked at write against c^T Q c and the bar 1e-9 sqrt(|QC| |Q_jj|)
    (`CHECK`); a model of more than 256 basis rows is stored NOT-BUILT, cause `CONDUCTORS`,
    chain word `drive:CHECK-ROWS`; the trace tool writes `check.csv`, `check2.csv` first; the
    recipe version is `p10a-2.0.0`. Palace's compiled code does not read these files. The
    tests read the stored entries, and every fault the writer refuses (by the same name), by
    the schema's draft reference tool of round 7c3.
  - THE 2D SECTION BUILDER'S WALL FORMS JUDGED ON THE DEVICE'S OWN CUT (ruling P10AE-R37):
    a rim whose rate lies between tan 1 degree and 0.071, and a rim near 2.41 R, stay served;
    a step on the facing sheet and an own step whose floor lies in the box stay held
    (`WALL-FACING`, `WALL-FLOOR`). A section problem's record keeps its representative
    station's substrate side (ruling P10AE-R45); a problem holding both sides is counted
    (`both_sides`). The store pins the schema page of record at draft 7c3, whose tool of
    record the tests read every stored entry with. Palace's compiled code does not read these
    files.
  - THE 2D SECTION BUILDER'S READER AFTER ITS REVIEW (ruling P10AE-R46): a station whose
    `kap` and `kR` are NaN (the producer's mark of a station not read SECTION, erratum E12
    (b)) is skipped by name, `NOT-SECTION`, counted with its length, instead of refused; any
    other value not finite stays refused. A station whose frame's `n_z` is not +e_z is
    refused by name, `FRAME-NZ` (heights are measured along `n_z`; the mirror by the sign of
    `n_z` is not served). No station of the two chips read so far changes.
    Palace's compiled code does not read these files.
  - Surface-response-corrected runs write `surface-participation.csv`: per adaptive level
    the raw and corrected participations with their verdicts and a convergence indicator.
    The optional `"Verdict"` member of the `Resolution.BarsFile` file replaces the built-in
    verdict data. (this branch's schema 6-1-1)
  - A `"PreflightOnly"` run of a surface-response-corrected electrostatic, eigenmode or
    driven configuration evaluates the resolution census of the first mesh without a solve
    (no system matrix is assembled and nothing is solved; a wave port's boundary-mode
    matrices are built with the space operator): the knots and PREFLIGHT lines,
    `SurfaceResponse.Resolution` of `palace.json` and, with `"PatchEnergy"`,
    `surface-response-resolution-patches.csv`, as a corrected run writes them before its
    first solve, and one row set of `surface-participation.csv` whose resolution reads
    the table's word before a solve and whose values are `nan` (not computed); a
    preflight that fails closed by its default `GeometryFailurePolicy` prints that
    summary and then builds the census, as a solve-form run does, before its exit
    status 3. Where a solve-form run stops before its census
    (`"UnmatchedPolicy": "Error"` with missing requirements, a library its reader refuses, a
    response model whose fabricated domain matrix its matrix step refuses, a library file
    its model loop refuses: a basis-point, domain-matrix or surface-matrix file that cannot
    be read, holds a cell the table parser refuses (text, a binary file, a cell beyond the
    header's columns), does not fit its basis points, or lacks a mapped coupon's response
    (a header-only surface file), blend sources without the same coupon interfaces, or
    interface mappings without surface
    matrices, an explicit `"GeometryFailurePolicy": "FailClosed"` with a fallback) no
    census is built,
    one line says why (for library files every refused model once, with every refused
    file's message, the first being the solve form's; also kept as
    `SurfaceResponse.ResolutionCensusNotEvaluated` of
    `palace.json`), and the exit status is the one the preflight had before. The model
    files are read by non-aborting forms of their readers, which the solve form's readers
    call and stop with the same message; a library CSV file is read in one pass by the
    table parser's own rules without stopping (`TryParseTable`, the same table bit for
    bit), since a build without MFEM exceptions (the containers) cannot catch the parser's
    stop. A solve form stopped by a non-numeric library cell now prints a message that
    names the file (`Response matrix file "<path>": Could not parse CSV table from
    string! ...`, where it printed `Could not parse CSV table from string!`); its exit
    status is unchanged. Other corrected solve runs are unchanged. The census
    reuses the manifest pass's identification: on a designers' chip (one node of 192
    cores) it was printed about 114 minutes after the start (measured
    before the matrix-step prediction, which adds one eigendecomposition per model on the
    root; not re-measured), against 72 to 76 minutes for a solve-form run to reach the same
    census.
  - Added the configuration keys of the surface-response correction and of the features
    below to the schema, all optional (a configuration accepted before is accepted with the
    same meaning): `Solver.SurfaceResponseCorrection`; `Solver.Electrostatic`
    `"ResponseMatrix"`, `"AggregateResponseMatrix"`, `"ResponseArchive"` and
    `"ResponseCorrection"`; the edge and ownership keys of
    `Boundaries.Postprocessing.Dielectric[]` (`"EdgeAttributes"`, `"AutomaticEdges"`,
    `"EdgeExcludeAttributes"`, `"EdgeExcludeSegments"`, `"EdgeExcludeSegmentTolerance"`,
    `"EdgeExcludeSegmentSagittas"`, `"EdgeDistances"`, `"EdgeDistanceSmoothing"`,
    `"LocalizeEdgeEnergy"`, `"SaveLocalEdgeEnergy"`, `"OwnershipDataFile"`,
    `"OwnershipGroup"`, `"OwnershipSlot"`, `"OwnershipQuadratureOrder"`,
    `"EdgeFrameNormal"`, `"EdgeRefinement"`, `"FluxRecovery"`, `"Region"`);
    `Model.Axisymmetric`; `Model.Refinement.MaxSizePredicted` and `"MinElementSize"`;
    `Boundaries.PrescribedPotential`; `"Length"` of a lumped port and of its
    `"Elements"`; and the impedance-metal rule's `"ImpedanceMetalRule"` (`"Off"`,
    `"Record"`, `"Apply"`), `"ImpedanceMetalFilmOverrides"` and
    `"ImpedanceMetalMaxInductance"` of `Solver.SurfaceResponseCorrection` (EXPERIMENTAL);
    and `"ConductorConsistency": {"Exclusion"}` (`"PerExcitation"`, `"Sticky"`) of the
    surface-response correction, whose default `"PerExcitation"` CHANGES the meaning of a
    configuration whose run has a conductor-consistency exclusion before a later excitation
    (that excitation's correction no longer omits the patch unless its own test fails; set
    `"Sticky"` for the former rule). (this branch's schema 6-1-0)
  - Added the edge-resolution census of the surface-response correction (lane
    rescensus-product; outputs only, ON by default whenever the correction is on:
    `"Resolution": {"Enabled", "BarsFile"}`): one added point location of every applied
    patch's contour knots per AMR level (the construction's own locator, no fallback
    search); per patch the lower median of the owning elements' longest edge over the
    matching radius (a knot on a face shared by several elements: the largest of their
    longest edges; on a given mesh independent of the rank count);
    `surface-response-resolution.csv` (per cell, interface `Type` and plane: the
    energy-weighted shares of RESOLVED / MARGINAL / UNDER-RESOLVED /
    NOT-EVALUATED patches, the `m10` / `m50` / `m90` quantiles, a status on INTERIM bars
    valid at `R` = 1.9 µm only, NO-BARS otherwise), the `palace.json` block
    `SurfaceResponse.Resolution`, a PREFLIGHT line before each solve, a banner line per
    `Type`, and with `PatchEnergy` `surface-response-resolution-patches.csv`. No corrected
    value or coverage status changes. RESOLVED is necessary, not sufficient.
  - Added the coverage outputs of the surface-response correction, on every corrected run of
    both solve families: the
    closed partition of the raw within-`R` energy `W` by the correction's ownership, one
    quadrature pass per target interface; `surface-response-coverage.csv` (per cell and
    interface `Type`: `W`, the uncovered / missing / method-gap / pending-model /
    no-status-model shares of `W`, the covered correction factor, its validated range, an
    INTERIM coverage status and a regime status, the untargeted raw energy of the `Type` and
    the loop-remainder terms), `surface-response-uncovered-energy-by-key.csv`
    (per Missing-class key) and `terminal-C-corrected-coverage.csv`; the coverage columns
    APPENDED to `surface-Q-corrected.csv` (both families) and
    `surface-response-confidence.csv`; `SurfaceResponse.Coverage` in `palace.json` and an
    end-of-run banner per cell that is not `OK`; the config block `Coverage` (`Policy`
    `"Warn"` only, `MaxUncoveredShare` 0.05 and `BuildTarget` 0.02 fixed interim bars, an
    optional `ValidatedRegime` sidecar checked against the library's SHA-256). Every existing column keeps its
    position, name and value. The geometry cache is version 25 (the uncovered features' key
    records; an older cache is refused by name).
    The coverage table also prints the signed method-gap share before its clamp at 0; a
    cell whose partition serves more than the correction removes reads `INCONSISTENT`
    (never `OK`); a served claim end one round-off short of its edge segment's end is
    snapped to it in the coverage partition only (every corrected value unchanged), and
    `SurfaceResponse.Coverage.ClaimEndCensus` counts such ends (served and kept) by
    direction: round-off short with the exact vertex energy concerned, round-off beyond
    (the end past the vertex: nothing at stake), near; a
    `ValidatedRegime` range requires `N` >= 1 and a `Provenance`; a served model without a
    qualification record counts as no-status; the log prints, per interface `Type`, the
    Missing share of the target perimeter LENGTH before the solve. A configured target
    interface on which no loaded model has a fabricated surface is a coverage interface
    (its within-`R` raw energy uncovered in its `Type`'s `W`) with the status
    `TARGET-NOT-SERVED`, a startup warning and `SurfaceResponse.Coverage.
    ConfiguredTargetsNotServed`; a run with no coverage cell writes `NoCellsReason` and
    `"Complete": true` only with that reason. The coverage block names the AMR `Level` that
    wrote it of `Levels` (`Refinement.MaxIts` + 1) and gets `"Final": true` only after the
    AMR loop has ended, so the block of a run killed during a later level is not read as
    final. A cell whose coverage is `OK` but whose regime is `NO-RANGE` is flagged per cell
    (banner and `SurfaceResponse.Coverage.Flagged`) as an `OK` + `OUT` cell is, with the
    words "computed, NOT VALIDATED in this regime". A `ValidatedRegime` file with a
    `Driven` range is refused by name (the class lumps every driven excitation).

  - Added `Coverage.Policy` `"MarkNotApplied"` to the surface-response correction (both solve
    families; `"Warn"` stays the default and prints every value as before): a corrected value
    built from a cell whose coverage status is `PARTIAL`, `NOT-ACHIEVABLE`, `INCONSISTENT`,
    `TARGET-NOT-SERVED` or `NOT-MEASURED` prints `nan` and its value moves to an appended
    `<column> partial (uncovered part raw)` column; the corrected normalizations, frequency
    shifts, self-consistent frequencies and terminal matrices built from such a cell are
    marked the same way (palace.json nulls + `FixedTracePartial` / `SelfConsistentPartial`;
    `MarkedCells` / `MarkedMeasurements` / `Flagged[].Marked`; banner lines); every corrected
    table states each cell's mark explicitly in integer `coverage mark ...` columns appended
    last (`1` = marked; the headers are listed in the reference). No computed value changes.

  - Added `Diagnostics.UncoveredFeatureEnergy` to the Maxwell `SurfaceResponseCorrection`
    (off by default; refused by the electrostatic driver): the raw within-`R` energy of the
    uncovered requirements (`surface-response-uncovered-energy.csv`) split per type by
    identification FEATURE into `surface-response-uncovered-feature-energy.csv` (the label's
    portions, length and bounding box, the energy per target interface; overlapping features
    of one type share a `+`-joined label), one quadrature pass per interface; per mode, type
    and interface the rows sum to the uncovered table (lane designc-miss, decision 1567 (b)).

  - Added `Solver.Electrostatic.ResponseArchive` (`Mode` `"None"` / `"Archive"` /
    `"Reduce"` / `"Estimate"`, `Directory`, `BlockSize`, `SourceTiming`,
    `RecycleInitialGuess`, `EstimateRequest`): the archived coupon-response generation
    modes as configuration keys, so that a run launched with a configuration file only (a
    container job) can select them. The
    `PALACE_RESPONSE_ARCHIVE_ONLY` / `_REDUCE_ONLY` / `_ESTIMATE_ONLY` / `_ARCHIVE_DIR` /
    `_BLOCK_SIZE` / `_SOURCE_TIMING` / `_RECYCLE_INITIAL_GUESS` / `_ESTIMATE_REQUEST`
    variables stay as aliases with their meaning unchanged; a key and its variable that are
    both set must agree. Results are unchanged.
  - Added `Diagnostics.Directory` and `Diagnostics.ConductorConsistencyRecords` to the
    surface-response correction (`Solver.Electrostatic.ResponseCorrection` and
    `Solver.SurfaceResponseCorrection`; decision 1685): with a directory name set, the
    per-patch tables `surface-response-patches.csv`, `surface-response-patch-energy.csv`,
    `surface-response-traces.csv` and `surface-response-patch-loops.csv` are written into
    that sub-directory of `Problem.Output` (the same names and bytes; each AMR
    `iterationNN/` gets its own), and `"ConductorConsistencyRecords": "Directory"` moves
    the `Records` array of `SurfaceResponse.Diagnostics.ConductorConsistency` out of
    `palace.json` into `surface-response-conductor-consistency-records.json` there (the
    same array text; `palace.json` lacks only that member). Defaults: absent and
    `"Metadata"`, every output as before.

  - Added the magnetic (inductive) defect of finite-thickness metal to the Maxwell
    self-consistent surface-response correction for the 2D translational model families
    (mx-sc-magnetic DESIGN-v2 option (C); USER decision 1221 D2-D8; decisions 1227 / 1229):
    OPTIONAL Version-3 library leaves `MagneticFabricatedMatrix` / `MagneticThinMatrix` /
    `MagneticSource` (the model's electrostatic coupon pair re-run at ``eps = 1``, the exact
    2D duality ``S_m = Q_dom,vac``; assembled by `examples/cpw2d/attach_magnetic_leaves.py`)
    with the top-level `MagneticRules`; the K-side defect ``dK = P_m^T W dS_m P_m`` on the
    flux trace of ``curl E`` in every corrected operator (uniform and adaptive driven, the
    self-consistent eigenproblem, its shift-invert and nonlinear refine); the refusal rules
    r1-r4 by name (r4 two-level: FINDING / REFUSAL); the first-order fixed-trace frequency
    shift as the corrected frequency of record (`fixed-trace frequency shift`,
    `f fixed-trace corrected (GHz)`, `magnetic term applied`, `Re{f self-consistent
    (magnetic)} (GHz)` in `surface-response-confidence.csv`), `surface-response-magnetic.csv`,
    the preflight manifest's `Library.Magnetic` / `Summary.MagneticElectricOnly` and the
    coverage report's `MagneticElectricOnly` row; the config keys
    `SurfaceResponseCorrection.Magnetic` (default true) and `AllowElectricOnlyFallback`
    (default false). A library without the leaves is unchanged, bitwise. The spatial
    families stay electric-only (named); the kinetic (London) term is out of scope
    (OI-MAGNETIC-KINETIC-LONDON-TERM). Review fix-ups (decisions 1235 / 1237): the magnetic
    half of the shift is withheld on the electric loop-fit fallback patches (`magnetic
    fallback patches`, `withheld magnetic domain correction (J)`), `magnetic confidence pass`
    gains the loop-response failure fraction (`magnetic loop-response fraction above limit`),
    the magnetic records are written whenever a leaf was read, the manifest keys are
    Maxwell-only, `magnetic term applied` means a non-zero ``dK``, and
    `attach_magnetic_leaves.py` writes relocatable (relative) leaf paths.
    Phase 2 (decision 1242): the r3 same-mesh rule is TWO-TIER: the optional
    `MagneticRules.SameMeshToleranceWithMeshIdentity` applies to a twin whose
    `MagneticSource.MeshOfRecordSha256Match` records both coupon meshes identical to the
    model's meshes of record (absent = `SameMeshTolerance` everywhere).
    Decision 1250 (Phase 2, the (ii) resonator): the fixed-trace shift follows the SAME
    coverage rule as the electric fixed-trace correction (printed on partial coverage, the
    uncovered requirements kept raw): it is no longer withheld by the closure-independent
    confidence gate (whose coverage criterion >= 1 - 1e-10 made it NaN on every device
    with ends); the magnetic loop gate stays; `fixed-trace shift coverage` prints the
    matched energy share the shift rests on. Decision 1251 (INTERIM): the optional library
    rule `MagneticRules.ConductorConsistencyTolerance` sets the MAGNETIC conductor-consistency
    gate's tolerance (absent = the electric gate's 0.02, bitwise as before); the probe form is
    OI-MAGNETIC-DUAL-GATE-PROBE-DISCRETISATION (Phase 3).
    Phase 3 (a) + (b) (decisions 1284 / 1292 / 1302 / 1309 / 1323 / 1334): the magnetic
    conductor-consistency gate reads the LIFTED probe form (its legs lifted off the sheet
    and set back from the singular edges into their piece; the library leaves
    `MagneticRules.ProbeLiftOverR` / `ProbeSetbackOverR` / `ProbeSetbackWidthFraction` /
    `ProbeSheetNudgeOverR` / `ProbeBandHeights`; FLAT = 0 / 0 = the electric legs, the
    comparison form of record); `MagneticRules.ConductorConsistencyTolerance` may be
    per-order (`{"3": t3, "4": t4, ...}`, the solve's order applies, an absent order is
    refused); the magnetic TERM's chain, loop fit, dual gate, fixed-trace shift and ``dK``
    read the conductor anchors set back `MagneticRules.StateAnchorSetbackOverR` x R into
    their piece as twin lines (R-MAG-17; absent = 0 = the legacy anchors, bitwise), an
    anchor within `MagneticRules.StateAnchorEdgeToleranceOverR` x R (default 0.1) of an edge
    snapped onto it (one rule for the term's state anchors and the probe form's anchor end;
    the tolerance below half the narrowest model gap when either setback is in effect; the
    snapped counts recorded as `Correction.MagneticStateAnchorSnapped`); the DIAGNOSTIC
    CONTROLS `ConductorConsistency.ControlFlipProbePiece` and `ControlStateAnchorSetbackOverR`
    (`RecordOnly` only; never of record); the per-model / per-patch magnetic energies
    (`magnetic domain correction (J)` / `magnetic thin energy (J)` in
    `surface-response-magnetic.csv` and, with `Diagnostics.PatchEnergy`,
    `surface-response-patch-energy.csv`) and `Diagnostics.WithinRVolumeEnergy` (the raw
    field's within-R magnetic / electric energies and volume per patch; a per-model sum
    over-counts a multi-edge model by its edge count, OI-WITHIN-R-MULTI-EDGE-OVERCOUNT); the
    records `Correction.MagneticProbeForm` / `MagneticProbeLines` / `MagneticGateTolerance` /
    `MagneticStateAnchorSetbackOverR` / `MagneticStateAnchorPatches`; the attach tool's
    matching flags (`--probe-lift`, `--probe-setback`, `--probe-width-fraction`,
    `--probe-nudge`, `--probe-band-heights`, `--state-anchor-setback` (default 0.5, the
    form of record; 0 = the legacy form), `--state-anchor-edge-tolerance`). Named open items:
    OI-MAGNETIC-DUAL-GATE-3D-ENCLOSED-FLUX (the dual gate's deviation on a device is the 3D
    field's enclosed flux at junctions / ends, excluded by the calibrated per-order
    tolerance) and OI-MAGNETIC-SC-GMRES-STAGNATION (the self-consistent GMRES with ``dK``
    stagnates on a device; the fixed-trace shift of record is unaffected).
  - Added `"GeometryFailurePolicy"` (`"RecordRaw"` | `"FailClosed"`) to the electrostatic
    `ResponseCorrection` and the Maxwell `SurfaceResponseCorrection` blocks (readiness
    hardening, USER decision 1000 (b)): the former geometry-reachable abort sites of the
    identification / placement (no matched feature, every coupon outside the mesh, no metal
    perimeter, overlapping coupon supports without an owner, a refused placement, an alias
    key mismatch) become recorded raw fallbacks on a solve run (`SurfaceResponse.
    Diagnostics.GeometryFallbacks`, `surface-response-geometry-fallbacks.csv`, a LOW
    CONFIDENCE banner with the raw share per interface type) and a deferred abort after the
    manifest on the preflight; nothing changes when no site fires. Readiness hardening-2
    adds the classes `UnlocatedPatch` (a coupon's metal-edge reference off the mesh beyond
    the boundary tolerance `1e-3 R`; a reference within it is read as located) and
    `InterfaceMappingConflict` (a matched model whose interface slots cannot bind the
    feature's distinct interface target maps; the feature is read as Missing, never mapped
    through slot 0), makes the same-class coupon-support overlap test oriented (the
    frame-aligned boxes of the placed basis points by the separating-axis test; the
    cluster-over-vertex priority keeps the mesh-aligned test), and makes the discovery
    (`discover_surface_response_requirements.py`) record the Missing requirements it can
    give no placeholder (`UnboxableRequirements`: an Unboxable key; `UnbuildableRequirements`:
    a key the coupon generator refuses by name) in the manifest and the closure history with
    a `DISCOVERY FALLBACKS` listing instead of dying. The stage-F fail-safe adds the class
    `LongitudinalAxisOutOfTolerance` (a pair / stack quadrature cell whose placed frame's
    AxisW lies beyond |cos| 0.95 of the sample's own segment, the former fail-closed check of
    `LongitudinalCellOffsets`: the cell is excluded from the correction and kept raw with
    the DomainBoundary portions, one entry per affected feature; the tolerance unchanged).
  - New optional `config["Model"]["Refinement"]["MinElementSize"]`, an element-size floor
    for AMR marking (a length in mesh units; default `0` = off, bitwise the previous
    marking). With a floor, only elements whose volume-based size `h` (the `h` of the mesh
    statistics in the log) is at least twice the floor are eligible for marking, the Dörfler
    threshold is computed over the eligible elements only, and the error estimate and the
    `"Tol"` test keep every element. Each AMR iteration logs the floor, the ineligible count
    with its share of the error and the number of elements below the floor created by the
    conformity closure; AMR stops cleanly when no element is eligible.
  - Added `"CorrectionMode"` for electrostatic and Maxwell surface-response correction,
    with `"PostprocessOnly"`, `"SelfConsistent"`, and backward-compatible `"Both"`
    execution modes.
  - Documented the caveat OI-MAXWELL-SC-ELECTRIC-ONLY in the Maxwell response-correction
    reference: the self-consistent driven / eigenmode correction adds only the electric
    (electrostatic-coupon) defect, no magnetic / inductive defect of the thick metal, so its
    corrected frequencies, self-consistent participations and corrected fields are not
    validated (the ordinary port and S-parameter outputs are the raw thin-metal result; the
    fixed-trace participations of record are much less affected); a fix is under design.
  - Accelerated aggregated electrostatic coupon response matrices with batched surface
    Gram assembly and one collective domain-matrix reduction. Added probe-only and
    concurrent-coupon controls to the process-library planner, plus exhaustive virtual
    closure discovery so a partial library cannot hide nested geometry requirements.
    Multi-slot spatial coupons now partition MA/MS surfaces by interface slot and
    conductor before summing repeated target-interface contributions. Electrostatic runs
    also report additive per-model response energies and model metadata.
  - Added `"PatchEnergy"` to the electrostatic `"ResponseCorrection"` (default `false`):
    `surface-response-patch-energy.csv` with the domain correction and fabricated
    interface energies of every applied patch (model, feature, longitudinal cell, weight,
    origin) per source and evaluation, the per-patch rows of
    `surface-response-model-energy.csv`. Added an optional `"Region"` to interface
    dielectric postprocessing entries: a quadrature-level spatial filter (axis-aligned box
    and / or the translational cells of given segments: along-range between the end cuts,
    in-plane transverse distance), so that one interface can be partitioned into entries
    on the same attributes without re-tagging mesh faces. Without either option every
    output is unchanged.
  - Corner-class placement rules of the automatic surface-response correction: at a matched
    corner whose arms are not perpendicular the second arm's straight cells begin where
    that arm exits the corner coupon's matching square, at `R / max(|cos t|, |sin t|)`
    from the vertex (t the corner angle; unchanged at 90 degrees), recorded under
    `Diagnostics.CornerArmTrim`; and a feature without a library model keeps its raw
    within-`R` surface energy in the corrected interface energies, reported per feature
    type in `surface-response-uncovered-energy.csv` (written only when something is
    uncovered); the part of an uncovered portion inside a matched spatial cluster's
    support box is removed at placement (recorded under
    `Diagnostics.Uncovered.ClippedBySpatialSupport` and in the CSV), and trimmed corners
    whose coupon is not applied are counted under
    `Diagnostics.CornerArmTrim.ExcludedCoupons`. Response-geometry cache version 9.
  - The translational `SurfaceMortar` projects the device trace onto the coupon's own hat
    basis: the constrained metal-band knots where the fabricated metal meets the matching
    contour (listed as `ZeroTraceIndices`, or inserted at library load from the model's
    topology and `Fabrication.MetalThickness` for a library that publishes the free knots
    only; a library whose knots disagree with its constraints is refused) are vertices of
    the basis without a coefficient, so the adjacent hats no longer span the band. Recorded
    under `Diagnostics.ConsistentMortar`; libraries without a derivable band and the
    `Collocated` coupling are unchanged. Response-geometry cache version 10.
  - Rounded corners in the automatic surface-response correction: the corner coupon
    planner's refined trace basis rule (`all-rings-follow-metal`) now applies to rounded
    corners as to sharp ones (the box basis does not depend on `CornerRadius`; the legacy
    rule it replaces failed the held-out self-check on every 90-degree corner), the
    library load checks rounded refined coupons against the rule at their angle, and a
    matched rounded corner's arm cells (or an unmatched neighbour's uncovered portion)
    begin where the arm exits the coupon's matching square — its identification claim ends
    `r / tan(t / 2)` beyond it, a stretch that was modelled by nothing — recorded under
    `Diagnostics.CornerArmExtension` (a stretch with nothing to extend is counted in
    `UnhostedLength` with a warning; a virtual corner on a natural truncation plane exits
    at the mirror arm trim's `s_half`). Sharp corners are unchanged. Response-geometry
    cache version 16 (the stacks own-cell pre-image, the corner-arm extension records and
    the foreign-context lane's `Chain: false` context pieces; a version-15 cache of either
    earlier schema is refused).
  - The surface-response requirements manifest writes `KeyText` beside `Hash` on every
    Signature-bearing record (the version-2 `Requirements[]` records and the
    `Identification.Features[]` entries): the exact text the key is the SHA-256 of (the
    signature with its `Type`, nlohmann's compact dump), so a consumer verifies
    `sha256(KeyText) == Hash` and `parse(KeyText) == Signature` without re-serialising doubles
    (nlohmann's Grisu2 writes some doubles with 17 digits where Python's repr is shorter; the
    Python key checks of the coupon tooling use `KeyText` when present and keep the legacy
    float hash for manifests without it).
  - The mirror-formed cluster REQUIREMENT CONTRACT of the automatic surface-response
    correction (`SURFACE-RESPONSE-IDENTIFICATION.md` (e); impl-B5 CONTRACT.md v3): an Unmerged
    mirror-formed SpatialEdgeCluster / CurvedEdge configuration across a natural truncation
    plane is emitted as a merged feature with its contract (the canonical Frame with its
    Chirality, the real / image split of the serialised portions mapped exactly by geometry,
    the lengths over R; refused by name otherwise) and as a Missing / Exact requirement
    carrying `MirrorFormedContract`; a Signature-keyed model of its key is placed on the
    configuration's REAL half only (weight = the real length fraction, the model's edges on
    the real portions, the image half evaluated by even extension within the coupon's reach,
    the touched real cells owned by the coupon and no longer DomainBoundary raw); a model
    carrying the consumer's `MirrorFormed` ENTRY stamp must agree with the contract (fail
    closed). The patch dry run `surface-response-patches.csv` gains a `DomainWeight` column.
    Response-geometry cache version 17 (the mirror-formed placement of every spatial patch;
    a version-16 cache is refused).
  - The conductor-consistency gate's probes of a spatial cluster patch snap onto the nearest
    device arc chord when within the identified arc's recorded largest chord sagitta (plus
    the arc-fit tolerance); straight edges are unmoved; the snaps are recorded as
    `ProbeSnaps` per patch and excitation and travel with the placed patch; the tolerance
    is unchanged. A placed spatial model whose trace data is not readable at the placement
    (a discovery placeholder: its basis-points file is never written) is placed without
    snaps (`ProbeSnapsComputed` false; the geometry-only preflight and the discovery
    closure proceed) and refused by a solve on every rank alike. Response-geometry cache
    version 18 (the `ProbeSnaps` and `ProbeSnapsComputed` of every spatial patch; a
    version-17 cache is refused). A probe of a mirror-formed coupon's image half, which
    the solve evaluates at its reflection into the domain, is snapped at that reflected
    position (the displacement carried back through the same mirror planes); every other
    probe is read as before. Response-geometry cache version 19 (a version-18 cache, whose
    image-side probes are un-snapped, is refused).
  - Added the METAL-GRADED corner trace basis rule (the concave-MS remedy, supervisor
    decisions 590 / 629 O-9; a decide-step branch, not adopted by this entry): the record key
    `TraceBasis.MetalKnotGrading` grades the metal-interior knots from each metal-arm
    crossing into the metal arc exactly as `FreeKnotGrading` grades the free knots (scaled by
    `min(1, MetalArc / FreeKnotGradingReferenceFreeArcOverR)` on a short metal arc; the same
    reference constant); the generator's `--trace-basis all-rings-follow-metal-metal-graded`
    (MetalInteriorKnots 9, RingSize 20, 220 knots). An absent key is the recorded
    equal-fraction rule, so every published model reads unchanged; the load-time file check
    refuses a graded coupon whose record lacks the key. The planner's default rule is
    unchanged. The identification `Conventions.CornerTraceBasisRule` text is a dated history
    of the known rules asserting no per-model fact.
  - Spatial-cluster contract rule T5 (excluded-corner containment) of the automatic
    surface-response correction: a free corner whose claim window lies partly inside a
    cluster's contract box and partly outside every cluster box (the corner coupon the
    spatial-cluster priority drops, leaving its outside arms uncorrected) widens that box by
    `0.25 R` steps until the corner's `R`-neighbourhood is contained, recorded under
    `SpatialSupport.CornerContainment` (the stage-1 growth history merged into the re-read
    record, `Growth.Reread`); a grown cluster without a library model falls back to the
    ungrown key's model (`CornerContainment.Fallback`, reason `NoMatchedModel`) and the
    grown signature is listed as a Missing-class `FallbackPlaced` requirement
    (`Summary.FallbackPlaced`; none for an `Unboxable` grown signature). The electrostatic
    solver writes the diagnostic-only companion table
    `surface-response-spatial-cluster-priority-clipped-correction.csv` (the dropped corner
    coupons' fabricated / raw / clipped-correction energies; every existing output
    unchanged). Response-geometry cache version 20 (a version-19 cache, which may hold the
    ungrown placement of a cluster this rule grows, is refused).
  - Continuation ownership of the automatic surface-response correction: a translational
    stretch that ENTERS a spatial cluster's contract box without continuing one of its
    claims is now judged per cell on the cell's inside interval against the cluster's
    `Chain: true` context pieces (previously only a stretch lying wholly inside the box was):
    a context-edge cell inside the box is owned (weight 0) and a context-edge cell
    straddling a box face is re-cut at the face exactly as a continuing cell (the inside
    part owned, the outside part kept with the weight scaled by kept / cell). Recorded and
    left untouched: a cell the box lies strictly inside of and every `Chain: false` cell of
    such a stretch. New diagnostics leaf
    `TranslationalStretchesPartiallyInsideSpatialSupport` (written only when it has
    records), `PartialStretch: true` on the `ContinuationOwnership.OwnedCells` entries the
    rule touches and a `ContinuationOwnership.PartialStretch` counter block (only when it
    acted). A placement rule: keys, requirements and the response-geometry cache (version
    20) are unchanged.
  - Self-consistent corrected eigenmode runs write the number of corrected linear solves
    that did not reach `config["Solver"]["Linear"]["Tol"]` within `"MaxIts"` to
    `palace.json` as `SurfaceResponse.CorrectedSolver.Eigenmode.NonConvergedLinearSolves`
    (the total over the whole solve, beside `LinearSolves` and `LinearIterations`; 0 in
    every run whose solves converged), and print one warning at the end of the log when it
    is above 0. The example configurations with an AMR size cap now state
    `"MaxSizePredicted"` beside `"MaxSize"` (checked by
    `python3 examples/test_max_size_predicted.py`), and the transmon refinement example no
    longer pre-refines edge tubes by default (`"EdgeRefinement"` stays an explicit opt-in).

  - Added perfectly matched layer (PML) absorbing regions for 3D frequency domain driven and
    eigenmode simulations, meshed with the model (`config["Domains"]["PML"]`) or extruded by
    *Palace* from farfield boundaries of the mesh (`config["Boundaries"]["PML"]`), with a
    stretch evaluated at a reference frequency or at the solve frequency. The multigrid
    preconditioner solves the PML regions with a sparse direct solver, and `eig.csv` reports
    the fraction of the energy of each mode in the PML regions. SchemaVer 6-1-0
    [PR 1048](https://github.com/awslabs/palace/pull/1048).

  - Added interface capacitance matrices to adaptive driven circuit synthesis. For each
    interface of `config["Boundaries"]["Postprocessing"]["Dielectric"]`,
    `rom-interface-<index>-C.csv` holds its electric energy form in the reduced basis,
    normalized like `rom-C-re.csv`, so that `yᴴ C_Γ y / yᴴ Re{C} y` is the surface
    participation ratio of a field with synthesized coordinates `y`.
    [PR 1156](https://github.com/awslabs/palace/pull/1156).
  - Added `Solver.Driven.AdaptiveSaveBasis`: the adaptive frequency sweep writes its
    reduced-order basis and the curl of the basis as grid functions, and the reduced
    solution coefficients at every output frequency to `rom-basis-coefficients.csv`, so the
    electric field and the magnetic flux density can be reconstructed at all output
    frequencies from a few basis files. SchemaVer 6-2-0
    [PR 1294](https://github.com/awslabs/palace/pull/1294).
  - Added quasistatic anchor solves to adaptive driven circuit synthesis: a lumped port with
    `"SynthesisAnchor": true`, such as a Josephson junction, adds its screened quasistatic
    response to the reduced basis as the column `anchor_<index>_re`, with the screening
    frequency, or a list of them, set by `Solver.Driven.AdaptiveCircuitSynthesisAnchorFreq`.
    SchemaVer 6-4-0
    [PR 1157](https://github.com/awslabs/palace/pull/1157),
    [PR 1425](https://github.com/awslabs/palace/pull/1425).
  - Incident plane wave excitations (`Domains.PlaneWave`) for driven simulations, with the
    total-field/scattered-field formulation, in the uniform and adaptive frequency sweeps.
    The outputs use the total field, the far field the scattered field, and with a far-field
    surface the bistatic and monostatic radar cross sections are written
    (`farfield-rcs.csv`, `rcs-monostatic.csv`). Each plane wave has an `"Index"` and an
    `"Excitation"`, which it can share with ports, and an excitation has at most one plane
    wave. The `"PlaneWave"` lists of the `"Excitations"` in `palace.json` hold the `"Index"`
    of the plane waves. With plane waves, there are no S-parameters, so the ports keep their
    excitation indices (`"Excitation": true` is excitation 1), and a warning names the ports
    excited with a plane wave. See the new example `examples/rcs_coated_sphere`.
    SchemaVer 6-5-0 [PR 1212](https://github.com/awslabs/palace/pull/1212),
    [PR 1370](https://github.com/awslabs/palace/pull/1370).
  - Added `MattisBardeen` and `TabulatedConductivity` terms to frequency-dependent
    `Permittivity` objects, for superconductors and other conductors with a complex
    conductivity `σ(ω) = σ₁ - iσ₂`, in driven, boundary mode, and eigenmode simulations,
    and an optional `"Permittivity"` of the conductor on finite conductivity boundaries,
    which models superconducting films by their surface impedance. SchemaVer 6-7-0
    [PR 1309](https://github.com/awslabs/palace/pull/1309),
    [PR 1371](https://github.com/awslabs/palace/pull/1371).
  - Added shape and material sensitivities. With the `"Sensitivity"` section, *Palace*
    writes the derivatives of the capacitance and inductance matrices (electrostatic and
    magnetostatic simulations), and of the frequencies and quality factors of the eigenmodes,
    with respect to design parameters, the material properties and the lumped port elements
    to `sensitivity.json`, with no adjoint solve. The design parameters are given by a table
    of their velocities at the nodes of the input mesh, for example from DeviceLayout.jl,
    which *Palace* carries through its refinement of the mesh, so that the derivatives are
    those of simulations on morphed input meshes, at fixed lumped port elements and source
    currents. With `"Gradient"`, it also writes the gradients of the outputs with respect to
    the positions of the mesh nodes, for any number of parameters. SchemaVer 7-1-0.
    [PR 1127](https://github.com/awslabs/palace/pull/1127).
  - Added `"ConvergenceFailures"` to `palace.json`: the outputs which did not converge, with
    their errors and tolerances or a reason. It is empty when all outputs converged. See
    [Convergence failures](https://awslabs.github.io/palace/dev/guide/postprocessing/#Convergence-failures).
    [PR 1392](https://github.com/awslabs/palace/pull/1392).
  - Added `config["Problem"]["OutputFormats"]["InteriorBoundaries"]`. With `"TwoSided"`, the
    ParaView boundary output writes each side of an interior boundary, such as a metal
    sheet, as its own cell with the fields of that side instead of their average, tagged by
    `DomainAttribute` and `Normal`. The default, `"Average"`, is unchanged. SchemaVer 6-8-0
    [PR 1358](https://github.com/awslabs/palace/pull/1358).
  - Extended the Method of Manufactured Solutions (MMS) verification to the magnetostatic
    and driven operators, following the five tests of Garcia-Doñoro et al. (2016): optimal
    convergence and polynomial exactness on hexahedra and tetrahedra with anisotropic
    materials, for the mass and curl-curl terms and for PEC, PMC and impedance boundaries.
    [PR 1361](https://github.com/awslabs/palace/pull/1361).
  - The configuration schema declares that the `"Index"` of `LumpedPort`, `WavePort`,
    `FloquetPort`, `SurfaceCurrent`, `FluxLoop`, and `Terminal` entries share one pool of
    indices, with the custom keyword `"x-palace-index-pool"`, for tools which write
    configuration files. [PR 1370](https://github.com/awslabs/palace/pull/1370).
  - Floquet port S-parameters (`port-floquet-S.csv`) for the excitations of a plane wave on
    a periodic cell, normalized to the incident plane wave: the reflection and transmission
    coefficients of each diffraction order
    [PR 1324](https://github.com/awslabs/palace/pull/1324).

#### Interface Changes

  - The surface-response correction is post-processing only by default (the v1 default
    path): `"CorrectionMode"` defaults to `"PostprocessOnly"` (was `"Both"`, which also
    ran the self-consistent corrected solves), and the options set aside from the default
    path need the new developer switch `"Developer": true` of the response-correction block
    (refused by name without it): `"CorrectionMode"` `"SelfConsistent"` / `"Both"`.
    `"SolveTol"` and `"TranslationalDomainCorrection"` configure that solve only: they are
    read with it and, in a block without it, not read and named in one warning
    (`keys ignored`). With the switch the run prints one
    line `DEVELOPER OPTIONS: ...` and `palace.json` records the list as
    `SurfaceResponse.Developer`. Without the switch the parked columns are not written
    (their values are still computed): the fixed-flux and self-consistent columns of
    `surface-Q-corrected.csv` (Maxwell 8 of 33; electrostatic 6 per interface and 2
    totals), the `corrected` matrices of `terminal-*-corrected.csv`, the self-consistent
    columns of `surface-response-confidence.csv` and
    `SurfaceResponse.TerminalCapacitance.SelfConsistent`. The legacy options need the
    switch too: `"PatchConstruction": "Legacy"`,
    `"ConductorConsistency": {"Exclusion": "Sticky"}`, and
    `config["Model"]["CrackInternalBoundaryElements"] = true` in a
    correction run where it would crack an interior perfect conductor (PEC, Ground,
    Terminal, PrescribedPotential; refused at mesh load, naming the per-sheet `"Crack"`);
    the key stays accepted where the interior metal it cracks is impedance (Ls) sheets.
    The device-run writers of the examples default to `--crack-policy default` (the v1
    form; `--developer` writes the records' `legacy` crack with `"Developer": true`), and
    the preflight writer's `legacy` default writes `"Developer": true` with it. The
    alternatives need the switch: `"TraceCoupling": "SurfaceMortar"` (its quadrature key
    `"MortarOversampling"` is not read without it, and named in the `keys ignored`
    warning) and the hand-placed form (a block without `"Library"`). The
    library's magnetic (kinetic) leaves are read only with the switch (by default with
    it; without it the run is that of `"Magnetic": false`, byte-identical to a library
    without leaves); `"Magnetic": true`, `"AllowElectricOnlyFallback": true` and
    `"ConductorConsistency": {"ControlStateAnchorSetbackOverR"}` need it. So do the
    two-dimensional boundary-mode correction, the conductivity or rational-impedance
    coupons of a library where the device carries that law (refused when the library is
    read; listed as `DEVELOPER OPTIONS (library)` with the switch; a coupon of a law the
    device does not carry is never matched and not refused), `"Crack": true` on a
    `Conductivity` or `RationalImpedance` boundary of a correction run, and
    `"ConductorConsistency": {"ControlFlipProbePiece"}`. And the conductor-consistency
    records leave `palace.json` by default: `"Diagnostics": {"ConductorConsistencyRecords"}`
    defaults to `"Directory"` (was `"Metadata"`), which no longer requires
    `Diagnostics.Directory` (without it the file is written to `conductor-consistency/` of
    the output); `palace.json` keeps the count and the gate summary, and the readers of the
    examples (`spatial_qualification.py`'s gate, `coverage_report.py`) read the Records from
    that file where `palace.json` lacks them. Nothing is removed.
    SchemaVer 4-6-0

  - The config writers of the examples write the v1 form by default: the recorded settings
    less the parked options (`developer_form.py`); `--developer` writes the recorded
    developer form (the recorded parked settings, the default of record
    `"CorrectionMode": "Both"` stated where they relied on it, and `"Developer": true`), and
    each writer prints which form it wrote. No bar or threshold changes: values from the v1
    form are not comparable with records made before this cut until the benchmark's
    collocated twins are read.

  - A non-finite numeric cell of a CSV table written through the table formatter or the
    CsvNumber helper is a bare token (`nan` for any NaN, where the directly written tables
    printed `+nan`; `+inf` / `-inf`, and `inf` / `-inf` in an integer column) instead of
    being padded to the column width, so that a reader that takes only a bare token as
    missing (pandas' default `read_csv`) reads the column as numbers; every finite, text and
    header cell is unchanged (the padded `NULL` of a missing cell stays), and the writers
    that print unsigned, unpadded numbers are as before (they can print `inf` or `-nan`,
    also bare).

  - The Maxwell `surface-Q-corrected.csv` and `surface-response-confidence.csv` column
    `matched edge fraction` is renamed `matched edge length fraction` (a length figure, not
    an energy coverage; values unchanged).

  - With the new optional `config["Model"]["Refinement"]["MaxSizePredicted"]` set to `true`,
    AMR checks `config["Model"]["Refinement"]["MaxSize"]` against the predicted size
    of each refined mesh (the last solved number of degrees of freedom scaled by the
    element-count growth of the refinement step) and stops before the solve when the
    prediction exceeds it; the last solved mesh is the final result and `palace.json`
    records the stop under `"AdaptiveMeshRefinement"`/`"MaxSizeStop"`. Previously the
    check used only the last solved size, so the final solve could exceed `"MaxSize"` by
    the growth of one Dörfler step (observed 2-3x); that remains the default rule (off by default, as upstream).

  - `Im{f}` and `Q` in `eig.csv` are computed from the energy balance of the eigenvectors
    instead of the eigenvalues, whose error is amplified by up to 2Q in the quality factor.
    A warning is printed when an eigenvalue differs from the energy balance by more than 10
    times `Solver.Eigenmode.Tol`. [PR 1320](https://github.com/awslabs/palace/pull/1320).
  - Eigenmode simulations now postprocess the converged modes, with a warning, when fewer than
    `Solver.Eigenmode.N` modes converge within `Solver.Eigenmode.MaxIts` iterations,
    instead of aborting without output.
    [PR 1048](https://github.com/awslabs/palace/pull/1048).
  - For problems with damping, the SLEPc eigenvalue solver no longer searches for modes with
    `|Q|` below `config["Solver"]["Eigenmode"]["MinQ"]` (new, default `0.54`), which could
    stall the others. With adaptive mesh refinement, warm starts also follow two-cycle cold
    solves and accept eigenpairs at their first restart only below `Tol / 10`, and solves
    after one of over 10 cycles use 6 more basis vectors and `Tol / 10`. SchemaVer 6-6-0
    [PR 1205](https://github.com/awslabs/palace/pull/1205).
  - `"BoundaryMode"` simulations now stop when a boundary attribute is given more than one
    boundary condition, as the other simulation types do, instead of adding the terms of
    each. `"WavePortPEC"` still overrides the other boundary conditions of an attribute.
    [PR 1298](https://github.com/awslabs/palace/pull/1298).
  - `config["Model"]["Refinement"]["SaveAdaptMesh"]` now saves the mesh of the final solve
    also when no adaptation iteration runs (`"MaxIts": 0`, or the initial solve meets
    `"Tol"` or exceeds `"MaxSize"`), so that a mesh refined with boxes can be reused.
    SchemaVer 6-7-1 [PR 1348](https://github.com/awslabs/palace/pull/1348).
  - `"BoundaryMode"` simulations now fail, without postprocessing, when a linear solve of
    the mode eigenvalue solve does not converge. They and wave ports also warn, with an
    estimate of the relative error, when roundoff limits the accuracy of a quasi-TEM mode
    on elements much smaller than the wavelength, such as on thin superconducting strips at
    a few GHz. [PR 1357](https://github.com/awslabs/palace/pull/1357).
  - `config["Model"]["ExportPrerefinedMesh"]` now saves the mesh to the output directory, as
    an adapted mesh is saved (`<mesh>_preprocessed.meshgz`, or `.mesh` without `zlib`),
    instead of next to the input mesh, where the write could fail or replace the mesh
    exported by another simulation. `SaveAdaptIterations` leaves it in the top-level output
    directory. SchemaVer 6-7-3 [PR 1344](https://github.com/awslabs/palace/pull/1344).
  - Eigenmode simulations with GMRES or FGMRES now choose the V-cycles of their geometric
    multigrid preconditioners on the first two linear solves: symmetric ones, or one-sided
    ones, which only pre-smooth, at twice the smoothing order of each level.
    `config["Solver"]["Linear"]["MGCycleType"]` (`"Symmetric"`, `"OneSided"` or `"Auto"`)
    sets them. SchemaVer 6-9-0 [PR 1233](https://github.com/awslabs/palace/pull/1233).
  - The `"Index"` of `config["Boundaries"]["Postprocessing"]["Impedance"]` and
    `config["Boundaries"]["Postprocessing"]["Voltage"]` entries must be positive, as every
    other `"Index"`. `config["Domains"]["Materials"]`, `config["Boundaries"]["Terminal"]`,
    the `"Elements"` of a lumped port and the `"FluxAmounts"` of a flux loop need at least
    one entry, so they cannot be empty. A `"VoltagePath"` needs at least two points, and a
    `"CurrentPath"` at least three. SchemaVer 7-0-0
    [PR 1370](https://github.com/awslabs/palace/pull/1370).
  - Uniform driven sweeps with several excitations now solve all excitations at each
    frequency before the next one. `config["Solver"]["Driven"]["Restart"]` and the solve
    numbers in the log count the solves in this order, and the rows of `farfield-rE.csv` and
    `farfield-rcs.csv` follow it. SchemaVer 8-0-0
    [PR 1397](https://github.com/awslabs/palace/pull/1397).
  - A far-field surface (`Boundaries.Postprocessing.FarField`) on a periodic boundary (a
    donor or receiver attribute of `Boundaries.Periodic`) is now an error: it cuts through
    the periodic structure, and its integral is not a far field. So is an interior far-field
    surface with a face on a plane through the center of its bounding box, such as a single
    plane across a periodic cell: the side its faces are traced from is then undefined.
    [PR 1295](https://github.com/awslabs/palace/pull/1295).
  - With a Floquet wave vector, lumped ports which share an excitation index are now driven
    in phase, unless `"ExcitationPhase"` is set, or they go through the unit cell. Before,
    they followed the phase of the wave vector. The same holds for surface currents and
    current dipoles. The voltages in `port-V.csv` are those of the physical field instead of
    its periodic envelope.
    [PR 1415](https://github.com/awslabs/palace/pull/1415).

#### Performance Improvements

  - THE STORED MODELS' STAGE: ITS PARTS LINE NAMES THE WALK'S PARTS AND THE STAGE OUTSIDE
    ITS ROUNDS, AND ITS BLOCKS ARE SPREAD BY NODE (identification v2): the parts line gives
    the walk's parts summed over the rounds (its mesh tables and walker, its starts, its
    floods, its exchange rounds, the rest) with its exchange rounds, the items flooded and
    the cells they tested, then the stage outside its rounds (the index read and the
    placements listed, the deal, the index rows and the headroom, the builds read, the
    centres located, the schedule and the schedule without the node bound, the schedule's
    gathers, the last call, the give-back, the records), the waits where parts end that it
    names (the levelled line integrals' waits, the call's wall less its own work, and the
    stops' waits, each read after its stop) and the seconds under no part (the seconds
    between the parts' reads); each part the
    most, with its process, and the least; no value reads them. The stored models' blocks,
    formed in the store index's order, go to the processes in the order (place in its
    node, node), so that the first builds' blocks no longer all lie on the first node; with
    one node the order is the processes' own. The processes' nodes are read once a serving
    and serve the deal, the headroom, the schedule and the parts line. Each block and its
    chunk are as before; the rounds can differ where the schedule breaks a tie by the
    process that holds a placement; every output is unchanged.

  - THE SECTION PASS HOLDS EACH THING ONCE AND GIVES IT BACK AT ITS LAST READ
    (identification v2): a walked piece's record is held once, where the values' exchange
    returns it (the pieces by owned item are an index into it, read in the same order); the
    seeds, their records and the walked lists are given back at their last read, before the
    values' exchange; a section station's amplitudes are emptied once its cell form's
    energy, their one later reader, is formed in the walk. A log line after the pass's parts
    gives its holders' bytes, each summed over the processes and the most one process holds:
    the sections' heavy members and their residue, the applications and of them the
    amplitudes, the walked pieces, the values' records sent and got, the pieces by item, the
    seeds, the knot edges, the dealt runs, the walk's and the locator's tables, what is still
    held when the values' exchange starts, and the processes' high water before and after
    the pass. Its counts made inside the sections' application run within that part's
    seconds (their cost is below what those seconds show); the others are made outside
    the pass's timed parts, and it is reduced after the pass's last collective; no value
    reads it. Every output is unchanged.

  - THE SURFACE POST SET-UP'S METAL PERIMETER FASTER ON THE ROOT: the weld of the gathered
    metal faces' points looks up the cells of its tolerance grid in a hashed map (the same
    cells, lists, search order and answers as the ordered map before), and the perimeter's
    coincidence test against the dielectric interfaces', ports' and truncation surfaces'
    support trees passes over every node whose box lies farther than the tolerance plus a
    bound on the roundings (2^-40 of the squared diagonal), running the nearest search only
    where a segment within the tolerance remains. Both are the root's serial work on a chip
    mesh while the other processes wait. No output or log line changes.

  - THE STORED MODELS' STAGE BY ITS PARTS (identification v2): after the stored models'
    stage line, one log line gives what its rounds' seconds are made of (each part's own
    seconds: the most, with its process, and the least; the parts whose seconds include a
    wait for the slowest process are named, and the line integrals' seconds are each
    process's own work), the line pieces held, given and
    helped, the most stored triangles one process's cells and one node's processes receive
    in a round, and by node (the processes that share a memory) the largest rise of the high
    water, the processes whose mark moved, the owners' and the cells' side a round and the
    placements held whole above the chunk. The stage's line integrals are levelled over the
    processes: a process whose cells hold more line pieces than the mean (rounded up) gives
    the rest to processes below it, a round's packets' payload within the chunk's bytes
    (beyond it: a header a packet, the exchange's second copy on each side, so up to about
    twice the chunk's bytes while a round travels, and the helped values, held until the
    last exchange); a piece's
    integrals are formed by one compiled body on the same numbers wherever they run (a piece
    of a cell whose inverse Jacobian is not one to the bit at its points stays on its cell's
    process). No value changes. The stored models' rounds are bounded on the receiving side
    by node too: a round holds, for every node, at most its processes' chunks of the stored
    triangles whose walls' cells are on that node (a placement above it a round of its own
    there, counted); the parts line gives the most one process's cells and one node's
    processes receive in a round with the bound and as the schedule without it would give.
    A stated limit: one process's cells' receipts stay balanced, not bounded (they may still
    receive many chunks in a round); the node's sum is what is bounded.
  - THE SECTION PASS OPENS NO entry.json (identification v2): the store read before the
    solve, which already reads every served build's entry.json over the processes and
    checks it on the root against its sha256, keeps on the root each build's sha256 and box
    parent (its entry.json's `box_of.parent`) and the bytes of the builds the section runs
    name, held with the serving's route; a process asks the root for its builds' names
    alone and receives their index rows, their parents' rows and those bytes in one
    exchange, so that no process opens an entry.json in the section pass (each held
    build's entry.npz is still read by its process). Every output is unchanged, at every
    process count. A run serves and describes its section builds from the bytes its store
    read checked: an entry.json changed on disk under the run changes nothing served from
    them (the served builds' records are read from them too); an index row that pins other
    bytes than the store read checked (the library changed during the run) holds its build
    refused (JSON-SHA), its pieces served by the next candidate or raw and counted, as a
    changed entry.json is.

  - THE SERVING'S ORCHESTRATION IN BYTES (identification v2): the stored 3D models are
    placed in rounds whose size follows a byte law (a stored triangle's bytes counting the
    field parts; a process's round 5 % of what the node with the least holds over the most
    processes on a node, at least 64 MiB, never above 1 / 12 of the least headroom over
    them), not a process's whole block at once; a Maxwell run's fields a batch (at most 16)
    are set once by the same headroom (one field a batch where nothing can be read); the
    served models' records (MA's and the stored entries') are read once a run over the
    processes, not on the root at every batch; a placement list's work is read over the
    processes. Every output is unchanged, at every process count and batch. A stop of the
    serving names its cause on every process, not on the root alone.

  - THE SERVING'S ROUNDS AND SECTION PASS LIGHTER (identification v2): the stored models'
    rounds are formed on the root by where each model's cells are (its centre located):
    a round's walk and line integrals wait for their slowest process, so models whose
    cells one process holds go to different rounds where the budget allows (the log prints
    the rounds' most a process's cells receive, summed, against the most in all);
    the section pass's runs are dealt from the root, each process holding its own runs and
    the outline of those its mesh's vertices can meet, not the whole pass (each run's
    count of processes is tested again against every process's box without the root's
    grid: a run the grid leaves out stops the run on every process, named); a Maxwell
    batch gives its freed pages back to the system at its end. Every output is
    unchanged, at every process count, batch and round.

  - THE MATCHING BEFORE THE SOLVE SPREAD OVER THE WAITING PROCESSES (identification v2):
    while the root process runs the matching's stages, the other processes, which only
    waited for it, answer blocks of independent items it packs for them (`RootSpread`,
    `identificationv2spread`): the section test's S2 readings, the chains' classes and
    their stations' curvature, the 3D owners' reading pairs (`LibraryLookup::Pairs3D` and
    `Decide3D`: Find3D in two steps) and the stations' SMPs. Each item is answered by the
    routine the root's loop calls, on the same numbers, and the results are taken in the
    items' order; where a call does not complete, its items are answered again on the root
    one by one, so that a stop is raised where and as before. A call carries at most
    64 MiB (`kSpreadCallBytes`). Also: a station's SMP is made without its canonical text
    where nobody reads it, and the split's domain test passes over the items its bounds
    show far from a region. Every output is unchanged, at every process count. A new check,
    `scripts/check-identificationv2-kernel-fp <build-dir>`, fails where a floating-point
    multiply, add or subtract, fused or not, lies on the path of the spread's kernels in
    the units compiled with the compiler's default contraction.

  - THE REST OF THE MATCHING OVER THE WAITING PROCESSES, AND ITS FREED MEMORY GIVEN BACK
    (identification v2): the fold decision's readings from each edge's flood on
    (`FoldSectionsKernel`) and the provider map's uncertain corners
    (`UncertainCornersKernel`, for chains read with the provider stage's own calls) are
    answered by the waiting processes as the other stages' items are; the edge stage's
    second and third subdivisions read their splits from the first (the third, the
    surface's, only where no untagged face remains); every process, the root included,
    builds the fillets' arc-length table at once before the edges' folds (the root built it
    in the folds, then each other process at its first chain of the class statement while
    the root waited: about 2 s of the wall at every process count); an exception of the
    folds on the root is a stop told on every process; at the matching's end every process
    gives its freed pages back to the system before the solves, and a line says how much.
    Every output is unchanged, at every process count. The spread's packers take
    arithmetic, enum, `std::array` and `std::pair` values only; an MPI error in its
    messages ends the job with a line; and
    `scripts/check-identificationv2-kernel-fp` follows every function a kernel reaches in
    libpalace, taken addresses and pointers held in data included, failing on a
    floating-point multiply, add or subtract in any unit whose last `-ffp-contract=` value
    is not `off` or that is compiled with `-ffast-math` or a like flag.

  - THE MATCHING'S HAND-OVER HELD AS AN INDEX OFF THE ROOT (identification v2): every
    process held the whole hand-over through every solve and the serving (on a full chip
    about 230 MB on every process), though off the root only its counts, its runs' claim
    kinds and its owner-to-run index are read. The root now holds the whole hand-over and
    every other process that index alone (`RouteHandOver`, every member private: the index
    read through `OwnerCount`, `RunCount`, `RunClaimKind`, `OwnerRunsOff` and `OwnerRuns` on
    every process, the whole through `Whole()`, which on a process holding the index writes
    a line naming its reader and ends the job); the broadcast sends the index. A route
    hand-over made by default or moved from is unset: any read of it ends the job the same
    way. An index of a wrong shape (its owner-to-run offsets or runs) is a stop named on
    every process. The hand-over's dump arrays are made on the root alone, a failure there
    a stop told on every process. The line reads "the hand-over holds N bytes on the root
    and its index M bytes on every other rank". Every output is unchanged, at every process
    count.

  - THE SECTION TEST'S READS PREPARED WHILE THE PROCESSES READ THE BATCH BEFORE
    (identification v2): the section test's S2 reads go over the waiting processes in
    batches of at most 64 MiB of jobs; the root prepared a batch (the claims' grids, the
    segments near each claim, the packing) and then waited while the processes read it, so
    that neither worked while the other did. From three processes on, a batch is now sent
    when it is full and its results are taken when the next one is full (`SpreadCall`, the
    spread's call in two steps; `S2Batches`): the root prepares the next batch while the
    others read the one before, reading no share of it itself; the last batch, and every
    batch at one or two processes, is read as before, the root reading its share. A batch
    whose call does not complete is read on the root job by job, as before; a throw while a
    batch is with the processes takes that batch first, so that the stop raised is the one
    of before. The root holds at most two batches' jobs, and a record of about 100 bytes a
    job of the pass. Every output is unchanged, at every process count.

  - A PRESCRIBED POTENTIAL'S TRACE FILE IS READ ONCE (decision 2595): the root process
    reads the file's bytes and broadcasts them, and every process parses the same bytes;
    before, every process opened and parsed the file of every source (on a library leg a
    file of a few MB for each of hundreds of sources: 6 to 35 % of the leg). The parse, its
    numbers and its messages are unchanged: a file that cannot be opened or parsed stops
    every process with the message of before. A row made only of plain decimal numbers is
    converted by `std::from_chars` (`ParsePlainTraceRow`, about five times faster than the
    stream), every other row by the stream as before: the same doubles to the bit.

  - THE LINEAR SOLVER RELEASED AFTER THE ELECTROSTATIC SOURCE LOOP (decision 2595): the
    Krylov solver and its preconditioner (a sparse direct solver's factorization) are
    released once the loop over the sources has ended (nothing solves after it; the log
    says the resident memory released), and the batched interface response pass
    (`AggregateResponseMatrix`) makes each source's E field into one reused true vector just
    before its grid function is filled instead of holding the E fields of all the sources
    beside their grid functions. The node's memory peak of a library leg, a spike right
    after the loop with the factorization still held, is gone. Every output is unchanged.

  - THE CELL MATRIX'S BASIS VALUES KEPT BY THE POINT: the cut-cell matrix of a library leg
    (`"CellMatrix"`) evaluated the field's and the transformation's nodal bases at every
    rule point (an LU solve of each, a point); the points repeat from element to element,
    so their values are kept by the element and the bits of the point (at most 120,000
    points a table; a point past the cap is evaluated as before) and the transformation's
    Jacobian, weight and point follow by MFEM's own steps. On a 3D leg at one process the
    pass takes about two thirds of its time (9.9 to 6.7 s); every value is unchanged to the
    bit. A stage line of the log says at how many points the values were kept.

  - THE CELL MATRIX'S WORK SPREAD OVER THE WAITING PROCESSES: the elements a cell meets sit
    on few processes while the others wait (88 to 95 % of them on a library leg). A process
    whose candidates weigh more than 1.5 times the mean (`kCellMatrixGiverFactor`) now hands
    them all out, in chunks of 64 elements and rounds of at most 64 MiB a taker
    (`kCellMatrixRoundBytes`), to processes below the mean, which compute them by the same
    routine; it adds the returned entries in its own element order, so every value is
    unchanged to the bit. The routine returns the upper triangle as summed and the lower one
    as its mirror (the stored table holds j >= i). A failure on one process stops every
    process with its text. A stage line says how many elements were handed out.

  - THE TRIMMED EDGE-DISTANCE TREES of the surface postprocessing (always on):
    every rank but the root keeps of each edge-distance tree only the nodes that a query from
    its own boundary elements can enter (`EdgeDistanceTree::Trimmed`, bounded by
    `EdgeDistanceTree::TrimReachSquared`), instead of the whole metal perimeter of the mesh
    on every rank; the root keeps every tree whole and locates the portion lists of the
    coverage and uncovered-energy tables for every rank. A trimmed tree's search does every
    operation of the whole tree's, and a query it could not answer stops with an error
    instead: at an `EdgeDistanceSmoothing` of 0 (the default) every output is equal bit for
    bit (above 0: below). The LocalizeEdgeEnergy trees stay whole. The
    log gains one line per set-up (`Edge-distance trees: ...`: the global segment count and
    what the other ranks keep) and one at the operator's end when portion lists were located
    on the root. The whole tree also reserves its exact node count. The weight of an edge
    distance (`EdgeDistanceOutsideWeight`) evaluates its smoothing band in one fixed form of
    explicit fused multiply-adds: the weight's value is the same at every call site in every
    build (before, the compiler fused the band where it inlined the helper). A sum in a
    caller that takes the weight remains a function of that caller's compiled code: at an
    `EdgeDistanceSmoothing` above 0 (a legacy option) the tables that read the smoothed
    weight are reproducible between builds to round-off, not to the bit (two builds of this
    source that differ only in the helper's inlining: at most 3.5e-13 of a cell of
    `surface-Q-edge-local.csv` where measured). Against the previous build, three tables
    moved where measured: `surface-response-region-share.csv` (at most 4.6e-13 of a cell),
    LocalizeEdgeEnergy's `surface-Q-edge-local.csv` (its annulus columns: at most 2e-13 of
    a column's largest value) and `surface-response-uncovered-feature-energy.csv` (cells
    below 6e-51 J now read exactly 0).

  - THE POINT LOCATOR'S CANDIDATES BY CELL on the new route of identification v2: the walls'
    placement, the walk's centroid starts, the stations' seeds, the segment flood and the
    walls census send a point's query only to the ranks one of whose element boxes meets the
    point's cell (a cell's first point goes to every rank whose routing boxes meet the cell,
    and each says whether its own element boxes do), instead of to every rank whose routing
    boxes hold the point; the same owner, element and reference coordinates for every point,
    to the bit, at any cell length (`DistributedPointLocator`'s `cell_length`; the length
    from the mesh is 4 times the least over the ranks of a rank's mean element-box extent).
    The old route keeps the routing boxes' candidates.

  - THE SECTION PASS'S SHAPES ONCE A POINT FOR EVERY PART on the Maxwell route of
    identification v2: a section piece's values of all the parts of a batch (the real and
    imaginary parts of every field) take the cell's dofs once a part and the Nedelec shapes
    once a point (`SectionIntegrand::pieces`), instead of both once a part at every point;
    every value is the one `GetVectorValue` gives, to the bit. Parts on more than one space,
    a cell that is not a local element and a scalar element keep the per-part form; the
    electrostatic route is unchanged.

  - THE SURFACE POSTPROCESSING'S SET-UP HOLDS NOTHING OF THE WHOLE MESH'S SIZE ON A RANK
    BUT THE ROOT AND ITS HELPERS (always on): the metal-edge extraction forms the lists of
    the support trees of its perimeter classification (the SA sheets' perimeters, the
    junction tests, the port faces and the domain's exterior faces) on the root alone, where
    every rank formed them before (`mesh::GetBoundaryEdgeSegments` and
    `mesh::GetBoundaryElementEdgeSegments` take `root_only`); the perimeter stays on the
    root and the edge-distance trees are built there. Every other rank receives its own
    part of each tree (cut at `EdgeDistanceTree::PartReachSquared`, whose margin bounds
    rounding only) and makes on it the trim it made on the whole tree before, so it keeps
    the same nodes. The parts are cut by the root below 16 ranks, else by every G-th rank
    (a helper; G about the square root of the rank count), each from an exact copy of the
    root's tree for the ranks of its group, one tree at a time (`ShareEdgeDistanceTree`).
    At an `EdgeDistanceSmoothing` of 0 (the default) every output is equal bit for bit
    (above 0: as before). A stop of the root's or a helper's steps, or a part found short,
    stops every rank with a named error. A run with a LocalizeEdgeEnergy entry keeps the
    trees that entry reads whole on every rank, and the perimeter there, because its table
    sums every segment on every rank.

  - THE BATCHED INTERFACE EVALUATION of the interface response matrices (ruling AC-R2 Q4;
    always on): the N coefficients of the pass share, at each sample, the neighbour
    transformations and the normal made by the first one
    (`InterfaceDielectricCoefficient::SetGeometrySource`; any other coefficient makes its
    own), and each field's dofs on an element are gathered and transformed once for the
    element's samples (`ElementVectorShapeCache`). Every amplitude is formed by the same
    operations in the same order from the same inputs: the tables are equal bit for bit to
    the former build's; the unit tests compare both forms by memcmp on a mesh of the tree.

  - THE BATCHED INTERFACE GRAM after the source loop (the interface response matrices of
    the N sources; lane leg-speed, ruling LP-R7): the vector shapes of an element at a
    sample are computed once for the N sources' fields (a cache shared by their N
    coefficients for one pass) and the products are formed by rank-one updates over the
    samples in ascending order, which read the sample matrices contiguously. Every
    amplitude and every matrix entry is equal bit for bit to the former build's (the same
    MFEM calls on the same data; the same products added to the same sums in the same
    order); the unit tests compare both forms by memcmp on a mesh of the tree.

  - THE TRACE SEARCH of a prescribed-potential surface trace (`"DataFile"` with triangle
    rows; lane leg-speed, ruling LP-R4): the potential at a wall point is still the one of
    the trace triangle at the smallest computed distance, the lowest triangle index among
    equal distances, but a uniform grid over the triangles' boxes (built once a source)
    hands a query only the triangles that can reach that minimum, where every triangle was
    evaluated for every wall point. The choice is defined by ONE out-of-line evaluation
    routine compiled without floating-point contraction (the closest point clamped into the
    triangle's vertex box, the identity in exact arithmetic), used by the grid and by the
    brute force kept as the reference: the two choose the same triangle and value bit for
    bit. Against the former build, every wall potential may differ by round-off (the former
    routine was compiled with fused operations and had no clamp) and a point where tied
    triangles meet may take another of them.

  - ONE PASS OVER THE INTERFACES in a run that makes the aggregated surface response matrix
    from prescribed-potential trace sources (`"ResponseMatrix"` and
    `"AggregateResponseMatrix"`, no `"ResponseCorrection"`, every `"Dielectric"` entry with
    `"OwnershipDataFile"`, `"LocalizeEdgeEnergy"` and `"EdgeDistances"`, none with
    `"SaveLocalEdgeEnergy"`, no frequency-dependent substrate; lane leg-speed, rulings
    LP-R4, LP-R5): the per-source interface
    pass of the source loop is not run; `surface-Q.csv` and `surface-Q-edge.csv` are still
    written, with the same rows and columns, from the diagonal of the pass after the loop
    (the energy: its total matrix; the edge energies: the loop's own edge windows summed over
    the amplitudes that pass already holds, made only in such a run). The rows are written
    after the source loop: a run stopped before the pass after the loop has none.
    `surface-response-matrix.csv` is unchanged to the bit by this change (with the trace
    search above, a run with surface traces moves by round-off); the two tables agree with
    the loop's pass to round-off; every other run is unchanged. No key, no schema change.

  - The per-source ownership pass of an interface entry with `OwnershipDataFile`, every
    output unchanged to the bit (package P10d part B; rulings P10D-R1, R8, R9): the
    quadrature points the entry keeps (its slot and its `Region`), their physical weights,
    edge-distance windows and nearest edges are found ONCE per entry and mesh (keyed per
    entry: two slots of one group may carry different regions and edge distances), and the
    measurement evaluates the field once per kept point for the entry's energy and all its
    edge energies, where each of the 1 + 2n integrals walked every point of the attributes
    through the slot, region and edge-tree filters (the field evaluations were about 90 % of
    that pass on a window and a corner model of DESIGN-C at Order 4). The same terms in
    the same order with the same global sums; the cached path rounds the edge-distance
    weights and the local-edge products where the filtered loops round them. Shown on this
    host's compiler by a dual-path comparison (both routes on the same fields, memcmp per
    source, entry and rank) at 1, 2 and 4 ranks and by a check of the object code.

  - The surface-response geometry passes at chip scale, every output unchanged (lane
    v1prefast; decision 2403 (3)): the corner-arm trim and extension read the patches near
    each corner arm (an AABB tree over the own-edge cells) instead of every patch; the
    identification's T5 corner-containment read skips a corner site whose inside length
    cannot reach the quantum before clipping it against every cluster box, and
    `ClusterSupport` reads the excluded and the truncation segments from two lists built
    once; the preflight's knife-edge census runs its two identifications at R (1 -/+ 0.01)
    on ranks 1 and 2 beside the root's own (on one rank as before). On the designers' flip
    chip (1.6 M patches, 192 ranks) the census comes after 36.5 minutes in `PreflightOnly`
    (114.0 before) and 32.8 minutes in the solve form (74.4), the identification of
    `PreflightOnly` taking 2.3 minutes (54 before); on the DESIGN-C chip the `PreflightOnly`
    census comes after 20.4 minutes (61.7). Of what remains on the flip chip, the mesh load
    is 15 minutes.

  - The surface-response correction's per-evaluation memory no longer grows on every rank
    with the GLOBAL patch and point counts (lane fix-response-memory; USER decision 1439,
    decisions 1446 / 1447; results bitwise): the gathered per-patch records of every
    response evaluation (patch contributions, traces, loop shares, path residuals, within-R
    volume energies)
    and the conductor-consistency gate's `Records` live on the root only in the drivers
    (`SurfaceResponseOperator::PatchRecordResidency::ROOT_ONLY`; the default stays
    `REPLICATED` for a caller that reads them on every rank: OI-RESIDENCY-DEFAULT-REPLICATED);
    the per-patch CSV tables are written per excitation (`TableWithCSVFile::
    AppendRowsAndClear`, the former bytes); the raw-claim maps hold a rank's local patches
    only and an excluded patch's claim is fetched from its owner; the placed-patch
    configuration is kept local between AMR constructions and re-assembled exactly before
    the next; the domain-boundary containment test runs in candidate blocks of at most
    `PALACE_RESPONSE_CONTAINMENT_BLOCK_POINTS` points (default 2^20; results-neutral) and
    the raw-claim partition's co-located-interval scan uses an insertion-ordered feature
    index (the same first match). Still replicated by design: the response SETUP's
    placed-patch list (the identification's `config.patches` and the placement's copy of it,
    O(global patches) on every rank until the construction ends) and the placement's other
    setup transients, the model library (the metadata of every model and the matrices of
    every model a rank's patches reference), the derived / file matrix caches (released
    after the construction when no AMR construction follows), the
    within-R box list of a measurement and the PatchEnergy model-raw-claim partition
    (OI-CONDUCTOR-CONSISTENCY-RECORDS-PALACE-JSON-SIZE stays open: the file's size is
    unchanged).

  - `palace.json` is streamed to the file by the JSON serializer (no in-memory text of the
    whole record) and every metadata write is checked: a short write (a full disk, an I/O
    error) aborts instead of leaving an incomplete file (OI-METADATA-WRITE-UNCHECKED-ENOSPC).
    In the drivers the response operator's final metadata write moves its diagnostics
    record instead of copying it, and the root spills the conductor-consistency `Records`
    of each excitation / mode to a scratch file in the output directory
    (`.palace-conductor-consistency-records.spill`, removed after the write) that is
    spliced into `palace.json` byte for byte; the domain-boundary containment cache's
    signature is kept on the root only; a rank frees the matrices of the models none of its
    patches references; under glibc the allocator is trimmed after the identification and
    after the construction; the PatchEnergy claims are held once per rank (the drivers take
    them from the operator into the partition's list); without AMR (`Refinement.MaxIts` 0)
    the per-process response-matrix caches are released after the construction (lane
    fix-response-memory round 2; decisions 1475 / 1484; results bitwise).

  - The point locator of the surface-response correction (the candidate exchange of the
    Maxwell contour quadrature and of the electrostatic trace points, its rank-local gslib
    fallback) and the Maxwell contour-line exchange run in rounds of at most 4,096 local
    points per rank, so that a rank whose routing boxes cover most of the device (a rank
    owning large elements) receives at most ~0.5 GB of queries per round instead of every
    point of the device; every int MPI count of these exchanges and of the owner plan is
    checked in 64 bit before use (an abort instead of a wrapped count). Results are bitwise
    unchanged (every query of a point travels in one round; the answers, the owner rule and
    the output order are unchanged). In the Maxwell construction the placed-patch lists
    (the shared geometry's list, the placement's list, now moved into the applied list, and
    the applied list), the matrices of the models no local patch references and, without
    AMR, the response-matrix caches are released before the line and point exchanges
    instead of after the construction. `PALACE_RESPONSE_EXCHANGE_SUMMARY=1` prints the
    per-rank receive counts of the candidate exchange and the most-loaded ranks' routing
    boxes (log only); `PALACE_RESPONSE_EXCHANGE_BLOCK_QUERIES` is a test-only override of
    the round size (lane fix-response-memory round 3; decision 1501; results bitwise).

  - A SECTION LEG OF THE SURFACE-RESPONSE LIBRARY BUILDS IN LESS THAN HALF THE TIME, every
    stored array and response table unchanged (ruling SL-R1): the sections builder
    (`sections2d.config2d`) writes `"SaveLocalEdgeEnergy": false` in each Dielectric entry of
    its legs, as the 3D builder (`devcut.configure`) already did. Palace's default (true)
    measured the per-segment local edge energies of `surface-Q-edge-local.csv` once a source
    on the volume near the edges: 85 % of a section leg's post-processing on four sections
    (4 ranks), for a table the builder did not keep. The leg writes every other file as
    before; its configuration record gains the key; the recipe stamp stays `p10a-2.2.0`.
    No Palace code or output changes.

  - At `Problem.Verbose: 0`, mesh reports show the global element count and omit the
    detailed quality statistics. [PR 1316](https://github.com/awslabs/palace/pull/1316).
  - Added STRUMPACK patches for
    [pghysels/STRUMPACK#176](https://github.com/pghysels/STRUMPACK/pull/176),
    [pghysels/STRUMPACK#177](https://github.com/pghysels/STRUMPACK/pull/177) and
    [pghysels/STRUMPACK#178](https://github.com/pghysels/STRUMPACK/pull/178): selective
    inversion is decided per triangular factor, skips fronts stored with ZFP, and does not
    invert a factor U whose condition number has a lower bound above the limit.
    [PR 1359](https://github.com/awslabs/palace/pull/1359).
  - Added a STRUMPACK patch for
    [pghysels/STRUMPACK#173](https://github.com/pghysels/STRUMPACK/pull/173), selective
    inversion: the solves with the fronts distributed over several processes use products
    with inverted triangular factors instead of distributed triangular solves, for a slower
    factorization. The STRUMPACK coarse solvers use it for all problem types except driven
    simulations, where a factorization serves too few solves.
    [PR 1300](https://github.com/awslabs/palace/pull/1300).
  - The STRUMPACK coarse solvers map the elimination tree to the processes by factor size,
    the cost of a triangular solve, instead of by the operations of the factorization. On a
    model with 115M unknowns on 3072 processes a coarse solve takes 43 ms instead of 72 ms.
    [PR 1306](https://github.com/awslabs/palace/pull/1306).

  - In GPU runs, when the MPI launcher sets the node-local rank of each process, the GPU
    of each process is selected, and its context created, before `MPI_Init`, so that MPI
    libraries which set up the communication between the GPUs of a node in `MPI_Init`,
    like Open MPI 5, can do so. [PR 1260](https://github.com/awslabs/palace/pull/1260).
  - When the real and imaginary parts of a complex-valued matrix have the same sparsity
    pattern, the local rows for the sparse direct solvers in complex arithmetic add the two
    parts in place, so each row sorts half as many entries. For a matrix with 749k unknowns
    on one process, this step takes 1.6 s instead of 3.6 s.
    [PR 1334](https://github.com/awslabs/palace/pull/1334).
  - Uniform driven frequency sweeps assemble the frequency-independent lumped port and
    surface current excitation once per excitation, on the excited boundary attributes
    only. [PR 1373](https://github.com/awslabs/palace/pull/1373).
  - Uniform driven sweeps with several excitations assemble the system matrix and the
    preconditioner, and solve for the wave port modes, once per frequency instead of once
    per excitation and frequency. [PR 1397](https://github.com/awslabs/palace/pull/1397).
  - For eigenmode problems without frequency-dependent terms, such as wave ports or
    second-order absorbing boundaries, the linear solver applies the finest level of the
    multigrid preconditioner as the system operator, instead of the stiffness, damping, and
    mass operators one after the other.
    [PR 1398](https://github.com/awslabs/palace/pull/1398).
  - With `config["Solver"]["Linear"]["ComplexCoarseSolve"]`, and for the PML subdomain
    solves, cuDSS now factors the complex-valued matrix in complex arithmetic instead of
    the equivalent real-valued system of twice the size, as SuperLU_DIST, STRUMPACK, and
    MUMPS do. On one V100, a direct solve with 749k complex unknowns peaks at 15.4 GiB of
    GPU memory instead of 29.4 GiB. Results change at the level of the linear solver
    tolerance. SchemaVer 7-1-1
    [PR 1333](https://github.com/awslabs/palace/pull/1333).
  - The packed complex libCEED operators, which driven and eigenmode simulations with losses
    use on CPUs, read only the six independent entries of the symmetric material tensors.
    This takes 1% to 3% off the run time of large models.
    [PR 1399](https://github.com/awslabs/palace/pull/1399).
  - PT-Scotch, instead of METIS, partitions new meshes, and also adapted meshes when they are
    rebalanced or read by a restart: first into the nodes of the computer, then into the
    processes of each node. The processes of an adapted nonconforming mesh share fewer faces
    than before, above all between nodes, so the solvers communicate less. Results can
    change slightly, since refinement can mark different elements. The elapsed time report
    has new rows for the partition of the mesh and for moving its elements.
    [PR 1130](https://github.com/awslabs/palace/pull/1130).

  - THE SERVING'S CUT-CELL RULES AND MAXWELL CELL ENERGIES, CHEAPER WITH EVERY OUTPUT
    UNCHANGED: after the solve, identification v2 builds the cut-cell rules of the elements
    near the metal's edges and integrates each field's energy on them. A sub-element's ball
    now forms the slots' minimum distances in one pass over its segments (the minimum a slot,
    then the best two) instead of one pass a slot, and hands its children only the segments
    within its reach; a sampled point reads that list (the indicator's tree for a long one);
    the segments' candidate grid is read by one walk of its sorted cells; an element whose
    held rules are kept takes them instead of copying every point. The Maxwell cells'
    integrand reads an element's dofs once for both parts, keeps the Nedelec reference
    shapes of a rule point (at most 16 MiB a process; a point past it is evaluated as
    before), and on a first-order simplex takes the Jacobian's inverse and the weight once
    an element (the same numbers at every point, to the bit). An eigenmode run that serves
    the new route stages its modes in host memory and releases its eigensolver and
    operators before the serving, as it does when fields are written. A library file is
    read by one read of its size. Every output is the same to the bit.
  - THE SERVING'S DEVICE CELLS A PROCESS'S OWN, WITH EVERY OUTPUT UNCHANGED: after the
    solve, every process but the first forms the device's claim-plane pieces and each
    field's cells only where the cut-cell rules of its own elements can reach them (the
    rules' own reach of its elements' box, with a margin of round-off), instead of the whole
    lists on every process; the first process keeps the whole lists and shares their slots,
    records and coordinate scale, so that every rule and every cell energy is the whole
    lists' to the bit. Two fields' cells share their rules where the first process finds its
    whole cells the same. A refusal of the rules' build on one process stops every process.
  - THE SERVING'S CANDIDATE GRID FORMED ONCE, A PROCESS'S OWN, AND THE CUT-CELL RULES NEVER
    HELD, WITH EVERY OUTPUT UNCHANGED: the grid that finds a point's candidate owners is
    formed once a batch with the surface cells' cut (no longer by every classifier, the
    device pieces and the port keys of every field), whole on the first process and, on
    every other, holding only the cell blocks its keys read; the owner cells' stage reads a
    grid of its own elements' blocks; a query outside a process's blocks stops every
    process by name. The class table's run words stay on the first process, their one
    reader. On the Maxwell route the fields of one cell geometry share one build of the
    cut-cell rules whose rules are built, read by every field's sums and dropped element by
    element, never held, and their integrands share one table of reference shapes. The cost
    is time: the Maxwell cells' stage takes 8 to 15 percent longer (two matched pairs of
    desktop runs of 16 fields at 8 processes; 3 to 4 percent of the run).
  - Identification v2: the walls census of the resolution word reads most of a section
    run's knots from the station walk's own leaves instead of locating them again. The walk
    reports, with each piece of a wall's sub-segment, its leaf's longest edge and the part of
    the segment that lies inside the leaf farther from its faces than any other leaf's point
    test can reach (eight times the locator's barycentric tolerance times the mesh's largest
    edge, on a mesh of straight tetrahedra: not a curved mesh, nor one whose node space is
    discontinuous, as a periodic mesh's is); a knot there is held by that leaf alone and
    takes its edge; every other knot, and every knot on another mesh, is located
    as before. A run's lower median is taken over both sets, so every output is the same to
    the bit where the locator's own rounding stays below its tolerance (leaves of aspect up
    to about 3e6);
    the log adds one line with the counts of the knots read, the knots located and the
    wall vertices located. A periodic mesh file read with `"RemoveCurvature": true` keeps
    its seam: its discontinuous nodes are kept, straight (order 1), instead of removed with
    the seam they hold, which left the elements across the seam with the wrong geometry;
    every other mesh is read as before.
  - THE SERVING'S CELL LEDGERS AND CLASS TABLE MADE CHEAPER, WITH EVERY OUTPUT UNCHANGED:
    the run holding a sample's foot is found in cells over its chain's arclength for a list
    of 48 runs or more (the walk's run: the list's first, in its order, holding the foot);
    the Maxwell serving keeps one class table a batch (formed and broadcast whole once; each
    field's record columns set on the first process and broadcast alone); the cell ledgers'
    keyed samples are kept through the key's pass and through the fields' ledgers, and a
    field's terms formed by the key's pass are kept for its ledger (8 bytes a keyed sample a
    field, from the pass through the stored models' stage; nothing when every stored model
    is placed), each sample accepted by its image counted once as before; a cell ledger's
    labels of a box are read from the box's own range. On two processes the device pieces'
    line says "the one rank". A read of kept terms formed on another cut, on another keyed
    list or for another field or part stops by name on every process, as does a defect in
    forming a field's classes in the Maxwell serving's ledgers. The Maxwell key's pass keeps
    a field's terms while the kept fields' terms fit what the batch law leaves of its share
    of the node's headroom; a field past it forms them again at its ledger, to the bit.
  - THE MAXWELL CELLS' CUT-CELL RULES STREAMED IN BLOCKS OF ELEMENTS, WITH EVERY OUTPUT
    UNCHANGED: the rules that the fields of one cell geometry share are built a block of
    elements at a time (a block closes at the first element that brings its rules to 4 MiB
    on a process); every field's sums then take the block's elements in the build's order
    and the block is dropped, in place of the build and every field's energies alternating
    at each element. The Maxwell cells' stage takes 6 to 9 percent less time than with
    the rules built and dropped element by element (two matched pairs of desktop runs, 16
    fields at 8 processes), for one block of rules more a process (under 4 MiB and the
    element that closes it).
  - THE OWNER CELLS' CANDIDATE GRID HELD AS RUNS OF CELL BLOCKS, WITH EVERY OUTPUT
    UNCHANGED: a process's grid holds the same set of cell blocks as before, now as runs
    along one axis (per column of blocks, the intervals it holds), so that a flat element
    of size S costs of order (S / b)^2 runs for blocks of size b, where every block was
    listed before (of order (S / b)^3: a coarse face is widened by its own radius along its
    normal too), and a query checks one run a column of the blocks it reads; the runs added
    since the last compaction alone are sorted and merged. A face about 1 mm across at
    R = 1.9 um (blocks of 7.6 um) costs about 110 thousand runs instead of 22 million
    listed blocks, in the owner cells' stage of the matching and in the serving's cut.
    Every answer and every stop of the grid (the same block named in the same words) is as
    before. The log adds one line for the owner cells' stage of the matching: the process
    high-water mark before and after it and its seconds.
  - THE SERVING'S LARGE TABLES WRITTEN ONE ROW AT A TIME, AND EVERY TABLE'S CELLS FORMATTED
    WITHOUT A FORMAT STRING A CELL: the per-owner file (surface-response-owners.csv) and the
    Maxwell run checks are written row by row through one checked write (a temporary file
    renamed over the path: no half file), each row by the tables' own formatter, so that one
    row is held while writing where the whole table, its text and a copy of the text were
    held (about three times the file's bytes, on the root); their columns are found once. A
    table's cells (tablecsv.cpp) are formatted by one routine that gives fmt the column's
    width and precision as arguments instead of building and parsing a format string for
    every cell. No byte of any table changes; a table of 1,000,000 rows and 28 columns is
    written in 5.6 s where it took 12.2 s (one core).
  - THE ELECTROSTATIC CELLS' ENERGIES BY A KEPT FORM OF THE POTENTIAL'S INTEGRAND, WITH
    EVERY OUTPUT UNCHANGED: the device cells' energy of a solved potential evaluated its
    gradient afresh at every point of the cut-cell rules (the element's values, the
    nodal basis's reference gradients and the inverse Jacobian each time). It now takes
    an element's values once, keeps the reference gradients of each rule point (at most
    16 MiB a process; a point past it is evaluated as before) and, on an affine simplex,
    the inverse Jacobian of the element's first point, as the Maxwell cells' integrand
    does; the products are the same calls in the same order, so that every value is
    unchanged to the bit. On a desktop window at 8 processes a source's cells' energies
    take 0.22 s instead of 0.95 s (the device cells' stage of three sources 2.9 s
    instead of 5.1 s). The energies' stage line of each source now also prints the rule
    points evaluated past the 16-MiB bound, summed over the processes.
  - THE ELECTROSTATIC CELLS' RULES NO LONGER HELD ACROSS THE SOURCES, WITH EVERY OUTPUT
    UNCHANGED: the device cells' cut-cell rules of an electrostatic run were built once and
    held whole on every process while each source's energies were formed. The sources whose
    cells are one geometry on one space now form a group served as the Maxwell fields are:
    the rules are built a block of elements at a time, every source's sums take the block
    and the block is dropped, the sources' integrands sharing one table of gradients a
    group; every value is unchanged to the bit. A process holds one block's rules (under
    4 MiB beyond its last element) where it held all of its rules. Where the sources' cells
    change on one space, a later group's rules are built afresh: its rules line keeps no
    element's rules from the source before. The count of rule points past the table's bound
    is read from the table the group's sources share. A cut-cell integrand that throws on
    one process now stops every process with the same message, where the held rules' apply
    left the other processes waiting. The forms no run calls have left the product:
    DeviceCellRules (fresh, and from another source's held rules), DeviceCellEnergies (on
    held rules, and on its own), RebuildPartitionCellRules, BuildPartitionCellRules,
    ApplyPartitionCellRules, PartitionCellEnergies, CellEnergies and PotentialDensity of a
    potential alone; the unit cases hold their references in a test header, made of the
    rules' build loop with a sink that keeps every element and its per-element energies.
  - THE EDGE STAGE'S COMMON SUBDIVISION CHEAPER ON THE ROOT, AND THE STORE READ'S LINE
    READS ITS BLOCKS APART: a subdivision's incidences are placed by their lower nodes and
    sorted node by node, its split edges' sub-edges are merged into the others instead of
    sorting all of them again, and the first subdivision searches the edges by their lower
    nodes in the Morton order of the nodes, so that searches one after another meet the same
    cells of the k-d tree. Each edge's split nodes and the sorted incidences are those of
    before: no output changes. On a full chip's boundary at 4 processes the edge stage
    takes 20.9 s where it took 24.3 to 24.9 s. The store read's line also
    prints the slowest process's seconds in its own block of entry files with that process,
    the median block's seconds, the most file operations of one process and the root's own
    parse and checks of the entries.
  - A LONG CHAIN'S STATIONS READ IN PIECES OVER THE PROCESSES: the device stage's station
    curvature reads a chain that holds more than a fair share of all the stations (their
    count over the processes) in pieces of consecutive stations, each with the chain's
    reading, as many as the share asks, each piece's item held like any other item of the
    spread (one call at a time); a chain whose section density has a weight of 2^960
    or more in magnitude is read whole. A chain's reading answers each point from that point
    alone, so the stations' kR and kap are those of before: no output changes. Where the
    processes outnumber a long chain's share, the stage no longer waits for that chain's
    whole reading on one process. A line of the stage tells the chains cut, the items and
    the calls, and how many times every chain was read again one by one after a call that
    did not complete.
  - THE 3D LOOKUP'S FINDER NUMBERS READ OVER THE PROCESSES: with more than one process the
    3D owners' finder numbers (each reading's probe and grid distances) are computed on the
    processes other than the root, in batches of at most 64 MiB of problems or of their
    finders, from each owner's problem sent by its bits; the root keeps the checks, the
    bucket search, the admission and every exact test. The same routine on the same numbers
    gives the same finders, so no output changes; where a batch cannot be read the root
    computes it as before. The wiring's 3D lookup line counts the owners and readings whose
    finders were read on other processes.
  - THE LAST FIELD BATCH OF A MAXWELL RUN ON A CLEAN BASE, AND THE PREPARED WALLS RELEASED
    WITH THEIR STAGE (identification v2's route alone): before a driven or eigenmode run's
    last batch of fields is served, and before an electrostatic run's serving, the driver
    releases the error estimator (its operators, their vectors and the projector's solver);
    the error indicators are kept. A batch that fills at the run's last field is served
    after that field's error indicator instead of before. The stored models' prepared 3D
    walls are released right after that stage's give-back of memory, before the section
    pass, instead of at the batch's end. No output changes; a run without the route runs as
    before.
  - THE DEVICE STAGE'S CLAIM SWEEP READ OVER THE PROCESSES: with more than one process the
    claim sweep's own rows (a chain's own segment's presence along each row, every change
    bisected) are read on the processes other than the root, a chain's rows in pieces of
    at most a fair share with its kept polyline. The same routine on the same numbers gives
    the same cuts, so no output changes; a call that cannot be read is read on the root as
    before. The device stage's units line counts the own rows and those read on other
    processes.
  - THE SURFACE CELLS CUT HELD SMALLER ON EVERY PROCESS BUT THE ROOT, WITH EVERY OUTPUT
    UNCHANGED (identification v2): a process other than the root keeps of the owner
    geometry's segments only those its later queries read (the segments its candidate grid
    names and its device cut's, with every other segment of their owners), in their order,
    where every process held the whole list; each device piece records its segment's
    number in the whole list as before. The cut's samples, frames, roots and offsets are
    held at their own size and released once the last ledger that reads them is formed.
    Two log lines print a process's bytes of each holder of the cut and of the cells'
    ledgers: the least, the most and the sum over the processes.
  - A LIBRARY BUILD'S JOBS SIZED BY THE MEASURED LEG (the surface-response library's builders,
    `examples/surface_response_library/devcut/`; examples only): the build list's `est_min`
    (column 10), by which the run harness fills a job, can be the legs' median, `FILL_LAW` (k_s N^p,
    a scale and a power of the leg's unknowns, fitted on the 4,371 legs of the ended library
    build by the new `devcut.leglaw`), given to 0.01 min, instead of the upper law (4.3 times the
    measured leg), under the plan step's new option `--fill` (and `prepare --fill`), OFF BY
    DEFAULT: the default list is the upper minutes, byte for byte as before. Asked, the fill is
    written only where the legs' solver, recipe and node class are those `FILL_LAW` names (it was
    measured on STRUMPACK, p10b-recipe-14, r8g.48xlarge at 192 ranks), else the upper minutes; the
    plan step's line and `prepare.json` (`est_min`) say which and why in one line (`FILL: ...` or
    `UPPER: <why>`). It is for a run harness whose re-make of a cut leg is limited by the leg's
    own limit. `limit_min` (column 4) keeps the upper law's value. Re-planned by the harness's
    own rule on that build's measured walls the fill makes 466 jobs where 1,127 ran, none past
    its limit. A build's records hold the value in `plan_row.legs[].list_est_min` and `est_min` (a
    planning number; in no key or recorded hash); MUMPS has no fill.
  - THE BUILDERS' MESH WORKER COMPILED ONCE (examples only): the window mesher's pinned project
    `examples/cpw3d_surface/window_validation` is the package `DevcutMeshWorker` (the builders'
    `devcut/mesher.jl` and the meshers it includes, precompiled with a workload on a synthetic
    cut; the pinned Manifest unchanged), and each model's worker process starts from its
    compiled code (`devcut/mesher_image.jl`) instead of compiling the mesher afresh: the same
    sources, Julia, Gmsh and target, nothing carried between models. The worker names each file
    of its image with its sha256; `devcut.mesh` refuses an image whose file differs from the
    disk's (MESHER-IMAGE-STALE). `mesher.jl` still runs as a script (its jobs are `run_job`, its
    loop `serve`). The image is built once an extract (README, about 250 s, 41 MB).
  - A PLAN PREPARED ON ANOTHER HOST, AND THE CHECK SAMPLE'S FRONT NAMED (the surface-response
    library's builders; examples only; no byte of a plan, a samples file or a model that builds
    today changes): `prepare --device-root DIR` finds each set's device as DIR/<the file name
    samples.json records>, bound by the sha256 samples.json records (the recorded path is not
    read; without the option the recorded path as before, so old plans load unchanged). A
    check-sampled model whose second build's own check level decided its one join way
    (build.json `front_decided_by`) and whose every differing mesh is of a level that way joined
    again (`joined_by_front`) is refused `CHECK-SAMPLE-FRONT`, a stated limit (its first build
    is planned, the check is not made; its check-sample record's cause is that word), where
    `CHECK-SAMPLE-MESH` was written; every other difference stays `CHECK-SAMPLE-MESH`. The
    guide's stated limits: the far cure's G1 limit in three forms (5 models of a two-chip plan
    of 2,125, 0.0167 % of its weight) and a note on owners answered GROUP-UNMAPPED at narrow
    crossings (no cure in this recipe).

  - THE MATCHING'S METAL QUERY BY LAYER, AND THE MESH FILE READ ONCE A PASS: the box query
    of the metal near a piece (the station lists, the split, the preflight) visits, for each
    layer it names, a tree of that layer's metal triangles instead of the tree of every kept
    triangle; the same triangles are kept in the same order, so no output changes. The
    preflight records the mesh file's sha256 that the device stage read in the same pass
    instead of reading the whole file again; the recorded value is unchanged. A new line
    names the matching's parts on the root with their seconds (the mesh file's hash, the
    station check and the pass's dump among them) and what lies outside every stage.

#### Bug Fixes

  - A STORED BUILD THAT CHANGED UNDER A RUN (identification v2): never served from bytes that
    were not checked, never a stop after the solve. Each read of a stored archive (a
    candidate's contacts at the lookup, a 3D build's full read at the stored models' stage, a
    section's at the section pass) hashes the bytes it parses, read once, against the sha256
    its entry.json pins, before any other check: a mismatch, or an archive that cannot be
    read, refuses the build (NPZ-SHA); the developer option that alone asked for that check
    is removed. A 3D build's entry.json read at the serving is compared with the pin the
    store read checked right after the read, before any parse (JSON-SHA, as where it cannot
    be read, the serving cannot read the index or the index no longer lists it). A build so
    refused serves nothing: its placements go to their next candidate or raw by a word of
    their own in every table, the refusing check's name (JSON-SHA or NPZ-SHA; STAMP keeps its
    meaning alone), its section pieces likewise; the stage's line counts such builds
    by each check's name (the holds summed over the processes, the distinct builds, the
    unreadable, the first by name) after the words THE LIBRARY CHANGED, and a warning says it
    once a stage; the lookup's line says its own refusals (none of it for an unchanged
    library). The served builds' records (MA's numbers, the stored entry's list and key; 3D
    builds and sections alike) come from the store read's checked entries on the root (about
    6.7 MB for 2,121 3D builds and 22,545 sections), no index and no file read for them after
    the solve: an entry.json re-made, or the index removed, while the stage holds the builds
    no longer stops the run after its solve, and the records are the unchanged run's. Every
    output is unchanged for a library that does not change; the records' stage line counts
    the builds answered from the checked entries. A run takes t, R and a Maxwell run's metal
    thickness from the process the load read (the root's one read of the index, broadcast;
    an index that cannot be read or parsed there stops the run by name before the solve),
    never from the index read again: a Maxwell run no longer re-reads the index a batch.

  - A STOP ONE PROCESS RAISES IN THE SECTION PASS'S WALK (identification v2) ended a run
    with that process's words alone (the job's end; under the unit harness it left the
    others waiting): a stop in a step that a process makes on its own before the values'
    exchange (its items, a flood, a piece's values) is now carried to just after that
    exchange, the process still taking its part in every collective step; a stop after it,
    in the stations' assembly, is carried in the same form. The serving then stops every
    process by name ("the sections at their stations: ...") before the section hook reads
    a value. An exception raised inside one of the walk's own collective steps is not
    carried: it leaves as before and ends the job. Every output is unchanged.

  - THE CUT'S CURE AT A JOINT (the far recipe `p10b-recipe-13` / `-14`, its definition amended:
    every owned end inside a metal curve is a station, but an end whose station would fold the
    band's first row at its curve's end point is recorded unmatched): an owned stretch's end at
    s <= r / tan(w / 2) from an end point of its metal curve (w the narrower of the curve's two
    side wedges there whose neighbouring curve is metal; r the first row of the attempt the
    level is made from, so that an end has one answer at every level of a model: a finer level
    of the junction-gap class, whose vertex ladder is not held, reads it from the mesh job's
    19th token, written only there) makes no
    station (`far_law.jl` `cure_cuts`): the band's quad there would not be strictly convex and
    the band mesher refused the model (NO-MESH), at 90-degree vertices and at joints of a few
    degrees that are no ladder vertex alike. The end is listed in the thick mesh's
    `band.cure.unmatched_ends`, so in `build.json` `far.cure`, with its `vertex`, its
    `distance_um` from it and `fold_bound_um`; `unmatched` counts it; `far.cure.at_vertex`
    lists each such end once. The vertex ladder keeps
    its first rung at 2 r / tan(phi / 2) or more (phi <= w), so no station of a mesh the recipe
    made before lies inside the bound: every model the recipe built builds to the same bytes and
    the recipe names do not move. A STATED LIMIT, in two forms: an end just outside the bound
    (1.0006 times it, beside a 90-degree end point), where the band's first-row quad is nearly a
    triangle, or an end a fraction of a nanometre beside a ladder rung, leaves an element the
    quality gate G1 refuses (in a two-chip plan of 2,125 models: 3 of the first 1,850, two of the
    first form and one of the second, 0.015 % of the plan's weight); such a model stays NOT-BUILT
    by name.

  - THE POINT LOCATOR'S STOPS ON EVERY RANK: a search that throws on one rank while
    answering, and a contour point of the old route that no rank located, now stop every
    rank with the same words (the domain-boundary exclusion's notch section hung at 4 and 8
    ranks: some ranks stopped while the others waited in the exchange).

  - A configuration with `"SynthesisAnchor"` on a lumped port of an adaptive driven sweep with
    circuit synthesis and a self-consistent `"SurfaceResponseCorrection"` (`"CorrectionMode"`
    `"SelfConsistent"` or `"Both"`, a parked developer option) is refused at load, naming the
    port: upstream's anchor modes (#1157) reach the raw reduced model only. With
    `"PostprocessOnly"` (the default) or without the correction, the run is unchanged. The
    corrected eigenproblem of a self-consistent run takes the `"MinQ"` search limit (#1205)
    of the raw solve too. No key, no schema change.

  - The four tables that the surface response library's builders turn into the stored
    arrays of a library entry, `surface-response-matrix.csv`, `domain-response-matrix.csv`,
    `cell-response-matrix.csv` and `cell-volume.csv`, write every float column with 17
    significant digits (`kRoundTripFloatPrecision` in `palace/models/responsetables.hpp`), so
    that each value reads back as the double Palace computed. At the former 13 digits the
    rounding alone could exceed the bar of an entry's stored energy check when the check
    drive's energy cancels strongly. The integer columns, column names and order, and row
    order are unchanged; no other table changes.

  - Fixed the libCEED element restrictions of H(curl) spaces of order 2 and higher on meshes
    with pyramids, which left out the DOF transformation of the pyramids' triangular faces.
    Every libCEED operator with such a space was wrong there: the system operators of
    eigenmode, driven, transient and magnetostatic simulations, the discrete gradient and
    curl used in postprocessing (the electric field of electrostatic simulations and every
    surface and interface quantity computed from it), and the p-multigrid prolongation.
    Meshes of tetrahedra, prisms and hexahedra are not affected.
  - The per-type portion tables and the loop-fit tables of the Maxwell correction write
    their header with their first rows whatever print that is (a table first written at a
    later mode or frequency, such as the conductor-consistency table, was appended without
    a header).

  - `Mpi::BroadcastLarge` now bounds every single `MPI_Bcast` it issues IN BYTES, by the
    compile-time constant `mpi::BROADCAST_LARGE_CHUNK_BYTES` = 2^28 bytes (the element count
    per call = that / `sizeof(T)`, at least 1; an explicit chunk is capped at it), instead of
    INT_MAX elements. On Open MPI 5.0.8 + libfabric-aws 2.6.0 the broadcast of the mesh's
    serialized text in chunks of up to INT_MAX `MPI_CHAR` elements (~2^31 bytes) segfaults in
    the transport (one broadcast of 2^28 `MPI_DOUBLE` elements = 2^31 bytes passes; the
    failing size is not located), so the restart from a nonconforming mesh whose serialized
    text exceeds 2^31 bytes crashed in the mesh distribution
    (OI-NC-LOAD-BYTESTRING-ABOVE-2GIB-SEGFAULT). Results are bitwise unchanged (the same
    bytes are delivered in the same order).
  - The conductor-consistency gate of the surface-response correction no longer aborts
    ("excluded patch ... without a raw claim record") on the Maxwell path at more than one
    rank when an excluded patch is held by a rank other than its raw claim's owner (the
    applied position vs the placed index; a regression of the round-1 memory fix): the
    excluded patches are gathered and each owner serves its raw claims (lane fix-gate-claim;
    decision 1533; results bitwise for every run that completed before).
  - The Maxwell surface-response patch-energy CSV no longer rebuilds a response's per-patch
    maximum loop residuals for every row on the root (rows x loop records: a chip-scale
    eigenmode postprocessing stalled there, OI-PATCH-ENERGY-CSV-QUADRATIC-ROOT-WRITER), and
    the conductor-consistency gate no longer scans the whole patch table per excluded patch;
    both are indexed once (decision 1544; the same bytes are written).
  - The surface-response construction holds less replicated data per rank at its setup
    peak (lane setupmem-impl, decision 1546): a rank other than the root builds the model
    matrices only of the models its own patches reference, after the placement (the root
    still builds every model: the records and the log are unchanged), and the placement
    moves the configured patch list instead of copying it (the original values of the
    fields it writes are kept in a side table for the readers of the original list);
    two log-only memory-census instants are added inside the patch build. Results are
    bitwise unchanged (the same functions of the same inputs; only where the originals
    are read from changes). A model-matrix failure on some ranks only (the root, or a
    referencing rank) is exchanged after the model loop and after the referenced build,
    so that every rank fails instead of waiting in the next collective (decision 1553),
    and a placement that throws leaves the shared AMR geometry's patch list as a completed
    placement does (decision 1554).

  - Fixed the stored energies of lumped capacitors and inductors in transient simulations,
    `E_cap` and `E_ind` in `domain-E.csv`, which were always zero. The inductor energy uses
    the flux linkage of each inductive lumped port, integrated in time together with the
    fields. With capacitive lumped ports, the transient interface participation ratios in
    `surface-Q.csv` now include `E_cap` in their normalization, as in the frequency domain.
    [PR 1367](https://github.com/awslabs/palace/pull/1367).
  - Fixed the current of the voltage-current impedance `Z_VI` (and so `L_VI` and `C_VI`) of
    boundary mode simulations in magnetic materials: the current is now the line integral of
    the in-plane magnetic field `H_t = μ⁻¹ B_t`, instead of `B_t`, which was only correct
    for `μ_r = 1`: for a CPW on a substrate with `μ_r = 2`, `Z_VI` was 28% lower than
    `Z_PV`. `H_t` is projected onto the edge elements with the mean of the values of the
    elements sharing each edge, so `Z_VI` also changes slightly for `μ_r = 1`.
    [PR 1374](https://github.com/awslabs/palace/pull/1374).
  - Fixed the exact wave port mode solves in the online sweep of adaptive driven
    simulations with circuit synthesis (`"AdaptiveCircuitSynthesis"`), which used the
    tolerances of the synthesis, 1e-11 for the eigenvalue solve and 1e-12 for its linear
    solves, instead of the configured `"EigenTol"` and `"KSPTol"` of the ports.
    [PR 1384](https://github.com/awslabs/palace/pull/1384).
  - Fixed the circuit synthesis (`"AdaptiveCircuitSynthesis"`) with wave ports on
    nonconforming meshes, for example after adaptive mesh refinement. The port modes in the
    synthesized circuit were wrong, and so were `Y_ref` and `Z_ref` in
    `rom-port-reference.csv`, and the circuit reduced to its ports did not reproduce the
    S-parameters of the simulation. `port-S.csv` and `rom-coupled-S.csv` were not affected.
    [PR 1416](https://github.com/awslabs/palace/pull/1416).
  - Fixed coordinate-path line integrals (wave port `"VoltagePath"`, and the `"VoltagePath"`
    and `"CurrentPath"` of `config["Boundaries"]["Postprocessing"]["Impedance"]` and
    `["Voltage"]`) which aborted with "LineIntegrator failed to locate a quadrature point in
    its element!" when a path passes within round-off of a mesh vertex. The elements around
    the vertex then compute crossing parameters which differ by round-off, and a quadrature
    point of the resulting sliver sub-interval can lie just outside the element it is
    assigned to. Such a point is now accepted when the element maps its projection to within
    the tolerance with which the sub-interval is assigned to the element, also on meshes
    refined towards the vertex. [PR 1386](https://github.com/awslabs/palace/pull/1386).
  - Fixed wrong results of the x86 containers, for example of adaptive driven sweeps with a
    frequency-dependent PML: the containers are built with GCC 16, which Spack builds,
    instead of GCC 15.2, which miscompiles complex arithmetic for x86 targets with FMA
    ([GCC PR 124802](https://gcc.gnu.org/PR124802)), and the Spack package conflicts with
    GCC 15.0 to 15.2 and the GCC 16.0 snapshots on x86.
    [PR 1349](https://github.com/awslabs/palace/pull/1349).
  - Fixed adaptive frequency sweeps which aborted with "Minimal rational interpolation sample
    in the span of the previous ones". Near high-Q resonances, where the samples are
    dominated by the same few modes, the state of a new sample can be in the span of those
    of the previous samples to round-off: such a sample is now a support point of the
    interpolation which selects the samples, but adds no direction to it, as before 0.20.0.
    [PR 1360](https://github.com/awslabs/palace/pull/1360).
  - Fixed the eigenvectors of eigenmode simulations with loss tangents which vary between
    materials or directions, or with a lumped port or impedance boundary which has only a
    capacitance: the divergence-free projection of the eigenvalue solve removed part of
    them. This changed the energies (by 16% for a domain of a test cavity with a capacitive
    lumped port), the errors in `eig.csv` and its `Im{f}` and `Q` from the energy balance,
    and kept `"NonlinearType": "SLP"` from converging; the eigenvalues were right.
    [PR 1340](https://github.com/awslabs/palace/pull/1340).
  - Fixed the eigenmodes of simulations with a conductivity in a material: the
    divergence-free projection of the eigenvalue solve changed them, for example by a
    relative 8e-4 in the frequency and 5.5e-3 in `Q` for a cavity half filled with
    σ = 0.2 ωε, and it is now disabled with a conductivity, as `"DivFreeTol"` documents.
    SchemaVer 6-7-2
    [PR 1340](https://github.com/awslabs/palace/pull/1340).
  - Added a STRUMPACK patch for
    [pghysels/STRUMPACK#180](https://github.com/pghysels/STRUMPACK/pull/180): the
    distributed STRUMPACK solver crashed in its reordering for matrices with 2³¹ or more
    nonzeros. [PR 1356](https://github.com/awslabs/palace/pull/1356).
  - Fixed the abort `Column abs_P1_0_0_TM_exc1 not found in table` of driven simulations
    whose Floquet port excitation has a circular `"IncidentPolarization"` (`"RHC"` or
    `"LHC"`). [PR 1351](https://github.com/awslabs/palace/pull/1351).
  - Fixed the handedness of circular Floquet port polarizations at normal incidence on a
    port whose outward normal points along a negative coordinate axis: its `"RHC"`
    excitation was left-handed, and its outputs were labeled with the opposite handedness,
    so that vacuum turned an RHC wave into an LHC one between two ports. Linear TE/TM
    results do not change. [PR 1351](https://github.com/awslabs/palace/pull/1351).
  - Fixed the circular Floquet port excitation at oblique incidence θ, which was elliptical
    with an axial ratio of 1/cos θ: its TE and TM parts had the same tangential field, not
    the same power. Through vacuum at 45°, 2.9% of its power (-15.4 dB) came out with the
    opposite handedness. [PR 1351](https://github.com/awslabs/palace/pull/1351).
  - Fixed the S-parameters of Floquet ports in `port-floquet-S.csv` for the excitation of a
    wave port with a nonzero `"Offset"`, which lacked the de-embedding factor
    exp(i kₙ d) of the excited wave port: their phase was off by kₙ d, and for a lossy wave
    port their magnitude too.
    [PR 1289](https://github.com/awslabs/palace/pull/1289).

  - Fixed the abort "Incident Floquet mode is evanescent or not found!" when measuring the
    S-parameters of a Floquet port which is not excited and whose specular (0,0) order is
    below cutoff, for example in total internal reflection. Such a port only terminates the
    model and needs no incident wave: it reports the orders which carry power, if any.
    [PR 1289](https://github.com/awslabs/palace/pull/1289).

  - Fixed the evanescent orders of Floquet ports next to a material with gain, for example a
    `"PoleResidue"` fit which is not exactly passive: they grew away from the port instead of
    decaying, so that the smallest gain changed the S-parameters.
    [PR 1424](https://github.com/awslabs/palace/pull/1424).
  - With a Floquet wave vector and `Solver.Linear.PCMatShifted`, the preconditioner matrix
    is now unsymmetric for the sparse direct solvers, which were told that it is symmetric
    positive definite: with MUMPS, the linear solver did not converge and gave wrong
    S-parameters. [PR 1048](https://github.com/awslabs/palace/pull/1048).

  - Fixed the resolved configuration `<input>_resolved.json`, which left out the default
    `"TwoSided": false` of `Boundaries.Superconductor` entries. The schema no longer gives
    their `PenetrationDepth`, `Thickness` and `KineticInductance` a default of 0.0, which
    only meant that the form is not used. SchemaVer 6-1-1
    [PR 1293](https://github.com/awslabs/palace/pull/1293).

  - `--dry-run` with more than one process no longer hangs when the configuration file
    fails the schema validation. [PR 1260](https://github.com/awslabs/palace/pull/1260).

  - *Palace* runs with more MPI processes than the mesh has elements, with MFEM patches for
    [mfem/mfem#5436](https://github.com/mfem/mfem/pull/5436) and
    [mfem/mfem#5791](https://github.com/mfem/mfem/pull/5791); the ARPACK eigenvalue solver
    still needs unknowns on every process.
    [PR 1276](https://github.com/awslabs/palace/pull/1276).
  - Fixed the marking of tetrahedra for conformal refinement, which could differ between the
    processes from 3 processes on and leave a mesh that was not conforming across them. The
    MFEM patch of [mfem/mfem#3847](https://github.com/mfem/mfem/pull/3847) is replaced by
    [mfem/mfem#5761](https://github.com/mfem/mfem/pull/5761), its commits with their fixes:
    in one build, refining the same elements gives the same mesh, curved or not, for any
    partition (unless `"ReorientTetMesh"` is set). Refined meshes can differ from before:
    conformal AMR in 2D and 3D, nonconformal AMR of tetrahedra (children follow the new
    vertex orders), uniform refinement of tetrahedra with tied diagonals. At exact ties of
    edge lengths, the marks, and so an adapted mesh, can differ between compilers.
    [PR 1232](https://github.com/awslabs/palace/pull/1232).
  - Writing ParaView or MFEM grid function output now restores the mesh coordinates exactly,
    rather than scaling them back by the inverse of the length unit, which changed them by
    round-off. With the exact marking above, that change could alter the next conformal
    rebalance, and so the adapted mesh.
    [PR 1232](https://github.com/awslabs/palace/pull/1232).
  - Added an MFEM patch for [mfem/mfem#5754](https://github.com/mfem/mfem/pull/5754): a
    prerequisite of the conformal rebalance of PR 1254; no other Palace path needs it.
    [PR 1232](https://github.com/awslabs/palace/pull/1232).
  - Fixed the partial assembly of nonsymmetric square operators (Floquet periodic boundary
    conditions, nonsymmetric material tensors), whose transpose was taken equal to the
    operator itself: the transposes are now assembled from the transposed integrators.
    [PR 1212](https://github.com/awslabs/palace/pull/1212).
  - Fixed the quasi-Newton refinement of the `"Hybrid"` nonlinear eigenvalue solver
    returning unconverged eigenpairs when eigenvectors of distinct eigenvalues are linearly
    dependent, and modes farther from the target than those of its other guesses: once
    `"N"` modes are found, each guess left nearer the target is refined once, at some extra
    cost, and all those found of a degenerate last mode are returned. An attempt which
    stalls now ends early, `"MaxRestart"` also bounds the convergences of a guess below the
    target, and a `"PreconditionerLag"` of `0` is taken as `1`. SchemaVer 6-6-1
    [PR 1299](https://github.com/awslabs/palace/pull/1299).
  - Fixed the reference admittance `Y_ref` of wave ports in `rom-port-reference.csv`, which
    depended on round-off and on the basis: the ports of a symmetric line differed by up to
    about 130%. It is now the admittance of the port's load at its terminal with the other
    basis vectors held at zero, so that `|Y_ref| = 1/Z_0` at the center of the band; for
    hybrid modes, it can be several times its value in version 0.19.0.
    [PR 1217](https://github.com/awslabs/palace/pull/1217).
  - `"BoundaryMode"` simulations and wave port modes apply the second-order absorbing
    boundary condition (`"Absorbing"` with `"Order": 2`) on the edges of the cross-section,
    and wave ports its term along these edges, which changes their results (in a guide with
    absorbing sides, |S11| goes from −37 to −79 dB). Modes on non-passive edges warn.
    [PR 1298](https://github.com/awslabs/palace/pull/1298).
  - Fixed the boundary-mode `Sn` output for materials whose out-of-plane permeability
    differs from the in-plane one: the in-plane magnetic field of the mode was computed with
    the out-of-plane inverse permeability, so that `Sn` did not integrate to the mode power.
    [PR 1298](https://github.com/awslabs/palace/pull/1298).
  - Fixed the modes of `"BoundaryMode"` simulations and wave ports with an anisotropic
    permeability, which changes their results: for μ = diag(μx, μy, μz), the mode with E
    along y had the kₙ of μy instead of μx (TM01 of `cylinder_driven_wave_tm_aniso` goes
    from 75.2 to 90.19 1/m, against 90.22). A μ tilted from the normal now warns.
    [PR 1298](https://github.com/awslabs/palace/pull/1298).
  - Fixed the domain energies of boundary mode simulations, which omitted the out-of-plane
    electric field and the in-plane magnetic flux density: the magnetic energy of a
    quasi-TEM mode was nearly zero, and the electric energy of a mode with a longitudinal
    field was incomplete (a TM mode of a hollow guide lost 36% to 41% of it).
    [PR 1308](https://github.com/awslabs/palace/pull/1308).
  - Fixed the surface impedance of finite conductivity boundaries with a thickness of more
    than about 700 skin depths, which was NaN and aborted the solve.
    [PR 1309](https://github.com/awslabs/palace/pull/1309).
  - Added an MFEM patch for [mfem/mfem#5817](https://github.com/mfem/mfem/pull/5817): on
    nonconforming meshes with prisms, some edges inside refined faces were not constrained
    in parallel, so the number of unknowns depended on the partition, and the multigrid
    preconditioner could diverge and give spurious eigenmodes, for example on prism layers
    refined with `config["Model"]["Refinement"]["Boxes"]`.
    [PR 1352](https://github.com/awslabs/palace/pull/1352).
  - Fixed `"BoundaryMode"` simulations aborting with "Error indicator size does not match
    the number of local mesh elements!" when none of the requested modes is propagating,
    for example below cutoff (a regression of PR 1048, not in version 0.20.0).
    [PR 1355](https://github.com/awslabs/palace/pull/1355).
  - Fixed the sign of `"Absorbing"` boundaries next to a material with a frequency-dependent
    permittivity in eigenmode simulations: for some damped modes at a frequency where
    Re{ε} < 0, for example below the plasma frequency of a `"Drude"` material, the boundary
    condition was that of a growing instead of a decaying wave. In driven simulations, it
    was for a permittivity with gain where Re{ε} < 0.
    [PR 1371](https://github.com/awslabs/palace/pull/1371).
  - Improved the convergence of the `"Hybrid"` nonlinear eigenvalue solver, most of all for
    modes with strong damping: it took many iterations, stalled, or converged to a mode
    farther from the target, and the eigenvectors of a degenerate mode could be nearly
    parallel.
    [PR 1371](https://github.com/awslabs/palace/pull/1371).
  - Fixed the PML quadrature unit test hanging on 3 or more MPI processes.
    [PR 1366](https://github.com/awslabs/palace/pull/1366).
  - Fixed two unit tests that failed on some numbers of MPI processes because they checked
    the values of each process: the boundary mode `Sn` test and the libCEED diagonal check.
    [PR 1369](https://github.com/awslabs/palace/pull/1369).
  - Fixed the phase normalization of eigenmodes, wave port modes, and quasi-Newton initial
    guesses, which gave `NaN` for a vector with exactly zero mean, and a size assertion of
    the quasi-Newton refinement which failed in Debug builds. A quasi-Newton attempt now
    ends when its residual is not finite.
    [PR 1375](https://github.com/awslabs/palace/pull/1375).
  - Fixed ARPACK wave port mode solves aborting when a process has port elements but owns
    none of their unknowns, which can happen with `"Order": 1`
    ([#1317](https://github.com/awslabs/palace/issues/1317)).
    [PR 1382](https://github.com/awslabs/palace/pull/1382).
  - Fixed wave ports, lumped ports, surface currents, and current dipoles with a Floquet
    wave vector (`Boundaries.Periodic.FloquetWaveVector`) in driven and eigenmode
    simulations. They were applied to the periodic envelope of the field without the Floquet
    phase, so that ports lost power and phases between ports and sources were wrong.
    [PR 1415](https://github.com/awslabs/palace/pull/1415).
  - Fixed far-field extraction with a Floquet wave vector
    (`Boundaries.Periodic.FloquetWaveVector`): the Stratton-Chu integral took the periodic
    envelopes of the fields, without their Floquet phase.
    [PR 1295](https://github.com/awslabs/palace/pull/1295).
  - Fixed the COMSOL mesh reader (`.mphbin`, `.mphtxt`) for files whose counts or indices do
    not match their data, and for truncated binary files, which could crash *Palace* or give
    a wrong mesh. They are now rejected with an error.
    [PR 1409](https://github.com/awslabs/palace/pull/1409).
  - Fixed `config["Solver"]["Linear"]["DropSmallEntries"]` on GPUs, where the sparse direct
    solver got a corrupted matrix. With cuDSS, the simulation crashed in the factorization.
    [PR 1333](https://github.com/awslabs/palace/pull/1333).

#### Documentation

  - Added the microstrip patch antenna example and a PML section to the dipole antenna
    example, and described the PML in the boundary conditions guide.
    [PR 1048](https://github.com/awslabs/palace/pull/1048).
  - Added the superconducting line example, which reproduces the propagation of
    picosecond pulses on a Nb microstrip with the Mattis-Bardeen conductivity of the films,
    meshed or as surface impedance boundaries.
    [PR 1309](https://github.com/awslabs/palace/pull/1309).
  - Documented that the unit voltage of electrostatic terminals and the unit current of
    magnetostatic sources are units of the non-dimensional unit system, about 19.41 V and
    51.5 mA (written to `terminal-V.csv` and `terminal-I.csv`), that the energies and fields
    of each terminal or source are those of this voltage or current, that the unit of the
    `"FluxAmounts"` of flux loops depends on the characteristic length, and that a 2D model
    is a slab whose depth is the characteristic length.
    [PR 1313](https://github.com/awslabs/palace/pull/1313).
  - Added magnetostatic and driven sections, with convergence figures and data, to the
    numerical verification page, and generalized the MMS data and plot scripts
    (`docs/generate_mms_data.jl`, `docs/generate_mms_plots.jl`) to every MMS problem.
    [PR 1361](https://github.com/awslabs/palace/pull/1361).

#### Build system

  - The superbuild and CMake warn about the C, C++, and Fortran compilers with
    [GCC PR 124802](https://gcc.gnu.org/PR124802), which miscompiles complex arithmetic for
    x86 targets with FMA, such as `-march=x86-64-v3` (the default of the amd64v3 compiler
    packages of Ubuntu 26.04) or `-march=native`: GCC 15.1 and 15.2, and the development
    snapshots before the fix, when the flags enable vectorization and
    `-ffp-contract=fast`. Unless cross-compiling, they run a test of the bug, which sees a
    fix that a distribution backported. Use GCC 14, or 15.3 and later, or compile with
    `-ffp-contract=off`. The LAPACK of the amd64v3 packages of Ubuntu 26.04, compiled with
    GCC 15.2, has the bug too (in `zlaqr5`), whatever compiles Palace.
    [PR 1346](https://github.com/awslabs/palace/pull/1346).
  - The required `build-test-arm64-gcc` job of pull requests also runs the unit tests on
    MFEM's debug device, on 1 and 2 processes (the `debug` label of the installed tests),
    which fails on a host access to data whose valid copy is on the device. They ran only
    in the long tests, after the merge.
    [PR 1337](https://github.com/awslabs/palace/pull/1337).
  - Concurrent runs of the tests no longer overwrite or delete each other's temporary
    files, which made them fail or hang, or register fewer installed tests. Without
    `--regression-run-dir`, each run of `palace-unit-tests` stages its regression cases in
    a new temporary directory, which keeps only the stages of failing cases.
    [PR 1307](https://github.com/awslabs/palace/pull/1307).
  - The superbuild builds the versions of hypre (v3.2.1), MUMPS (5.9.2), PETSc (v3.26.2),
    and SLEPc (v3.26.1) that the Spack build uses with the updated spack-packages pin.
    [PR 1274](https://github.com/awslabs/palace/pull/1274),
    [PR 1343](https://github.com/awslabs/palace/pull/1343).
  - Fixed the LIBXSMM build on macOS with `SDKROOT` set, with
    [libxsmm/libxsmm#1116](https://github.com/libxsmm/libxsmm/pull/1116).
    [PR 1249](https://github.com/awslabs/palace/pull/1249).
  - The superbuild applies STRUMPACK's patches again, and rebuilds it, when the content
    of a patch file changes; before, only a change of the list of patches did.
  - The superbuild compiles fmt at C++20, the standard Palace is built at; it used the
    compiler's default (C++17 on GCC 14). fmt's big-integer type has another layout under
    the two standards, and the linker could pair libfmt's code with an inline fmt function
    compiled in a Palace object: the 18th significant digit of a floating-point value
    written with 18 or more digits (`{:.17e}`) followed stray stack bytes and could differ
    between runs (by one unit; the value read back was the same).
  - Fixed the hypre build with CUDA 13.5, with
    [hypre-space/hypre#1650](https://github.com/hypre-space/hypre/pull/1650).
    [PR 1362](https://github.com/awslabs/palace/pull/1362).
  - Added long regression cases on the 17-transmon processor of the DemoQPU17 example of
    DeviceLayout.jl: `qpu17_driven_uniform`, `qpu17_driven_synth` (adaptive sweep with
    circuit synthesis), and `qpu17_eigenmode`. Their mesh is gzip-compressed, so they are
    skipped when MFEM is built without zlib.
    [PR 1342](https://github.com/awslabs/palace/pull/1342).
  - The Spack package builds MFEM with exceptions, which the unit tests need, when it
    builds the tests (`--test root`), without `^mfem+exceptions`.
    [PR 1383](https://github.com/awslabs/palace/pull/1383).
  - The Spack package does not build the unit tests with Catch2 3.16.1 and later, which pass
    the extra arguments of `catch_discover_tests` to the test as one
    ([catchorg/Catch2#3239](https://github.com/catchorg/Catch2/issues/3239)), so that the
    unit tests on MFEM's debug device and on GPUs failed.
    [PR 1383](https://github.com/awslabs/palace/pull/1383).
  - *Palace* now requires PT-Scotch, which the superbuild builds and the Spack package takes
    as `scotch+mpi`. [PR 1130](https://github.com/awslabs/palace/pull/1130).

## [0.20.0] - 2026-11-23

#### New Features

  - Magnetostatic simulations now model domains with a `LondonDepth`: the London term is
    added to the curl-curl operator and the kinetic energy of the supercurrent to the
    extracted inductance, so conductors of any thickness and width can be modeled as
    volumes. SchemaVer 4-4-1
    [PR 1111](https://github.com/awslabs/palace/pull/1111).
  - `validate-config` accepts several configuration files and validates them in one Julia
    session.
    [PR 1180](https://github.com/awslabs/palace/pull/1180).
  - Added `Boundaries.LumpedPort[].ExcitationAmplitude` and `ExcitationPhase` (degrees),
    a complex weight a = A e^{iφ} on the unit-power incident wave of each lumped port, so
    ports sharing an `Excitation` index can be driven with different amplitudes and phases.
    S-parameters of single-port excitations are normalized by the weight; with a phase that
    is not a multiple of 180 degrees `port-V.csv` and `port-I.csv` report the real and
    imaginary parts of the incident voltage and current. A phase that is not a multiple of
    180 degrees is an error for transient simulations. SchemaVer 4-3-0
    [PR 1169](https://github.com/awslabs/palace/pull/1169).
  - Added scalar frequency-dependent `Permittivity` objects, with a `HighFrequencyLimit`
    and additive Drude, Debye, Lorentz, PoleResidue, and native Djordjevic-Sarkar terms.
    Frequency-domain operators, ports, postprocessing, energy/error estimates, adaptive
    sweeps, and circuit synthesis use the material model at the solution frequency.
    Compatible static limits are supported; transient problems are not. With the default
    solver settings, eigenmode problems whose only frequency-dependent terms are Drude,
    Debye, Lorentz, or PoleResidue terms are solved as linear eigenvalue problems, with
    SLEPc and ARPACK; with other frequency-dependent terms, the initial guesses of the
    nonlinear eigensolver take these pole terms exactly. General PoleResidue models remain
    usable with gain warnings; a PoleResidue term with a nonzero pole specifies no stored
    electric energy, so the electric energy outputs of a material with one are omitted.
    SchemaVer 5-1-0
    [PR 877](https://github.com/awslabs/palace/pull/877).
  - Far-field extraction (`Boundaries.Postprocessing.FarField`) on interior surfaces, so
    that far fields can be computed when the outer boundary is not a valid integration
    surface, or away from the truncation. The fields of each face are taken from the side
    facing the center of the bounding box of the surface. SchemaVer 4-2-3
    [PR 1110](https://github.com/awslabs/palace/pull/1110).

#### Interface Changes

  - **Breaking:** Frequency-domain energies and powers are time averages of the peak
    phasors: energies carry a factor 1/4 and powers 1/2. Lumped, wave and Floquet port
    excitations carry 1 W of time-averaged incident power; a 50 Ω lumped port has 10 V and
    0.2 A peak. Impressed current sources are unchanged: a surface current source drives
    1/√Z₀ A ≈ 51.5 mA peak (the `I_inc` of `surface-I.csv`), and a current dipole its
    `"Moment"` in A·m. SchemaVer 6-0-0
    [PR 937](https://github.com/awslabs/palace/pull/937).

    To compare with results from 0.19 or earlier, for the same configuration:

    | Solver / excitation                 | Fields, V/I, probes, `rE`, electric/magnetic flux | Energies and power flux |
    |:----------------------------------- |:------------------------------------------------- |:----------------------- |
    | Driven lumped or wave port          | ×√2                                               | same                    |
    | Driven Floquet or impressed current | same                                              | ×1/2                    |
    | Eigenmode or boundary mode          | same                                              | ×1/2                    |
    | Transient or static                 | same                                              | same                    |

    S-parameters, impedances, eigenfrequencies, Q, κ, EPR, participation ratios and error
    indicators are not rescaled. The wave port mode field `E0_<i>` of the boundary output is
    the 1 W mode, ×√2 in eigenmode simulations too. In a mixed-port sweep, use the row for
    each excitation; a drive that combines current and port sources has no single factor.
    Write results to a new output directory rather than appending to restart CSVs from an
    earlier version: the headers and units match, but the values do not. The factors that
    remain against COMSOL and HFSS (time domain port drives, current sources, the HFSS peak
    electric energy, eigenmode scales, COMSOL's quality factor) are listed under
    [Comparing with other tools](https://awslabs.github.io/palace/dev/reference/#Lumped-ports-and-wave-ports).

  - `config["Solver"]["Linear"]["GSOrthogonalization"]` accepts `"Default"`, its new
    default: GMRES and FGMRES use `"CGS2"` on GPUs (`config["Solver"]["Device"]` `"GPU"`)
    and `"MGS"` otherwise, as before, and the SLEPc eigenvalue solvers keep `"MGS"`. The
    GMRES and FGMRES of the wave port and boundary mode solvers, which always used
    `"MGS"`, now follow it too. Set `"MGS"` to keep the previous behavior on GPUs.
    SchemaVer 6-3-0 [PR 1246](https://github.com/awslabs/palace/pull/1246).

  - With adaptive mesh refinement on nonconforming meshes, the SLEPc Krylov-Schur eigenvalue
    solves of later adaptation iterations can start from the eigenvectors of the previous
    one, transferred to the refined mesh, instead of the start vector of
    `config["Solver"]["Eigenmode"]["StartVector"]`, and then need fewer Krylov restarts. The
    eigenvalues of adaptive simulations change at the level of the solver tolerances, and
    fewer converged eigenpairs beyond the requested ones can be reported. SchemaVer 4-4-2
    [PR 1203](https://github.com/awslabs/palace/pull/1203).

  - Rebalancing a nonconforming mesh during adaptive refinement now keeps each root of its
    refinement tree on one process, when the load stays within half of
    `Model.Refinement.MaximumImbalance`, so that saving the adapted mesh needs no
    redistribution; the partition, and so round-off, can differ from before.
    [PR 1214](https://github.com/awslabs/palace/pull/1214).

  - When `Solver.Linear.Type` is `"Default"` (or omitted) for frequency domain problems,
    and for the wave port and boundary mode eigenvalue solves, *Palace* now prefers
    STRUMPACK over SuperLU_DIST, then MUMPS, as the sparse direct solver when built with
    several of them. Set `"Type": "SuperLU"` to keep using SuperLU_DIST. SchemaVer 4-2-0
    [PR 1148](https://github.com/awslabs/palace/pull/1148).

  - The `mode-Z.csv` output of boundary-mode solves now reports the complex characteristic
    impedances, `Re{Z_PV}` and `Im{Z_PV}` with `Z_PV = |V|² / 2P*` as for wave ports, and
    `Re{Z_VI}` and `Im{Z_VI}` with `Z_VI = V / I` (oriented with the mode power) instead of
    `|V| / |I|`. The per-unit-length inductance and capacitance are now
    `L = Re{n_eff Z} / c0` and `C = Re{n_eff / Z} / c0`, which are unchanged for lossless
    modes.
    [PR 1119](https://github.com/awslabs/palace/pull/1119).

  - Circuit synthesis (`"AdaptiveCircuitSynthesis"`) now rejects a nonzero Floquet wave
    vector (`"FloquetWaveVector"`), as it already did Floquet ports, instead of synthesizing
    L⁻¹, R⁻¹, and C matrices which are not symmetric: the Floquet terms make the system
    matrices Hermitian rather than complex symmetric. Such configurations must be updated.
    [PR 1112](https://github.com/awslabs/palace/pull/1112).

  - `"AdaptiveGSOrthogonalization": "MGS"` now orthogonalizes the reduced-order basis of
    adaptive driven sweeps with `"CGS2"`, which is as stable with fewer reductions. The
    minimal rational interpolation of the error estimate always uses `"CGS2"`.
    SchemaVer 4-3-1
    [PR 1187](https://github.com/awslabs/palace/pull/1187).

  - Added a warning for interior `"Conductivity"` boundaries without `"Crack"`, such as the
    surface of a conductor meshed as a dielectric volume. Since
    [PR 994](https://github.com/awslabs/palace/pull/994) these are uncracked sheets with the
    admittance of both faces, which lowers the conductor loss compared to previous versions:
    set `"Crack": true` to restore the previous results, or `"Crack": false` to silence the
    warning.
    [PR 1168](https://github.com/awslabs/palace/pull/1168).

  - Uniform lumped ports and surface current sources now take their width from a
    cross-section across the port, and their length as their area over their width (in 2D,
    the width counts the edges crossing it). This fixes setup aborting for ports with curved
    ends, folded ports, and cylindrical ports. Ports which are not strips along
    `"Direction"`, such as L-shaped ports, and 2D ports with `"Direction"` normal to their
    edge, now abort.
    [PR 1194](https://github.com/awslabs/palace/pull/1194).

  - `config["Solver"]["Linear"]["InitialGuess"]` now defaults to `true` for adaptive
    frequency sweeps too. There, the HDM solve of the sample which would complete the
    convergence memory starts from the PROM solution, to certify the PROM: if the linear
    solver converges, to the tighter of `"Tol"` and `"AdaptiveTol"`, and changes it by less
    than `"AdaptiveTol"`, the sweep stops, and this solution is added to the basis as the
    last sample (unless it is already in the span of the basis, for example when the PROM
    solution already meets this tolerance); otherwise, the sample is solved again from zero
    (reusing the operators and the preconditioner), as are all other samples. With GMRES and
    left preconditioning (the defaults), a certification which fails stops as soon as the
    change exceeds `"AdaptiveTol"`. With an explicit `"InitialGuess": true`, adaptive sweeps
    used to start each HDM solve from the solution at the previous sample. When the PROM is
    certified, the last HDM solve of the excitation needs fewer linear solver iterations,
    and the results of adaptive sweeps change by about the accuracy of the PROM. Set
    `"InitialGuess": false` to restore the previous default behavior. SchemaVer 5-0-0
    [PR 1126](https://github.com/awslabs/palace/pull/1126).

#### Performance Improvements

  - With `config["Solver"]["Linear"]["GSOrthogonalization"]` `"CGS2"`, GMRES and FGMRES now
    reorthogonalize each basis vector one iteration late, with the first pass of the next
    one (classical Gram-Schmidt with delayed reorthogonalization): an iteration takes one
    global reduction (and one host-device synchronization on GPUs) and one fused update pass
    over the basis, instead of three reductions and two Gram-Schmidt passes. Iteration
    counts and residual norms are unchanged up to round-off.
    [PR 1246](https://github.com/awslabs/palace/pull/1246).
  - Classical Gram-Schmidt with reorthogonalization, used for the reduced-order models of
    adaptive driven sweeps, now takes the norm from the inner products of its second pass,
    unless that pass removes most of the vector: one global reduction fewer per vector. On
    GPUs, the inner products and updates of classical Gram-Schmidt pass the vectors and
    coefficients as kernel arguments, instead of copies to the device for which the host
    waited, and the inner products read each basis vector once instead of once per product.
    [PR 1246](https://github.com/awslabs/palace/pull/1246).
  - On GPUs, the inner product of two vectors and the sum of the entries of a vector take
    one reduction kernel and one host-device synchronization instead of one hypre reduction
    per real-valued product or sum (four for a complex inner product), which speeds up the
    `"MGS"` orthogonalization of GMRES and FGMRES.
    [PR 1246](https://github.com/awslabs/palace/pull/1246).
  - Added a hypre patch, a prototype for
    [hypre-space/hypre#1654](https://github.com/hypre-space/hypre/issues/1654), with which
    AMS gathers the coarse levels of its auxiliary space BoomerAMG hierarchies onto fewer
    processes during the solve and runs the additive Pi-space corrections concurrently.
    `config["Solver"]["Linear"]["AMSAgglomerationTarget"]` sets the target number of rows
    per process (`0` disables it). Results agree up to the summation order. SchemaVer 5-2-0
    [PR 1154](https://github.com/awslabs/palace/pull/1154).
  - When AMS is the coarse solver of geometric multigrid for a singular operator (see
    [`"AMSSingularOperator"`](https://awslabs.github.io/palace/dev/config/reference/#config-solver-linear-amssingularoperator)),
    each AMS iteration now applies 8 to 32 smoothing sweeps before and after its auxiliary
    space corrections, instead of `"MGSmoothIts"`: the more, the larger the finer multigrid
    levels are next to the coarsest one. This lowers the number of linear solver iterations.
    [PR 1159](https://github.com/awslabs/palace/pull/1159).
  - The AMS solver, used with a fixed number of iterations, now has a tolerance of zero and
    flags its zero initial guess. With a hypre patch, it then computes no residual norms,
    each a fine-level matrix-vector product and a reduction over all processes, and the
    first relaxation of its auxiliary space solves skips the exchange of their zero initial
    guess. Results are unchanged.
    [PR 1238](https://github.com/awslabs/palace/pull/1238).
  - With `Model.Refinement.SaveAdaptMesh`, a nonconforming adapted mesh is saved without
    gathering it on the root: every process prints its part of the file, and the root only
    writes the compressed parts. The saved file holds the same mesh and refinement tree as
    before, numbered differently (the roots are listed process by process). Meshes the
    parallel save does not support are still gathered, with a warning.
    [PR 1214](https://github.com/awslabs/palace/pull/1214).
  - A restart from a nonconforming adapted mesh which *Palace* saved reads the mesh in
    parallel: every process reads a slice of the file (the root decompresses a compressed
    file and sends each process its slice), the coarse mesh is rebuilt from the roots of the
    refinement tree, and each process refines its roots and reads their nodes, instead of
    every process reading the whole mesh.
    [PR 1215](https://github.com/awslabs/palace/pull/1215).
  - Added a STRUMPACK patch for
    [pghysels/STRUMPACK#174](https://github.com/pghysels/STRUMPACK/pull/174), which *Palace*
    always enables: the STRUMPACK solvers store their fill-reducing permutation once per
    node, in an MPI shared memory window, instead of on every process, for the sequential
    column orderings (all but ParMETIS and PT-Scotch) without compression. If the window
    cannot be allocated, or with `OMPI_MCA_osc=^sm,ucx` for Open MPI, every process keeps
    its copy. Results are unchanged.
    [PR 1231](https://github.com/awslabs/palace/pull/1231).
  - Complex operators on CPUs which pack matching pairs of real and imaginary libCEED terms
    now also pair the H1 diffusion terms and pack the real terms without a partner, such as
    those of the lossless materials of partially lossy models, so that each of them acts on
    the real and imaginary parts in one application. This speeds up every multigrid level
    above the coarsest, and its H1 auxiliary operator, in driven and eigenmode simulations
    with losses. Operators without any pair, as in lossless problems, keep their original
    action, which needs less memory. Results change at most at the level of round-off.
    [PR 1173](https://github.com/awslabs/palace/pull/1173).
  - With `config["Solver"]["Linear"]["ComplexCoarseSolve"]`, SuperLU_DIST (with or without
    `"SuperLU3DCommunicator"`), STRUMPACK (with or without compression), and MUMPS now
    factor the complex-valued coarse-level matrix in complex arithmetic instead of the
    equivalent real-valued system of twice the size, which reduces the memory of the factors
    by about 40%. This changes the behavior of an explicit `"ComplexCoarseSolve": true`: the
    factorization differs, so results change at the level of the linear solver tolerance,
    and by more with STRUMPACK compression, which now compresses the factors of the
    complex-valued matrix. With `"DropSmallEntries"`, they drop the small entries of the
    complex-valued matrix, by the rule which is applied to the real-valued system, and with
    `"PCMatReal"` the coarse-level matrix is real-valued and is factored as before. When the
    imaginary part of the complex-valued matrix is exactly zero, as for a model without
    losses, these solvers factor its real part in real arithmetic, which halves the memory
    of the factors again. The log says which matrix is factored, and whether in complex
    arithmetic or as a real-valued system. With the AMS and BoomerAMG linear solvers, which
    cannot be given the real-valued system of twice the size (AMS aborted, and simulations
    with BoomerAMG did not converge), `"ComplexCoarseSolve": true` is now disabled with a
    warning. Wave ports keep it for their mode solver, which uses a sparse direct solver.
    SchemaVer 4-4-0
    [PR 1193](https://github.com/awslabs/palace/pull/1193).
  - The linear solves of driven simulations without adaptive frequency sweep now start from
    the minimal-residual combination of the solutions at up to four previous frequencies,
    and GMRES and FGMRES scale nonzero initial guesses to minimize the initial residual
    (except when certifying the PROM solution of an adaptive frequency sweep). This reduces
    the iterations of frequency sweeps. SchemaVer 5-0-1
    [PR 1229](https://github.com/awslabs/palace/pull/1229).
  - Each excitation of a uniform driven sweep now starts its first linear solve from zero
    instead of from the last solution of the previous excitation, which saves a few
    iterations for every excitation after the first.
    [PR 1219](https://github.com/awslabs/palace/pull/1219).
  - Added a STRUMPACK patch for
    [pghysels/STRUMPACK#171](https://github.com/pghysels/STRUMPACK/pull/171), which lowers
    the memory of the distributed STRUMPACK solver by 12 bytes per coarse matrix row on
    each process: the row-to-front map and the column scaling were stored for the whole
    matrix on every process. Results are unchanged.
    [PR 1198](https://github.com/awslabs/palace/pull/1198).
  - STRUMPACK is now built with a PBLAS block size of 128 instead of 32 in the superbuild
    and in Spack builds of STRUMPACK without SLATE, the default of the Spack package since
    [PR 1223](https://github.com/awslabs/palace/pull/1223). Spack builds of STRUMPACK with
    SLATE keep the block size of 512 of SLATE. The block size is set with a STRUMPACK
    patch for [pghysels/STRUMPACK#169](https://github.com/pghysels/STRUMPACK/pull/169).
    The patch for [pghysels/STRUMPACK#165](https://github.com/pghysels/STRUMPACK/pull/165)
    ([PR 1170](https://github.com/awslabs/palace/pull/1170)) is still applied, but its
    lower-latency distributed triangular solves for a few right-hand sides only handle
    block sizes up to 32 and are thus no longer used. With a block size of 128, the time
    of the STRUMPACK coarse solver is 4-17% lower than with these solves and a block size
    of 32, and its memory is lower.
    [PR 1197](https://github.com/awslabs/palace/pull/1197).
  - Used two levels of aggressive coarsening in the BoomerAMG coarse solver of the
    multigrid preconditioner of the divergence-free projection, instead of one. Its
    V-cycle is latency bound at high process counts, and the shorter hierarchy makes it
    faster.
    [PR 1149](https://github.com/awslabs/palace/pull/1149).
  - Uniform frequency sweeps of driven simulations release the linear solver and system
    matrices after the last solve, before the final field output and error estimation.
    This lowers the peak memory when the final postprocessing sets it.
    [PR 1087](https://github.com/awslabs/palace/pull/1087).
  - Added a hypre patch, based on
    [hypre-space/hypre#1652](https://github.com/hypre-space/hypre/pull/1652), for
    multicomponent vectors in hybrid Gauss-Seidel relaxation and Gaussian elimination, and
    the BoomerAMG preconditioner now applies one V-cycle to several right-hand sides at
    once, such as the real and imaginary parts of a complex vector, with one halo exchange
    per level for all of them. This speeds up the divergence-free projection at high
    process counts. Results are unchanged.
    [PR 1145](https://github.com/awslabs/palace/pull/1145).
  - Added a hypre patch for
    [hypre-space/hypre#1651](https://github.com/hypre-space/hypre/pull/1651), which skips
    the halo exchange of a zero initial guess in the hybrid Gauss-Seidel relaxation of
    BoomerAMG and AMS, and marked the zero initial guess of the BoomerAMG preconditioner as
    zero. This saves one halo exchange per level and V-cycle, which is latency bound on the
    coarse levels at high process counts. Results are unchanged.
    [PR 1139](https://github.com/awslabs/palace/pull/1139).
  - Added a STRUMPACK patch for
    [pghysels/STRUMPACK#163](https://github.com/pghysels/STRUMPACK/pull/163), which lowers
    the communication cost of its distributed solve phase: point-to-point exchanges of only
    the nonempty messages instead of all-to-all collectives, cached right-hand side
    redistribution patterns and extend-add index maps, and the row interchanges of the
    forward solve applied in one exchange. This speeds up the repeated solves of STRUMPACK
    as the coarse solver at high process counts, with unchanged results.
    [PR 1143](https://github.com/awslabs/palace/pull/1143).
  - SuperLU_DIST now uses relaxed supernodes of up to 200 columns instead of 30. This gives
    fewer, larger blocks and many fewer messages in its distributed triangular solves,
    which speeds up the repeated solves of SuperLU_DIST as the coarse solver at high
    process counts. Results change at the level of round-off. It uses a patch for
    [mfem/mfem#5731](https://github.com/mfem/mfem/pull/5731), which adds the setter of the
    relaxed supernode size to `mfem::SuperLUSolver`.
    [PR 1166](https://github.com/awslabs/palace/pull/1166).
  - Added SuperLU_DIST patches for
    [xiaoyeli/superlu_dist#250](https://github.com/xiaoyeli/superlu_dist/pull/250),
    [xiaoyeli/superlu_dist#251](https://github.com/xiaoyeli/superlu_dist/pull/251),
    [xiaoyeli/superlu_dist#252](https://github.com/xiaoyeli/superlu_dist/pull/252) and
    [xiaoyeli/superlu_dist#253](https://github.com/xiaoyeli/superlu_dist/pull/253), which
    lower the communication cost of SuperLU_DIST as the coarse solver at high process
    counts: point-to-point exchanges of only the nonempty messages instead of dense
    all-to-all collectives in the symbolic factorization and in the final permutation of
    the solution, a static schedule reused by refactorizations with the same sparsity
    pattern, cached row indices for the redistributions of the right-hand side, which on
    several nodes go through one process per node, the matrix values for MC64 gathered on
    one process only, and fewer barriers in the triangular solves. Results are unchanged.
    [PR 1162](https://github.com/awslabs/palace/pull/1162).
  - Skipped the eigenvalue estimate of the Jacobi preconditioner of the error estimator's
    flux recovery, on which the preconditioned conjugate gradient iterates do not depend.
    This speeds up the construction of the error estimator, which is repeated at every
    adaptive mesh refinement iteration.
    [PR 1134](https://github.com/awslabs/palace/pull/1134).
  - Solved the second divergence-free projection in each shift-and-invert application of
    the linearized quadratic eigenvalue problem (eigenmode problems with damping) to a
    relative tolerance of 10⁻³. Its right-hand side is already at round-off, which the
    projection previously reduced to machine precision.
    [PR 1138](https://github.com/awslabs/palace/pull/1138).
  - Operator norm estimates, such as the maximum eigenvalue estimate of each Chebyshev
    smoother, now use the Lanczos method with the same tolerance in all builds, instead of
    SLEPc or the power iteration. Each Chebyshev smoother also starts its estimate from the
    dominant vector of its previous operator, and estimates real operators in real
    arithmetic. This makes the multigrid preconditioner setup several times faster at
    each frequency of a driven sweep.
    [PR 1140](https://github.com/awslabs/palace/pull/1140).
  - Fused the residual update, Jacobi preconditioner and inner product of each conjugate
    gradient iteration into a single pass over memory on CPUs with one thread per process,
    and computed inner products on CPUs with several partial sums, complex ones in a single
    pass over memory. Each conjugate gradient iteration also updates the solution in the
    same pass as the next search direction, with any preconditioner and on CPUs and GPUs.
    This speeds up the error estimator's flux recovery and the GMRES orthogonalization of
    driven and eigenmode simulations.
    [PR 1146](https://github.com/awslabs/palace/pull/1146).
  - Expanded the reduced-order solution at each frequency of an adaptive sweep into the
    full space in one pass over memory on CPUs, reading each basis vector once.
    [PR 1165](https://github.com/awslabs/palace/pull/1165).
  - Sped up the offline phase of adaptive driven sweeps and lowered its memory use. Each
    Gram-Schmidt pass of a new basis vector, and of GMRES with `"CGS"` or `"CGS2"`
    orthogonalization, computes all inner products in one pass over the basis with one
    reduction, the projections onto the basis are summed in one reduction per update, and
    the error estimate no longer stores the full-size solutions.
    [PR 1187](https://github.com/awslabs/palace/pull/1187).
  - The lumped and wave port outputs of adaptive driven sweeps are evaluated without
    expanding the reduced-order solution at each frequency.
    [PR 1188](https://github.com/awslabs/palace/pull/1188).
  - The wave and Floquet port terms of the reduced-order model of adaptive driven sweeps
    are evaluated from the projections of the port modes, without assembling and projecting
    full-size vectors at each frequency, and the reduced system is assembled and solved once
    per frequency for all excitations (once per frequency and excitation with field output).
    A frequency-dependent boundary condition without a reduced-order term now stops the
    simulation instead of falling back to assembling it at each frequency.
    [PR 1189](https://github.com/awslabs/palace/pull/1189).
  - The reduced system of adaptive driven sweeps is solved with partial-pivoting LU instead
    of full-pivoting QR, falling back to the QR when the LU solution is not finite or
    inaccurate.
    [PR 1190](https://github.com/awslabs/palace/pull/1190).
  - The Floquet port DtN correction and the wave-port modal correction now use a single MPI
    reduction per operator application instead of four per rank-one term, and only touch
    the port degrees of freedom instead of full-length vectors.
    [PR 1089](https://github.com/awslabs/palace/pull/1089).
  - The Floquet port DtN correction and the wave-port modal correction now pack their
    rank-one terms per port, so that each term only touches the degrees of freedom of its
    own port, and compute their dot products on GPUs with block reductions instead of one
    thread per term.
    [PR 1155](https://github.com/awslabs/palace/pull/1155).
  - GPU builds now share one Umpire device memory pool between MFEM and hypre, created on
    each rank's GPU, and use standard host memory instead of the slow Umpire host allocator.
    hypre no longer reserves its own 4 GiB device pool per rank, which reduces peak GPU
    memory use substantially for small and medium problems (5.2 GiB to 1.25 GiB for the
    spheres example on one NVIDIA L4) and speeds up setup and postprocessing.
    [PR 1085](https://github.com/awslabs/palace/pull/1085).
  - Sped up the per-port wave-port PROM of adaptive driven sweeps for port modes whose shape
    changes with frequency, as for lossy lines, where every exact port solve adds a basis
    vector. Its projections and residual Gram matrix are now built with dense matrix
    products instead of one inner product per entry, a reduced solve checks the residuals of
    only the modes nearest to the target, and the reduced model is only used with a basis of
    at most `2√N` vectors for `N` port unknowns, beyond which exact port solves are cheaper.
    [PR 1119](https://github.com/awslabs/palace/pull/1119).
  - Driven simulations apply the system matrix through the finest level of the multigrid
    preconditioner and no longer assemble it separately for uniform sweeps, reducing CPU
    time by 1–5% and peak memory by up to 6%.
    [PR 980](https://github.com/awslabs/palace/pull/980).

#### Bug Fixes

  - Fixed the boundary-mode `Sn` output, which lacked the 1/μ₀ that converts B to H.
    [PR 937](https://github.com/awslabs/palace/pull/937).
  - Fixed S-parameter CSVs being written for driven excitations that are not a single
    power-normalized port, such as an impressed current. Their port overlaps are not
    S-parameters, and a fresh run removes the S-parameter CSVs of an earlier run.
    [PR 937](https://github.com/awslabs/palace/pull/937).
  - Fixed sparse direct solves with `config["Solver"]["Linear"]["ComplexCoarseSolve"]`
    which could crash, hang, or return NaN when a process owns no unknowns of the solve: in
    `BoundaryMode` and wave port mode solves, and on the coarsest multigrid level with the
    solvers which factor the real-valued system of twice the size.
    [PR 1206](https://github.com/awslabs/palace/pull/1206).
  - Fixed slow and failing linear solves with the second-order absorbing boundary condition
    (`"Absorbing"` with `"Order": 2`) without `"ComplexCoarseSolve"`: the sign of its term
    is now flipped in the real-valued coarse solve, as it already was for AMS and BoomerAMG,
    which now flip it only there.
    [PR 1252](https://github.com/awslabs/palace/pull/1252).
  - A failed write of an output file, for example on a full disk, aborts the run instead
    of leaving the file empty or truncated, and a failed rewrite keeps the previous file.
    [PR 1256](https://github.com/awslabs/palace/pull/1256).
  - Fixed boundary terms that could take the anisotropic material tensor of another
    boundary. The scalar coefficient of an `"Impedance"`, `"Conductivity"` or
    `"RationalImpedance"` boundary or a lumped port could be replaced by the tensor of an
    `"Absorbing"` boundary, wave port or Floquet port on an anisotropic material when the
    first diagonal entry of the tensor was equal to the scalar to a relative 1e-9. In one
    `"BoundaryMode"` example this changed the propagation constant by 6%.
    [PR 1209](https://github.com/awslabs/palace/pull/1209).
  - The `"Problem"`/`"Iteration"` field of `palace.json` is now updated only after the AMR
    iteration's output is in its final location. With `SaveAdaptIterations`, it used to be
    written before the output was moved into `iterationXX`, so a reader polling it could
    find a partially filled `iterationXX` directory.
    [PR 1235](https://github.com/awslabs/palace/pull/1235).
  - The `Initialization` time now includes MPI initialization and the parsing of the
    configuration file, which were counted in `Total` but in no row of the report (up to
    tens of seconds on many nodes). MPI initialization, which includes waiting for all
    processes to start, has its own row, `MPI Startup`.
    [PR 1242](https://github.com/awslabs/palace/pull/1242).
  - Fixed the error estimates being all zero when MFEM uses a device but libCEED a CPU
    backend, as with `"Device": "Debug"` or a GPU run with a CPU `"Backend"`, which kept
    adaptive mesh refinement from refining. Default GPU runs were not affected.
    [PR 1241](https://github.com/awslabs/palace/pull/1241).
  - Fixed magnetostatic solves that did not converge, and gave wrong inductances, when the
    PEC boundaries allow a constant vector potential: no PEC at all, or PEC only on planes
    normal to one axis, such as planar films with a natural far field. For singular
    operators, AMS now relaxes the coarsest level of its auxiliary space solves instead of
    using Gaussian elimination.
    [PR 1244](https://github.com/awslabs/palace/pull/1244).
  - Fixed the pivoting of distributed BLR fronts in STRUMPACK with a patch from upstream.
    With BLR compression (`"STRUMPACKCompressionType"` `"BLR"`, `"BLR-HODLR"` or
    `"ZFP-BLR-HODLR"`) on two or more MPI processes, the factorization of an indefinite
    matrix was inaccurate whatever the tolerance, so the linear solves needed more
    iterations and could return wrong solutions with `"ComplexCoarseSolve"`.
    [PR 1222](https://github.com/awslabs/palace/pull/1222).
  - Fixed adaptive frequency sweeps which could keep sampling up to `"AdaptiveMaxSamples"`,
    with spurious resonances in the band, when `"AdaptiveTol"` is close to the accuracy of
    the HDM solutions. *Palace* now refines the samples which the PROM does not reproduce to
    `"AdaptiveTol"`, no longer aborts on a sample in the span of the basis, and warns when
    the sampling reaches `"AdaptiveMaxSamples"` before converging.
    [PR 1218](https://github.com/awslabs/palace/pull/1218).
  - Fixed the flux recovery in the error estimators to use the projection which minimizes
    the error it is measured in (ε⁻¹-weighted for the electric flux, μ-weighted for the
    magnetic field). The unweighted projection overestimated the error in the
    low-permittivity elements next to a dielectric interface, by up to an order of magnitude
    next to a sapphire substrate, and AMR spent refinement there. The error indicator
    decreases for models with material interfaces, and their AMR meshes change.
    [PR 1072](https://github.com/awslabs/palace/pull/1072).
  - Scaling a nonconforming mesh without nodes (for example with
    `Model.RemoveCurvature`) now also scales the top-level vertex coordinates kept by its
    refinement tree, so that its saved adapted mesh and restarts from it have the right
    length unit.
    [PR 1214](https://github.com/awslabs/palace/pull/1214).
  - Fixed wave port sweeps with a degenerate pair of port modes, where the polarization
    selected within the pair could jump between frequencies: the fields of the sweep were
    then not those of one excitation, and an adaptive sweep could excite another
    polarization than it was trained with. Every port mode solve now starts from the same
    vector, so that its result, and with it the polarization, depends on the frequency
    only, also in `BoundaryMode` simulations. The index of a mode above an exactly
    degenerate pair can still depend on roundoff.
    [PR 1208](https://github.com/awslabs/palace/pull/1208).
  - Fixed driven frequency sweeps aborting with "... not found in sample frequencies!" when
    overlapping `"Samples"` ranges compute the same frequency with different rounding.
    [PR 1192](https://github.com/awslabs/palace/pull/1192).
  - Fixed the domain magnetic energies of adaptive driven sweeps evaluated from the
    reduced-order model, which lost up to 10⁻² relative accuracy at low frequency, where
    the curls of the basis vectors nearly cancel, and were only checked against the full
    evaluation for the first excitation. All reduced outputs are now checked against the
    full evaluation at the first frequency of every excitation (the first one without field
    output), which is the one written to the output files, reverting to the full
    postprocessing with a warning if they differ by more than a tenth of `"AdaptiveTol"`
    (or about 10⁻⁹ for tighter tolerances).
    [PR 1188](https://github.com/awslabs/palace/pull/1188).
  - Fixed the coupling of a lumped port in the circuit of adaptive circuit synthesis
    (`rom-coupled-G.csv`, `rom-coupled-H.csv`, and `rom-coupled-S.csv`). The port was
    coupled through a unit selector on its terminal row, but the basis vector of that row,
    the projection of the port mode normalized in the W norm, does not have a unit voltage,
    and the other basis vectors carry small voltages. It is now coupled through its voltage
    on every basis vector. The S-parameters of the circuit of a shorted coaxial line driven
    by a lumped port match those of the reduced-order model to 1e-6 instead of 2e-2, and
    those of the `coaxial_lumped_wave_synth` regression case to 7e-13 instead of about
    6e-4. These files change for every circuit synthesis with lumped ports.
    [PR 877](https://github.com/awslabs/palace/pull/877).
  - Fixed circuit synthesis with wave ports aborting, without writing `port-S.csv` or the
    `rom-*` files, when a wave port mode did not converge at the complex frequency of a
    synthesized eigenvalue estimate. The HDM errors of such estimates are now written as
    NaN, with a warning, and the other outputs are written as before. For this, an ARPACK
    eigenvalue solve which reaches its iteration limit now returns the eigenpairs which have
    converged, as SLEPc does, instead of aborting.
    [PR 877](https://github.com/awslabs/palace/pull/877).
  - Fixed errors of up to 1e-4 in the S-parameters of a synthesized circuit with wave ports
    in a lossy or frequency-dependent material, relative to the reduced-order model the
    circuit is made from, while the reported fit residuals were below `AdaptiveTol`. The two
    parts of a wave port fit were realized on different sets of port directions, and the
    rounding-level imaginary part of a real wave port mode was kept as a circuit node.
    The circuits of existing inputs change: of a wave port with poles in its fit also in
    vacuum (the S-parameters of the circuit of the `adapter_driven_synth` regression case
    by 5e-8), and of a wave port with a real mode, which loses its `waveport_<n>_im` node
    and one auxiliary direction for each pole of its fit (in the
    `cylinder_driven_wave_tm_lossy_synth` regression case, also its exported reference
    impedance by 5e-4).
    [PR 877](https://github.com/awslabs/palace/pull/877).
  - Changed the fits of circuit synthesis for surface conductivity boundaries, and for
    rational impedance boundaries which are not split exactly, to bound their error relative
    to the fitted response at each frequency instead of relative to its largest value over
    the band, which did not bound the error where the response is small. The polynomial
    part of a fit with poles, of a surface conductivity or a rational impedance boundary
    (split exactly or not), is now realized on the directions of its poles only, as for the
    frequency-dependent materials: on the full mass, a direction below the rank cutoff kept
    the polynomial part alone, which for a series RLC sheet below its resonance left the
    term in the circuit 3e-5 from that of the reduced model where the fit residual was
    1e-13. The circuits of existing inputs with these boundaries change, including the
    support points of their AAA fits: the S-parameters of the circuit of the
    `coaxial_wave_conductivity_synth` regression case differ from those of its reduced-order
    model by 5e-6 instead of 9e-6.
    [PR 877](https://github.com/awslabs/palace/pull/877).
  - Added a warning when eigenvalue estimates of a synthesized circuit
    (`rom-eigenvalues.csv`) have Im{f} < 0. These roots grow in time, which their Q does not
    show. They come from the poles of the AAA fits of frequency-dependent boundaries, such
    as wave ports in lossy or frequency-dependent media, which are not constrained to the
    stable half-plane: the circuit can match the reduced-order model on the band and not be
    stable, for example in a transient circuit simulation.
    [PR 877](https://github.com/awslabs/palace/pull/877).
  - Fixed the quasi-Newton nonlinear eigenvalue solver stalling below
    `config["Solver"]["Eigenmode"]["PreconditionerLagTol"]`, where it kept a stale
    preconditioner and could stop without the requested modes. Below that residual, the
    preconditioner is now updated when the tolerance would otherwise not be reached within
    the next `"PreconditionerLag"` iterations.
    [PR 877](https://github.com/awslabs/palace/pull/877).
  - Added a STRUMPACK patch for
    [pghysels/STRUMPACK#164](https://github.com/pghysels/STRUMPACK/pull/164), which fixes
    the solves after the matrix values change when STRUMPACK compression is enabled
    (`Solver.Linear.STRUMPACKCompressionType` other than `"None"`) and the reordering is
    reused (`Solver.Linear.ReorderingReuse`, the default). With the STRUMPACK patch of
    [PR 1143](https://github.com/awslabs/palace/pull/1143), these solves could abort with
    an MPI error at high process counts, or give a poor preconditioner which needs more
    linear solver iterations.
    [PR 1164](https://github.com/awslabs/palace/pull/1164).
  - Fixed SuperLU_DIST solves with `config["Solver"]["Linear"]["SuperLU3DCommunicator"]`,
    which gave wrong solutions and crashed at exit. SuperLU_DIST patches for
    [xiaoyeli/superlu_dist#254](https://github.com/xiaoyeli/superlu_dist/pull/254) and
    [xiaoyeli/superlu_dist#255](https://github.com/xiaoyeli/superlu_dist/pull/255) fix the
    solutions with several right-hand sides and uneven rows, and the refactorizations with
    the same sparsity pattern, on a 3D process grid. An MFEM patch for
    [mfem/mfem#5732](https://github.com/mfem/mfem/pull/5732) frees the factors on all the
    process layers. ParMETIS ordering, which SuperLU_DIST does not support with a 3D process
    grid and with which it hung, now falls back to METIS with a warning, and a patch for
    [xiaoyeli/superlu_dist#256](https://github.com/xiaoyeli/superlu_dist/pull/256) makes
    SuperLU_DIST return an error for it instead of hanging.
    [PR 1167](https://github.com/awslabs/palace/pull/1167).
  - Fixed STRUMPACK sparse direct solves which could crash, fail with `ZERO_PIVOT`, or hang
    when a process holds very few rows of the matrix, for example a coarse multigrid level
    at a high MPI rank count. The sparsity pattern of the matrix passed to STRUMPACK is no
    longer declared symmetric, since hypre's parallel matrix products can store explicit
    zeros without their transposes.
    [PR 1137](https://github.com/awslabs/palace/pull/1137).
  - Added an MFEM patch for [mfem/mfem#5717](https://github.com/mfem/mfem/pull/5717),
    which fixes hangs and memory corruption on nonconforming meshes with triangular faces
    when the face neighbors of some processes have only quadrilateral faces.
    [PR 1124](https://github.com/awslabs/palace/pull/1124).
  - Added an MFEM patch for [mfem/mfem#5711](https://github.com/mfem/mfem/pull/5711),
    which fixes current dipole sources (`config["Domains"]["CurrentDipole"]`) with
    `config["Solver"]["Order"]` of 2 and above on meshes with tetrahedra, prisms or
    pyramids. Their amplitude, sign and direction were wrong, depending on the element
    containing the dipole.
    [PR 1121](https://github.com/awslabs/palace/pull/1121).
  - Fixed the Floquet port MaxOrder cap reading past the boundary element Jacobian, which
    gave a garbage element size and could randomly drop Floquet orders from the solve and
    the `port-floquet-S.csv` output.
    [PR 1091](https://github.com/awslabs/palace/pull/1091).
  - Fixed the ParaView and grid function output of the out-of-plane magnetic flux density
    `B` of 2D simulations and boundary modes, which was scaled by `L0 / Lc`, the mesh length
    unit over the reference length, along with the surface current `J_s` (and the Poynting
    vector `S` of 2D simulations), while the magnetic energy density `U_m` was scaled by
    `(L0 / Lc)^2`. This put them off by orders of magnitude for meshes in micrometers with
    the default `Lc`. The CSV postprocessing was not affected.
    [PR 1098](https://github.com/awslabs/palace/pull/1098).
  - Added an MFEM patch for [mfem/mfem#5721](https://github.com/mfem/mfem/pull/5721),
    which makes the refinement and rebalancing of nonconforming meshes in parallel
    independent of the arrival order of MPI messages. The numbering of adapted meshes, the
    meshes written with `"SaveAdaptMesh"`, and the round-off of the results computed on
    them no longer depend on the timing of MPI messages.
    [PR 1129](https://github.com/awslabs/palace/pull/1129).
  - Added an MFEM patch for [mfem/mfem#5686](https://github.com/mfem/mfem/pull/5686), which
    fixes nondeterministic, non-converging multigrid solves of multi-GPU runs with GPU-aware
    MPI ([#1061](https://github.com/awslabs/palace/issues/1061)).
    [PR 1226](https://github.com/awslabs/palace/pull/1226).
  - Fixed a segmentation fault reading 2D meshes with boundary elements which are not an
    edge of any element, for example a conductor face tagged on an outer boundary of the
    mesh, which the conductor (a hole in the mesh) covers. These boundary elements, which
    no domain element is attached to, are now removed with a warning.
    [PR 1100](https://github.com/awslabs/palace/pull/1100).
  - Fixed driven-sweep restarts with more than one excitation aborting with
    `Writing data table at incorrect index`, because the frequencies reloaded from the CSV
    tables (rounded to their printed precision) were compared exactly with the recomputed
    ones.
    [PR 1088](https://github.com/awslabs/palace/pull/1088).
  - Fixed the S-parameters of numeric wave ports with lossy port modes, for example with
    `"Conductivity"` or `"Impedance"` boundaries on the port boundary, or lossy dielectrics.
    The wave port boundary condition and excitation now use the complex propagation constant
    of the port mode, including its attenuation, instead of its real part. The S-parameters
    of lossy port modes are now the amplitudes of their pseudo-waves, from the unconjugated
    reaction of the field with the port mode, instead of the conjugated (power) projection
    onto it, which does not separate the incident and reflected waves of a lossy mode: this
    changes their values, but not those of lossless propagating modes. Below cutoff, the
    propagation constant is now the root with `Im{kₙ} < 0`, which decays away from the port,
    also for the modes of `"BoundaryMode"` simulations: for a lossless cross-section, the
    sign of its imaginary part followed the roundoff of the mode solve. The characteristic
    impedance `Z_PV` of a lossy port mode is now complex, `|V|² / P*` with the complex power
    `P` of the mode, consistent with the total-field impedance in `port-Z.csv`. Circuit
    synthesis now also fits the complex propagation constant of a lossy port mode, so that
    the synthesized port loads carry the attenuation of the port lines.
    [PR 1119](https://github.com/awslabs/palace/pull/1119).
  - Fixed a crash of circuit synthesis (`"AdaptiveCircuitSynthesis"`) when several wave
    ports share a boundary, for example inactive wave ports extracting the S-parameters of
    a second mode at the boundaries of the active ports.
    [PR 1119](https://github.com/awslabs/palace/pull/1119).
  - Fixed the characteristic impedance `Z_PV` of lossy modes in 2D boundary-mode solves, for
    example with `"Conductivity"` or `"Impedance"` boundaries on the conductors: the term of
    the mode power with the longitudinal electric field was conjugated wrongly, which added
    a spurious imaginary part to the power. This made `Z_PV` too low, by a factor of 3.2 for
    a strongly lossy coplanar-strip line at 1 GHz, and the power normalization of lossy
    modes wrong. Results are unchanged for lossless modes.
    [PR 1119](https://github.com/awslabs/palace/pull/1119).
  - Fixed the second-order absorbing boundary condition (`"Absorbing"` with `"Order": 2`)
    with Floquet periodic boundary conditions (`"FloquetWaveVector"`). Previously the
    absorbing boundary reduced to first order for an obliquely incident TE plane wave.
    For TM plane waves, the second-order condition is still the first-order one.
    [PR 1112](https://github.com/awslabs/palace/pull/1112).
  - Fixed the reduced-order model of adaptive frequency sweeps with a Floquet wave vector
    which does not depend on frequency (no `"FloquetReferenceFrequency"`), which projected
    the stiffness matrix as if it were symmetric.
    [PR 1112](https://github.com/awslabs/palace/pull/1112).
  - Fixed SLP and TOAR (`PEPLinear: false`) eigenmode solves aborting on a GPU.
    [PR 1068](https://github.com/awslabs/palace/pull/1068).
  - Fixed TOAR (`PEPLinear: false`) missing the eigenmodes near the target with the
    default `"Scaling": true`: the polynomial operators passed to SLEPc were not scaled,
    while the target, the preconditioner, and the returned eigenvalues were. TOAR can still
    return spurious eigenvalues near the target, with large backward errors; the default
    `"PEPLinear": true` is not affected.
    [PR 1068](https://github.com/awslabs/palace/pull/1068).
  - Fixed the preconditioners of the linear solves of `"BoundaryMode"` simulations with
    p-multigrid (`"MGMaxLevels"` greater than 1) or with `"PCMatReal"`, which left out loss
    terms of the system matrix, such as the conductivity of conductors meshed as volumes or
    the resistance of `"Impedance"` boundaries. Where these terms dominate the system
    matrix, the linear solves of the eigenvalue solver did not converge, and the modes were
    wrong. MUMPS now compresses the factorizations of boundary mode and wave port mode
    solves only with `"STRUMPACKCompressionType": "BLR"`. SchemaVer 4-2-2
    [PR 1178](https://github.com/awslabs/palace/pull/1178).
  - Fixed underestimated eigenmode resistive lumped-port loss when the field does not match
    the port mode, causing too-small coupling-rate magnitudes and too-large external quality
    factors.
    [PR 1086](https://github.com/awslabs/palace/pull/1086).
  - Fixed the grid function output (`Problem.OutputFormats.GridFunction`) of driven
    simulations with several excitations, where each excitation overwrote the saved fields
    of the previous one, so that only the fields of the last excitation were kept. As for
    the ParaView output, the fields of excitation `i` are now written to the subfolder
    `gridfunction/driven/excitation_i/`. The mesh, rank, and error indicator files are
    shared by all excitations and stay in `gridfunction/driven/`. The output of driven
    simulations with a single excitation is unchanged.
    [PR 1220](https://github.com/awslabs/palace/pull/1220).
  - Fixed SLEPc eigenvalue solves on more than one process that occasionally hung, failed
    (for example with "The inner product is not well defined"), or returned wrong modes
    when the LAPACK library did not return identical results on all processes, such as MKL
    on some Intel processors. All processes now use the first process's solution of the
    small dense problems of SLEPc's solvers.
    [PR 1251](https://github.com/awslabs/palace/pull/1251).
  - Fixed probe postprocessing aborting with "invalid host pointer access" in Debug builds
    on GPUs, and with MFEM's debug device.
    [PR 1042](https://github.com/awslabs/palace/pull/1042).
  - Added an MFEM patch for [mfem/mfem#5780](https://github.com/mfem/mfem/pull/5780),
    which fixes the unit tests on MFEM's debug device that could segfault at random in the
    AMS setup, as seen on 2 processes: with hypre built without GPU support, the debug
    device could protect a heap page of hypre with unrelated data on it.
    [PR 1266](https://github.com/awslabs/palace/pull/1266).

#### Documentation

  - The `microstrip` regression cases use the mesh of the new dispersive microstrip example,
    which also has the side walls and the ends of the line as boundaries: the inductance of
    `microstrip_pec` increases by 0.5%, from 5.641 to 5.669 pH, and that of
    `microstrip_superconductor` by 0.05%.
    [PR 877](https://github.com/awslabs/palace/pull/877).
  - Updated the configuration schema descriptions of `"AdaptiveCircuitSynthesis"`, which
    listed frequency-dependent boundary conditions it supports as unsupported, and of the
    absorbing boundary `"Order"`, and documented the limitations of the second-order
    absorbing boundary condition: it only improves on the first-order one for TE fields, and
    it is not passive for tangential wavenumbers above √2 times the wavenumber in the
    material. SchemaVer 4-2-1
    [PR 1112](https://github.com/awslabs/palace/pull/1112).

#### Build system

  - Fixed the unit-test build against Catch2 3.15.2 and later, which failed intermittently
    after linking: `catch_discover_tests` lists the tests through a file that every MPI
    process wrote at once. Only the root process writes it now.
    [PR 1248](https://github.com/awslabs/palace/pull/1248).
  - Fixed MPI runs of several unit tests at once (`mpirun -np 2 palace-unit-tests`) with
    Catch2 3.9.0 and later, which run the tests in random order by default: the processes
    used different seeds, ran the tests in different orders, and their collectives did not
    match. All processes now use the seed of the root.
    [PR 1248](https://github.com/awslabs/palace/pull/1248).
  - With MPICH and the MPI implementations derived from it, the superbuild patches the BLACS
    of ScaLAPACK to receive point-to-point messages with derived datatypes packed and unpack
    them locally. This works around an MPICH bug for processes on the same node
    ([pmodels/mpich#8169](https://github.com/pmodels/mpich/issues/8169), fixed on the main
    branch of MPICH by [pmodels/mpich#8172](https://github.com/pmodels/mpich/pull/8172),
    which no release up to 5.0.2 and 5.1.0b1 has), seen on macOS arm64, which corrupts or
    aborts the complex-valued distributed factorizations of STRUMPACK and MUMPS: a packed
    message received in several shared memory cells cannot be unpacked when a cell boundary
    splits a complex-valued element. Builds with other MPI implementations are unchanged.
    The ScaLAPACK of a Spack build is not patched.
    [PR 1193](https://github.com/awslabs/palace/pull/1193).
  - The superbuild now builds MUMPS with complex double precision (`zmumps`), which
    *Palace* now requires with `PALACE_WITH_MUMPS`, also in the Spack package
    (`mumps@5.3:+double+complex`).
    [PR 1193](https://github.com/awslabs/palace/pull/1193).
  - The superbuild now builds ParMETIS, which *Palace* links directly, whenever it is
    enabled. Previously it was built only with SuperLU_DIST, STRUMPACK, or MUMPS, so
    configuring with cuDSS as the only sparse direct solver failed.
    [PR 1133](https://github.com/awslabs/palace/pull/1133).
  - The superbuild's sub-makes (the unit tests, GSLIB, LIBXSMM, libCEED, SLEPc, and MFEM's
    test step) now inherit the make jobserver, so GNU make 4.3 and later build them in
    parallel instead of serially. The superbuild also skips Eigen's BLAS, LAPACK, and demos,
    which *Palace* does not use, and clones PETSc and SLEPc shallowly.
    [PR 1180](https://github.com/awslabs/palace/pull/1180).
  - The Spack package now builds STRUMPACK without SLATE by default, as the superbuild does.
    [PR 1223](https://github.com/awslabs/palace/pull/1223).
  - ParMETIS is now optional and disabled by default: enable it with
    `-DPALACE_WITH_PARMETIS=ON` (Spack variant `+parmetis`). Otherwise, `"ParMETIS"` for
    `config["Solver"]["Linear"]["ColumnOrdering"]` falls back to METIS with a warning.
    SchemaVer 4-4-3
    [PR 1195](https://github.com/awslabs/palace/pull/1195).
  - Building the unit tests now requires MFEM with exceptions (`PALACE_MFEM_USE_EXCEPTIONS`
    in the superbuild, `mfem+exceptions` in Spack). The tests of error handling expect
    `MFEM_VERIFY` and `MFEM_ABORT` to throw, and without exceptions the first of them ended
    the whole test run. Without them, `make palace-tests` in the superbuild now fails right
    away instead of after building all the dependencies.
    [PR 1240](https://github.com/awslabs/palace/pull/1240).
  - The superbuild builds fmt 12.1.0 instead of 12.2.0, which does not compile with nvcc,
    and builds Umpire with it instead of letting Umpire install its own copy of fmt over it.
    [PR 1228](https://github.com/awslabs/palace/pull/1228).
  - Removed the `PALACE_WITH_GPU_AWARE_MPI` option: *Palace* now asks MPI at runtime whether
    it is GPU aware.
    [PR 1226](https://github.com/awslabs/palace/pull/1226).
  - Spack builds with `+cudss` now allow cuDSS 0.8, which the builtin `mfem` package capped
    at 0.7.1, with a patch for
    [spack/spack-packages#7693](https://github.com/spack/spack-packages/pull/7693), which
    also applies [mfem/mfem#5758](https://github.com/mfem/mfem/pull/5758).
    [PR 1211](https://github.com/awslabs/palace/pull/1211).
  - With cuDSS, the superbuild now patches MFEM with
    [mfem/mfem#5758](https://github.com/mfem/mfem/pull/5758), as the Spack build does. With
    cuDSS 0.8, the parallel cuDSS solver of MFEM 4.10 did not set the communicator for
    device buffers, and `"Type": "cuDSS"` in `config["Solver"]["Linear"]` crashed in the
    first factorization.
    [PR 1250](https://github.com/awslabs/palace/pull/1250).
  - The unit tests now pass with MFEM's debug device, and the long tests run them on it, on
    1 and 2 processes, to catch host accesses to data whose valid copy is on the device. The
    installed test tree now also discovers each case on the number of processes it runs on,
    which adds the `[Parallel]`-only regression cases to the Spack test jobs.
    [PR 1241](https://github.com/awslabs/palace/pull/1241).
  - The local Spack repository (`spack_repo/local`) now has an `mfem` package which derives
    from the builtin one, so *Palace* builds from it without linking the builtin MFEM recipe
    into it by hand. Remove such a link (`spack_repo/local/packages/mfem`) before updating.
    [PR 1151](https://github.com/awslabs/palace/pull/1151).

## [0.19.0] - 2026-11-02

#### New Features

  - Added total (geometric + kinetic) inductance extraction for thin-film superconductors. A
    `Boundaries.Superconductor` sheet carries the one-sided London kinetic sheet inductance
    `L_ksq = mu0 * lambda * coth(d/lambda)` (via `PenetrationDepth`/`Thickness`, or directly
    via `KineticInductance`); a `FluxLoop` over such a film imposes a prescribed fluxoid and
    the total inductance is read from the field energy.
    [PR 929](https://github.com/awslabs/palace/pull/929).
  - Added `Solver.Linear.LondonPCShift`, a preconditioner-only gauge shift that keeps the
    London magnetostatic solve SPD-solvable by AMS. Magnetostatic simulations with
    `Superconductor` or `FluxLoop` boundaries also enable
    `Solver.Linear.MGAuxiliarySmoother` by default. SchemaVer 3-0-1
    [PR 929](https://github.com/awslabs/palace/pull/929),
    [PR 1051](https://github.com/awslabs/palace/pull/1051).
  - Introduced the `"AbsTol"` option for linear solvers, defaulting to 0.0, to allow using
    an absolute tolerance when defining convergence. SchemaVer 2-1-0
    [PR 734](https://github.com/awslabs/palace/pull/734).
  - Added Method of Manufactured Solutions (MMS) verification for the electrostatic solver,
    confirming optimal `L2` convergence of the potential and recovered field on affine
    hexahedra and curved (second-order) tetrahedra, with polynomial exactness checked on
    affine hexahedra and tetrahedra, and covering non-homogeneous Dirichlet and Neumann
    boundaries and anisotropic permittivity. The manufactured source terms are derived
    either analytically or, optionally, via
    [Enzyme-AD](https://github.com/EnzymeAD/Enzyme), an LLVM-level automatic
    differentiation tool, enabled with a new `PALACE_WITH_ENZYME=ON` build option or the
    `+enzyme` Spack variant (used only to build the unit tests).
    [PR 901](https://github.com/awslabs/palace/pull/901).
  - Added `Boundaries.FluxLoop[].Excitation`, the port excitation convention for flux
    loops: loops sharing a positive excitation index are driven together in one
    magnetostatic solve, each at its own `FluxAmounts`, and `0` holds a loop at zero
    fluxoid. With grouped excitations `terminal-Phi.csv` reports the stored energy and loop
    fluxoids of each excitation instead of the inductance matrix, and the ParaView fields
    are saved per excitation. The default, each loop its own excitation, is unchanged.
    SchemaVer 3-1-0
    [PR 979](https://github.com/awslabs/palace/pull/979).
  - Error estimation for adaptive mesh refinement now uses broken finite element spaces,
    allowing discontinuous fields across interior boundaries without cracking the mesh. Mesh
    cracking is now a per-boundary physical modeling choice (see Interface Changes).
    [PR 994](https://github.com/awslabs/palace/pull/994).
  - Added `Boundaries.Superconductor[].TwoSided`, which models a London film as two coupled
    coincident faces (the exact two-port response of a slab of thickness `d`), capturing
    screening on both faces when `d` is comparable to `lambda`. With the same field on both
    faces, the film reduces to `L_ksq = (mu0 * lambda / 2) * coth(d/(2 * lambda))`. The
    magnetostatic solution space is broken across the film, so the mesh is not cracked.
    Requires the `PenetrationDepth`/`Thickness` form, a 3D mesh, and an interior film.
    SchemaVer 4-1-0
    [PR 992](https://github.com/awslabs/palace/pull/992).

#### Interface Changes

  - Renamed the `FluxLoop` keys `FluxLoopPEC` to `FilmAttributes` and `Regularization` to
    `PecPenetrationDepth`, and limited each `FluxLoop` to a single hole (the schema still
    accepts arrays for `HoleAttributes`/`FluxAmounts`). Existing `FluxLoop` configurations
    must be updated. SchemaVer 2-0-0
    [PR 929](https://github.com/awslabs/palace/pull/929).
  - Added `Solver.Eigenmode.NonlinearMaxIts` (default 100), the maximum number of
    quasi-Newton iterations of each attempt to converge an eigenpair in the hybrid nonlinear
    eigenvalue solver. `Solver.Eigenmode.MaxIts` no longer limits these iterations, and
    only applies to the linear or quadratic eigenvalue solver computing the initial guesses
    of the hybrid solver. SchemaVer 2-2-0
    [PR 1036](https://github.com/awslabs/palace/pull/1036).
  - Removed the `"NSamples"` option of the wave port `"VoltagePath"` and of the
    `"Impedance"` and `"Voltage"` boundary postprocessing paths. Coordinate-path line
    integrals are now exact for the discrete field, so the number of samples no longer has
    any effect, and configurations specifying it must be updated. SchemaVer 3-0-0
    [PR 1049](https://github.com/awslabs/palace/pull/1049).
  - Added the `"Crack"` option to `"Impedance"`, `"RationalImpedance"`, and `"Conductivity"`
    boundaries, which selects the physical model of an interior sheet: a thin film coupling
    the fields on its two sides (`false`, the mesh is not modified) or a conductor much
    thicker than its penetration depth with two independent faces, each with the given
    surface impedance as on an exterior boundary (`true`, the mesh is cracked along the
    boundary). The default is `false`.
    [PR 994](https://github.com/awslabs/palace/pull/994).
  - The mesh is now only cracked by default along interior boundaries with boundary
    conditions which apply to each side separately (PMC or zero charge, and absorbing
    boundaries), and along impedance, rational impedance, and conductivity boundaries with
    `"Crack": true`. Interior PEC, ground, wave port PEC, impedance, rational impedance,
    conductivity, and surface current boundaries are no longer cracked by default. For a
    conductor much thicker than its skin depth with different currents on its two faces,
    this lowers the conductor loss compared to the cracked mesh: use `"Crack": true` to keep
    the previous results. Cracked impedance and rational impedance boundaries no longer
    split the given surface impedance between their two faces: use `"Crack": true` with
    twice the impedance (twice `"Rs"` and `"Ls"`, half `"Cs"`) to keep the previous results.
    Specifying `config["Model"]["CrackInternalBoundaryElements"]` is deprecated: `true`
    restores the previous behavior of cracking all interior boundaries with boundary
    conditions except for lumped ports, with split impedances, and `false` disables cracking
    entirely, which is an error for boundaries with `"Crack": true`. SchemaVer 4-0-0
    [PR 994](https://github.com/awslabs/palace/pull/994).
  - Results change for interior boundaries which are no longer cracked by default. Cracking
    required a local bisection of the elements next to the boundary, which is no longer
    done: on the same mesh, cracked and uncracked PEC sheets give the same results, but the
    coarser mesh changes results within the discretization error, for example by about 3.4%
    for the metal-air and metal-substrate participation ratios of the `cpw` regression
    cases, and by up to 2.8% for their external quality factors. Cracking an interior
    surface current excitation decoupled the fields on the two sides of the source sheet:
    the inductance of the `microstrip` regression case, for example, decreases from 7.43 pH
    to 5.64 pH with PEC conductors (below the parallel plate estimate of 6.28 pH, which
    neglects the fringing fields), and by 12% with superconducting conductors. Interior
    conductivity boundaries which are not cracked, also with
    `config["Model"]["CrackInternalBoundaryElements"]` set to `false`, now model the
    conductor surfaces on both faces of the sheet, with an admittance `2/Z` instead of
    `1/Z`.
    [PR 994](https://github.com/awslabs/palace/pull/994).
  - Interior boundaries which are to be cracked (with `"Crack": true`, or with boundary
    conditions which apply to each side separately) are an error where the mesh cannot be
    cracked along them: on a mesh with hexahedra, prisms, or pyramids refined by
    `config["Model"]["Refinement"]["Boxes"]` or `["Spheres"]`, which makes it nonconformal,
    and on a nonconformal input mesh, for example from a previous adaptive simulation,
    which is not already cracked along them. The mesh was previously left uncracked.
    [PR 994](https://github.com/awslabs/palace/pull/994).
  - Surface flux postprocessing with `"TwoSided": false` on interior boundaries which are no
    longer cracked gives the average of the fluxes on the two sides, instead of the sum of
    the fluxes of the two faces of the cracked mesh.
    [PR 994](https://github.com/awslabs/palace/pull/994).

#### Performance Improvements

  - Reduced matrix-free material and boundary operator work by omitting elements outside
    shared nonzero-coefficient support unions, including compatible complex operator
    packing.
    [PR 987](https://github.com/awslabs/palace/pull/987).
  - Accelerated adaptive online sweeps by replacing 2D wave-port EVP solves with a per-port
    PROM trained on the offline modes. Also reusing reduced operators and wave-port state
    across excitations, evaluating the wave-port modal correction and excitation of the
    PROM from port-space mode pairings instead of per-frequency assembly of mode vectors on
    the full mesh, evaluating default domain energies in reduced coordinates, and evaluating
    port quantities without unnecessary magnetic-field reconstruction when possible.
    [PR 909](https://github.com/awslabs/palace/pull/909).
  - Restricted the assembly of wave-port mode vectors (excitation and modal correction) to
    the port boundary elements instead of looping over all boundary elements of the mesh,
    and assembled the per-frequency wave-port mode forms (S-parameter projection and modal
    reactions) in a single sweep over the port elements.
    [PR 909](https://github.com/awslabs/palace/pull/909).
  - CSV output tables are now appended row by row instead of rewritten at every measurement,
    so long transient and single-excitation driven runs write O(N) rather than O(N²) bytes.
    [PR 942](https://github.com/awslabs/palace/pull/942).

#### Bug Fixes

  - Fixed the sign of the second-order absorbing boundary condition term (`"Absorbing"` with
    `"Order": 2`): it now matches β = μ⁻¹c₀/(2iω) in the documentation. Before, the extra
    term made the boundary reflect more than the first-order condition at oblique incidence.
    [PR 1070](https://github.com/awslabs/palace/pull/1070).
  - Fixed cracking of interior boundaries in meshes with quadrilateral faces, where a
    cracked face with three vertices on the crack front (at a corner of the crack) merged
    with its twin and broke parallel mesh construction.
    [PR 992](https://github.com/awslabs/palace/pull/992).
  - Fixed numeric wave ports on superconducting lines selecting an evanescent mode: the
    kinetic inductance makes the line modes slower than bulk waves, above the eigenvalue
    target of the port mode solve, which only sought modes below it. The port modes are
    now sought on both sides of the target. Added `Boundaries.WavePort[].Target`, the
    effective index near which the port modes are sought, to select a mode far from the
    default target. Wave ports warn when the selected mode is evanescent. SchemaVer 2-3-0
    [PR 1067](https://github.com/awslabs/palace/pull/1067).
  - Fixed the 2D magnetic field energy (`E_mag`, `p_mag`) of driven, eigenmode, and
    transient simulations and of boundary modes (the out-of-plane part), and the 2D error
    estimates of all problem types but electrostatics, which also drive adaptive mesh
    refinement. Both used the out-of-plane magnetic flux density scaled by the element
    Jacobian determinant, which could put `E_mag` off by orders of magnitude.
    [PR 1069](https://github.com/awslabs/palace/pull/1069).
  - Fixed the sign of `Im{Z}` in `port-Z.csv` for wave ports with a `"VoltagePath"`: the
    total-field impedance was computed as `|V|² / P` instead of `|V|² / conj(P)`, giving
    `conj(Z)`. `Re{Z}` and `Z_PV` are unchanged.
    [PR 1066](https://github.com/awslabs/palace/pull/1066).
  - Fixed the final ParaView save (mesh partition and error indicator) overwriting a saved
    field when sources are written out of index order, for example a magnetostatic
    `SurfaceCurrent` index above a `FluxLoop` index.
    [PR 979](https://github.com/awslabs/palace/pull/979).
  - Fixed boundary coefficient terms being added to attributes outside their boundary when
    attributes with equal properties shared one material entry (a term stamped per attribute
    or per port element was counted once per attribute on all of them). This affects every
    coefficient combining several boundary terms: the boundary mode (wave port) system
    matrices and the driven extra-system matrix (surface conductivity, rational impedance,
    wave ports), whose results change for configurations with several such attributes, and
    the 3D preconditioner, which now matches the intended matrix.
    [PR 962](https://github.com/awslabs/palace/pull/962).
  - Fixed the flux error estimators on meshes with several element geometry types, where
    every estimate after the first (and the imaginary part of complex fields) reused stale
    field data for all geometry types but the first.
    [PR 962](https://github.com/awslabs/palace/pull/962).
  - Fixed `"BoundaryMode"` simulations with p-multigrid preconditioning
    (`"MGMaxLevels"` > 1) aborting in the Chebyshev smoother setup. The Chebyshev and Jacobi
    smoother spectral estimates now accept any finite, nonzero diagonal, scaling by its
    absolute value (unchanged for positive diagonals).
    [PR 977](https://github.com/awslabs/palace/pull/977).
  - Fixed a bug with first-order absorbing boundary condition on the out-of-plane field
    component in `"BoundaryMode"` simulations and wave port mode solves, which sometimes
    used incorrect boundary material properties.
    [PR 977](https://github.com/awslabs/palace/pull/977).
  - Fixed `GitTag` in `palace.json` reporting `"UNKNOWN"` for builds without usable Git
    metadata. The version can now be supplied with the `PALACE_GIT_COMMIT_ID` CMake option;
    the Spack package sets it from the resolved commit (`v<version>` for releases, from
    0.19.0 on), and the containers embed the `git describe` of the built commit.
    [PR 974](https://github.com/awslabs/palace/pull/974).
  - Corrected the `FluxLoop` hole inductance, which was low in 0.18 (e.g. the
    `circular_hole` PEC limit moves from 2.00 to 2.85 pH): 0.18 pinned the film's tangential
    field to a regularized 2D surface-curl solution, whereas the film is now driven by a
    curl-free cut generator and relaxes freely. Re-run existing `FluxLoop` cases; the
    regression references were re-baselined.
    [PR 929](https://github.com/awslabs/palace/pull/929).
  - Fixed CG, GMRES, and FGMRES returning NaN when the initial residual is exactly zero
    (e.g. a zero right-hand side) and no absolute tolerance is set.
    [PR 941](https://github.com/awslabs/palace/pull/941).
  - Fixed driven-sweep restarts (`"Restart"` > 1) aborting with
    `Column ... not found in table`, because reloaded CSV tables kept stale column-name
    indices.
    [PR 944](https://github.com/awslabs/palace/pull/944).
  - Fixed the ordering of the initial guesses of the hybrid nonlinear eigenvalue solver
    when a linear eigenpair has a residual equal to the low-error threshold, for example
    when several residuals are exactly zero: the ordering was undefined, and could try most
    of the low-error guesses after the high-error ones.
    [PR 999](https://github.com/awslabs/palace/pull/999).
  - Fixed the sign of the London penetration depth term for the out-of-plane field component
    in `"BoundaryMode"` simulations and wave ports.
    [PR 1025](https://github.com/awslabs/palace/pull/1025).
  - Fixed issues affecting non-cracked 2D nonconformal meshes, and the wave ports of
    non-cracked 3D nonconformal meshes, where the edges on the unrefined side were not
    constrained. This patches MFEM with
    [mfem/mfem#5531](https://github.com/mfem/mfem/pull/5531).
    [PR 1023](https://github.com/awslabs/palace/pull/1023).
  - Fixed boundary mode simulations extracting their cross-section from a nonconformal 3D
    mesh (such as a mesh saved by an adaptive mesh refinement run), which lost all boundary
    conditions of the cross-section.
    [PR 1023](https://github.com/awslabs/palace/pull/1023).
  - Fixed a memory leak in the AMS preconditioner at order 1, including the lowest-order
    level of p-multigrid: the interpolation matrices that hypre builds from the vertex
    coordinates were never freed, so memory grew at every operator update, such as each
    frequency of a driven sweep (about 1.9 GiB per frequency for 3.9M unknowns on GPU).
    [PR 1038](https://github.com/awslabs/palace/pull/1038).
  - Fixed integer range expansion in configuration files rewriting brackets inside strings,
    so a path such as `"mesh[1-3].msh"` is no longer read as `"mesh[1,2,3].msh"`, in both
    *Palace* and `scripts/validate-config`.
    [PR 970](https://github.com/awslabs/palace/pull/970).
  - Fixed the electric surface flux (`surface-F.csv`) and boundary surface charge (`Q_s`)
    of complex fields in lossy dielectrics, which used the real permittivity only; they now
    use the complex permittivity `ε(1 − i tanδ)` of the material model, consistent with the
    solver. Also corrected the documented `Q_s` units to C/m².
    [PR 953](https://github.com/awslabs/palace/pull/953).
  - Fixed a heap overflow in 2D surface flux postprocessing with an explicit `"Center"`.
    [PR 953](https://github.com/awslabs/palace/pull/953).
  - Fixed a segmentation fault of the hybrid nonlinear eigenvalue solver when the
    quasi-Newton refinement converges none of the eigenpairs, which is now reported as an
    error since fewer eigenmodes than requested were found.
    [PR 1036](https://github.com/awslabs/palace/pull/1036).
  - Fixed numeric wave-port and boundary-mode mode ordering on lossy cross-sections (e.g.
    with absorbing or finite-conductivity boundaries) that could select a strongly
    evanescent mode instead of the intended propagating mode. Exact and reduced (adaptive
    sweep) mode solves now rank modes by the complex distance of the propagation constant
    from the target.
    [PR 1019](https://github.com/awslabs/palace/pull/1019).
  - Fixed crashes in the libCEED setup on nonconforming domain submeshes and in the flux
    error estimators on processes without elements of a submesh.
    [PR 1022](https://github.com/awslabs/palace/pull/1022).
  - Fixed silent misparsing of Nastran coordinates with implicit or Fortran `D` exponents
    (e.g. `-7.-1` was read as `-7.0` instead of `-0.7`), and read blank or
    trailing-trimmed fixed-width fields as zero instead of aborting.
    [PR 951](https://github.com/awslabs/palace/pull/951).
  - Fixed reading Nastran meshes exported by Gmsh, which have no `BEGIN BULK` line. Free
    field (comma-separated) cards that omit trailing fields no longer reuse the previous
    field (`CTRIA3,1,1,1,2,3` became a degenerate 6-node triangle), free field and
    blank-field continuation lines are read, and the final line no longer needs a newline.
    `GRID` points with a nonzero coordinate system (`CP`, or a `GRDSET` default) now abort,
    since coordinate systems are not applied.
    [PR 951](https://github.com/awslabs/palace/pull/951).
  - Fixed driven frequency sampling edge cases: `"NSample": 1` now samples `"MinFreq"`
    instead of producing a NaN frequency, and a `"FreqStep"` sweep with `"MaxFreq"` below
    `"MinFreq"`, a nonpositive step, or too many steps for an `int` now aborts instead of
    sampling only `"MinFreq"`, crashing, or sweeping below `"MinFreq"`. `validate-config`
    now also rejects circuit synthesis without a positive `"AdaptiveTol"`, as *Palace*
    already did, and the schema rejects 0 GHz samples, where the driven solve is singular.
    SchemaVer 2-2-1
    [PR 952](https://github.com/awslabs/palace/pull/952).
  - Fixed adaptive frequency sweeps hanging when all samples were nearly the same
    frequency, and circuit synthesis with a single distinct sample, which now aborts at
    startup instead of failing in the sweep.
    [PR 952](https://github.com/awslabs/palace/pull/952).
  - Fixed out-of-bounds writes for `"Impedance"` and `"Conductivity"` boundary attributes
    outside the range of the mesh boundary attributes (for example `0` or a typo). They are
    now ignored with a warning, like other unknown boundary attributes.
    [PR 1002](https://github.com/awslabs/palace/pull/1002).
  - Fixed coordinate-path line integrals (wave port `"VoltagePath"` and the `"Impedance"`
    and `"Voltage"` postprocessing paths in `"BoundaryMode"` simulations) losing accuracy
    on locally refined meshes: a few tenths of a percent in `Z_PV` on the CPW examples, and
    up to about 1% after several levels of adaptive refinement towards conductor edges,
    where `Z_PV` then changed erratically from one level to the next. They are now exact for
    the discrete field on affine elements, and the wave port voltage no longer needs GSLIB
    or a point search over the full 3D mesh.
    [PR 1049](https://github.com/awslabs/palace/pull/1049).
  - Fixed wave port modes depending on the mesh partitioning: for some partitionings, the
    finite element spaces of the wave port cross-section were inconsistent between
    processes, and the port eigenvalue problem gave spurious modes. This patches MFEM with
    [mfem/mfem#5639](https://github.com/mfem/mfem/pull/5639), which orders the shared
    entities of `ParSubMesh` consistently across processes.
    [PR 1056](https://github.com/awslabs/palace/pull/1056).
  - Fixed wave port boundary conditions after nonconforming adaptive mesh refinement in
    parallel: the boundary edges of the port cross-section could miss the attribute of the
    adjacent boundary when that boundary was owned by another process, so its boundary
    condition was not applied on the port. Likewise, an uncracked internal boundary
    crossing the port (now the default; before with
    `"CrackInternalBoundaryElements": false` or a nonconformal input mesh) could miss its
    boundary condition on the port in parallel.
    [PR 1056](https://github.com/awslabs/palace/pull/1056).
  - Fixed driven-sweep restarts (`"Restart"` > 1) with `"FarField"` postprocessing, which
    always aborted while reloading the CSV tables because the far-field table was never
    read back. It now reloads and validates like the other tables, matching its
    one-row-per-direction layout.
    [PR 1075](https://github.com/awslabs/palace/pull/1075).
  - Fixed interface dielectric energies on uncracked interior metal sheets (now the default;
    before with `config["Model"]["CrackInternalBoundaryElements"]` disabled), which used
    the energy of the average of the fields of both sides for type `"Default"`, and a single
    face for types `"MA"` and `"MS"` on sheets with the same material on both sides, such as
    air bridges. They now give the same results as on a cracked mesh.
    [PR 994](https://github.com/awslabs/palace/pull/994).
  - Fixed silently wrong results of multi-GPU simulations with GPU-aware MPI, such as wrong
    S-parameters and slow or failed GMRES convergence, caused by a race in the device
    matrix-vector product of hypre. The superbuild now patches hypre v3.2.0 with
    [hypre-space/hypre#1629](https://github.com/hypre-space/hypre/pull/1629); for Spack
    builds, the patch is in
    [spack/spack-packages#7198](https://github.com/spack/spack-packages/pull/7198).
    [PR 1062](https://github.com/awslabs/palace/pull/1062).

#### Documentation

  - The developer testing notes now describe `TestMeshPath` for the unit test meshes and
    `PALACE_TEST_DATA_DIR` instead of the removed `MFEM_DATA_PATH`, and
    `test/data/mesh/README.md` records the source and MFEM version of each test mesh.
    [PR 1073](https://github.com/awslabs/palace/pull/1073).
  - Fixed the sign in the denominators of the finite-thickness surface impedance formula in
    the reference docs, which now match the implementation.
    [PR 1074](https://github.com/awslabs/palace/pull/1074).
  - Documented in the developer notes that schema validation tightenings which only
    reject configurations that never produced valid solver output are bug fixes
    (ADDITION), not breaking (MODEL) changes.
    [PR 952](https://github.com/awslabs/palace/pull/952).
  - Restored the paragraph on the outputs of the lumped and wave port case of the coaxial
    example, which was cut off mid-equation.
    [PR 1018](https://github.com/awslabs/palace/pull/1018).
  - The installation guide and quick start now install Spack from the release series
    *Palace* is tested with (`releases/v1.2`) instead of Spack `develop`.
    [PR 990](https://github.com/awslabs/palace/pull/990).

#### Build system

  - *Palace* now requires a C++20 compiler, including for CUDA and HIP device code, so
    CUDA builds need CUDA 12.0. The Spack recipe keeps
    `cxxstd=17` available for 0.16 to 0.18.
    [PR 654](https://github.com/awslabs/palace/pull/654).
  - GPU Spack builds from 0.19 no longer cap Umpire at 2025.12; MFEM is built as C++20 to
    match. 0.16 to 0.18 keep Umpire 2025.12 as C++17.
    [PR 654](https://github.com/awslabs/palace/pull/654).
  - Bumped the MFEM dependency to v4.10 and dropped the backport patches merged
    upstream (PRs 4983, 5246, 5415, 5124, and the Gmsh reader rewrite), keeping
    only the still-unmerged patches (PRs 3847, 5353, 5494, 5502).
    [PR 918](https://github.com/awslabs/palace/pull/918).
  - Bumped the MUMPS dependency of the superbuild to 5.9.1. The superbuild now uses the
    ParMETIS and METIS it builds instead of letting MUMPS download its own.
    [PR 1026](https://github.com/awslabs/palace/pull/1026).
  - A `BLA_VENDOR` passed to CMake now takes precedence over the BLAS/LAPACK vendor
    detected from the environment, and AOCL is located through CMake's `FindBLAS` and
    `FindLAPACK`. *Palace* now requires CMake 3.27 or later.
    [PR 1026](https://github.com/awslabs/palace/pull/1026).
  - `palace --version` now reports the version of every linked dependency, and the build
    identifier set with the `PALACE_BUILD_ID` CMake option (the Spack package sets it to
    its DAG hash).
    [PR 1028](https://github.com/awslabs/palace/pull/1028).
  - The superbuild dependencies are now pinned to release tags instead of commit SHAs and
    were bumped to their latest releases. The Spack package now uses a libCEED release
    instead of a development commit.
    [PR 1028](https://github.com/awslabs/palace/pull/1028).
  - The `cudss` variant of the Spack package now requires *Palace* 0.19 or later, which
    builds against MFEM 4.10: the MFEM `cudss` variant does not exist for the MFEM 4.9 of
    0.16 to 0.18.1, so `palace@0.18+cudss` could not be concretized.
    [PR 1053](https://github.com/awslabs/palace/pull/1053).
  - Added an MFEM patch for [mfem/mfem#5698](https://github.com/mfem/mfem/pull/5698)
    (`NCMesh::GetRootTransforms`), used to identify the interior boundary sides of
    nonconforming meshes.
    [PR 994](https://github.com/awslabs/palace/pull/994).
  - Added an MFEM patch for [mfem/mfem#5610](https://github.com/mfem/mfem/pull/5610),
    which keeps host hypre matrix products from reading a device-resident row cache.
    [PR 992](https://github.com/awslabs/palace/pull/992).
  - Bumped the superbuild dependencies to their latest releases: libCEED v1.0.1,
    SuperLU_DIST v9.3.1, json-schema-validator 2.4.1, fmt 12.2.0, Umpire v2026.07.2, and
    Enzyme v0.0.303. ButterflyPACK stays at v4.1.0, as STRUMPACK 8.1.0 does not link
    against ButterflyPACK 5.0.0.
    [PR 1114](https://github.com/awslabs/palace/pull/1114).
  - Added an MFEM patch for [mfem/mfem#5714](https://github.com/mfem/mfem/pull/5714),
    which restores reading Gmsh meshes whose boundary elements have a different order than
    the volume elements, such as linear tetrahedra with second-order boundary triangles, as
    produced by Gmsh when optimizing a second-order mesh with Netgen. The Gmsh reader of
    MFEM 4.10 rejected them with "Variable order Gmsh meshes are not supported", whereas
    *Palace* 0.18 read them as linear meshes.
    [PR 1122](https://github.com/awslabs/palace/pull/1122).

## [0.18.1] - 2026-09-21

#### New Features

  - Added machine-readable schema compatibility data to the installed schema files and
    generated the developer documentation table from the same source
    [PR 881](https://github.com/awslabs/palace/pull/881).
  - Improve BoundaryMode linear solver convergence when lossy boundary conditions are present
    by including complex terms in the real-valued preconditioner, or using an exact
    complex-valued preconditioner when `"ComplexCoarseSolve"` is true. Numeric wave ports
    can override this choice per port with `"ComplexCoarseSolve"`, without changing the full
    3D system preconditioner. SchemaVer 1-7-0
    [PR 921](https://github.com/awslabs/palace/pull/921).

#### Interface Changes

  - The adapted mesh saved by `config["Model"]["Refinement"]["SaveAdaptMesh"]` is now
    gzip-compressed and written with a `.meshgz` extension when *Palace* is built with `zlib`
    support (otherwise it is written uncompressed as `.mesh`, as before). This mesh can be
    used directly in Palace. [PR 923](https://github.com/awslabs/palace/pull/923).

#### Performance Improvements

  - Reduced repeated work in complex operators [PR
    932](https://github.com/awslabs/palace/pull/932).
  - Reduced repeated work in PROM construction [PR
    930](https://github.com/awslabs/palace/pull/930).
  - Adaptive driven sweeps now buffer CSV output tables in memory during the online phase
    and rewrite them at most once every 10 s (and at the end of the sweep), instead of
    rewriting the growing tables at every output frequency.
    [PR 938](https://github.com/awslabs/palace/pull/938).

#### Bug Fixes

  - Fixed issues with nonconformal AMR corrupting the wave port mesh and VoltagePath line
    integral in 3D simulations. [PR 919](https://github.com/awslabs/palace/pull/919).
  - Fixed issues with reading from MFEM meshes (`.mesh`) deadlocking simulations
    or leading to incorrect results. [PR 927](https://github.com/awslabs/palace/pull/927).
  - Fixed numeric wave ports ignoring their configured `"MaxIts"` and `"KSPTol"`, so the
    port-mode linear solve inherited the tolerance of the full 3D linear solver instead.
    [PR 921](https://github.com/awslabs/palace/pull/921).
  - Fixed cuDSS builds with MPI implementations other than Open MPI. The cuDSS MPI
    communication layer is now built against the selected MPI, by the superbuild from the
    source in the cuDSS archive and by Spack via `cudss+mpi`, instead of loading NVIDIA's
    Open MPI binary. [PR 826](https://github.com/awslabs/palace/pull/826).
  - Fixed a reference-counter overflow in nonconformal meshes with high-valence vertices,
    which could assert or crash during adaptive mesh refinement.
    [PR 934](https://github.com/awslabs/palace/pull/934).
  - Fixed the units of the far-field output `farfield-rE.csv`, which was off by a factor
    `Lc / Z₀` and so depended on the characteristic length `Lc`.
    [PR 936](https://github.com/awslabs/palace/pull/936).
  - Fixed the quadrature data offset in the H(div) mass build QFunction, which left the cached
    curl-curl block of 2D-in-3D H(div) operators unwritten and partially overwrote the mass
    block. [PR 931](https://github.com/awslabs/palace/pull/931).
  - Fixed non-unitary wave-port S-parameters for modes with a longitudinal electric field
    (TM/hybrid modes), where a lossless shorted guide could report `|S11| > 1`. A modal
    correction to the port Robin operator restores unitarity and reciprocity across driven,
    adaptive, eigenmode, and circuit-synthesis solves; TEM/TE modes are unchanged.
    [PR 886](https://github.com/awslabs/palace/pull/886).
  - Fixed the SLP nonlinear eigensolver to fall back to the Hybrid method when SLEPc is
    unavailable or an ARPACK backend is selected (SLP is realized only through SLEPc), resolved
    before the Hybrid interpolation is built, and to handle a null damping matrix and a missing
    nonlinear term, preventing crashes on otherwise valid problems.
    [PR 886](https://github.com/awslabs/palace/pull/886).
  - Reported synthesized eigenvalue estimates with the same `Q = |ω|/(2|Im ω|)` convention as
    the eigenmode postprocessor, and report HDM absolute and backward residuals for every root
    instead of filtering by fixed quality-factor or coordinate-norm cutoffs.
    [PR 886](https://github.com/awslabs/palace/pull/886).

#### Build system

  - Improved PETSc and SLEPc CMake configuration diagnostics to include output from failed
    compile and runtime probes [PR 880](https://github.com/awslabs/palace/pull/880).
  - Pinned the libCEED commit in the Spack recipe per Palace release instead of building an
    unpinned libCEED `develop`. [PR 940](https://github.com/awslabs/palace/pull/940).

## [0.18.0] - 2026-09-09

#### New Features

  - Improved configuration schema validation errors to list valid enum values through nested
    schema alternatives and suggest the canonical capitalization for case-only mismatches
    [PR 890](https://github.com/awslabs/palace/pull/890).
  - Added libCEED-based GPU evaluation for domain and boundary visualization fields in
    ParaView and grid function output, preserving native primary-field spaces and
    discontinuous element-local derived fields
    [PR 825](https://github.com/awslabs/palace/pull/825).
  - Added libCEED-based GPU evaluation for boundary postprocessing functionals, avoiding
    host coefficient projection for energy, flux, current, port, and far-field reductions
    [PR 824](https://github.com/awslabs/palace/pull/824).
  - Added a `RationalImpedance` boundary condition: a surface (Robin) impedance boundary
    whose per-square impedance is an arbitrary rational function of frequency,
    `Zs(s) = N(s)/D(s)` with `s = iω`, given by numerator and denominator polynomial
    coefficients (its zeros and poles), generalizing the parallel-RLC `Impedance` boundary
    to any passive lumped-network response. SchemaVer 1-1-0
    [PR 770](https://github.com/awslabs/palace/pull/770).
  - Added support for the [NVIDIA cuDSS](https://docs.nvidia.com/cuda/cudss/index.html)
    high-performance CUDA sparse direct solver, selectable via
    `config["Solver"]["Linear"]["Type"] = "cuDSS"` for the KSP and wave port solvers.
    Enable at build time with `PALACE_WITH_CUDSS=ON` (requires `PALACE_WITH_CUDA=ON`).
    SchemaVer 1-3-0 [PR 717](https://github.com/awslabs/palace/pull/717).
  - Added control over how *inactive* surface current ports are treated during a
    magnetostatic inductance sweep, via `config["Solver"]["Magnetostatic"]["InactivePorts"]`
    (`"Open"`, the default, or `"Short"`). `"Open"` applies a natural (zero surface current)
    boundary condition so no induced current flows across an inactive port, while `"Short"`
    treats it as a perfect conductor (PEC) allowing induced screening currents. The mode can
    be overridden per port with `config["Boundaries"]["SurfaceCurrent"][...]["InactiveMode"]`.
    SchemaVer 1-5-0 [PR 831](https://github.com/awslabs/palace/pull/831).
  - Added flux-loop excitation support for magnetostatic simulations, enabling
    flux-trapping analysis with surface-curl postprocessing, flux-only
    inductance extraction, and corresponding examples.
    [PR 461](https://github.com/awslabs/palace/pull/461).
  - Added support for magnetostatic inductance extraction with combined `SurfaceCurrent` and
    `FluxLoop` excitations, which was previously rejected. The self-inductance blocks come
    from the usual cross-energies, while the current-flux mutual inductance is measured from
    the magnetic flux linked through each current port's aperture during the flux excitations,
    since the two excitation types are energy-orthogonal and their coupling does not appear in
    the cross-energy matrix. Every surface-current element in a mixed simulation specifies
    an oriented `"Aperture"` containing its spanning-surface `"Attributes"` and Cartesian
    `"Direction"`; multielement ports combine the element linkages using the same weights as
    their parallel current excitations. Mixed extraction requires all current ports to be
    open when inactive and always reports one complete bare inductance matrix. SchemaVer
    1-6-0 [PR 861](https://github.com/awslabs/palace/pull/861).
  - Improve hybrid nonlinear eigensolver convergence when using 2nd-order absorbing and
    rational impedance boundary conditions. [PR 792](https://github.com/awslabs/palace/pull/792).
  - Enable circuit synthesis with frequency-dependent boundary conditions, including
    wave ports with a new optional `IncludeInSynthesis` wave-port flag. SchemaVer 1-4-0
    [PR 811](https://github.com/awslabs/palace/pull/811).
  - Added a `"Problem"`/`"Iteration"` field to the `palace.json` metadata file, recording the
    1-based index of the most recently completed adaptive mesh refinement (AMR) iteration
    (`1` for the initial solve, matching the `iterationXX` archive subdirectory).
    [PR 906](https://github.com/awslabs/palace/pull/906).
  - Emit a `SavedAdaptedMesh` block to `palace.json` when
    `config["Model"]["Refinement"]["SaveAdaptMesh"]` is enabled and adaptation was performed,
    recording the true (conforming) topological entity counts of the adapted mesh broken down
    by element and face geometry (vertices, edges, faces per face geometry, and cells per
    element geometry), together with the sorted domain and boundary attributes. The block is
    written for every adapted mesh: the top-level `palace.json` describes the final mesh, and
    (with `SaveAdaptIterations` also enabled) each `iterationX/palace.json` describes that
    iteration's mesh, so each saved mesh is paired with a matching block.
    [PR 911](https://github.com/awslabs/palace/pull/911).

#### Interface Changes

  - Eigenmode simulations with frequency-dependent boundary conditions (e.g. waveports,
    second-order absorbing, surface conductivity) now evaluate the boundary conditions at
    the true complex frequency/eigenmode. Previously, the boundary conditions were
    evaluated using only the real component of the eigenmode.
    [PR 778](https://github.com/awslabs/palace/pull/778).
  - Enabled the `RationalImpedance` boundary condition in eigenmode simulations, handled
    by the nonlinear eigenvalue solver and evaluated at the complex eigenfrequency.
    SchemaVer 1-3-1 [PR 778](https://github.com/awslabs/palace/pull/778).
  - Excited lumped ports may now carry reactance (`"L"` and/or `"C"`, or the
    surface-parameter equivalents `"Ls"`/`"Cs"`, including purely reactive ports with
    `"R": 0` / `"Rs": 0`). The reactance enters the system matrix as a physical
    termination; the incident drive is normalized to the port `"R"` when positive, or to
    an internal unit reference impedance for a purely reactive port. Previously, excited
    lumped ports were required to be purely resistive. As part of this change, *passive*
    purely reactive lumped ports (`R = 0` with `L` and/or `C`) now report a finite
    S-parameter row referenced to the internal unit impedance, where previously their
    `port-S.csv` row was identically zero; similarly, the incident columns `inc<idx>` of
    `port-V.csv` and `port-I.csv` at a purely reactive excited port now report finite
    unit-reference values, where previously both were zero. These are bookkeeping
    quantities referenced to the internal unit impedance, not physical incident waves.
    [PR 841](https://github.com/awslabs/palace/pull/841).

#### Performance Improvements

  - Omit material terms with mathematically exact-zero coefficients from fine-level partial
    assembly while retaining the configured coarse sparse structure for symbolic reuse.
    [PR 876](https://github.com/awslabs/palace/pull/876).
  - Reused screened magnetostatic operators and AMS preconditioners across
    open-port excitations with the same inactive shorted-port set, avoiding
    repeated assembly and setup during multi-port inductance sweeps.
    [PR 879](https://github.com/awslabs/palace/pull/879).

#### Bug Fixes

  - Fixed a distributed NLEPS fallback crash when a rank has no essential true
    degrees of freedom and the nonlinear eigensolver exhausts its initial
    guesses. The solve now reports the unconverged result rather than
    dereferencing a null DoF list.
    [PR 922](https://github.com/awslabs/palace/pull/922).
  - Fixed `linalg::MatrixSqrt`/`MatrixPow` returning incorrect results for fully
    anisotropic material tensors (all three off-diagonal entries nonzero, e.g. a crystal
    with generically-rotated `MaterialAxes`). The closed-form 3x3 eigen-decomposition used
    an incorrect invariant and eigenvector expressions that break for degenerate spectra
    (such as rotated uniaxial tensors); this branch now uses MFEM's robust symmetric
    eigensolver. Affected `√(μ⁻¹ε)`, `(με)^(-1/2)`, `ε·√(I + tanδ·tanδᵀ)` in the material
    operator and the flux error-estimator weights.
    [PR 912](https://github.com/awslabs/palace/pull/912).
  - Fixed adaptive iteration output archiving overwriting earlier meshes and made its
    filesystem updates more robust. [PR 892](https://github.com/awslabs/palace/pull/892).
  - Fixed ParaView output for multiple driven excitations deleting fields from earlier
    excitations. [PR 892](https://github.com/awslabs/palace/pull/892).
  - Fixed a false-positive in the domain material-coverage check that could abort numeric
    wave-port simulations under nonconformal AMR on multiple MPI ranks. The check now
    validates only domains owned by a local volume element, ignoring ghost/neighbor
    bookkeeping attributes. [PR 888](https://github.com/awslabs/palace/pull/888).
  - Reject all-zero numerator or denominator polynomial coefficients in
    `config["Boundaries"]["RationalImpedance"]` during schema validation, matching the
    existing checks in the configuration parser and providing users with earlier feedback.
    SchemaVer 1-5-1 [PR 874](https://github.com/awslabs/palace/pull/874).
  - Fixed validation of domain material coverage so postprocessing and retained mesh
    attributes without a corresponding `config["Domains"]["Materials"]` entry are rejected
    instead of silently assigning zero material coefficients to retained volumes. [PR
    840](https://github.com/awslabs/palace/pull/840).
  - Fixed smoother spectral estimates to pass a Hermitian similarity operator to the HEP
    solver [PR 837](https://github.com/awslabs/palace/pull/837).
  - Fixed saving output to non-shared filesystems [PR 813](https://github.com/awslabs/palace/pull/813).
  - Fixed S-parameter post-processing for mixed Floquet + lumped/wave port configurations.
    Previously, `MeasureSParameter()` skipped processing when Floquet ports coexisted with
    lumped or wave ports, leaving `port-S.csv` with incorrect values. The fix applies a power
    normalization factor, restoring S-matrix unitarity and reciprocity for the mixed
    case [PR 804](https://github.com/awslabs/palace/pull/804).
  - Fixed a bug where a mesh saved with `"SaveAdaptMesh"` during nonconformal AMR on a
    periodic problem could not be used as the input mesh for a subsequent solve. Loading now
    detects the already-periodic mesh and skips the periodicity construction.
    [PR 810](https://github.com/awslabs/palace/pull/810).
  - Fixed an overflow in the mesh broadcast path used when loading nonconformal meshes by
    introducing a chunked MPI broadcast call handle arbitrarily large meshes.
    [PR 810](https://github.com/awslabs/palace/pull/810).
  - Fixed a bug in the 2D mode eigensolver that sometimes led to crashes when waveports
    were used in conjunction with non-zero conductivity materials.
    [PR 778](https://github.com/awslabs/palace/pull/778).
  - Fixed a bug in the 2D mode eigensolver for lossy cross-sections, where a complex
    permittivity term was missing. [PR 778](https://github.com/awslabs/palace/pull/778).
  - Fixed numeric wave port and automatic boundary-mode targeting for anisotropic
    materials, which could select an evanescent mode instead of the mode with the largest
    propagation constant. [PR 836](https://github.com/awslabs/palace/pull/836).
  - Fixed intermittent MPI deadlocks in output-directory unit tests when ranks observed
    filesystem changes at different times. [PR
    839](https://github.com/awslabs/palace/pull/839).

#### Documentation

  - Added a circuit-extraction guide covering the reduced-order circuit
    workflow, including the treatment of nonlinear frequency-dependent
    boundary terms.
    [PR 812](https://github.com/awslabs/palace/pull/812).
  - Corrected the configuration validation script name in the docs
    (`validate-config`). [PR 891](https://github.com/awslabs/palace/pull/891).
  - Clarified how to interpret the elapsed time report: indented rows are exclusive
    sub-categories, parent rows are remainders, and Min/Max/Avg are over MPI ranks.
    [PR 885](https://github.com/awslabs/palace/pull/885).

## [0.17.0] - 2026-06-28

#### New Features

  - Added a new feature guide for adaptive frequency sweeps in driven simulations, with
    CPW lumped-port and transmon examples, plus reference documentation for the adaptive
    PROM/MRI algorithm and practical guidance on tolerances, convergence, and validation
    [PR 702](https://github.com/awslabs/palace/pull/702).
  - Added a
    [SchemaVer](https://docs.snowplow.io/docs/pipeline-components-and-non-pipeline-components/iglu/common-architecture/schemaver/)
    version to the root configuration JSON schema via the standard `"$id"` field
    (`"urn:palace:schema:1-0-0"`). The schema contract is now versioned independently of
    the *Palace* release so downstream tools can reason about configuration
    compatibility. See `docs/src/developer/notes.md` for details. [PR
    765](https://github.com/awslabs/palace/pull/765).
  - Added `"IncludeInSynthesis"` boolean flag to lumped port configuration (default
    `true`). When adaptive driven circuit synthesis is enabled
    (`config["Solver"]["Driven"]["AdaptiveCircuitSynthesis"]`), this flag controls
    whether the port contributes a port-mode basis vector to the reduced-order model.
    The boundary condition is still enforced for `"IncludeInSynthesis": false` ports —
    only the row/column in the synthesized circuit matrices is omitted. Useful for
    keeping passive terminations in the simulation for correct physics without paying
    their basis-vector cost. Excited ports must always be included; the parser rejects
    configurations otherwise. [PR 741](https://github.com/awslabs/palace/pull/741).
  - Added `BoundaryMode` solver for mode analysis on 2D meshes, supporting both
    standalone 2D meshes and 2D boundary submesh extracted from a 3D mesh [PR
    657](https://github.com/awslabs/palace/pull/657).
  - Added support for 2D meshes in all simulation types [PR
    657](https://github.com/awslabs/palace/pull/657).
  - Changed waveport formulation to enable support for impedance boundary conditions [PR
    657](https://github.com/awslabs/palace/pull/657).
  - Enabled voltage and impedance postprocessing for waveport and BoundaryMode by
    specifying a line from ground to conductor, either through mesh coordinates or
    boundary attribute in `config["Boundaries"]["Postprocessing"]["Impedance"]` [PR
    657](https://github.com/awslabs/palace/pull/657).
  - Adaptive mesh refinement is now supported for `BoundaryMode` simulations on a 2D
    submesh extracted from a 3D input mesh. [PR
    727](https://github.com/awslabs/palace/pull/727).
  - Palace now writes a fully-resolved copy of the run configuration to
    `<output_dir>/<input>_resolved.json` at startup, with every implicit default and
    `"Default"` sentinel filled in (options delegated to an external library, such as
    `"ColumnOrdering"` and `"PCSide"`, remain `"Default"`). The sidecar passes schema
    validation and can be used to re-run the same simulation deterministically; it can
    also be printed without running via `--dry-run` [PR
    719](https://github.com/awslabs/palace/pull/719).
  - Enable S-parameters calculations when both lumped and wave ports are present [PR
    743](https://github.com/awslabs/palace/pull/743).
  - Added Floquet port boundary conditions for frequency-domain driven simulations on
    periodic structures, with support for oblique incidence, multi-order diffraction,
    TE/TM/circular polarization, and adaptive frequency sweeps. [PR
    693](https://github.com/awslabs/palace/pull/693).
  - Upgraded documentation of Palace JSON config. Added script to generate config page
    automatically from fields in the JSON schema. Enables linking to individual tags and
    better html visuals. [PR 716](https://github.com/awslabs/palace/pull/716)
  - Palace now prints mesh statistics after conformal adaptive refinement, making mesh
    quality changes easier to track during AMR runs.
    [PR 750](https://github.com/awslabs/palace/pull/750).

#### Interface Changes

  - The regression test suite has moved from the Julia harness in
    `test/examples/runtests.jl` to Catch2 cases registered in the
    `palace-unit-tests` binary. Run with
    `mpirun -np $NUM_PROC_TEST palace-unit-tests "[Regression]"` or via
    CTest as `ctest -R "^regression-"`. Regression fixtures now live with
    the rest of the installed test data under `test/data/regression/`:
    configs and meshes in `input/`, reference CSVs in `ref/`. Shared example
    inputs may be symlinked in the source tree, but installed test data is
    self-contained.
    Re-baselining is now `palace -np N test/data/regression/input/<case>/<config>.json`
    followed by copying the live `postpro/` CSVs into the matching
    `test/data/regression/ref/<case>/<subdir>/` directory.
    [PR 735](https://github.com/awslabs/palace/pull/735).
  - Box and sphere region refinement (specified under
    `config["Model"]["Refinement"]["Boxes"]` and
    `config["Model"]["Refinement"]["Spheres"]`) is now applied to the mesh before
    partitioning rather than after, and is no longer reflected as a distinct level of
    the geometric multigrid mesh hierarchy used when
    `config["Solver"]["Linear"]["MGUseMesh"]` is enabled. The finest solve mesh is
    unchanged. [PR 727](https://github.com/awslabs/palace/pull/727).
  - Fixed a bug where `farfield-rE.csv` did not distinguish per-excitation rows in
    driven simulations with multiple lumped-port excitations. The file now includes an
    `exc` column so each (frequency, angle, excitation) row is uniquely identifiable.
    Existing single-excitation output gains the column too (a constant value), shifting
    downstream column indices by one. [PR
    746](https://github.com/awslabs/palace/pull/746).
  - `Solver.Eigenmode.MaxSize` now resolves to a concrete value at parse time, using
    SLEPc's default `max(2 * N, N + 15)` for both SLEPc and ARPACK (previously the unset
    default was backend-dependent). `Solver.Eigenmode.MaxIts` now defaults to
    `1'000'000` [PR 719](https://github.com/awslabs/palace/pull/719).

#### Performance Improvements

  - Cached the GSLIB point locator used for wave-port voltage-path line integrals,
    avoiding repeated setup work during adaptive sweeps with wave ports while
    preserving results.
    [PR 768](https://github.com/awslabs/palace/pull/768).

#### Bug Fixes

  - Fixed the driven solver ParaView output writing the nondimensional angular frequency
    to the `Time` field instead of the physical frequency in GHz. [PR
    754](https://github.com/awslabs/palace/pull/754).
  - Fixed a contradiction between the configuration schema and runtime behavior where
    omitting `config["Problem"]["Output"]` (allowed by the schema) aborted at startup
    with "Invalid output directory, got empty string". `Output` now defaults to
    `"postpro"` when omitted [PR 753](https://github.com/awslabs/palace/pull/753).
  - Fixed impedance boundary mesh-cracking scaling to apply per-attribute rather than
    per-block, allowing mixed cracked and uncracked attributes within a single impedance
    boundary definition. [PR 748](https://github.com/awslabs/palace/pull/748).
  - Revert change of adaptive PROM from interpolation back to projection. [PR
    733](https://github.com/awslabs/palace/pull/733).
  - Fixed nondeterministic current-dipole assembly when the source lies on a shared mesh
    entity by distributing the underlying MFEM delta source over all containing
    elements. [PR 742](https://github.com/awslabs/palace/pull/742).
  - Fixed a bug where nonconformal AMR would lead to erroneous results when waveports
    are present. Part of [PR 657](https://github.com/awslabs/palace/pull/657).
  - For `BoundaryMode` simulations on a 3D mesh, the non-dimensionalization reference
    length `Lc` is now computed from the extracted 2D solve mesh rather than the loaded
    3D mesh, so reported scales match the geometry actually being solved. [PR
    727](https://github.com/awslabs/palace/pull/727).
  - Fixed a bug where `BoundaryMode` simulations on a 3D mesh could abort during
    non-dimensionalization in parallel runs. The 2D submesh extraction was computing its
    tangent-plane normal against a stale attribute list, collapsing the normal and the
    reference length `Lc` to zero. Pre-existing from [PR
    657](https://github.com/awslabs/palace/pull/657). [PR
    727](https://github.com/awslabs/palace/pull/727).
  - Fixed a bug causing incorrect S-parameters when lumped port pairs have different R
    values [PR 743](https://github.com/awslabs/palace/pull/743).
  - Fixed a bug where mesh cracking refinement (`RefineCrackElements`) would fail on
    periodic meshes [PR 777](https://github.com/awslabs/palace/pull/777).
  - Fixed a bug where the magnetic energy field calculation in 2D simulations used the
    incorrect permeability vector components [PR
    782](https://github.com/awslabs/palace/pull/782).

#### Documentation

  - Corrected second-order absorbing boundary condition documentation and examples to
    match the code behavior.
    [PR 738](https://github.com/awslabs/palace/pull/738).

#### Build system

  - Fixed the ButterflyPACK superbuild, updated ButterflyPACK to v4.1.0, and enabled
    ButterflyPACK coverage in CI.
    [PR 667](https://github.com/awslabs/palace/pull/667).

## [0.16.1] - 2026-04-24

#### New Features

  - Added a new table reporting memory consumption for various stages in the
    simulation. [PR 708](https://github.com/awslabs/palace/pull/708)

  - Expanded JSON schema validation to cover required fields, mutual exclusion constraints
    (e.g., `PEC`/`Ground`, `PMC`/`ZeroCharge`), array type validation, and numeric bounds.
    Many runtime checks are now caught earlier at configuration parsing time with clearer
    error messages [PR 635](https://github.com/awslabs/palace/pull/635).

#### Bug Fixes

  - Reduced memory usage when `MaxIts` for GMRES is larger than the number of
    required iterations. [PR 715](https://github.com/awslabs/palace/pull/715)
  - Improved IO performance for simulations with Adaptive Mesh Refinement. Now,
    files from previous iterations are moved instead of being copied. The latest
    output is always available at the top level of the output directory (as
    symlinks to the latest `iterationXX` folder). [PR
    673](https://github.com/awslabs/palace/pull/673)
  - Fixed port excitation parsing to correctly handle signed integer values
    [PR 635](https://github.com/awslabs/palace/pull/635).
  - Fixed linear solver stalling in the nonlinear eigenvalue solver by adding an absolute
    tolerance and adapting the relative tolerance to the outer residual
    [PR 694](https://github.com/awslabs/palace/pull/694).
  - Fixed divergence of the Quasi-Newton nonlinear eigensolver by adding an
    Armijo line search to damp overshooting Newton steps
    [PR 713](https://github.com/awslabs/palace/pull/713).
  - Replaced boundary mass matrix CG solve workaround for lumped port excitation
    projection with direct interpolation via MFEM's
    `ProjectBdrCoefficientTangent`. An MFEM patch fixes the underlying face DOF
    orientation bug for Nedelec elements at order >= 2 in parallel, removing the
    need for the expensive mass solve
    [PR 684](https://github.com/awslabs/palace/pull/684).
  - Fixed bug when using a `SurfaceCurrent` in a driven simulation without a pre-existing excitation
    [PR 661](https://github.com/awslabs/palace/pull/661).
  - Added warning when STRUMPACK is selected for magnetostatic problems, which
    will fail due to the singular curl-curl operator
    [PR 680](https://github.com/awslabs/palace/pull/680).
  - Embedded JSON schemas are now regenerated at build time instead of configure time,
    so schema edits no longer require a full CMake reconfigure
    [PR 679](https://github.com/awslabs/palace/pull/679).
  - Backport positive-weight simplex quadrature rules from MFEM
    ([mfem/mfem#5246](https://github.com/mfem/mfem/pull/5246))
    [PR 706](https://github.com/awslabs/palace/pull/706).

## [0.16.0] - 2026-03-05

#### New Features

  - Added `PALACE_BUILD_WITH_SANITIZERS` CMake option and `asan` Spack variant
    for AddressSanitizer and UndefinedBehaviorSanitizer support. [PR
    642](https://github.com/awslabs/palace/pull/642)
  - Added reporting for memory used by Palace. Peak values are also stored in
    `postpro/palace.json`. [PR 629](https://github.com/awslabs/palace/pull/629)
  - Added JSON schema validation for configuration files at runtime, with embedded schemas
    and detailed error messages including valid enum options
    [PR 613](https://github.com/awslabs/palace/pull/613).
  - Added support for electric current dipole source excitations. Current dipoles can be
    configured as an array in `config["Domains"]["CurrentDipole"]` with specifications for
    `"Index"`, `"Moment"`, `"Center"`, and `"Direction"`. Consult the
    [documentation](https://awslabs.github.io/palace/dev/examples/antenna/#alternative-short-dipole-using-the-electric-current-dipole-operator)
    for additional information. [PR 556](https://github.com/awslabs/palace/pull/556).
  - Added an option to specify the number of AMS iterations in `config["Solver"]["Linear"]["AMSMaxIts"]`,
    with the default value changed from 1 to the solution order, and changed some of the AMS options.
    [PR 625](https://github.com/awslabs/palace/pull/625).
  - Added support for circuit synthesis from the ROM in adaptive driven simulations
    (`config["Solver"]["Driven"]["AdaptiveCircuitSynthesis"]`). Modifies ROM to add `LumpedPort`
    fields to make circuit. Prints out the projected matrices of the driven problem as well as the
    basis orthogonalization matrix. Extended tests on aspects related to ROM and LumpedPortOp. [PR 326](https://github.com/awslabs/palace/pull/326).
  - Upgraded internal orthogonalization routines to optionally allow taking non-identity weights in
    inner product. Part of [PR 326](https://github.com/awslabs/palace/pull/326).

#### Bug Fixes

  - Fixed a bug in the computation of the waveport maximum propagation constant in parallel simulations
    [PR 580](https://github.com/awslabs/palace/pull/580).
  - Fixed a bug where `BdrFieldCoefficient::Eval` used a comma operator instead of addition
    when computing the average of field values on interior boundaries, causing incorrect
    results for interior trace postprocessing.
    [PR 621](https://github.com/awslabs/palace/pull/621).
  - Fixed a bug in complex diagonal operator multiplication where the imaginary part used an
    incorrect term in `AddMult` and `AddMultHermitianTranspose`.
    [PR 633](https://github.com/awslabs/palace/pull/633).

#### Interface Changes

  - `config["Boundaries"]["Terminal"]` must now be used for electrostatic simulations to
    compute capacitance matrices, and `config["Boundaries"]["SurfaceCurrent"]` for
    magnetostatic simulations to compute inductance matrices. Previously, terminals and
    surface current sources could also be specified under `"LumpedPort"`.
    [PR 624](https://github.com/awslabs/palace/pull/624).
  - `config["Solver"]["Eigenmode"]["Target"]` is now always required for eigenmode
    simulations. Previously, it could be omitted if a `"Driven"` section was also present.
    [PR 624](https://github.com/awslabs/palace/pull/624).

## [0.15.0] - 2025-12-2

#### New Features

  - Added support for nonlinear eigenvalue problems arising from frequency-dependent
    boundary conditions. Two nonlinear eigensolvers are now available and can be specified
    by setting the `config["Solver"]["Eigenmode"]["NonlinearType"]` option to `"Hybrid"`
    (default) or `"SLP"`. The nonlinear eigensolver will automatically be used if
    frequency-dependent boundary conditions are used. [PR
    467](https://github.com/awslabs/palace/pull/467).
  - Added support for extraction of electric fields in the radiative zone.
    Consult the
    [documentation](https://awslabs.github.io/palace/dev/features/farfield) for
    additional information. [PR
    449](https://github.com/awslabs/palace/pull/449).
  - Added support for more granular tests and for computing the testing coverage.
    Consult the
    [documentation](https://awslabs.github.io/palace/dev/developer/testing/) for
    additional information. [PR
    398](https://github.com/awslabs/palace/pull/398), [PR
    480](https://github.com/awslabs/palace/pull/480).
  - Added option to export field solutions as MFEM grid functions to visualize with
    [GLVis](https://glvis.org). Output formats can be specified in `config["Problem"]["OutputFormats"]`.
    [PR 518](https://github.com/awslabs/palace/pull/518).
  - Added an option to drop small entries (below machine epsilon) from the matrix used in the sparse
    direct solver. This can be specified with `config["Solver"]["Linear"]["DropSmallEntries"]`.
    [PR 476](https://github.com/awslabs/palace/pull/476).

#### Interface Changes

  - `config["Boundaries"]["Periodic"]` is now a dictionary where all periodic boundary
    pairs, built into the mesh file or not, should be specified in
    `config["Boundaries"]["Periodic"]["BoundaryPairs"]` and a single global Floquet wave
    vector can be specified in `config["Boundaries"]["Periodic"]["FloquetWaveVector"]`. [PR
    471](https://github.com/awslabs/palace/pull/471).
  - Changed Paraview and GLVis output fields from nondimensional to SI units
    [PR 532](https://github.com/awslabs/palace/pull/532).
  - The name of the unit test executable is now `palace-unit-tests` (instead of `unit-tests`)
    [PR 549](https://github.com/awslabs/palace/pull/549).

#### Bug Fixes

  - Changed wave port eigenproblem shift and sorting to fix an issue with the mode ordering.
    The first mode now has the largest propagation constant, closest to the TEM limit, and
    subsequent modes are ordered by decreasing propagation constant. [PR
    448](https://github.com/awslabs/palace/pull/448).
  - Fixed an issue where Gmsh meshes with built-in periodicity (specified in the mesh file)
    were failing. [PR
    471](https://github.com/awslabs/palace/pull/471).
  - Fixed bug where a mesh from a previous nonconformal adaptation could not be loaded to
    use in a non-amr simulation. [PR
    497](https://github.com/awslabs/palace/pull/497).
  - Fixed bug where `"CrackInternalBoundaryElements"` would result in incorrect results for
    some lumped port boundary conditions. [PR
    505](https://github.com/awslabs/palace/pull/505).
  - Changed the sign of the Floquet phase factor from $\exp(+ik\cdot x)$ to $\exp(-ik\cdot
    x)$. [PR 510](https://github.com/awslabs/palace/pull/510) and [PR
    526](https://github.com/awslabs/palace/pull/526).
  - Update EM constants to CODATA Recommended Values of the Fundamental Physical Constants
    2022 [PR 525](https://github.com/awslabs/palace/pull/525).
  - Scaled Rs/Ls/Cs of impedance boundary conditions affected by mesh cracking, fixing bug
    where `"CrackInternalBoundaryElements"` would lead to incorrect results. [PR
    544](https://github.com/awslabs/palace/pull/544).
  - Fixed Paraview/MFEM output for transient simulations. [PR 561](https://github.com/awslabs/palace/pull/561).
  - Fixed units of energy. Results were incorrectly reported in joules, while the correct
    unit was nanojoules. Results are now correctly in joules. [PR
    541](https://github.com/awslabs/palace/pull/541).
  - Fixed a bug in transient solver implicit formulation affecting the magnetic flux density fields computed with
    `"GeneralizedAlpha"` or `"RungeKutta"` transient solver types (`config["Solver"]["Transient"]["Type"]`)
    [PR 568](https://github.com/awslabs/palace/pull/568).

#### Build system

  - When building on a machine with a GPU, `CMAKE_CUDA_ARCHITECTURES` has now a
    default value that is automatically determined to be the consistent with the
    GPU (when no GPU is detected, `CMAKE_CUDA_ARCHITECTURES` is set to 70). [PR
    530](https://github.com/awslabs/palace/pull/530).
  - The spack Palace build now supports compilation of unit tests with Spack
    tests. [PR 549](https://github.com/awslabs/palace/pull/549).
  - MFEM is no longer unconditionally compiled alongside of Palace and can now
    be built separately. This is used in the Palace spack build, which now
    explicitly depends on MFEM. [PR
    550](https://github.com/awslabs/palace/pull/550).

## [0.14.0] - 2025-08-20

  - Added `--version` command line flag for displaying Palace version information.
  - Fixed a small regression bug for boundary postprocessing when specifying
    `"Side": "LargerRefractiveIndex"`, introduced as part of v0.13.0.
  - Added an improvement to numeric wave ports to avoid targeting evanescent modes at
    higher operating frequencies. Also finite conductivity boundaries
    (`config["Boundaries"]["Conductivity"]`) are automatically marked as PEC for the wave
    port mode solve (previously these were marked as PMC unless specified under
    `"WavePortPEC"`).
  - Fixed a bug in divergence-free projection for problems without essential or mixed
    boundary conditions.
  - Added `"MakeSimplex"` and `"MakeHexahedral"` mesh options to convert an input mesh to
    all tetrahedra or all hexahedra. Also adds `"SerialUniformLevels"` option to
    `config["Model"]["Refinement"]` for testing or debugging.
  - Added `config["Model"]["CrackInternalBoundaryElements"]` which will separate or "crack" the mesh
    along all internal boundaries. This improves the performance of error estimation and AMR
    as the recovered smooth fields do not enforce additional erroneous continuity at
    internal boundaries. This will change the default behaviour in the case of internal
    impedance boundary conditions, and can be disabled by setting this option to false.
  - Added support for exact periodic boundary conditions, these can be specified as part of
    the mesh file (where supported by the format) or by specification of `"DonorAttributes"`
    and `"ReceiverAttributes"` in `config["Boundaries"]["Periodic"]` which will attempt to
    match the mesh on the boundaries specified by the donor and receiver attributes. This is
    only possible the mesh on the donor and receiver match exactly, non-matching meshes are
    not supported.
  - Exposed configuration linear solver and eigen solver options for the wave port
    subproblem. These can now be specified as part of the `config["Boundaries"]["WavePort"]`
    configuration. The defaults align with the previously hardcoded values.
  - Nonconformal adaptation is now supported for WavePort boundary conditions. This was
    achieved through a patch applied to MFEM to support `mfem::ParSubMesh` on external
    nonconformal surface subdomains.
  - Added adaptive time-stepping capability for transient simulations. The new ODE integrators
    rely on the SUNDIALS library and can be specified by setting the
    `config["Solver"]["Transient"]["Type"]` option to `"CVODE"` or `"ARKODE"`.
  - Added an option to use the complex-valued system matrix for the coarse level solve (sparse
    direct solve) instead of the real-valued approximation. This can be specified with
    `config["Solver"]["Linear"]["ComplexCoarseSolve"]`.
  - Fix bug in London equation implementation where a curl-curl term was added to the
    stiffness operator instead of a mass term.
  - Added support for Floquet periodic boundary conditions with phase-delay constraints.
    The Floquet wave vector can be specified along with periodic boundaries in the
    `config["Boundaries"]["Periodic"]` configuration.
  - Fixed bug where the default `config["Model"]["CrackDisplacementFactor"]` would cause
    lumped port discovery to fail by reducing default from `1e-3` to `1e-12`.
  - Fixed bug in Nastran mesh reader where carriage returns (`\r`) in the mesh file could
    cause a failure to read the mesh.
  - Changed post-processing, so that appropriate measurements are always written to disk as CSV
    files. This is a breaking change, since users are now required to specify a valid output
    folder in `config["Problem"]["Output"]`. Previously an empty string `""` would suppress file
    printing. ParaView printing is still controlled and suppressed by the `"Save"` or `"SaveStep"`
    options in the `config["Solver"][...]`.
  - Changed measurement and printing during post-processing substantially. This change is not
    user-facing, but will enable future multi-excitation support. All measurements are now
    performed as part of the `PostOperator` class, which is templated on solver type. The public
    interface of the `PostOperator` has been simplified: measurements can no longer be called
    individually, but are grouped in a `MeasurePrintAll` function. The actual printing of
    measurements has moved out of individual solvers and is orchestrated by the `PostOperatorCSV`
    class. Other helper classes include a small `Table` class (for data storage and formatting)
    and a light wrapper `TableWithCSVFile` (with file interaction).
  - Changed unit conversion interface: this was moved out of `IOData` into a separate `Units` class.
  - Changed csv output to print more digits.
  - Changed boundary indexing to enforce that the value of `Index` is unique between `LumpedPort`,
    `WavePort`, `SurfaceCurrent` and `Terminal`. This is a breaking change — e.g. currently a lumped
    port and a wave port could share an index.
  - Added multi-excitation support. `Excitation` in `LumpedPort` and `WavePort` boundary conditions
    can now be specified either as bools or excitation integers. Allow driven simulations to have
    multiple excitations indices in same configuration file to be simulated consecutively during the
    same Palace run. The measurement output of multiple excitations is printed to the same csv files
    with distinguish columns being post-indexed by the excitation index.
  - Changed `RomOperator` to split out rational interpolation component into the separate
    `MinimalRationalInterpolation` class to support multiple excitations. The MRI is unique to each
    excitation, but the PROM is shared between excitations.
  - Added `PortExcitations` to manage excitation pattern and print it to json metadata.
  - Update spack configuration to address `0.12` API breakage between libxsmm and libCEED.
  - Support spack vended libCEED and GSLIB builds.
  - Fix bug where `MakeSimplex` would fail for higher order meshes.
  - Fix bug in STRUMPACK build where dependency SCALAPACK library install directory could
    change based on build environment.
  - Introduce `"Samples"` mechanism for driven simulation, which allows for specifying a
    range of sample frequencies by combining `"Linear"`, `"Log"` and `"Point"`
    specifications. These are joined together effectively allowing for variable resolution
    sampling (for examples a coarse sampling supported by a fine sampling in a subset
    region). This is in addition to the prior existing `"MinFreq"`, `"MaxFreq"`,
    `"FreqStep"` interface which is now implicitly converted to a `"Linear"` sample scheme
    internally.
  - Introduce `"Save"` keyword for `"Driven"` simulation type, which will save specific
    frequency choices as opposed to the existing (and maintained `"SaveStep"` based on a
    regular sampling). Only frequencies contained within the set of `"Samples"` are
    supported, as no interpolation is performed.
  - Fix bugs in post processing where `E_cap`, `E_ind`, and `mode_port_kappa` and other
    dependent quantities were not dimensionalized correctly.
  - Refactor `PostOperator` usage of `Measurement` to be entirely non-dimensional, until
    `PostOperatorCSV` which dimensionalizes all measurements before writing to file. Reduces
    the risk of mixed unit bugs throughout `PostOperator`.
  - Fix bug in using `"MakeSimplex"` which would cause undefined behaviour for higher order
    meshes.
  - Fix bug when combining OpenMP and GPU builds in reduction operations over `Vector`.
  - Fix race condition that would affect OpenMP parallelism with periodic boundaries (exact
    and Floquet).
  - Fix race condition in `mfem::DenseTensor::operator()` with OpenMP, due to class member
    variable access.
  - Fix race condition in `DofToQuad` methods within mfem.
  - Normalize eigenmodes so their mean phase is a positive real number.
  - Added `scnlib` as a dependency to Palace.
  - Added parsing ability of existing csv files into the `Table` class. Fix `"Restart"`
    behaviour with the multi-excitation feature of driven solver.

## [0.13.0] - 2024-05-20

  - Changed default value of `config["Solver"]["PartialAssemblyOrder"]` in order to activate
    operator partial assembly by default for all operators in all simulation types.
  - Changed the normalization of computed eigenmodes for consistency across different domain
    decompositions. Eigenvectors are now normalized with respect to the mass matrix for unit
    domain electric field energy.
  - Added documentation for various timer categories and improved timing breakdown of
    various sections of a simulation.
  - Changed mesh files for the cavity and CPW examples, including prism, hexahedral, and
    tetrahedral meshes for the cylindrical cavity and correcting the wave port dimensions
    for the coplanar wave guide.
  - Fixed a few bugs and issues in the implementation of numeric wave ports for driven
    simulations.
  - Added GPU support for *Palace* via its dependencies, and added the
    `config["Solver"]["Device"]` and `config["Solver"]["Backend"]` options for runtime
    configuration of the MFEM device (`"CPU"` or `"GPU"`) and libCEED backend, with suitable
    defaults for users.
  - Added a new section to the documentation on
    [Parallelism and GPU support](https://awslabs.github.io/palace/dev/guide/parallelism/).
  - Removed use of `mfem::SparseMatrix` and replaced with HYPRE's `hypre_CSRMatrix` when
    needed for full assembly, wrapped as `palace::hypre::HypreCSRMatrix`.
  - Added `"Active"` configuration file parameter for lumped and wave port boundaries to
    disable the associated boundary condition and only use the surface for postprocessing.
  - Changed the smooth flux space for the electrostatic error estimator to fix performance
    on problems with material interfaces.
  - Fixed error estimation bug affecting time-dependent simulation types (driven, transient,
    eigenmode) where the recovery of the electric flux density also needs to be taken into
    account in addition to the magnetic field.
  - Fixed a bug related to mesh cleaning for unspecified domains and mesh partitioning.
  - Change computation of domain energy postprocessing for electrostatic and magnetostatic
    simulation types in order to improve performance.
  - Fixed a bug when computing the energy associated with lumped elements with more than
    one nonzero R, L, or C. This also affects the inductive EPR for lumped inductors with
    and associated parallel capacitance.
  - Fixed a bug for coaxial lumped ports which led to incorrect extraction of the geometric
    parameters, especially when coarsely-meshed or non-axis-aligned.
  - Added boundary postprocessing functionality for surface flux including electric,
    magnetic, and power given by the Poynting vector. This results in some breaking changes
    to the configuration file interface, see
    `config["Boundaries"]["Postprocessing"]["SurfaceFlux"]` and
    `config["Boundaries"]["Postprocessing"]["Dielectric"]`. In addition, related
    configuration file keyword changes to for consistency were made to
    `config["Domains"]["Postprocessing"]["Probe"]` and
    `config["Model"]["Refinement"]["Boxes"]`.
  - Fixed a bug in MFEM for nonconformal AMR meshes with internal boundaries affecting
    non-homogeneous Dirichlet boundary conditions for electrostatic simulations (see
    [#236](https://github.com/awslabs/palace/pull/236)).

## [0.12.0] - 2023-12-21

  - Added support for operator partial assembly for high-order finite element spaces based
    on libCEED for mixed and non-tensor product element meshes. This option is disabled by
    default, but can be activated using `config["Solver"]["PartialAssemblyOrder"]` set to
    some number less than or equal to `"Order"`.
  - Added flux-based error estimation, reported in `error-estimate.csv`. This computes the
    difference between the numerical gradient (electrostatics) or curl (otherwise) of the
    solution, and a smoother approximation obtained through a global mass matrix inversion.
    The results are reported in `error-estimates.csv` within the `"Output"` folder.
  - Added Adaptive Mesh Refinement (AMR), specified in the `config["Model"]["Refinement"]`,
    for all problem types aside from transient. To enable AMR, a user must specify
    `"MaxIts"`, while all other options have reasonable defaults. Nonconformal (all mesh
    types) and conformal (simplex meshes) refinement are supported.
  - Added support for non-axis-aligned lumped ports and current sources. Key words `"X"`,
    `"Y"`, `"Z"` and `"R"`, with optional prefix `"+"` or `"-"` still work, but now
    directions can be specified as vectors with 3 components. Users will be warned, and
    ultimately errored, if the specified directions do not agree with axis directions
    discovered from the geometry.
  - Added output of lumped port voltage and current for eigenmode simulations.
  - Added dimensionalized output for energies, voltages, currents, and field values based on
    a choice of the characteristic magnetic field strength used for nondimensionalization.
  - Added output of electric and magnetic field energies and participation ratios in regions
    of the domain, specified with `config["Domains"]["Postprocessing"]["Energy"]` and
    written to `domain-E.csv`. This replaces
    `config["Domains"]["Postprocessing"]["Dielectric"]` and `domain-Q.csv`.
  - Added improved `Timer` and `BlockTimer` classes with more timing categories for
    reporting simulation runtime.
  - Changed implementation of complex-valued linear algebra to use new `ComplexVector` and
    `ComplexOperator` types, which are based on the underlying `mfem::Vector` and
    `mfem::Operator` classes, instead of PETSc. PETSc is now fully optional and only
    required when SLEPc eigenvalue solver support is requested. Krylov solvers for real- and
    complex-valued linear systems are implemented via the built-in `IterativeSolver`
    classes.
  - Changed implementation of PROMs for adaptive fast frequency sweep to use the Eigen
    library for sequential dense linear algebra.
  - Changed implementation of numeric wave ports to use MFEM's `SubMesh` functionality. As
    of [#3379](https://github.com/mfem/mfem/pull/3379) in MFEM, this has full ND and RT
    basis support. For now, support for nonconforming mesh boundaries is limited.
  - Added build dependencies on [libCEED](https://github.com/CEED/libCEED), including
    [LIBXSMM](https://github.com/libxsmm/libxsmm) and [MAGMA](https://icl.utk.edu/magma/)
    to support CPU- and GPU-based operator partial assembly.
  - Added unit test framework for all integrators based on
    [Catch2](https://github.com/catchorg/Catch2), which also includes some automated
    benchmarking capabilities for operator assembly and application.
  - Added improved OpenMP support in `palace` wrapper script and CI tests.
  - Added Apptainer/Singularity container build definition for *Palace*.
  - Fixed bugs related to thread-safety for OpenMP builds and parallel tetrahedral meshes in
    the upstream MFEM library.

## [0.11.2] - 2023-07-14

  - Fixed a regression bug affecting meshes which have domain elements which are not
    assigned material properties in the configuration file.
  - Changed layout and names of `palace/` source directory for better organization.
  - Added many updates to build system: Removed use of Git submodules to download
    dependencies relying instead directly on CMake's ExternalProject, patch GSLIB dependency
    for shared library builds, add CI tests with ARPACK-NG instead of SLEPc, update all
    dependency versions including MFEM to incorporate bug fixes and improvements. This
    affects the Spack package recipe, so a new recipe is distributed as part of *Palace* in
    in `spack/` which will keep compatibility with `main` while changes are upstreamed to
    the built-in Spack repository.
  - Added a basic Makefile with some useful targets for development.

## [0.11.1] - 2023-05-03

  - Fixed a bug for interface dielectric loss postprocessing including when using
    `--dry-run`.
  - Fixed a regression bug affecting second-order absorbing boundary conditions.
  - Fixed a bug when the number of processors was large enough that some subdomains own no
    true dofs.
  - Fixed memory bug in destruction of SuperLU solver.
  - Fixed some typos in the documentation.
  - Fixed a bug in the cavity convergence study example for the coarsest hexahedral mesh
    case, as well as some other minor Julia fixes in the `examples/` and `scripts/`
    directories.
  - Added updates to superbuild including better ARPACK support, though still experimental
    compared to SLEPc.
  - Added updated submodules for superbuild.

## [0.11.0] - 2023-01-26

  - Initial public release on GitHub.
  - Added support for anisotropic materials through the use of `"MaterialAxes"` under
    `"Materials"`. These material axes allow for specifying symmetric material property
    tensors through a sum of weighted outer products of normal vectors. This can be used in
    conjunction with scalar material properties or multiple different anisotropic
    properties, though all properties are required to use the same set of basis vectors.
    Demonstration given for the coplanar waveguide example which now utilizes a sapphire
    substrate.
  - Added to default postprocessing outputs: Bulk and interface dielectric loss writes
    energy-participation ratios in addition to quality factors associated with lossy
    regions, IO coupling $\kappa$ in addition to quality factor for eigenmode
    simulations, lumped element energy for transient simulations similar to eigenmode and
    frequency domain driven simulations.
  - Changed configuration file syntax to simplify support for multielement lumped ports,
    where each index for a multielement port should now use the `"Elements"` object to
    describe the attributes for each port element.
  - Changed configuration file keywords to better reflect meaning:
    `config["Boundaries"]["Current"]` => `config["Boundaries"]["SurfaceCurrent"]`, and
    `"UseGMG"`, `"UsePCShifted"`, `"MGCycleIts"`, and `"MGSmoothIts"` under
    `config["Solver"]["Linear"]`.
  - Changed geometric multigrid implementation to generalize across problem types (added
    for electrostatics) and use Jacobi-preconditioned Chebyshev smoothing with optional
    auxiliary space smoothing at each multigrid level as well. The auxiliary space matrices
    are constructed directly in H1 now to allow for matrix-free/partial-assembly support
    eventually. Geometric multigrid is turned on by default.
  - Added structured simulation metadata output in the form of a JSON file `palace.json`
    written to the directory specified by `config["Problem"]["Output"]`.
  - Added JSON Schema files for the configuration file format as well as a helper script
    to check a provided configuration file against the schema.
  - Added optional interface to GSLIB library which enables `"Probe"` functionality to
    sample the computed electric and magnetic fields at points in space.
  - Added preliminary support for builds using Spack. This includes an option in the build
    system for user-supplied dependencies as an alternative to the superbuild
    configuration.
  - Added updated submodules for superbuild, fixing a bug in SuperLU_DIST solver causing
    communication hangs for certain numbers of processors.

## [0.10.0] - 2022-10-04

  - Added interfaces to ARPACK and FEAST eigenvalue solvers.
  - Added divergence-free projection for eliminating spurious DC modes for eigenmode
    solves.
  - Added option for visualizing fields on mesh boundaries, output alongside the full 3D
    solution fields for ParaVeiew visualization.
  - Added real and imaginary fields output for complex-valued phasors, and electric and
    magnetic energy density fields.
  - Added convergence study for the cavity example application, and example Julia code for
    automated mesh generation, running of the solver, and postprocessing.
  - Fixed bugs in mesh preprocessing related to precision of nodal coordinates when
    distributing a serial mesh to each process.
  - Added option for `"Driven"` and `"Transient"` simulations to accelerate postprocessing
    by only considering port boundaries.
  - Added `-dry-run`/`--dry-run` command line option to check configuration file for errors
    and exit.
  - Changed dependency build process to rely less on PETSc build system, no longer give
    option to build BLAS/LAPACK libraries from source, added detection for OpenBLAS and AMD
    Optimizing CPU Libraries (AOCL) blis/libflame.
  - Fixed issues when compiling with Intel or Clang compilers.
  - Added CI test builds to test various build options and added easier default build
    options in CMake configuration.
  - Added `clang-format` and `JuliaFormatter` configurations for automated C++, Julia, and
    Markdown code formatting.

## [0.9.0] - 2022-07-11

  - Added region-based mesh refinement with box or sphere refinement regions.
  - Added new sparse direct solver interfaces to SuperLU_DIST and STRUMPACK libraries, to
    complement the existing MUMPS interface.
  - Changed configuration file keywords for linear solver and preconditioner parameters to
    make more options available to the user and clarify them.
  - Added check that all external boundary surface attributes must have an associated
    boundary condition specified in the configuration file (adds new `"PMC"` and
    `"ZeroCharge"` boundaries for natural boundary conditions).
  - Added advanced configuration options for GMRES/FGMRES/SLEPc eigenvalue solver
    orthogonalization, making CGS2 (classical GS with iterative refinement) the default.

## [0.8.0] - 2022-06-06

  - Added new comprehensive example applications and detailed tutorials in the
    documentation.
  - Added CI pipeline for build and regression testing.
  - Fixed bugs for shared library builds, which are now the default for dependency builds.
  - Added complex lumped port voltage and current output for computing impedance and
    admittance parameters from frequency domain driven simulations.
  - Fixed a bug in mesh parsers for COMSOL and Nastran formats for high-order hexahedra,
    prism, and pyramid element types.
  - Changed adaptive frequency sweep implementation to introduce optimizations which, in
    particular, speed up driven simulations with wave ports.
  - Fixed bug related to domain dielectric postprocessing and surface dielectric loss
    postprocessing now automatically detects correct side for substrate-air interfaces
    (always evaluates on vacuum side).

## [0.7.0] - 2022-03-25

  - Added adaptive fast frequency sweep implementation for frequency domain driven
    simulations, activated with `config["Solver"]["Driven"]["AdaptiveTol"] > 0.0`.
  - Changed ASCII file postprocessing to write out .csv files instead of generic whitespace
    delimited .txt for easier parsing.
  - Changed field output postprocessing for visualization to save the mesh in the original
    mesh length units (rather than nondimensionalized ones).
  - Added electric and magnetic field energy output to files as function of mode, frequency,
    time, or solution step, in `domain-E.csv`.
  - Added option to specify circuit R/L/C parameters for lumped port boundaries as an
    alternative to the surface Rs/Ls/Cs ones.
  - Added improved and expanded documentation.
  - Added new MFEM features, including support for ND and RT spaces on wedge or prism
    elements and bug fixes.

## [0.6.0] - 2022-02-17

  - Changed implementation of boundary conditions and excitations to do a better job
    separating spatial discretization and algebraic operators. This is also in preparation
    for future additions of boundary conditions which are not quadratic in the frequency
    such as wave ports, as well as linear algebra improvements.
  - Added a `config["Boundaries"]["Current"]` configuration file parameter to specify a
    surface current excitation, and removed the lumped port `"Termination"` option as it is
    no longer relevant. Magnetostatics simulations use this `"Current"` excitation rather
    than `"Port"` now.
  - Changed lumped port and surface current excitations to now use a unit circuit voltage
    and circuit current excitation, rather than unit electric field or surface current
    density.
  - Added numeric wave port boundaries for frequency domain driven simulations. To
    differentiate, lumped port boundaries are now specified using the keyword
    `"LumpedPort"` instead of just `"Port"` in the configuration file.
  - Fixed farfield boundaries to account for non-vacuum materials at the boundary and added
    second-order option for absorbing boundary condition (ABC).
  - Added finite conductivity surface impedance boundary condition, with optional thickness
    correction.
  - Added dielectric loss calculation specializations for metal-air, metal-substrate, and
    substrate-air interfaces in accordance with
    [this paper](https://aip.scitation.org/doi/10.1063/1.3637047).
  - Changed implementation of frequency domain linear algebra to eliminate the use of PETSc
    matrix types, relying instead on wrappers of the real and imaginary Hypre matrices
    making up a complex operator.
  - Added geometric multigrid AMS solvers (in two variants) using h- or p-coarsening, which
    employs either a specialized smoother for Nedelec space coarsening or geometric
    coarsening for the auxiliary space solves.
  - Changed build process to include PETSc as a submodule and configure as part the standard
    CMake build process.

## [0.5.0] - 2021-11-08

  - Changed postprocessing implementation which leads to some configuration file changes,
    namely `config["Domains"]["Postprocessing"]` and
    `config["Boundaries"]["Postprocessing"]`.
  - Changed some filenames for postprocessed quantities to be more intuitive.
  - Added dielectric (bulk and interface) loss calculations for all simulation types.
    Correctly handles two-sided internal surfaces using `"Side"` specification.
  - Added mutual capacitance matrix extraction to electrostatic solver.
  - Added built-in mesh support for COMSOL (`.mphbin` and `.mphtxt`) and Nastran (`.nas` and
    `.bdf`) mesh formats.
  - Removed Gmsh dependency for mesh format conversion.
  - Added some improvements to the default build flags and dependency build options.

## [0.4.0] - 2021-09-27

  - Added `"Capacitance"` and `"Inductance"` options to extract surface charges and fluxes
    in frequency and time domain simulation types.
  - Changed `"Transient"` solver implementation to use real-valued scalars (user must use a
    domain electrical conductivity as opposed to a loss tangent for loss modeling), for a
    roughly 2x performance improvement.
  - Added new MFEM features, including upgrades to high-order Nedelec element spaces on
    tetrahedra which no longer require global dof reordering.
  - Changed system matrix assembly to use Hypre P^T A P within MFEM and keep the full dense
    element matrices when the coefficient is nonzero (`skip_zeros = 0` always). The
    stiffness and mass matrices thus always share the same sparsity pattern now.

## [0.3.0] - 2021-09-02

  - Added electrostatic solver for capacitance matrix extraction.
  - Added `"Termination"` option for ports to allow for open or short circuiting but still
    enabling port postprocessing.
  - Changed timer to separate out time spent for disk I/O during initialization and
    postprocessing.
  - Added options to job wrappers for new instance types and subnet ID option.
  - Added changes from Hypre and MFEM dependencies to include improvements and bug fixes
    from those libraries.

## [0.2.0] - 2021-06-25

  - Added a proper [changelog](./CHANGELOG.md) for the project.
  - Added time domain solver with various excitation options to accompany existing frequency
    domain driven and eigenmode simulation types.
  - Added wrapper scripts in [`bin/`](./bin) for launching parallel simulations either
    interactively or as batch jobs using PBS.
  - Changed JSON configuration file keywords for frequency and time intervals.
  - Added domain conductivity models for normal and superconducting metals.
  - Fixed a bug for coaxial lumped port postprocessing.
  - Added visualization of surface currents on domain boundaries to accompany existing
    $\bm {E}$- and $\bm{B}$-field visualization.
  - Changed default length scale for nondimensionalization.
  - Changed default filenames for port-related postprocessed quantities.
  - Fixed many smaller issues and added various other improvements.

## [0.1.0] - 2020-11-03

  - Initial development release.
