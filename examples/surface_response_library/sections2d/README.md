<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# sections2d: the 2D section builder with a facing plane

Identification v2, package P10a (design note P10a+P10e, rulings P10AE-R1..R41). A *section*
is the normal cross-section of a straight (or gently curved) metal edge whose content is the
same along the edge over its box: the builder solves it in 2D and stores its response in the
shared library layout (`v1/lanes/idv2-schema/SCHEMA.md`). Palace's compiled code does not read
these files.

## The modules

| module | what it holds |
|---|---|
| `smp.py` | the section model problem (SMP): `smp-1` as stored, `smp-2` with the curvature `kappa` and the dielectric steps `walls`; the canonical form and its sha256 (made here only); refusals `PROFILE`, `WALL`; the named state `CLIPPED-BOX`; the wall section's one switch `WALL_SECTIONS_SERVED` |
| `mesh2d.py` | the thick and thin meshes (gmsh's built-in kernel on an explicit planar graph: one SMP, one mesh, byte for byte); the profile drawn (sloped faces, rounded corners) or refused `PROFILE` |
| `wall.py` | the dielectric step drawn on a sheet's surface path, or refused `WALL` |
| `gates2d.py` | the mesh gates G1-G8 (a failed gate: `GATE-Gn`) |
| `drive.py` | the wall's trace knots and the drive set (lifts, K wall modes, a device drive's projection) |
| `config2d.py`, `palace_run.py` | the Palace configuration of a leg and its run |
| `axisym.py` | the curved section (`Model.Axisymmetric`; the response per unit length) |
| `build.py` | one build: every leg at the corner levels, the record's orders, the one retry, the served Q under the library's limit form, a work directory |
| `store.py` | the build written to the store as the ruled page makes it (entry.json, entry.npz, records/), the lock, the trace tool; the index is the job driver's |
| `stations.py` | the identification's stations read as P3b writes them (`p3b-stations-1`: LIST StationList and SubStretches) with the station record beside them (`read_record`); base 13's records by the adapter `base13-sr1`; folded by sha |
| `cover_ref.py` | the section cover of record, ported (K4 in 2D, round 13's greedy) |
| `plan.py` | the library's build plan: a bounded cover of built representatives; the run-time choice |
| `buildlist.py` | the sections' build list: one row a plan representative in rank order, the SMPs beside it (B1) |
| `planfile.py` | the chip's section plan file (PLAN.json) from its station file and record: the fold, one `plan.plan` call (P10S-R3) |
| `node_build.py` | the node command of one row: claim, build, write, release; its last line and return code (B2, B7) |
| `equality.py` | the equality check of a section across hosts: the meshes on one platform, the arrays at their digits (B6) |

## One build

`python -m sections2d.build SMP.json OUT --palace PALACE [--np 4] [--form THEORY]
[--levels 0.002,0.001] [--thin meshed]` (from `examples/surface_response_library`): the SMP
is refused first if the builder does not build it (`PROFILE`: a profile it does not draw or
its films and gaps cannot hold; `WALL`: a dielectric step while the wall section is not
served, or one it cannot draw; `CHECK-ROWS`: more than 256 basis rows); else the drive set
is made (Palace's Index 1 and 2 are the check drives CHECK and CHECK2 of the page's F4 as
ruling SCH-R49 rules it, `drive.check_weights`: a mode row by F4's two dense formulas, a
lift row by 0 or 1; the basis rows from Index 3), every leg is meshed, gated and
solved at the corner levels (the finest also at the orders p - 1 and p + 1 for the
convergence record of `limit/`), retried once at half the levels and growth, and the served
Q is written with the stamps into the work directory `OUT` (its `build.json` record names
every cause). `store.write_build(store, work, library, rank, station)` then writes the build
to a library as the page rules (BUILT, NOT-BUILT with one cause of the page's list, or the
state WALL), given the representative station's record from the product's station file
(`stations.record`: the own sheet's substrate side, the product's K, K_cause and K_grow);
without it nothing is stored (`SHEET-SIDE`, `K-RECORD`): base 13's adapter holds none, so its
plans are counted, never stored. A build given that record takes the larger K.

From a raw reading to a build (`--launcher`: the MPI launcher's argv up to the rank count,
default `mpirun -n`; `--palace-lib`: put first on `LD_LIBRARY_PATH`):

```
python -B - <<'EOF'
from sections2d import smp
raw = {"own": [[0, 9, "sig"], [-3, -1, "gnd"]], "facing": None, "own_label": "sig",
       "ground": ["gnd"], "R": 1.9, "profile": smp.PROFILE, "layers": smp.LAYERS,
       "eps_sub": smp.EPS_SUB}
open("SMP.json", "w").write(smp.dumps(smp.canonical(raw)))
EOF
python -m sections2d.build SMP.json OUT --palace PALACE --palace-lib LIB \
  --launcher "mpirun -n" --np 4
```

THE INDEX IS NOT WRITTEN HERE: the library's one index writer is the job driver's (P10AE-R17;
the run harness's rebuild driver, tools round 15): stored entries are servable only once it
has indexed them.

## The plan of a library's sections

`stations.read(path, R, t_R)` (the producer's station file: header.json listing every
array, one `<list>.<name>.npy` a field) -> `stations.read_record(st, record_path)` (the
lookup stage's record beside it: each sheet's z and substrate side, StationSMP's K, K_cause,
K_grow; until the product writes it, a lane tool's stand-in) (or `stations.from_base13`)
-> `stations.fold` (the member stations' SMPs by sha, weights in 1-pm quanta; a station of
weight zero, a wall, a refused one: counted, no member) -> `plan.plan(smps, shas, weight,
radius_R)` (a product plan at t - t / 8) -> the representatives in rank order; at run time
`plan.serve` picks the first within t. The distance is the lookup's: `keys/pairs.within2d`
(K4 in 2D, the curvature and wall clauses, the images and the narrow-feature clause of
decision 2513, decided exactly; the plan imports it and holds no test of its own; the role
of `cover_ref.ROLE`). A problem's record is its first station's with the largest K, its
substrate side that station's (the page has no field for a set of sides: P10AE-R45; a
problem holding both sides is a count, `both_sides`, and the reader mirrors when it serves);
the stations whose record differs are counted by
field (`record_differs`, `k_rose`, `both_sides`; P10AE-R38). THE CANONICAL FRAME of a
section problem has the own sheet's substrate at h < 0: a station whose record's
`substrate_side` is +1 (a top chip) is read mirrored, h -> -h for the facing sheet and
every wall, by the one function `stations.canonical_heights`, so one entry serves both
sides; no record of the side is refused `SHEET-SIDE` (the side is the lookup stage's,
never inferred here), a facing sheet then in the own substrate's half is refused by name
(P10AE-R40, R41); `h_facing` NaN: no facing sheet. Heights are measured along the frame's
`n_z`, +e_z or -e_z (erratum E1: -e_z on a chain walked metal-right): the side that mirrors
is the record's side times the sign of `n_z` (P6-R87, `stations.effective_side`); a frame
not right-handed and orthonormal with a vertical `n_z` is refused `FRAME-NZ`. A dielectric
step is read from the
producer's traces (erratum E6: walls and floors): a rim vertical to 1 pm from a sheet's
plane into its substrate, its foot inside the box only with its floor; a bent or sloped
trace is `WALL-NOT-STEP`; a trace of undecided side `WALL-SIDE`; a station on a TRUNC-COND
claim `TRUNC-COND`, one with a curved trace `WALL-CURVED`: counted, no member. A station
whose `kap` and `kR` are NaN is one P2 does not read SECTION (erratum E12 (b)): skipped
`NOT-SECTION`, counted with its length; any other value not finite is refused.

## At scale: the build list and the node command (design sec-scale 3, B1-B7)

`python -m sections2d.buildlist --stations DIR --record DIR --plan PLAN.json --out
SECTIONS.tsv` writes one TAB-separated row a plan representative to build, in plan rank
order (`buildlist.COLUMNS`, 17 columns; `sample` is `-` on every row: a section's p - 1,
p + 1 and thin legs are its standard recipe), each SMP beside the list as
`smp/<sha>.smp.json`; PLAN.json is `plan.plan`'s result as JSON (its `reps` are read; a seed
has no row), written from the chip's station file and record by `python -m sections2d.planfile
--stations DIR --record DIR --out PLAN.json [--nproc N]` (ruling P10S-R3: the list's own fold,
one `plan.plan` call at t - t / 8, no seeds; equal inputs give equal bytes; it prints the
file's sha256). Equal inputs give equal lists; the command prints the list's sha256 and the
plan file's (`plan_sha256`). A run harness builds one row on a node by

```
python -m sections2d.node_build ROW.json --store S --work W --launcher L --palace P \
  --image NAME:SHA256 --np 4
```

ROW.json is one list row ({column: text}; its `smp` path read relative to ROW.json's
directory). The command claims the sha (`store.claim`: one build a sha, so many side by
side on one store never meet), builds, writes and releases; L is the launch form the harness
passes (paladin's within a slot), every `PBS_*` variable unset first; the form, the image and
the host's CPU part are recorded beside the binary. Its last line is `ENTRY <STORED|NOT-BUILT|
REFUSED-EXISTS|REFUSED-INPUT|NOT-RUN> <name|-> <npz sha256|-> [(why)]`, its return code 0 | 1
| 2 (both refusals) | 3; W is removed after STORED or NOT-BUILT, kept after REFUSED-* or
NOT-RUN. NOT-RUN is THE VEHICLE'S CAUSE `LAUNCH` (not a NOT BUILT cause): a run in which
Palace never wrote its `palace.json`, whatever the launcher's return code (ruling P10S-R4), or
a launcher that did not start; nothing is stored and the harness makes the section again. The
kind's trace tool is `python -m sections2d.store traces ENTRY OUTDIR` (`TRACES-OK` |
`REFUSED-INPUT`; an entry.npz that is not its `npz_sha256` is `NPZ-SHA`), its
manifest compared with the entry's `proof.trace_manifest`, a curved section placed as built.
Two builds of one SMP are compared by `equality.compare(entry_a, entry_b)`: each leg's mesh
sha256 only within one platform string (kernel + glibc) and CPU part; the stored arrays always
(C, L, xy, s, group bit for bit; Z to 8 digits, w to 12; every served Q to 10). A version-2
entry's cell arrays, PROVISIONAL BARS (ruling P10S-R5; `equality.DIGITS`, the measured value
beside each): D_s0, DC_s0, DX_s0 9 digits (11.65, 11.61, 11.62 measured), DB_s0 5 (7.98: a
difference of two levels that carries its cancellation), EC, MR_s0, VC_s0, VM_s0, VR_s0 12
(bit-equal measured; 12 as w); measured on ONE straight section, the desktop against the node
soca-green-job (one CPU generation; two binaries whose planar legs are equal by the cut-cell
lane's check). OWED: the same pair with a compute node (the other CPU generation) and a curved
version-2 section once an image holds the radial weight. An array with no bar reads DIFFERENT
`no bar: <name>`. The per-array measure (max |a - b| <= 10^-n max |a|) leaves an array's
entries far below its largest unread: 93-97 % of a real Q's entries lie below 1e-3 of its
largest (on that section, per entry the served Q agree to 6.95-10.03 digits).

## Named states and switches

- `CHECK-FLOOR`: the writer's R9 refusal (`store.check_rows`) where every failing reading's
  bound from the digits its inputs were written with exceeds the bar: the served arrays are the
  limit's combination of the levels, so the bound is the sum over levels of |weight| times the
  level's own rounding bound (`store.served_floor`), at the digits of that leg's own response
  table (`store.table_digits`: 13 or 17, no constant); one decidable failure reads `CHECK`.
  The check cannot decide it (a check drive whose energy cancels thousands-fold); nothing
  stored, as for `CHECK` (rulings P10S-R2, R4).
- `CLIPPED-BOX`: a curved section whose box reaches its curvature axis: refused by the store
  by name (P10AE-R23, R25).
- `WALL`: a section holding a dielectric step the wall section does not serve
  (`smp.walls_served`). The switch `smp.WALL_SECTIONS_SERVED` is on since the comparison N1'
  (the 2D wall section against the device's own cross-section at a near parallel rim, like
  for like, on two chips) passed (P10AE-R4, R30, R34): a step in the near ring
  (`|x_w| < smp.NEAR_RING_R R` = 2.7 R) is built and served; a step in the far ring is refused
  at build, stored as the state WALL and skipped by the plan; its stations go to the
  fallback, counted. A station's step is served only where every end's |dx_w / ds| (the
  dielectric row's `rate`) is at most `smp.GAMMA_MAX` = 0.071, the statement's taper cut
  (P10AE-R36; above it `WALL-RATE`, with none `WALL-NO-RATE`); a step on the facing sheet
  (`WALL-FACING`) or whose floor lies inside the box (`WALL-FLOOR`) is held until a
  comparison of that form passes (P10AE-R37; N1'' of lane p10g: no floor inside any box of
  the producer's files; the facing step's site could not judge, both planted faults within
  the bar; a rim of rate in (tan 1 deg, 0.071] and a rim near D passed, served).
  `smp.wall_cause` is the geometry's test (the build and the entry), `smp.walls_served` the
  station's (the plan).

## Tests

`scripts/check-identificationv2-builders` runs `limit/` and `sections2d/` tests (`PYTHON`:
numpy, scipy; gmsh's Python API for the meshers). The solves of `tests/test_store.py` run only
with a Palace binary: `SECTIONS2D_PALACE` (and `SECTIONS2D_LAUNCHER`, `SECTIONS2D_LIB`,
`SECTIONS2D_NP`); without it they are skipped. The fixtures under `tests/fixtures/` are
small; `schema2_reference.py` is the byte copy of the schema lane's reference writer and
reader (its sha256 in `tests/fixtures/README.md`), read by the tests only.
`tests/test_producer_bytes.py` reads `tests/fixtures/producer-synth/`, THE PRODUCER'S OWN STATION FILE of a
synthetic layout (package P3b's recorder, made by `tests/fixtures/make_producer_synth.py`): the relation, the claim
kind, the flag and wall bits, the curvature (finite and NaN), the metal law and the image rows are pinned by the
producer's bytes against the layout, not by this reader's constants (P10AE-R47). The producer writes no Ls sheet
and no image row: those two paths meet no producer file yet.

## The large-asset gates (run by the code lane, not by the repository's tests)

Their inputs are the offline builder's records (`v1/lanes/bld-section/`, version 3) and base
13's cover, outside the repository; the code lane's driver runs them once before a merge and
its RESULT gives the outputs:

- T-A: every stored leg (1,787 legs, 658 distinct meshes of 243 SMPs) re-meshed by `mesh2d`,
  byte-equal by sha256, its gates equal to the record's;
- T-C, T-L: the stored flat records and the end-to-end limit rows rebuilt by `build`, every
  device value within 1e-9 of the record;
- T-K2: round 13's covers re-made by `plan` (1,147 and 635 representatives, the same ones).

## What this builder does not do

- A section built for a box (the page's I4: the response inside a declared box and, where
  the box wall is oblique to the edge, the zeroth and first lateral moments per linear piece):
  refused `BOX`, nothing stored; at run time such a part is raw, reason BOX, counted.
- Serve a wall section with a step in the far ring (`WALL`: no site long enough to test it),
  or a section whose box reaches its curvature axis (`CLIPPED-BOX`).
- Place stations: it reads the identification's (P10AE-R26).
