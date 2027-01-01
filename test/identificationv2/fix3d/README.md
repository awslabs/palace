<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# The fixture FIX3D-A: a synthetic device served by the builders' own entries

THE FORM (one served corner class and one served window class, within the bar): the store holds the pocket's corner K1 (4 places) and the finger roots' window W2
(4 places) BUILT, the finger ends' window W1 (2 places) stored NOT-BUILT (its basis kept, its leg not run),
and the straight section BUILT; the island's corner K2 (4 places) and the hole's curved section are not
built (their keys absent: RAW, NO-MODEL). One index. `test/data/identificationv2/fix3d/`: 11,741,894 B (11.74 MB) with
MANIFEST.tsv, and with the kept references `expected-*/` (126,562 B) 11,868,456 B (the bar: 12 MB). The cases: `test/unit/test-identificationv2fix3d.cpp`.

THE DEVICE (`spec.txt`, synthetic, no chip data, um): a box 120 x 100, substrate 30 deep (11.45), vacuum 30
high; the ground plane (attribute 5) to the box faces with a pocket 60 x 40, two ground fingers 4 x 6 from
its x walls and a round hole r 8; the island (attribute 9, terminal 1) 36 x 16; a port face (attribute 20,
unused in electrostatics). The product plans 14 3D owners on 4 keys (members 4, 4, 2, 4) and 11 section
owners; no 3D owner of this device holds a station run of its own, so the NOT-BUILT W1 is RAW by the word
NOT-BUILT (a NOT-BUILT owner is served by its own station runs alone), not served by sections.

## THE TEST RECIPE (`fixture_recipe.py`): NOT A RECIPE OF THE BUILDERS, NO ACCURACY CLAIM OF ANY KIND

Its constants are the generator's (no designer can select a test recipe); it is not in `devcut/recipe.py`'s table and no command
of the builders names it. They reach the builders' own functions as the builders' own tests run them under
other constants (`mock.patch.object` on the builders' names, `fixture_recipe.patched`, inside the
generator's process only); NO BUILDER FILE IS CHANGED. The step `check-store` then reads every output against
the constants and fails by name where one did not reach a builder; it also reads what was MADE, not only the
constants handed over: each model's mesher's record (the first row (r, t) as meshed, the wall's interval 4 R), each
BUILT 3D entry's V (161 rows, a column a wall node) and the section's stamped levels (0.004, 0.002 um).

| constant | test recipe | the release's | why |
|---|---|---|---|
| name (every entry's name and stamps: the test recipe's mark) | `test-fixture-1` (3D `-v2`; sections `test-fixture-1-sec-v2`) | p10b-recipe-13 / -14 | |
| corner levels; limit form | r alone; NONE | cr2 (r, r / 2); THEORY | no accuracy is claimed |
| check sample, far check, element-order legs, count check | none (the prepare steps alone, no samples step) | sampled | no accuracy is claimed |
| 3D legs' Solver.Order | 2 | 4 | the legs solved on a desktop |
| base row (r, t) | (0.04, 1.0) um | (0.01, 0.25) um | the walls' size (the bar) |
| wall bound `WALL_DZ_MAX_R` | 4 R | 1 R | the walls' size (the bar) |
| mode count K | 160 | 160 | the product's one count (kModeCount) |
| interface layers SA, MS, MA | 5 nm at 5.0, 8.0, 6.0 | 2 nm at 4.0, 11.45, 10.0 | SYNTHETIC: no fabricated process |

WHY THESE NUMBERS (measured on K1, the first model): an entry is V (160 x the wall's nodes x 8 B) plus
seven fixed 161 x 161 blocks (1.45 MB). K1's wall: 5,549 nodes at the release's numbers, 5,549 with r 0.04
alone, 3,986 with the wall bound 4 R, 1,675 with t 1.0 um (V 2.16 MB, the entry 3.75 MB). REFUSED BY THE
GATES: t 1.5 and 2.0 um fail G7 (the size at the matching radius, 1.12 R), also after the vzone retry; the
wall bound 8 R fails G7 at the base row. Every retry row of the recipe takes the test's base numbers (the half
row half of them), so that no retry falls back to the release's.

THE TEST STORE'S OWN PROCESS: the interface layers are synthetic values, NO FABRICATED PROCESS OF
OURS. WHAT REFUSES: the product's load check compares the configuration's six layer numbers (the thickness and
the permittivity of SA, MS and MA) with the index's and refuses the store where one differs beyond its 1 % rule
(EFFECT rows; the case THE TEST STORE's OWN PROCESS, with the public single-transmon library's layers); a
configuration whose six numbers are within 1 % of these is accepted. The metal profile (film 0.1, over-etch
0.05, 90 degrees, no rounding) is NEVER COMPARED (no configuration field holds one; the load check only prints
it); it stays the builders' own (`devcut.recipe.check_profile` refuses another by name at the build). R is the
public 1.9 um. THE SECTIONS' PROCESS: the section builder
writes its own process of record into every SMP (`sections2d.buildlist.PROCESS`): the recipe patches it to the
synthetic layers (`fixture_recipe.patched`), else the section's key (the SMP's sha256) would not meet the key
the product forms from the index's layers; the case THE PLAN checks that it does (the 10 section runs are
served by the stored straight section). The sections keep the section builder's own Order 4 (a dataclass
default no name hands over) and its levels 2 h and h below the one stamped level (`built_levels`).

## THE ONE COMMAND

    PY=<the lock's python> PALACE=<palace-*.bin of a build of this tree> LD_LIBRARY_PATH=<its lib, lib64> \
    LAUNCH='plaunch -np' NP=4 SPR_HARNESS=<the run harness> test/identificationv2/fix3d/make_fixture.sh WORK

`python-lock.txt`'s Python (numpy, scipy, shapely); Julia with the window mesher's pinned Manifest instantiated
(`examples/surface_response_library/README.md`); the section mesher's gmsh Python API is the gmsh_jll artifact
of that environment (`make_fixture.py gmsh_env`). THE ONE COMMAND CALLS A RUN HARNESS THAT IS NOT IN THIS
REPOSITORY (SPR_HARNESS): the index's one writer is the harness's job driver, called by its path (`sprrun/compose.py`
write_index, the tail of that writer), so A DESIGNER WITH THE TREE ALONE CANNOT RE-MAKE THE INDEX (nor the fixture). The
index's rows are a COPY, in `make_fixture.py step_index`, of the row the job driver forms when it lists a stored build
(the harness's `sprrun/build.py`); the driver's check of a build's records directory is not run (the fixture keeps no
records). INTERIM: the one writer is to move into the builders. The legs are the job driver's form made by the generator:
each leg in `legs/<model>/<leg>/fetched` with `inputs.json` in the harness's form beside it and
`postpro/palace_config_resolved.json` (paladin's name of the product's `config_resolved.json`). On the cloud
desktop the whole command ran in one slot of 4 cores and 8 GB.

THE STEPS (the first make, seconds wall; MB: the step's process, its largest child): mesh 3.0 (26, 417); template 0.4;
preflight 2.6 at 2 ranks (children 41); plan 1.1 (85); device 0.5 (93); model K1 75.7, W2 71.1, W1 69.6 at
one core (318-529, the mesher 1,006-1,024); legs K1 28.6, W2 25.3 at 4 ranks (Palace's peak 3.1 GB in all,
largest rank 1,047 MB); entry K1 13.8, W2 15.0 (563); W1 NOT-BUILT 0.4; section 125.3 at 4 ranks (763);
index 0.2; check-store 0.0; collect 0.2: about 7 minutes.

A RE-MAKE DOES NOT GIVE THE COMMITTED BYTES BACK (two re-makes against the committed fixture, one binary, one
host each): the mesh, the configuration and the NOT-BUILT W1's arrays are bit-equal; the BUILT entries'
solved arrays differ by at most 1e-9 of an array's largest entry (max |a - b| over max |a|, the two re-makes:
W2 2.5e-12 and 5.5e-13, K1 8.5e-14 and 8.5e-14, the section 4.7e-13 and 7.4e-10, its block DB_s0); their basis
arrays are bit-equal. Every entry.json differs: its creation time and its archive's sha256; in the 3D entries
the recorded sha256 of the problem's inputs (the preflight configuration carries the work folder's absolute
paths); in the section's entry the recorded binary path and its convergence numbers (b_conv, delta, r); hence
the index. MANIFEST.tsv PINS THE COMMITTED BYTES, not a re-make; no case needs a re-make.

WHAT THE FIXTURE CANNOT HOLD: a flip chip (a facing sheet, bumps), a junction gap, a pocket wall (a substrate
trench), a fillet or a compound corner, Ls sheets and cracks, box values, adaptive rounds that re-match a
placement, chip scale (8 places served against 34-46 k), the curve-fed re-mesh, a NOT-BUILT owner served by
its sections (no 3D owner here holds a run of its own), and any accuracy (no thick truth; a test recipe).
