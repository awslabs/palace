<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# limit: the sharp limit and the profile of the surface-response library builders

`limit/` is the one module of the library build's limit forms, the exponents from the profile,
the extrapolation, the third-level check, the convergence record and the stamps (identification
v2, package P10e). The 2D section builder (`sections2d/`) and the 3D device-cut and junction-gap
builders import it and pass their own corner level h. It is Python only (numpy, scipy); Palace's
compiled code does not read it, and no Palace output or value changes with it.

| module | what it holds |
|---|---|
| `profile.py` | the five profile parameters (MetalThickness, OveretchDepth, SidewallAngle, TopRoundingRadius, BottomRoundingRadius), the substrate permittivity and the SA / MS / MA layers, validated in the corner coupon's ranges; the refusals `PROFILE` |
| `exponents.py` | the singular exponents from the profile and the per-type rule |
| `forms.py` | the four limit forms, the levels, the extrapolation of Q columns (arrays and Palace's `surface-response-matrix.csv`) |
| `check.py` | the third-level check of S2.7, per drive and summed |
| `convergence.py` | the convergence record of S2.12, its refusal, the one retry, the cause `CONVERGENCE` |
| `stamps.py` | the stamps of an entry and of its library; the one module of their field names; the refusal `STAMP` |

## The profile is an input of the build

A build takes one `Process` (a `Profile`, the substrate permittivity, the layers): one per
library. A builder declares what it draws (`Drawn`); `refuse_undrawn` refuses by name, with
the cause `PROFILE`, a sloped wall or a rounding it does not draw, and `one_process` refuses a
flip chip whose two chips differ in profile, substrate or layers. Nothing is built silently
with another profile. Rounding in 3D is refused by name today (ruling P10AE-R10).

## The exponents come from the profile

`exponents.type_rates(process)` solves the wedge at the etch's foot, the metal's foot (the
triple line) and the metal's top corner with the sectors of the sidewall angle and the
substrate permittivity (the ambient is vacuum), at full precision: at 90 degrees SA 0.44857
(foot), MS 0.74310 (triple line), MA 1/3 (top corner); at 80 degrees 0.48579 / 0.64213 /
0.38462. Each type takes the slowest point it touches (SA: foot, triple; MS: triple; MA: top,
triple). A rounded point leaves the list; no radius rounds the triple line, so a rounded
profile still needs the levels and the extrapolation (ruling P10AE-R9 (a)). With no overetch
the triple line sits on the flat substrate and its rate falls to about 0.05.

## One limit form per library

| form | levels | served value |
|---|---|---|
| `NONE` | 1 to 3 | the finest level's value (not the sharp limit) |
| `FAMILY-TAIL` | 1 to 3 | the finest level's value times (1 + the family's tail per type) |
| `THEORY` | h, h / 2 | Q_(h/2) + (Q_(h/2) - Q_h) / (2^a - 1), entry by entry |
| `THEORY+CHECK` | h, h / 2, h / 4 | the finer pair's limit; the (h, h / 2) limit is kept for the check |

The number of levels is the USER's after the rebuild's pilot: every form is buildable and the
library stamps one (ruling P10AE-R7). `forms.serve` gives an entry's served Q;
`forms.extrapolate_surface_csv` writes the limit of two levels' Palace CSVs with the types read
from the configuration. Domain matrices are not extrapolated.

## The third-level check

`check.check_model(dimension, energies, rates)` gives, per type, S2.7's clauses (i) and (ii)
on the stored basis's drives each and on their sum (bars: 2D SA and MS 0.1 %, MA 1 %; 3D SA
and MS 0.5 %, MA 1 %); both are recorded and the type's verdict is the summed form's (ruling
P10AE-R8). It refuses nothing at build time.

## The convergence record (spec S2.12)

`convergence.model_record` reads each type's energies at orders p - 1, p, p + 1 on the finest
corner level and at order p on the next coarser level, per drive and summed, and records delta,
r, b_conv and the h / 2 move; a probe is refused at r > 0.8 or b_conv > eps_conv (1 %,
provisional, a stamped parameter). FOR VERSION 1 THE REFUSAL AND THE ONE AUTOMATIC RETRY ARE
TAKEN ON THE GRADED TYPES SA AND MS ONLY (`GRADED_TYPES`, ruling P10AE-R15): MA's numbers are
computed, recorded and stamped on every entry (`Converged`, `Graded` false), never a refusal
or a retry by themselves. `convergence.decide(record, attempt)` gives `BUILT`; `RETRY` after a
first build that fails SA or MS (every leg rebuilt with the corner level and the near-edge
growth halved: `retry_levels`); `NOT BUILT` with the cause `CONVERGENCE` after the retry.

## Stamps

`stamps.entry_stamps` writes the profile in the keys Palace's library reader takes, the
layers, the limit form, the levels, the exponents, the convergence bar and record, the check
where built, the thin-leg option (meshed or solved) and the builder's own records. The rates it
is handed must equal the profile's own (`exponents.type_rates(process)`: each rate within
`RATE_TOLERANCE` = 1e-12 and at the same point), else it refuses with the cause `STAMP`. The
library-wide stamps (`LIBRARY_WIDE`: the profile, the layers, the limit form, the exponents,
the convergence bar) are equal on every entry (the exponents within `RATE_TOLERANCE`);
`refuse_other_library` refuses another with the cause `STAMP`.
The field names follow the draft of the shared schema page: a ruling on it changes
`stamps.py` only.

## Tests

    PYTHON=<an interpreter with numpy and scipy> scripts/check-identificationv2-builders

runs the tests of every builder subpackage. The fixtures in `tests/fixtures/` are small copies
of stored lane readings, listed with their sha256 in `tests/fixtures/README.md`.
