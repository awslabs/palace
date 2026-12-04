<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# The shared pair set of identification v2's lookup (package P6, design note 4b, 5.4)

Written by `examples/surface_response_library/keys/pairset.py` (`write`). Each file: a table
of problems (`pairs.py`'s `pack3d` / `pack2d`), the pairs (`pair_a`, `pair_b`, `pair_source`,
`name`), per pair `pairs.py`'s exact first failing clause per GROUND role (merged; the
reference's, test only) and t of 5.4 (`pair_cause`, 0 = within), and the reference's own
decision where a pair comes from it (`pair_ref`). `test-identificationv2problems.cpp` and
`keys/tests/test_pairs.py` re-make every decision. NO PROBLEM HERE IS DRAWN FROM A CHIP
(rulings P6-R43, P6-R44): a chip-drawn set of the same form stays outside the tree; the
cases gated on `PALACE_IDV2_KEYS_CHIP_PAIRS` (a directory holding its two files) re-make it.

THE 53-BIT NEAR-TIES (ruling P6-R45): full-mantissa ties at exactly t and one float either
side where the binary64 value of a clause's polynomial is a rounding error inside the
filter's bound; a filter that trusts that value, or a product that is not error-free,
decides some of them otherwise than the file (both twins' cases fail).

THE NARROW-FEATURE CLAUSE ON A 3D KEY (its planted pairs): `pairset.narrow3d_fixed`, hand cases
with known answers (widths at the bound 177 : 176, 54 : 53 and one float beyond, a taper moved
and opened, a taper beyond the gap's angle, a slot behind a strip, a facing sheet, a gap against
an overlap and against none, a corner's other arm, a rounded end, an edge at the gap's angle in
binary64, the pair reversed and to 10 digits), each also under the eight plane symmetries
(`turned3d`), and `narrow3d_at`, full-mantissa near-ties at D = 176 t (53 t) and at the bound,
both sides. ITS SECOND TERM, the closest approach to another conductor (`approach3d_fixed`, with
the same images: end-on and at the served piece's end at 176 : 177 and one float beyond, touching,
a second approach and an unserved own piece's gap not read, a piece in one key only at its cut,
a tie not exact in binary64 three ways; `approach3d_at`: near-ties at D and at the bound, each
pair also reversed, a piece at the cut). None of them is drawn from a chip.

THE FRESH REVIEW'S PLANTED PAIRS (ruling P6-R69): per t a gap and an approach EXACTLY D = 176 t
(as rationals of the binary64 inputs) and one float under, B's foot exactly t away
(`_exactly_d`); and `review3d_fixed` (with the same images): the review's edges as it drew them
(a zero-length own piece, a far piece parallel to the normal, a normal grazing a far piece's
end, two far pieces at one distance, a partner for one far point only, B's partner on its foot
(B's width 0), a served piece whose ends lie at depth below t, GROUND against another
conductor's far edge, tied far pieces) and three of its generated pairs written out, each also
reversed, their answers named at their t.

THE RECIPE (ruling P6-R45 (3)): the files are re-made byte for byte, from a clean scratch,
by the P6 S0 lane's `bin/remake_pairset.sh SCRATCH [CHECKOUT]` (outside the repository: it
reads the reference implementation): the two reference test captures (base 12's
`tests/test_problem_key.py`, base 13's `tests/test_cover13.py`), the synthetic pairs, then
`pairset.write` through `bin/make_pairset_tree.py`, and the sha256 compared with this table.

| file | sha256 | pairs | sources |
|---|---|---|---|
| pairs3d.npz | 31a3dd264f248c36fd0963ff8248b0d2c169a84bfab1100853a53e82f8be1162 | 1677 | planted 786 (keys/pairset.py: 120 of them 53-bit near-ties, 1 the halving at the rounding's end; 650 the narrow-feature clause's: 60 hand cases (12 of them the closest approach's, 28 the fresh review's) with their 7 plane-symmetric images each, and per t 34 near-ties at D (both orders), at the bound, beyond the reach and at the cut (15 of them the closest approach's; 8 exactly D and one float under); 2 the clause's domain end); base 12's and base 13's synthetic test pairs 167 + 34 (test_problem_key.py, test_cover13.py, as the reference formed them); synthetic 642 (30 hand layouts of base 13's planted12.py: 8 motions, near pairs, plants in both orders); symmetry 48 (the 8 plane symmetries on 3 layouts, each an image and a variant moved 0.01 R); the contraction canary (256 rows) |
| pairs2d.npz | 8fecf005fa82589d8d3131a27d76992d0a0d67e0da2ac9a4fa0402d634511821 | 191 | planted 104 (40 of them 53-bit near-ties); the clause's 15 vectors (tol-sensitivity tests/clause_vectors.json, sha16 666fb128d28d166b); symmetry 72 (the 8 plane symmetries on 3 layouts read at a station and made canonical by sections2d/smp.py: an image and two variants moved 0.01 R) |
