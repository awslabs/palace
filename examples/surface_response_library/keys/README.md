# keys/: the keys of identification v2 at build time (package P6)

Python only (numpy, scipy); Palace's compiled code does not read these files, and no Palace
output changes with them. The tests are run by `scripts/check-identificationv2-builders`
(this subpackage is found by its own discovery).

| module | what it is |
|---|---|
| `pairs.py` | THE DISTANCE: K4 in 3D (`within3d`) and its 2D reading (`within2d`), every comparison decided exactly; the twin of `palace/models/identificationv2problems` |
| `pairset.py` | the shared pair set's planted pairs and its files |
| `key13b_arrays.py` | the reference's problems as the pair set's arrays |
| `problem3d.py` | THE PREFLIGHT'S 3D PROBLEMS: the reader of their file form, the key digest, the tie key, a representative's problem file (the schema page's A) and plan row (B's rank and problem), a store's BUILT representatives as seeds |
| `cover3d.py` | THE COVER at t - t / 8: the finder (necessary conditions only), the fold of exact duplicates, the decisions by `pairs.within3d`, the lazy greedy with the mode-count relation |
| `plan3d.py` | THE 3D PLAN, one pass: the cover, every member's assignment by the matching rule at t, its reading, the files the builder reads |
| `poolpreflight.py` | THE POOLED PREFLIGHT of several chips (P10BC-R146, R147): `--set LABEL DIR` a chip, the sets in label order, owners and sheets moved by offsets, the rule fields compared, `POOL.json` naming the sources; one plan of both chips |

## The plan

    python -m keys.plan3d --preflight DIR [--store STORE/process-library.json --recipe-version V]
        --out NEW_DIR [--nproc N] [--entry-version 1|2]

(`--entry-version`: default `devcut.recipe.ENTRY_VERSION`, 2; P10BC-R142.) A plan of several chips:
`python -m keys.poolpreflight --set chip1 DIR1 --set chip2 DIR2 --out POOLED`, then `--preflight POOLED`.

DIR holds the preflight's three files:

- `preflight.json`: `preflight_version` 1, `mesh_sha256`, `config_sha256`, `R_um`, `t_R`
  (the rule's 0.02), `rule_version`, `k_source` (where the K record comes from:
  `PRODUCT`, `K-ON-REACH`, `ONE-COUNT` or `BUILDER-BOX`: an input of the plan, never
  evaluated by it), `profile` (the five), `sheets` [{`z`,
  `substrate_side` -1 | +1 | 0 undecided}], `counts`.
- `problems3d.npz` (uncompressed): every array of `pairs.pack3d` as it stands, plus per
  problem `p_owner` (its row in `owners.npz`: the identity; rows may come in any order),
  `p_family` (0 corner, 1 window), `p_weight` (int64 > 0), `p_sheet`, `p_z0`, `p_zf` (um;
on one sheet `p_zf` is NaN and `p_z0` the own sheet's z),
  THE K RECORD (`p_K` 80 | 160, `p_K_cause` 0 NONE, 1 JUNCTION-GAP, 2 OTHER-PLANE-METAL,
  3 BOTH, 4 UNDECIDED; `p_box_M`, `p_box_O`, `p_box` x0, x1, y0, y1 in that frame, um,
  `p_box_w` um) and the device side (`d_ab`; `d_S_*` the stretch S; `o_*` the owned stretch;
  `c_off`, `c_rows` the page's owned rows). `problem3d.EXTRA3D` is the list of record.
- `owners.npz`: the owner list; the plan reads its `tier` and its sha256.

The reader refuses a form it cannot plan at the read, by name (`PreflightRefused.code`):
`RULE-VERSION`, `COUNTS`, `K-SOURCE` (ONE-COUNT exactly when every cause is UNDECIDED, K
160), `KIND`, `FAMILY`, `SHEET-SIDE`, `SHEETS`, `FRAME`, `ROWS`, `OWNED`, beside the
arrays' and records' own codes.

NEW_DIR receives `problems/<key>.problem.json` and `rows/<key>.plan-row.json` per new
representative (read by `devcut.entry.read_problem` and `devcut.entry.plan_record`),
`build-list.tsv` (one row a model: name, kind, K, K_cause, rank, key, members, weight, the
two files, entry, supersedes, the size proxy `edge_length_R` and the box's sides),
`plan-record.json` (the rule, the input's digests, the counts, the representatives and per
member its reading [key, i_r, i_m]: the same bytes for one input whatever the rows' order
and N) and `plan-run.json` (time, memory).

A STORE'S KEY MET AGAIN (ruling P6-R63 (1)). The seeds are the store's BUILT served builds
in rank. When the cover chooses a representative whose key is a stored served build's: a
NOT-BUILT build of the plan's recipe version V is not listed again (it stands in the rule M
at its stored rank; its members, where no BUILT or new model is within t, read NOT-BUILT,
listed in `not_built` and counted by cause); of another recipe version the key is listed
again at its stored rank with `supersedes` its name (nothing stored is replaced); a stored
build whose K is below the member's is refused (STORED-K-SHORT). A stored build's recipe
version is its name's third part (the page's I1); V is the plan's input: a store without
V, or a name without a recipe version, is refused (RECIPE-VERSION). A member within t of
no model, its own included, is refused (UNSERVABLE).

THE READING (7.5; ruling P6-R63 (2)): the placed box nearest the member's own box by the
exact bottleneck; the pairs whose distance lies within B = 2 E of the smallest are tied
and the smaller (i_r, i_m) is read; E = 2^-47 X + 2^-36 W um (`plan3d.tie_bound`: X the
placement's largest device coordinate, W its largest box coordinate) bounds the rounding
of a placed box's distance in this plan and in the product's lookup alike.
