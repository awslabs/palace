# Identification v2, package P7, commit p7-5: the sections at their stations' fixtures

SYNTHETIC ONLY (no file with data taken from a chip): two section problems drawn by hand,
built by the section builder of this tree and stored by its writer; read by
`test/unit/test-identificationv2stations.cpp` ("the per-piece form against the builder's
projection").

- `store/`: a product library (Test false) of two BUILT section entries, written by
  `sections2d.store.write_build` and `publish_batch` with the builders' test index writer
  (`sections2d/tests/test_store.py`, the schema page's reference tool of record in
  `sections2d/tests/fixtures/schema2_reference.py`); the problems `strip` (the own strip on
  x > 0 beside a ground film on x < -1.5 um, no facing sheet) and `flip` (the own strip
  [0, 2.6] um between ground films, a grounded facing plane at 4.8 um); R = 1.9 um, the
  profile and layers of record, the builders' test levels 0.008 and 0.004 um, K = 80, the
  limit form THEORY. Only `entry.json`, `entry.npz` and the index are kept: the product
  reads nothing else; each build's `records/` (legs, logs, convergence) is dropped here and
  re-made by the recipe.
- `builder-projection-<label>.npz` (`a`: per station, the K-vector in the stored row order;
  `V`: the groups' potentials) and `builder-projection.json` (the potential, the stretch,
  the group points, the stations' xi, the builds' names): THE BUILDER'S OWN PROJECTION
  (`drive.l2_project`, 6 Gauss points a wall segment, then `drive.drive_vector`'s gauge) of
  the potential 0.5 + x/4 - y/8 + 3z/8 + xy/16 - z^2/32 + yz/64 at the p + 1 = 3 and p + 2 =
  4 stations of the stretch (0, 0.3, 0.1) -> (20, 0.3, 0.1) um.

## Recipe

```
source <the 2D stack's env2d.sh>   # gmsh's Python API; PY2D: python 3.13.12, numpy 2.5.5
$PY2D -B test/identificationv2/p7s/make_sections.py build-cd/bin/palace-arm64.bin OUT \
  --np 4 --launcher "<an MPI launcher's argv up to the rank count>"
```

then `OUT/store/**/entry.json`, `OUT/store/**/entry.npz`, `OUT/store/process-library.json`
and `OUT/builder-projection*` copied here. Made 2026-12-04 with this tree's Palace (the
lane's worktree at 867e7ffb53 plus its working files; `palace-arm64.bin` sha256 ee4b9ff9...).

On 2026-12-06 the store's rule version moved from "10a" to "10a-19i" (rulings RV-R1, RV-R3)
by one scripted step (sha256 fc49b67cba6b5e6e...): the two entries' `stamps.rule_version`,
the index's `RuleVersion` and the index's `entry_json_sha256` that follow; no archive moved.
THE STORE IS NOT REPRODUCIBLE BY ITS GENERATOR ON TODAY'S TREE: it was made on 2026-12-04
from a lane worktree, and the generator today writes the recipe p10a-2.1.0 with the one mode
count; a re-make is owed.

## Files (bytes, sha256)

| file | bytes | sha256 |
|---|---|---|
| builder-projection-flip.npz | 5042 | c9c31b3efae8ce9252c9cfe75aa7e365cbe9f7dbc2b43c5f4c5fa0f29c1bb385 |
| builder-projection-strip.npz | 5042 | 889e59f0dc23922946a2410964ce36665a27f3b9c9e242942672b5b28cb5823a |
| builder-projection.json | 777 | a6a1c654fd053a395abf5a1d87917c6701475b6542131ec696347437650db5be |
| store/process-library.json | 1540 | b2efdc51006c5355ab0c80c6f0995708c868936d3da2c7ab21c55a8983332c03 |
| store/sections/880997bc.../THEORY/b0001/entry.json (strip) | 11487 | 6b4a0055b6064da3584fcf16276a575a9a4144328c1f820f7aeeccf2a580df13 |
| store/sections/880997bc.../THEORY/b0001/entry.npz (strip) | 422760 | 26a9a3824177005f2b17945a9ea5ed0a7c412379ceb36d18147f0d211f5e6216 |
| store/sections/c7a6bdad.../THEORY/b0001/entry.json (flip) | 11632 | d12a61cf6f6475fe61c3d4e3787535b9abd4ca6bb25d4a9f169b44772f8bcbe3 |
| store/sections/c7a6bdad.../THEORY/b0001/entry.npz (flip) | 461968 | baaa7aab2a193f69f88abc516c5ce4916942d5fbd70afc06478d761fc95299b7 |

The full keys: strip 880997bce37f0b046d83db3605295196331476043dc1ef13becfae064e2db2f6, flip
c7a6bdad56241e368c44a1a320f1f187f3e8f2126fc32f12335f34d894839ed6 (`p10a-2.0.0/7cddf6691501a692/THEORY/b0001` each).
