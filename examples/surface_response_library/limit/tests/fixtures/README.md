<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# Fixtures of limit/tests

Small byte copies of the stored readings the tests compare with (read-only copies of lane
records of the SPR programme; a data file carries no header so that its sha256 stays the
source's). Each row: file, sha256, source, what it holds.

| file | sha256 | source | holds |
|---|---|---|---|
| exponents.out | 09cf2a2c1c4c3e475c1433075e278fad0ad0df92333d2e0d1a0564b5e3eae2ee | lanes/idv2-p10ae/checks/exponents.out (libcorner tools/exponents.py) | lambda and a of the three points at 90 deg, to 4 digits |
| exponents_angle.out | 61053b26293d9c6b854de5223f4cb8a247c0462d3a2610f2fd71d5067b571a51 | lanes/idv2-p10ae/checks/exponents_angle.out | a of the three points at 90 / 85 / 80 deg, to 4 digits |
| flatr4-B1P30-L1-s0101-record.json | d85b037426f4f243f0ee90b0cb327f458d7977e6214d31d5e5b9c3e54e88084f | lanes/bld-section/runs/flat-r4/B1P30-L1-s0101-F-x/record.json | a built section at 2 / 1 / 0.5 nm: device energies per level and lim (a 0.449) |
| flatr4-B1P30-L2-s0177-record.json | cd5f928eebe06b98285c444bf98226944b72b67616f92f6f3295333a448b6338 | lanes/bld-section/runs/flat-r4/B1P30-L2-s0177-F-x/record.json | a built section at 2 / 1 / 0.5 nm: device energies per level and lim (a 0.449) |
| flatr4-B2-L2-s1542-record.json | 63ff56da8feb4591d8b05843a328c3017976b28228abf848b25496a43e0b4b90 | lanes/bld-section/runs/flat-r4/B2-L2-s1542-F-x/record.json | a built section at 2 / 1 / 0.5 nm: device energies per level and lim (a 0.449) |
| flatr4-B2-L2-s2622-record.json | 3a43137aa221b65d425ad53c060743cb5b7202c79ee7f469e3803539f1432628 | lanes/bld-section/runs/flat-r4/B2-L2-s2622-F-x/record.json | a built section at 2 / 1 / 0.5 nm: device energies per level and lim (a 0.449) |
| response-rep000-F-block8.json | 60caee5253c9ceaa79811065b96d2328510dd7a33177e79ccbab34703e58883a | DERIVED by lanes/idv2-p10e/tools/make_fixtures.py from lanes/bld-section/runs/cover/build-ctx/models/rep000-F/response.npz (sha256 7dc941eb4d55e688) | the 8 x 8 corner of a stored response: Q at 2 / 1 nm and its stored limit (a 0.449) |
| surface-m2774-r-head60.csv | a78ac5bf9bf1b08d0c8e726257c98cc4b8af541aaf1602965a36c40f39e650f9 | DERIVED by lanes/idv2-p10e/tools/make_fixtures.py from lanes/bld-cut/spr-run/runs/bldcut-f3-ctx-c-single_vertex-m2774-thick-r/fetched/postpro/surface-response-matrix.csv (sha256 b990468408f73205) | the header and the first 60 rows of a 3D cut's surface-response-matrix.csv at level r |
| surface-m2774-r2-head60.csv | b146e8389d56d3e866262623327a6f75113666727ddb8a6a7e3027e926aa9eaf | DERIVED by lanes/idv2-p10e/tools/make_fixtures.py from lanes/bld-cut/spr-run/runs/bldcut-f3-ctx-c-single_vertex-m2774-thick-r2/fetched/postpro/surface-response-matrix.csv (sha256 47fd3ad1972d4df0) | the header and the first 60 rows of a 3D cut's surface-response-matrix.csv at level r2 |
| dielectric-m2774.json | e33c37f961b8e0096c84d4021caf1ca8a45a54413a594da2b395b150b5538a44 | DERIVED by lanes/idv2-p10e/tools/make_fixtures.py from lanes/bld-cut/runs/models-f3/ctx002/corner-single_vertex-m2774/lib/thick-r/config.json (sha256 3353c74912cdef9d) | the Dielectric postprocessing entries of that cut's configuration |
