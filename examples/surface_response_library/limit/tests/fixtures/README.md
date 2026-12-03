<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# Fixtures of limit/tests

Small byte copies of the stored readings the tests compare with (read-only copies of lane
records of the SPR programme; a data file carries no header so that its sha256 stays the
source's). Each row: file, sha256, source, what it holds.

Where a source writes a design by its own name, the copy writes the neutral design label
instead (since 2026-12-03); the sha256 listed is then the copy's, not the source's.

| file | sha256 | source | holds |
|---|---|---|---|
| exponents.out | 09cf2a2c1c4c3e475c1433075e278fad0ad0df92333d2e0d1a0564b5e3eae2ee | lanes/idv2-p10ae/checks/exponents.out (libcorner tools/exponents.py) | lambda and a of the three points at 90 deg, to 4 digits |
| exponents_angle.out | 61053b26293d9c6b854de5223f4cb8a247c0462d3a2610f2fd71d5067b571a51 | lanes/idv2-p10ae/checks/exponents_angle.out | a of the three points at 90 / 85 / 80 deg, to 4 digits |
| flatr4-B1P30-L1-s0101-record.json | d85b037426f4f243f0ee90b0cb327f458d7977e6214d31d5e5b9c3e54e88084f | lanes/bld-section/runs/flat-r4/B1P30-L1-s0101-F-x/record.json | a built section at 2 / 1 / 0.5 nm: device energies per level and lim (a 0.449) |
| flatr4-B1P30-L2-s0177-record.json | cd5f928eebe06b98285c444bf98226944b72b67616f92f6f3295333a448b6338 | lanes/bld-section/runs/flat-r4/B1P30-L2-s0177-F-x/record.json | a built section at 2 / 1 / 0.5 nm: device energies per level and lim (a 0.449) |
| flatr4-B2-L2-s1542-record.json | 63ff56da8feb4591d8b05843a328c3017976b28228abf848b25496a43e0b4b90 | lanes/bld-section/runs/flat-r4/B2-L2-s1542-F-x/record.json | a built section at 2 / 1 / 0.5 nm: device energies per level and lim (a 0.449) |
| flatr4-B2-L2-s2622-record.json | 3a43137aa221b65d425ad53c060743cb5b7202c79ee7f469e3803539f1432628 | lanes/bld-section/runs/flat-r4/B2-L2-s2622-F-x/record.json | a built section at 2 / 1 / 0.5 nm: device energies per level and lim (a 0.449) |
| response-rep000-F-block8.json | 60caee5253c9ceaa79811065b96d2328510dd7a33177e79ccbab34703e58883a | DERIVED by lanes/idv2-p10e/tools/make_fixtures.py from lanes/bld-section/runs/cover/build-designl/models/rep000-F/response.npz (sha256 7dc941eb4d55e688) | the 8 x 8 corner of a stored response: Q at 2 / 1 nm and its stored limit (a 0.449) |
| surface-m2774-r-head60.csv | a78ac5bf9bf1b08d0c8e726257c98cc4b8af541aaf1602965a36c40f39e650f9 | DERIVED by lanes/idv2-p10e/tools/make_fixtures.py from lanes/bld-cut/spr-run/runs/bldcut-f3-designl-c-single_vertex-m2774-thick-r/fetched/postpro/surface-response-matrix.csv (sha256 b990468408f73205) | the header and the first 60 rows of a 3D cut's surface-response-matrix.csv at level r |
| surface-m2774-r2-head60.csv | b146e8389d56d3e866262623327a6f75113666727ddb8a6a7e3027e926aa9eaf | DERIVED by lanes/idv2-p10e/tools/make_fixtures.py from lanes/bld-cut/spr-run/runs/bldcut-f3-designl-c-single_vertex-m2774-thick-r2/fetched/postpro/surface-response-matrix.csv (sha256 47fd3ad1972d4df0) | the header and the first 60 rows of a 3D cut's surface-response-matrix.csv at level r2 |
| dielectric-m2774.json | 96b0970602cf4da651a56c7aa5f6f9065ab609d34a4ad0d3bc7ecea7bef67277 | DERIVED by lanes/idv2-p10e/tools/make_fixtures.py from lanes/bld-cut/runs/models-f3/designc/corner-single_vertex-m2774/lib/thick-r/config.json (sha256 3353c74912cdef9d) | the Dielectric postprocessing entries of that cut's configuration |
| libcorner-r2-buildcheck.json | 013dfbb3c7f8e3cc3dcaf4e8cb6e62f78db824d801462fdc9e9ef1b03b9e7740 | lanes/libcorner/runs/r2/buildcheck.json | R4 on the 2D and 3D device-trace ladders (round 2) |
| libcorner-r3-buildcheck3.json | 0332cc677254eaa407081cec6de54f592568a609c1870c7c0638d1bca68bdb72 | lanes/libcorner/runs/r3/buildcheck3.json | R4 round 3: cluster rows with E_J, the wider wrong list, the control |
| libcorner-c2-trace2d-ladder.json | 6a0689a80542e285c7e3e538dab0f39d392250a2da923e0c74bc9d9fe862b6d2 | lanes/libcorner/runs/c2/trace2d-ladder.json | the 2D device-trace energies at lc 4 / 2 / 1 / 0.5 nm |
| libcorner-r2-piece-d3p-O3.json | ce5f1dab1351ffbd4aa4e5bbe943dee1fc0e4e4643d4d36409ac6e5d9bab048c | lanes/libcorner/runs/r2/piece-d3p-O3.json | the positive control's O3 SA ladders (D3-prime) |
| libcorner-r2-piece-pkt-O3.json | 9d6cfc193f8924aeb2047627823419dbd160b381b9900d3d0cf95daa262672c2 | lanes/libcorner/runs/r2/piece-pkt-O3.json | the positive control's O3 SA ladders (pocket) |
| libcorner-r2-piece-b2d3p-O3.json | 78e61ba87ea9a65fc93387e01120525a0cd0faf3bfb079db325e907fcb0bb23b | lanes/libcorner/runs/r2/piece-b2d3p-O3.json | the positive control's O3 SA ladders (B2, D3-prime) |
| bldsection-r4-flat.json | 9e194ae5df8aa9b9c6dedaf703674572305a65b4eb7c4b4e0004ba4da29e6bdf | lanes/bld-section/runs/flat-r4/r4-flat.json | R4 on three flat stations' device traces |
| bldsection-r4-third.json | cbbd3f33a2b5532359a488c2cf6f77b6436804974af7b0078a80aae927267d25 | lanes/bld-section/runs/flat-r4/r4-third.json | R4 on the fourth flat station |
| bldcut-ANALYSIS-f3.json | 3f4dc678208333a164011abeb57ee391b5fd867132fa61ce8c5b1bc78bf0bc7c | lanes/bld-cut/runs/ANALYSIS-f3.json | bld-cut's readings: r4 per drive and summed on 8 models |
| bldcut-energies-f3.json | f92412fb7f9dc0a42c8bd824940a0c1cf94c80fa1d7484d907d9c5c49ea0a8cb | DERIVED by lanes/idv2-p10e/tools/make_fixtures.py from lanes/bld-cut/runs/ANALYSIS-f3.json (sha256 3f4dc678208333a1) | the drives' energies Q_ii at R (slot 0) per level r / r2 / r4 of the 8 READ models, read by bld-cut's analyse.energies |
| conv-rep000-F.json | 5b5fd113cc395cee487a9f1fc321e4b2161e5f6b2965bc23b050a21e6699678c | lanes/idv2-p10ae/checks/conv/rep000-F/conv.json | S2.12's record on a stored section: summed energies at O3 / O4 / O5 (1 nm) and O4 (2 nm); per drive derived |
| conv-rep002-F.json | 4782f23596d13b5e219ce76defd1bfc572e77e58592494677451046f07f6073e | lanes/idv2-p10ae/checks/conv/rep002-F/conv.json | S2.12's record on a stored section: summed energies at O3 / O4 / O5 (1 nm) and O4 (2 nm); per drive derived |
| conv-rep009-F.json | c613bb202ab57319958d6fa676db1402d59c13afb1c2fc25e1042fd3b41a9db8 | lanes/idv2-p10ae/checks/conv/rep009-F/conv.json | S2.12's record on a stored section: summed energies at O3 / O4 / O5 (1 nm) and O4 (2 nm); per drive derived |
| conv-rep032-F.json | c7c3e5b6022eefe51464a7bd7a480062195311bfbcd44bb72e2b1e4b49cbe0d6 | lanes/idv2-p10ae/checks/conv/rep032-F/conv.json | S2.12's record on a stored section: summed energies at O3 / O4 / O5 (1 nm) and O4 (2 nm); per drive derived |
| conv-B1P30-L1-s0005-N.json | 2c46cf450cc2d955c2c7215d5f11bca902d690dbea9148af6b23d63cb9e3bae8 | lanes/idv2-p10ae/checks/conv/B1P30-L1-s0005-N/conv.json | S2.12's record on a stored section: summed energies at O3 / O4 / O5 (1 nm) and O4 (2 nm); per drive derived |
| conv-retry-rep000-F.json | 97d6aa0f6c684f452d6e04f1efdec979ff9fa1b292a831242df4248b92eaa06d | lanes/idv2-p10ae/checks/conv-retry/rep000-F/conv.json | the retry read: the same at 0.5 nm (O3 / O4 / O5) and O4 (1 nm) |
| nested-ma-m978-m5684.json | f432a9aa768053f5d76f5b558a52252dae6074e2567be9ff4373f36ff01f9fd9 | DERIVED by lanes/idv2-p10f/tools/make_ma_fixture.py from lanes/nested-levels/read/m978.json (3b1cd06d260de7cf), m5684.json (3f913c6c844deb4f) | MA's summed (trace) and per-drive (diag) energies at the nested levels N1, N2, N4 (r, r/2, r/4) of two corners, with the rates the lane read (NL-R8) |
