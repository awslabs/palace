<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# Fixtures of sections2d/tests

Small copies of stored lane readings of the SPR programme that the tests compare with (a data
file carries no header so that its sha256 stays the one listed). Each row: file, sha256,
source, what it holds.

Where a source writes a design by its own name, the copy writes the neutral design label
instead (since 2026-12-03); the sha256 listed is then the copy's, not the source's.

| file | sha256 | source | holds |
|---|---|---|---|
| smp_stored.jsonl | 004a8eb8ba35c94934e6b3cf6961963fb17032bee3c1275996af3cf8a3afb097 | DERIVED by lanes/idv2-p10a/tools/gate_tj.py from lanes/bld-section/runs/{keys, flat, cover/build-designl/models, flat-r4}/*/smp.json and record.json | 15 stored SMPs (one per class: facing none / bare / metal, groups 1 / 2 / 3+, own intervals 1-3 / 4+; the first by sha) with the sha of their record |
| legs_stored.jsonl | 8f0f02a896e6ff5d226bcec69df526367cafbba67a2c0c51a9fe8ed9ed48ecb7 | DERIVED by lanes/idv2-p10a/tools/make_fixtures.py from lanes/bld-section/runs/*/record.json and runs/regate-close/regate-*.jsonl | the legs thick-2nm and thin-2nm of two stored SMPs (facing metal; no facing sheet): mesh sha256, G1-G5, G7, G8 of the record, G6 of the re-gate |
| planted.json | f2c9b65dce64e60d724be967d0b4037ea54a21eca3bf8997430a37ff0c64ed83 | lanes/bld-section/runs/regate-close/planted.json (byte copy) | the six planted faults at g 4.8 and 5.0 um: G6's probes and mismatches |
| configs.jsonl | b68ddf4140084cf969187df0f3fe8d66163a85aeb8928b028b3472fc26e0c3a7 | DERIVED by lanes/idv2-p10a/tools/make_fixtures.py from lanes/bld-section/runs/keys/{key002-F, key012-F-x}: thick-2nm.json (its directory as <DIR>), record.json, smp.json, response.npz | two stored models (K 80 no lift; K 160 one lift): the Palace configuration of the 2-nm leg with its attributes and sources, and the drive set's summary (knots, groups, sums of Z and L, w) |
| schema2_reference.py | 9e98e61e6709352d27d64fbd4b3f04215803be0ad04d5607fc2a5536c30207c6 | lanes/idv2-schema/tools/schema2-r13.py at the page of record 1a66a769baff782d... (draft 7f = 7e with the rule version 10a-19i, ruling RV-R2; the tool of record; byte copy but for the neutral design labels; the schema page's REFERENCE writer and reader, not product code; ruling P10AE-R17) | its reader (read_library, read_build: every check of section R) reads back every section build the store tests write; its index writer (write_index, new_index) is the tests' stand-in for the job driver's one index writer; imported by tests only |
| smp_key010F.json | 2ab62f1d121195dc259a695d2bc5cf1981c1ded7a7013f18ed4ffc635acaeddf | lanes/bld-section/runs/keys/key010-F/smp.json (byte copy) | the stored SMP of key010-F (K 80): a real build whose per-drive record holds infinite b_conv (review MAJOR-1; P10AE-R18) |
| producer-synth/ (header.json) | 97f455a7d7f22f5bc7ba67b501e1846e20e33fe0cd453e579777106e27e980b6 | WRITTEN BY THE PRODUCER: package P3b's recorder (record_stations.py; its commit and files in producer-synth/PROVENANCE.json) on a SYNTHETIC layout planted by make_producer_synth.py (a circle of the curve suite's synthetic designs, an OTHER rectangle, a facing square, one dielectric step; no chip data, decision 2524) | 153 stations of 10 sub-stretches with their header (every array's sha256 in it), the producer's summary.json, the layout's truth (layout.json) and PROVENANCE.json (the producer's checker rc 0); read by test_producer_bytes.py |
| make_producer_synth.py | 92ea6447b58e4f69139e39a4dfb7bff54bb5aa999732126df245afd16c02692a | this package (P10AE-R47) | the generator of producer-synth/ (not run by the suite; needs the producer's checkout, base 13, the curve suite and P2's bridge by environment); re-makes the files byte for byte |
