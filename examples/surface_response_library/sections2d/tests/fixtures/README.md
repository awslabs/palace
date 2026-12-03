<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# Fixtures of sections2d/tests

Small copies of stored lane readings of the SPR programme that the tests compare with (a data
file carries no header so that its sha256 stays the one listed). Each row: file, sha256,
source, what it holds.

| file | sha256 | source | holds |
|---|---|---|---|
| smp_stored.jsonl | beeb031ccbc0a196b471523a19155d516254559eed666eede3bdefa131ea6089 | DERIVED by lanes/idv2-p10a/tools/gate_tj.py from lanes/bld-section/runs/{keys, flat, cover/build-ctx/models, flat-r4}/*/smp.json and record.json | 15 stored SMPs (one per class: facing none / bare / metal, groups 1 / 2 / 3+, own intervals 1-3 / 4+; the first by sha) with the sha of their record |
| legs_stored.jsonl | 650d2f84475ea3b523f749e584fbb754e53ce43fd1fb4b1d2b2b083512966858 | DERIVED by lanes/idv2-p10a/tools/make_fixtures.py from lanes/bld-section/runs/*/record.json and runs/regate-close/regate-*.jsonl | the legs thick-2nm and thin-2nm of two stored SMPs (facing metal; no facing sheet): mesh sha256, G1-G5, G7, G8 of the record, G6 of the re-gate |
| planted.json | f2c9b65dce64e60d724be967d0b4037ea54a21eca3bf8997430a37ff0c64ed83 | lanes/bld-section/runs/regate-close/planted.json (byte copy) | the six planted faults at g 4.8 and 5.0 um: G6's probes and mismatches |
| configs.jsonl | 148fe44c99fe588ec75c9432313529cc3ef5262229da52b605a234575d330310 | DERIVED by lanes/idv2-p10a/tools/make_fixtures.py from lanes/bld-section/runs/keys/{key002-F, key012-F-x}: thick-2nm.json (its directory as <DIR>), record.json, smp.json, response.npz | two stored models (K 80 no lift; K 160 one lift): the Palace configuration of the 2-nm leg with its attributes and sources, and the drive set's summary (knots, groups, sums of Z and L, w) |
| schema2_reference.py | ad2dfd25af41f0bf6281b27287ba33d3faa84e0c008287d650e82417a70ce30b | lanes/idv2-schema/tools/schema2.py at the page of record 2ea4fe1e4794b11b... (draft 7b, decision 2498; the tool of record by ruling P10AE-R31; byte copy; the schema page's REFERENCE writer and reader, not product code; ruling P10AE-R17) | its reader (read_library, read_build: every check of section R) reads back every section build the store tests write; its index writer (write_index, new_index) is the tests' stand-in for the job driver's one index writer; imported by tests only |
| smp_key010F.json | dea35a2429c8852bc4f329507b0b5c16c37c20b9b0f1b0c172febfa2b0aad837 | lanes/bld-section/runs/keys/key010-F/smp.json (byte copy) | the stored SMP of key010-F (K 80): a real build whose per-drive record holds infinite b_conv (review MAJOR-1; P10AE-R18) |
