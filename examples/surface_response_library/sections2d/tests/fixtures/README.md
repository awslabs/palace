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
