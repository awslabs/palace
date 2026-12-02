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
