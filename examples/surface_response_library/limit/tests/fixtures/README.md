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
