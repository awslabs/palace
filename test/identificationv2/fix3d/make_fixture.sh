#!/bin/bash
# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
#
# THE ONE COMMAND THAT RE-MAKES THE FIXTURE FIX3D-A (README.md: the environment and what it gives back):
#
#   make_fixture.sh WORK        WORK: a new scratch directory; the fixture goes to FIX3D_OUT (default
#                               test/data/identificationv2/fix3d, which must not exist)
#
# Every step of make_fixture.py in order. The form of FX-R4: the island's corner K1 (plan rank 2) and the finger roots'
# window W2 (rank 0) BUILT, the finger ends' window W1 (rank 3) stored NOT-BUILT, the pocket's corner K2 (rank 1) not
# built (its key absent: RAW, NO-MODEL); the straight section (SECTIONS.tsv model 0) built, the curved one not.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
W=${1:?usage: make_fixture.sh WORK}
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
for s in mesh template preflight plan device "model 2" "model 0" "model 3" "legs 2" "legs 0" "entry 2" "entry 0" \
  "notbuilt 3" "section 0" index check-store collect; do
  read -r step rank <<< "$s"
  "$PY" "$HERE/make_fixture.py" "$step" "$W" ${rank:+"$rank"}
done
