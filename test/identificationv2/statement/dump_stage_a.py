# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2 (S3; design note 10.2 G13, 11.5): THE STAGE-A ASSET, B's feed: classify_chain's
locals at the cut (every field of ReadingAtoms, with the record) and what StageB reads beside them, dumped once from
the pinned statement on a set as the harness builds it. The same tool and harness form as the per-chain asset:
  python dump_stage_a.py <identv2 lane> <set> <out.npz> [--part i/n]   (= dump_chain_reading.py ... --stage-a)
Not run by CTest."""
import os
import runpy
import sys

sys.argv.append("--stage-a")
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "dump_chain_reading.py"), run_name="__main__")
