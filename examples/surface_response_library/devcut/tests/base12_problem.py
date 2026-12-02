# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""TEST CODE, NOT PRODUCT: the one-off reader of base 12's model-problem files (version 1, the device-cut lane's
problem_io.py), which feed the gate assets to the builder until P6 writes the shared schema page's file (note 2.3).

R: base 12's files carry R = 1.9000000000000001 um (a round-off of base 12); the lanes cut with the constant 1.9 um. The
programme's R is 1.9 um (the chip configuration's EdgeDistances), so a file's R within 1e-12 relative of R_UM_OF_RECORD is
read as R_UM_OF_RECORD (the builder itself takes one R, the one it is given)."""
import json

import numpy as np

VERSION = 1
R_UM_OF_RECORD = 1.9


def read(path):
    """the problem dict of the file at path (arrays as the builder reads them)."""
    with open(path) as f:
        d = json.load(f)
    if d.get("version") != VERSION:
        raise ValueError("problem file version %r is not %d" % (d.get("version"), VERSION))
    for k in ("O", "chord", "A", "B"):
        d[k] = np.asarray(d[k], float)
    for k in ("lab", "cond"):
        d[k] = np.asarray(d[k], np.int64)
    d["S"] = [np.asarray(s, float) for s in d["S"]]
    if abs(d["R"] - R_UM_OF_RECORD) <= 1e-12 * R_UM_OF_RECORD:
        d["R"] = R_UM_OF_RECORD
    return d
