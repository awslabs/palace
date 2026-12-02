# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""The builder's JSON records, written as the device-cut lane wrote them (json.dump, the same separators and indent), and
THE ONE CANONICAL ZERO of the cut's outputs (rule F1-ZERO, ruling P10BC-R17): every number the cut writes leaves it +0.0,
never -0.0, so that a problem moved, turned, mirrored or renumbered writes the same bytes."""
import json

import numpy as np


def canonical_zero(v):
    """F1-ZERO: a float leaves as v + 0.0 (IEEE 754: -0.0 + 0.0 = +0.0, every other value unchanged to the bit); a float
    array element by element; lists, tuples and dicts walked (keys and order kept); anything else unchanged."""
    if isinstance(v, float):
        return v + 0.0
    if isinstance(v, np.ndarray):
        return v + 0.0 if v.dtype.kind == "f" else v
    if isinstance(v, dict):
        return {k: canonical_zero(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [canonical_zero(x) for x in v]
    return v


def write_json(path, obj, indent=None):
    with open(path, "w") as f:
        json.dump(canonical_zero(obj), f, indent=indent)
