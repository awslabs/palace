# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""The names that records kept outside this repository still carry.

The repository writes every design by a neutral label (designa, designb2, ...). Records
made before that change and kept outside the repository (the run directories and record
files of the development lanes, which some tests and tools read when they are present)
still carry the designs' own names. lane_name(text) turns each neutral compact label of
text back into that name, by a private pair file (lines: neutral label TAB name; '#'
starts a comment) whose path the environment variable SPR_LANE_NAMES gives. Without the
variable text is returned unchanged: a record looked up by a neutral label is then not
found."""

import os
import re


def lane_name(text):
    """text with every neutral compact label (a whole token) replaced by its name in the
    pair file of SPR_LANE_NAMES."""
    path = os.environ.get("SPR_LANE_NAMES")
    if not path:
        return text
    with open(path) as pairs:
        for line in pairs.read().splitlines():
            if "\t" in line and not line.startswith("#"):
                label, name = line.split("\t")[:2]
                pattern = r"(?<![A-Za-z0-9])%s(?![A-Za-z0-9])" % re.escape(label)
                text = re.sub(pattern, name, text)
    return text
