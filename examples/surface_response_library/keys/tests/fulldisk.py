# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""A FULL DISK PLANTED (for the plan phase's cases): full(SUFFIX, ROOM) makes every write of a file whose name ends with
SUFFIX take ROOM characters (or bytes; 200 by default), then fail as a full disk does (OSError ENOSPC), half a file left."""
import builtins
import contextlib
import errno
from unittest import mock

_OPEN = builtins.open


class _Half:
    """a file that takes 200 characters, then 'No space left on device'."""

    def __init__(self, f, room):
        self.f, self.left = f, room

    def write(self, s):
        if len(s) > self.left:
            self.f.write(s[: self.left])
            self.left = 0
            raise OSError(errno.ENOSPC, "No space left on device (planted)")
        self.left -= len(s)
        return self.f.write(s)

    def __getattr__(self, k):
        return getattr(self.f, k)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.f.close()


@contextlib.contextmanager
def full(suffix, room=200):
    """the disk full for the files ending with SUFFIX while the block runs (every other open as it is)."""
    def opened(f, mode="r", *a, **k):
        g = _OPEN(f, mode, *a, **k)
        return _Half(g, room) if isinstance(f, str) and f.endswith(suffix) and "w" in mode else g
    with mock.patch("builtins.open", opened):
        yield
