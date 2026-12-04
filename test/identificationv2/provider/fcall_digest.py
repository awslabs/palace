# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2 (rulings P3-R16, P3-R20, P3-R21): THE DIGEST OF A SITE'S GUARDED CALLS, the one definition the
record tools (record_statement_calls.py; P2's round B7) and the C++ sink (test/unit/identificationv2fcalldigest.hpp)
compute. A guarded call hands in, per value, the margin d, the raised width g and the scale ref (n values each), the
first-order factor F (broadcast to the n values; argmin0: its keys' factors in key order, as handed in; EMPTY where the
helper hands none) and cmp's right-hand operand b (n values; EMPTY where the helper has none).
  mix(x)      = splitmix64's output function of x (2^64 arithmetic; mix(0) = 0xE220A8397B1DCDAF);
  salt(t, j)  = mix(t * 2^32 + j), field t = 1 F, 2 g, 3 b, 4 d, 5 ref, j the position within the call's field;
  call digest = mix(h + S mod 2^64), h = mix(... mix(mix(n) ^ mix(1 * 2^32 + len F)) ^ ... ^ mix(5 * 2^32 + len ref)),
                S = the sum mod 2^64 over the fields and positions of mix(bits(v_j) ^ salt(t, j));
  site digest = the sum mod 2^64 of its call digests (order-free across calls; exact within a call).
bits(v) is the binary64 bit pattern: -0.0 and 0.0 differ, a NaN hashes by its payload. A field's length enters h, so an
empty F differs from a vector of ones. The record stores a digest as int64 (two's complement). Not run by CTest."""
import struct
import sys

import numpy as np

MASK = (1 << 64) - 1
FIELDS = ("F", "g", "b", "d", "ref")
_SALT = {}   # field -> the salts of positions 0..len-1 computed so far (np.uint64)


def mix(x):
    """splitmix64's output function (Steele, Lea and Flood 2014) of a Python int in [0, 2^64)."""
    x = (x + 0x9E3779B97F4A7C15) & MASK
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
    return x ^ (x >> 31)


def _mix_arr(x):
    """mix of a np.uint64 array (numpy's unsigned arithmetic wraps modulo 2^64)."""
    x = x + np.uint64(0x9E3779B97F4A7C15)
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> np.uint64(31))


def _salts(t, m):
    s = _SALT.get(t)
    if s is None or len(s) < m:
        s = _mix_arr((np.uint64(t) << np.uint64(32)) | np.arange(max(m, 64), dtype=np.uint64))
        _SALT[t] = s
    return s[:m]


def call_digest(n, F, g, b, d, ref):
    """the digest of one guarded call: n its values; each field a sequence of floats (F, b possibly empty)."""
    h, s = mix(n), 0
    for t, v in enumerate((F, g, b, d, ref), 1):
        if len(v) == 1:   # the one-value path in Python ints (most calls)
            bits = struct.unpack("<Q", struct.pack("<d", float(v[0])))[0]
            s += mix(bits ^ mix(t << 32))
        elif len(v):
            a = np.ascontiguousarray(np.asarray(v, dtype=np.float64)).view(np.uint64)
            s += int(np.sum(_mix_arr(a ^ _salts(t, len(a))), dtype=np.uint64))
        h = mix(h ^ mix((t << 32) | len(v)))
    return mix((h + s) & MASK)


def to_i8(u):
    """a digest in [0, 2^64) as the record's int64 (two's complement)."""
    return u - (1 << 64) if u >= (1 << 63) else u


# THE KNOWN ANSWERS (asserted here and in the C++ unit case 'IdentificationV2 fcall digest's known answers'):
# (1) a one-value cmp with a factor; (2) a one-value sign (no F, no b); (3) three values with -0.0 and a NaN
# payload, F a vector of ones; (4) = (3) with F empty (must differ from (3)).
NAN_PAYLOAD = struct.unpack("<d", struct.pack("<Q", 0x7FF8000000000ABC))[0]
KAT_CALLS = (
    (1, [3.0], [2.5e-9], [1.0], [0.75], [1.0]),
    (1, [], [1.25e-12], [], [0.0], [0.0]),
    (3, [1.0, 1.0, 1.0], [1e-9, 1e-9, 2e-9], [-0.0, 2.0, NAN_PAYLOAD], [0.5, 0.0, NAN_PAYLOAD], [1.0, 2.0, 3.0]),
    (3, [], [1e-9, 1e-9, 2e-9], [-0.0, 2.0, NAN_PAYLOAD], [0.5, 0.0, NAN_PAYLOAD], [1.0, 2.0, 3.0]),
)
KAT_MIX0 = 0xE220A8397B1DCDAF
KAT_DIGESTS = (0x577F0F6284ED5904, 0xCF4AD81E5B22354D, 0xC90866B760355E68, 0x37581201C2BFE4D9)


def _call_digest_plain(n, F, g, b, d, ref):
    """call_digest written plainly in Python ints (the self-test's check of the array path)."""
    h, s = mix(n), 0
    for t, v in enumerate((F, g, b, d, ref), 1):
        for j, x in enumerate(v):
            s += mix(struct.unpack("<Q", struct.pack("<d", float(x)))[0] ^ mix((t << 32) | j))
        h = mix(h ^ mix((t << 32) | len(v)))
    return mix((h + s) & MASK)


def self_test():
    assert mix(0) == KAT_MIX0, hex(mix(0))
    got = [call_digest(*c) for c in KAT_CALLS]
    assert got == [_call_digest_plain(*c) for c in KAT_CALLS], "the array path is not the definition"
    assert len(set(got)) == 4, "an empty F hashes as a vector of ones"
    assert got == list(KAT_DIGESTS), [hex(x) for x in got]
    return got


if __name__ == "__main__":
    print(" ".join("0x%016X" % x for x in self_test()))
    sys.exit(0)
