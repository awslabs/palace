# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2: THE STATEMENT'S BIT CANARY ROWS (design note 6.7 (i)). 1,000 rows of the statement's
kernels at chip-scale coordinates, each computed in plain CPython floats (never fused; a square as x * x, a higher
power as x ** k = libm's pow, numpy's own forms) and kept only where a fused multiply-add form differs in its bits
(math.fma), so that a build that contracts the kernels' unit fails. One row per line: the kernel, its inputs, the
expected value, every float as float.hex (binary64 bit for bit). Kernels (identificationv2kernels.hpp /
firstorder.hpp): cross, dot (of two 2-vectors), norm (a chord), weight (HatSum's B-spline at x), cdf (its integral at
x, st; its only product-sum, t ** 4 / 8, is exact, so no fused form differs: its rows are bit rows only), hat3 (a three-node HatSum of width h at q, st = h / sqrt 2, its nodes in increasing order as HatSum sorts them: sum w_i a_i / st, left to right), flin (_f_lin of three open nodes, du = 0).
  python canary_rows.py <out.txt>
Not run by CTest; the standard library only (Python 3.13 or later for math.fma)."""
import math
import random
import sys


def cross(ax, ay, bx, by):
    return ax * by - ay * bx, [math.fma(ax, by, -(ay * bx)), math.fma(-ay, bx, ax * by)]


def dot(ax, ay, bx, by):
    # round 19i: fsum_np of the two products (their one addition, a zero +0.0)
    return (ax * bx + ay * by) + 0.0, [math.fma(ax, bx, ay * by) + 0.0, math.fma(ay, by, ax * bx) + 0.0]


def norm(dx, dy):
    return math.sqrt(dx * dx + dy * dy), [math.sqrt(math.fma(dx, dx, dy * dy)), math.sqrt(math.fma(dy, dy, dx * dx))]


def weight(x):
    if x <= 1:
        return 2.0 / 3.0 - x * x + 0.5 * x ** 3, [math.fma(0.5, x ** 3, 2.0 / 3.0 - x * x),
                                                 math.fma(-x, x, 2.0 / 3.0) + 0.5 * x ** 3]
    return ((2 - x) ** 3 / 6.0 if x <= 2 else 0.0), []


def cdf(x, st):
    t = min(abs(x) / st, 2.0)
    if t <= 1:
        a, b = 2 * t / 3 - t ** 3 / 3, t ** 4 / 8
        W, fused = a + b, [math.fma(t ** 4, 0.125, a)]
    else:
        W, fused = 11.0 / 24.0 + (1.0 - (2.0 - t) ** 4) / 24.0, []
    sg = 1.0 if x >= 0 else -1.0
    return 0.5 + sg * W, [0.5 + sg * f for f in fused]


def hat3(q, s0, s1, s2, a0, a1, a2, h):
    st = h / math.sqrt(2.0)
    w = [weight(abs(q - s) / st)[0] for s in (s0, s1, s2)]
    t = [w[0] * a0, w[1] * a1, w[2] * a2]   # round 19i: the sum by the one sum rule (math.fsum)
    return math.fsum(t) / st, [(math.fma(w[1], a1, t[0]) + t[2]) / st, math.fma(w[2], a2, t[0] + t[1]) / st]


def flin(w0, w1, w2, fi0, fo0, fo1, fo2):
    j = [abs(w0 - w1) * fo0, abs(w1 - w2) * fo1, abs(w2 - 0.0) * fo2]
    s = math.fsum(j)   # round 19i: the one sum rule
    plain = (s + abs(w0) * fi0) + 0.0
    return plain, [(math.fma(abs(w0), fi0, s)) + 0.0, (math.fma(abs(w1 - w2), fo1, j[0]) + j[2] + abs(w0) * fi0)]


def _draw(rng, kernel):
    u, mag = rng.uniform, lambda: 10.0 ** rng.uniform(-3, 4) * rng.choice((-1.0, 1.0))
    if kernel in ("cross", "dot"):
        return [mag(), mag(), mag(), mag()]
    if kernel == "norm":
        return [mag(), mag()]
    if kernel == "weight":
        return [u(0.0, 1.0)]
    st = 10.0 ** u(-1.5, 0.5)
    if kernel == "cdf":
        return [u(-1.2, 1.2) * st, st]
    if kernel == "hat3":
        q, h = u(0.0, 1e4), st * math.sqrt(2.0)
        st = h / math.sqrt(2.0)
        return [q] + sorted(q + u(-1.9, 1.9) * st for _ in range(3)) + [u(-math.pi, math.pi) for _ in range(3)] + [h]
    return [u(0, 1), u(0, 1), u(0, 1)] + [1.0 / 10.0 ** u(-3, 1) for _ in range(4)]


ROWS = (("cross", 150), ("dot", 150), ("norm", 150), ("weight", 150), ("cdf", 150), ("hat3", 150), ("flin", 100))


def main(out):
    rng, lines = random.Random(20261201), []
    for kernel, want in ROWS:
        f, got, tries = globals()[kernel], 0, 0
        while got < want:
            tries += 1
            if tries > 10000000:
                raise SystemExit("%s: too few rows where a fused form differs" % kernel)
            x = _draw(rng, kernel)
            plain, fused = f(*x)
            if any(v != plain for v in fused) or kernel == "cdf":
                lines.append(" ".join([kernel] + [float(v).hex() for v in x] + [float(plain).hex()]))
                got += 1
    with open(out + ".tmp", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    import os
    os.replace(out + ".tmp", out)
    print("%s: %d rows" % (out, len(lines)))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
