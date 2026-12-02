# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The wall of a 2D section and its trace mesh (spec S1.59-S1.62 read for sections).

The wall is the square |x|, |y| <= a, walked counter-clockwise from (-a, -a) by its
perimeter coordinate s in [0, 8a). Its P1 trace mesh (the knots) has spacing a / 40, a
quarter of it within four spacings of each contact end, and a knot at every corner and
contact end. A contact is where a metal film meets the wall (y in [0, t] on the own sheet,
[g - t, g] on the facing one; one trace space for the thin and thick legs). The mesher
splits the wall at the knots so that a drive's trace is carried exactly.
"""

import numpy as np

SPACING_PER_A = 40.0
GRADE_FACTOR, GRADE_SPANS = 4.0, 4.0


def perimeter_xy(a, s):
    """The wall point of perimeter coordinate s (counter-clockwise from (-a, -a))."""
    s = np.mod(np.asarray(s, float), 8 * a)
    x = np.where(
        s < 2 * a, -a + s, np.where(s < 4 * a, a, np.where(s < 6 * a, a - (s - 4 * a), -a))
    )
    y = np.where(
        s < 2 * a,
        -a,
        np.where(s < 4 * a, -a + (s - 2 * a), np.where(s < 6 * a, a, a - (s - 6 * a))),
    )
    return np.stack([x, y], axis=-1)


def contacts(smp):
    """The wall's contacts [(s0, s1, group)], sorted: films meeting the walls x = +-a."""
    a, t = smp["a"], smp["profile"]["t"]
    films = [(iv, 0.0, t) for iv in smp["own"]]
    if smp["facing"]:
        g = smp["facing"]["g"]
        films += [(iv, g - t, g) for iv in smp["facing"]["intervals"]]
    out = []
    for (x0, x1, _, grp), y0, y1 in films:
        if x1 >= a:
            out.append((3 * a + y0, 3 * a + y1, grp))  # right side: s = 3a + y
        if x0 <= -a:
            out.append((7 * a - y1, 7 * a - y0, grp))  # left side: s = 7a - y
    return sorted(out)


def knots(smp):
    """The trace mesh: knot perimeter coordinates s (sorted; the loop closes from the last
    to the first), their points and the contact group of each knot (-1: the free wall)."""
    a = smp["a"]
    hw = a / SPACING_PER_A
    C = contacts(smp)
    ends = sorted({e for c in C for e in c[:2]})
    spans = [
        np.clip(e + d, 0, 8 * a)
        for e in ends
        for d in (-GRADE_SPANS * hw, GRADE_SPANS * hw)
    ]
    brk = sorted({0.0, 2 * a, 4 * a, 6 * a} | set(ends) | set(spans))
    brk = sorted(set(round(b, 9) for b in brk) | {8 * a})
    s = []
    for b0, b1 in zip(brk[:-1], brk[1:]):
        m = 0.5 * (b0 + b1)
        near = any(abs(m - e) < GRADE_SPANS * hw for e in ends)
        near = near or any(c0 <= m <= c1 for c0, c1, _ in C)
        h = hw / GRADE_FACTOR if near else hw
        n = max(1, int(np.ceil((b1 - b0) / h - 1e-9)))
        s += list(b0 + (b1 - b0) * np.arange(n) / n)
    s = np.array(sorted(set(round(x, 9) for x in s)))
    grp = np.full(len(s), -1, np.int64)
    for c0, c1, gr in C:
        grp[(s >= c0 - 1e-9) & (s <= c1 + 1e-9)] = gr
    return {
        "s": s,
        "xy": perimeter_xy(a, s),
        "group": grp,
        "perimeter": 8 * a,
        "contacts": C,
    }
