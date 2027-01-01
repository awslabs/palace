# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FILL LAW FROM A BUILD'S OWN LEGS (devcut.buildlist.FILL_LAW: the list's est_min, the minutes by which the run harness
fills a job). fit(legs) makes the table from measured legs, each a dict:
  ranks_per_node (48, 96 or 192), nodes, unknowns, sources, order (3, 4 or 5), wall_s (the leg's wall as its job measured
  it), reader_factor (the factor the harness applied to the leg's est_min: its class ratio; 1 on two nodes and more)
The form (one power at 192 ranks x a ratio a class; the classes of a build hold disjoint unknowns, so a line per class or one
line x a ratio cannot be read apart from it):
  t = ratio(ranks) x k N^p x (1 + slope (S / S_ref - 1)) x [two_node on two nodes, more_node on more] x order[p]  seconds
fitted by medians: k, p by least squares of log t on log N over the one-node Order-4 legs of about S_ref sources, each wall
divided by its class's ratio, the ratios the medians of wall / (k N^p) a class (192 ranks = 1), alternated to a fixed point;
slope, two_node and order[3], order[5] the medians of their own legs (the legs of about twice S_ref sources, of two nodes, of
Orders 3 and 5); more_node = two_node. THE FILL: k x the median over ALL legs of wall / (the law at 192 ranks x the leg's
reader_factor): the fill is each leg's median as the harness reads it. A later build re-makes the table by
    python3 -m devcut.leglaw LEGS.tsv     (a header line naming the columns above; prints the table as JSON)
and a change of FILL_LAW in the code adopts it; nothing reads a table at plan time."""
import json
import sys

import numpy as np

S_REF = 162
COLUMNS = ("ranks_per_node", "nodes", "unknowns", "sources", "order", "wall_s", "reader_factor")


def _median(x):
    if not x:
        raise ValueError("NO-LEGS: a factor of the fill law has no measured leg")
    return float(np.median(np.asarray(x, float)))


def fit(legs, s_ref=S_REF, rounds=200):
    """{'fill': the FILL_LAW row, 'ratio': {ranks: ratio}, 'legs': counts} of the measured LEGS (see the module)."""
    L = [dict(x, N=float(x["unknowns"]) / 1e6, S=float(x["sources"]), w=float(x["wall_s"])) for x in legs]
    base = [x for x in L if int(x["nodes"]) == 1 and int(x["order"]) == 4 and x["S"] < 1.5 * s_ref]
    ranks = sorted({int(x["ranks_per_node"]) for x in base})
    if 192 not in ranks:
        raise ValueError("NO-LEGS: no one-node Order-4 leg at 192 ranks")
    r = {c: 1.0 for c in ranks}
    for _ in range(rounds):
        p, lk = np.polyfit(np.log([x["N"] for x in base]), np.log([x["w"] / r[int(x["ranks_per_node"])] for x in base]), 1)
        k = float(np.exp(lk))
        new = {c: _median([x["w"] / (k * x["N"] ** p) for x in base if int(x["ranks_per_node"]) == c]) for c in ranks}
        new = {c: v / new[192] for c, v in new.items()}
        done = max(abs(new[c] - r[c]) for c in ranks) < 1e-12
        r = new
        if done:
            break
    one = lambda x: r[int(x["ranks_per_node"])] if int(x["nodes"]) == 1 else 1.0  # noqa: E731
    power = lambda x: k * x["N"] ** p  # noqa: E731
    many = [x for x in L if int(x["order"]) == 4 and x["S"] >= 1.5 * s_ref and int(x["nodes"]) == 1]
    slope = _median([(x["w"] / (one(x) * power(x)) - 1.0) / (x["S"] / s_ref - 1.0) for x in many])
    g = lambda x: 1.0 + slope * (x["S"] / s_ref - 1.0)  # noqa: E731
    two = [x for x in L if int(x["nodes"]) == 2 and int(x["order"]) == 4]
    two_node = _median([x["w"] / (power(x) * g(x)) for x in two])
    node = lambda x: 1.0 if int(x["nodes"]) == 1 else two_node  # noqa: E731
    order = {4: 1.0}
    for o in (3, 5):
        order[o] = _median([x["w"] / (one(x) * power(x) * g(x) * node(x)) for x in L if int(x["order"]) == o])
    law = lambda x: power(x) * g(x) * node(x) * order[int(x["order"])]  # noqa: E731
    q = _median([x["w"] / (law(x) * float(x["reader_factor"])) for x in L])
    fill = {"k_s": k * q, "p": float(p), "sources_ref": s_ref, "sources_slope": slope, "two_node": two_node,
            "more_node": two_node, "order": order}
    return {"fill": fill, "ratio": r, "median_over_law": q,
            "legs": {"all": len(L), "one_node_order_4": len(base), "many_sources": len(many), "two_node": len(two)}}


def read(path):
    """the legs of a tab-separated file whose header names COLUMNS (other columns ignored)."""
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        missing = [c for c in COLUMNS if c not in head]
        if missing:
            raise ValueError("%s: no column %s" % (path, ", ".join(missing)))
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f if line.strip()]


if __name__ == "__main__":
    print(json.dumps(fit(read(sys.argv[1])), indent=1, sort_keys=True))
