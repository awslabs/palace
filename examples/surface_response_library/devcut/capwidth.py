# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10b-3 RULE CAPPED-CELL-WIDTH (lane idv2-p10b3 FIX-NOTE s.10b): where an attempt or a level fails G1 alone on its THICK
mesh only (the thin passes), its one retry meshes the thick leg with the window mesher's keyword capped_cell_width: rule
F3 (graded_sweep.jl chain_far_row) measures a capped column pair by its row height h_n alone in place of the largest of
h_n and the pair's plan spacings. The cell it bounds lies in the band's (n, z) cross-section: a capped column's far cell
is h_n wide and one far-stack interval L tall, its fan over the base's hanging levels has SICN ~ 2 (h_n / L)^2 whatever
the chain's plan spacing (measured on 7 cuts at r / 2: 5.8e-5, under G1's floor); with a = h_n and F3's ratio, L <= 2 x
16 h_n. Today's F3 stays in every other mesh (the meshes of record)."""
import json
import os


def thick_only_g1(gates_record):
    """the trigger: the attempt or level failed G1 and nothing else, on its thick mesh only (the thin passes)."""
    g1 = gates_record.get("G1") or {}
    return (gates_record.get("failed") == ["G1"] and not (g1.get("thick") or {}).get("pass", True)
            and bool((g1.get("thin") or {}).get("pass")))


def retry_fires(d, tag):
    """the rule's trigger read from the gate record of the attempt or level TAG of the cut in D. Called on a G1 the gates
    wrote: their record absent is a lost file, an OSError (a fault), never 'no retry' (P10BC-R169b)."""
    with open(os.path.join(d, "gates-%s.json" % tag)) as f:
        return thick_only_g1(json.load(f))
