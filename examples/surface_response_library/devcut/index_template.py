# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE STORE'S INDEX TEMPLATE BY A COMMAND (rulings T20-R1 (2), P10BC-R155 (3); the rehearsal's gap T2; MINORS-OWED 130):
    python -m devcut.build_library index-template --out F [--test]
writes F once (an existing F is refused): the empty index (I3, Version 4) of a store this builder fills, every field from
the code that stamps the entries, never by hand: the T1 stamps of devcut.entry.stamps_of (the recipe's profile of record,
devcut.configure's interface layers and substrate, the length unit, the metal law, the crack form and the rule version
devcut.entry.RULE_VERSION, the one constant) at the profile's matching radius limit.profile.MATCHING_RADIUS_UM (its literal,
written by its shortest repr: 1.9) and the plan's matching tolerance keys.plan3d.MATCHING_TOLERANCE_R; the library's form
devcut.recipe.LIMIT_FORM with the exponents the entries carry (devcut.entry.library_exponents); ModeCount the one mode count
(devcut.recipe.MODE_COUNT) for a version-2 library (devcut.recipe.ENTRY_VERSION 2); Test false (--test: true, a test
library). The run harness's first_index copies it into an empty store; the tool of record reads it READ."""
import argparse
import json
import os

from . import entry, recipe

INDEX_VERSION = 4   # the page's I3


def template(test=False):
    """the index template (a dict) of this builder's entries."""
    from keys.plan3d import MATCHING_TOLERANCE_R
    from limit.profile import MATCHING_RADIUS_UM
    st = entry.stamps_of({"profile": dict(zip(recipe.PROFILE_NAMES, (float(x) for x in recipe.PROFILE_OF_RECORD))),
                          "t_R": MATCHING_TOLERANCE_R}, MATCHING_RADIUS_UM)
    fab = dict(st["profile"], SubstratePermittivity=st["substrate_permittivity"], LengthUnit=st["length_unit"],
               InterfaceLayers=st["interface_layers"])
    idx = {"Version": INDEX_VERSION, "MatchingRadius": st["R_um"], "MatchingTolerance": st["t_R"], "Fabrication": fab,
           "MetalLaw": st["metal_law"], "CrackForm": st["crack_form"], "RuleVersion": st["rule_version"],
           "LimitForm": {"form": recipe.LIMIT_FORM,
                         "exponents": None if recipe.LIMIT_FORM == "NONE" else entry.library_exponents(st)},
           "CurvatureTolerance": None, "Test": bool(test), "Entries3D": [], "Sections": [], "Changes": []}
    if recipe.ENTRY_VERSION == 2:                     # draft 7e (I3): a version-2 library's one mode count
        idx["ModeCount"] = recipe.MODE_COUNT
    entry.matching_radius(idx["MatchingRadius"], "the index template")   # P10BC-R134: the literal, by type and bits
    return idx


def write(out, test=False):
    """OUT written once (temp + rename; sorted keys, one space indent); returns the template."""
    if os.path.exists(out):
        raise entry.InputRefused("EXISTS: %s exists: a template is written once" % out)
    idx = template(test)
    with open(out + ".partial", "w") as f:
        json.dump(idx, f, indent=1, sort_keys=True)
        f.write("\n")
    os.replace(out + ".partial", out)
    return idx


def main(argv):
    ap = argparse.ArgumentParser(prog="python -m devcut.build_library index-template", description=__doc__.split("\n")[0])
    ap.add_argument("--out", required=True, type=os.path.abspath)
    ap.add_argument("--test", action="store_true", help="a test library's template (Test true)")
    a = ap.parse_args(argv)
    try:
        idx = write(a.out, a.test)
    except (entry.InputRefused, OSError) as x:
        print("INDEX-TEMPLATE REFUSED %s %s" % (a.out, x))
        return 2
    print("INDEX-TEMPLATE OK %s form=%s radius=%r rule=%s mode_count=%s test=%s" % (
        a.out, idx["LimitForm"]["form"], idx["MatchingRadius"], idx["RuleVersion"], idx.get("ModeCount"), idx["Test"]))
    return 0
