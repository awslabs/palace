#!/usr/bin/env python3
# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE TEST RECIPE of the fixture FIX3D-A (a synthetic device whose plan serves stored 3D models).

A TEST RECIPE, NOT A RECIPE OF THE BUILDERS: it is defined here, as explicit constants, and is not in the builders'
recipe table (examples/surface_response_library/devcut/recipe.py); no command of the builders names or reaches it. Its
constants reach the builders' own functions the way the builders' own tests run them under other constants
(mock.patch.object on the builders' names: devcut/tests/test_cap_ladder.py, test_configure.py, test_far_net.py), inside
the generator's process only (`patched`); NO BUILDER FILE IS CHANGED. Every output is checked against these constants
afterwards (make_fixture.py check-store): a constant that did not reach a builder fails the generator by name.

What the recipe changes against the builders' release recipes, and why:
  - the name NAME in every entry's name and stamps (the mark of a test recipe);
  - ONE corner level (r only) and the limit form NONE, no check sample, no far check leg, no element-order legs, no
    count check: the stored response is level r's alone; the fixture claims NO accuracy of any kind;
  - the 3D legs at Order 2 (the release: 4), the base row's (r, t) = FIRST_ROW_UM and the wall bound
    WALL_DZ_MAX_R (the release: (0.01, 0.25) um and 1 R; every retry row the test's base numbers): the legs
    run on the desktop and the walls (V = K x wall nodes x 8 B) stay small (README.md: the gates that refused
    coarser numbers);
  - THE PROCESS: the interface layers (thickness and permittivity of SA, MS, MA) are SYNTHETIC: no fabricated process
    of ours: the product's load check refuses this store where a configuration's six layer numbers (thickness and
    permittivity of SA, MS, MA) differ from these beyond 1 %; the metal profile (film, over-etch, sidewall,
    roundings) is never compared by the product (the load check only prints it) and stays the builders' own
    (devcut.recipe.check_profile refuses another by name at the build);
  - the mode count stays the product's one count (identificationv2library.hpp kModeCount = 160; a library of
    another count stops a run at load and its entries fail the lookup's K-SHORT).
The sections keep the section builder's own element order (sections2d.build.ORDER, a dataclass default no name of
the builders hands over); their library form is the recipe's (NONE, one stamped level; the section builder adds the
level 2 h below it for its record, sections2d.build.built_levels); their SMP's process is the recipe's layers
(sections2d.buildlist.PROCESS, the section builder's process of record: patched, else the section's key, the SMP's
sha256, would not meet the key the product forms from the index's layers)."""
import contextlib
import os
import sys
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
BUILDERS = os.path.join(ROOT, "examples", "surface_response_library")

NAME = "test-fixture-1"                 # the meshes' recipe (build.json recipe.recipe_version)
NAME_V2 = "test-fixture-1-v2"           # a version-2 3D entry's recipe segment (as -12 is -11's)
SECTION_NAME = "test-fixture-1-sec"     # the sections' recipe version (sections2d.store.RECIPE_VERSION's place)
SECTION_NAME_V2 = "test-fixture-1-sec-v2"
MODE_COUNT = 160                        # the product's one count (unchanged)
CORNER_LEVELS = ()                      # one corner level: r alone
LIMIT_FORM = "NONE"                     # one level: no extrapolation
ORDER_3D = 2                            # the 3D legs' Solver.Order
FIRST_ROW_UM = (0.04, 1.0)              # the base row's (r, t): radial first row, tangential size (release 0.01, 0.25 um)
WALL_DZ_MAX_R = 4.0                     # the wall bound in R (the release's 1.0): the walls' nodes, hence V's bytes
SECTION_LEVELS_UM = (0.002,)            # the section builder's first level of record alone
INTERFACE_LAYERS = {"SA": (0.005, 5.0), "MS": (0.005, 8.0), "MA": (0.005, 6.0)}   # SYNTHETIC (um, relative)


def builders_path():
    """the builders' directory on sys.path (python -m from there is the README's form)."""
    if BUILDERS not in sys.path:
        sys.path.insert(0, BUILDERS)


def constants():
    """the recipe's constants as one record (MANIFEST.tsv's header and the README's table)."""
    return {"name": NAME, "name_v2": NAME_V2, "section_name": SECTION_NAME, "section_name_v2": SECTION_NAME_V2,
            "mode_count": MODE_COUNT, "corner_levels": list(CORNER_LEVELS), "limit_form": LIMIT_FORM,
            "order_3d": ORDER_3D, "first_row_um": list(FIRST_ROW_UM), "wall_dz_max_R": WALL_DZ_MAX_R, "section_levels_um": list(SECTION_LEVELS_UM),
            "interface_layers": {t: list(v) for t, v in INTERFACE_LAYERS.items()}}


@contextlib.contextmanager
def patched():
    """the builders' names set to the test recipe's constants for the body (and restored after it)."""
    builders_path()
    from devcut import configure, entry, recipe
    from sections2d import build as section_build
    from sections2d import buildlist as section_list
    from sections2d import store as section_store
    if recipe.MODE_COUNT != MODE_COUNT:
        raise SystemExit("TEST-RECIPE: the builders' one count is %r, the recipe's %r" % (recipe.MODE_COUNT, MODE_COUNT))
    base = tuple(FIRST_ROW_UM) + tuple(recipe.RECIPES["base"][2:])
    library = section_store.Library(LIMIT_FORM, SECTION_LEVELS_UM, section_list.RULE_VERSION, entry_version=2)
    with contextlib.ExitStack() as st:
        for obj, name, value in (
                (recipe, "RECIPE_VERSION", NAME), (recipe, "RECIPE_VERSION_V2", NAME_V2),
                (recipe, "RECIPE_VERSIONS", {NAME: NAME_V2, recipe.RECIPE_VERSION_FAR: recipe.RECIPE_VERSION_FAR_V2}),
                (recipe, "CORNER_LEVELS", CORNER_LEVELS), (recipe, "WALL_DZ_MAX_R", WALL_DZ_MAX_R), (recipe, "LIMIT_FORM", LIMIT_FORM),
                (recipe, "RECIPES", dict({k: base for k in recipe.RECIPES}, half=tuple(x / 2 for x in base))),
                (entry, "RECIPE_VERSION", NAME),
                (configure, "ORDER", ORDER_3D), (configure, "INTERFACE_LAYERS", dict(INTERFACE_LAYERS)),
                (section_store, "RECIPE_VERSION", SECTION_NAME), (section_store, "RECIPE_VERSION_V2", SECTION_NAME_V2),
                (section_build, "LEVELS_UM", SECTION_LEVELS_UM),
                (section_list, "PROCESS", dict(section_list.PROCESS, layers={t: list(v) for t, v in INTERFACE_LAYERS.items()})),
                (section_list, "library", lambda entry_version=None: library)):
            st.enter_context(mock.patch.object(obj, name, value))
        yield


if __name__ == "__main__":
    import json
    print(json.dumps(constants(), indent=1, sort_keys=True))
