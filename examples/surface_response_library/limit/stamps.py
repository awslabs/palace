# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The stamps of a stored entry and of its library: the one module of their field names.

The field names follow the shared schema page of identification v2 (a draft until it is
ruled: SCHEMA.md DRAFT 1, sections B8, D1 and D2); a ruling on that page changes this file
only. The profile is written in the keys Palace's library reader takes (Fabrication:
MetalThickness, OveretchDepth, SidewallAngle, TopRoundingRadius, BottomRoundingRadius,
SubstratePermittivity; SidewallAngleDegrees is read as SidewallAngle's alias, as Palace
reads it) and the layers as Layers {SA, MS, MA: [thickness um, relative permittivity]}. A
reader refuses a missing or an unknown field (never a default); an entry whose library-wide
stamps differ from its library's is refused with the cause STAMP.
"""

from .profile import INTERFACE_TYPES, Layer, Process, Profile

FABRICATION = (
    ("MetalThickness", "metal_thickness_um"),
    ("OveretchDepth", "overetch_depth_um"),
    ("SidewallAngle", "sidewall_angle_deg"),
    ("TopRoundingRadius", "top_rounding_radius_um"),
    ("BottomRoundingRadius", "bottom_rounding_radius_um"),
)
SIDEWALL_ALIAS = "SidewallAngleDegrees"
THIN_LEG_OPTIONS = ("meshed", "solved")

# The stamps every entry of one library shares (S2.8: one profile per library).
LIBRARY_WIDE = ("Fabrication", "Layers", "LimitForm")


class StampRefused(ValueError):
    """An entry or a field the library does not take: the cause STAMP."""

    cause = "STAMP"

    def __init__(self, reason):
        super().__init__("STAMP: " + reason)
        self.reason = reason


def fabrication_field(process):
    fields = {key: getattr(process.profile, name) for key, name in FABRICATION}
    fields["SubstratePermittivity"] = process.substrate_permittivity
    return fields


def layers_field(process):
    return {
        t: [process.layer(t).thickness_um, process.layer(t).permittivity]
        for t in INTERFACE_TYPES
    }


def process_from_fields(fabrication, layers):
    """The Process of a stored Fabrication and Layers; a missing or unknown field: STAMP."""
    fab = dict(fabrication)
    if "SidewallAngle" not in fab and SIDEWALL_ALIAS in fab:
        fab["SidewallAngle"] = fab.pop(SIDEWALL_ALIAS)
    known = [key for key, _ in FABRICATION] + ["SubstratePermittivity"]
    missing = [key for key in known if key not in fab]
    unknown = sorted(set(fab) - set(known))
    if missing or unknown:
        raise StampRefused("Fabrication missing %s, unknown %s" % (missing, unknown))
    if sorted(layers) != sorted(INTERFACE_TYPES):
        raise StampRefused(
            "Layers must name exactly %s, got %s" % (INTERFACE_TYPES, sorted(layers))
        )
    profile = Profile(**{name: fab[key] for key, name in FABRICATION})
    return Process(
        profile,
        fab["SubstratePermittivity"],
        {t: Layer(*layers[t]) for t in INTERFACE_TYPES},
    )


def entry_stamps(process, *, limit_form, levels_um, rates, thin_leg, builder):
    """The stamps of one entry: rates {type: (rate, point)} as exponents.type_rates gives
    them; builder: the builder's own records (tool versions, ...)."""
    from .forms import check_levels

    levels = check_levels(limit_form, levels_um)
    if sorted(rates) != sorted(INTERFACE_TYPES):
        raise StampRefused(
            "Exponents must name exactly %s, got %s" % (INTERFACE_TYPES, rates)
        )
    if thin_leg not in THIN_LEG_OPTIONS:
        raise StampRefused(
            "ThinLeg must be one of %s, got %r" % (THIN_LEG_OPTIONS, thin_leg)
        )
    return {
        "Fabrication": fabrication_field(process),
        "Layers": layers_field(process),
        "LimitForm": limit_form,
        "Levels": levels,
        "Exponents": {
            t: {"Rate": rates[t][0], "Point": rates[t][1]} for t in INTERFACE_TYPES
        },
        "ThinLeg": thin_leg,
        "Builder": dict(builder),
    }


def library_stamps(entry):
    """The library-wide part of an entry's stamps (the library's index carries it once)."""
    missing = [key for key in LIBRARY_WIDE if key not in entry]
    if missing:
        raise StampRefused("the entry's stamps miss %s" % missing)
    return {key: entry[key] for key in LIBRARY_WIDE}


def refuse_other_library(entry, library):
    """Publish check: an entry stamped otherwise than its library is refused (STAMP)."""
    mine, theirs = library_stamps(entry), library_stamps(library)
    differ = [key for key in LIBRARY_WIDE if mine[key] != theirs[key]]
    if differ:
        raise StampRefused("the entry differs from its library in %s" % ", ".join(differ))
    return entry
