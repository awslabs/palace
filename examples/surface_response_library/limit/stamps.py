# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The stamps of a stored entry and of its library: the one module of their field names.

The field names follow the shared schema page of identification v2 (a draft until it is
ruled: SCHEMA.md DRAFT 1, sections B8, D1 and D2); a ruling on that page changes this file
only. The profile is written in the keys Palace's library reader takes (Fabrication:
MetalThickness, OveretchDepth, SidewallAngle, TopRoundingRadius, BottomRoundingRadius,
SubstratePermittivity; SidewallAngleDegrees is read as SidewallAngle's alias, as Palace
reads it) and the layers as Layers {SA, MS, MA: [thickness um, relative permittivity]}. A
reader refuses a missing or an unknown field (never a default); an entry handed exponents
other than its profile's own, or whose library-wide stamps differ from its library's, is
refused with the cause STAMP.
"""

import math

from .exponents import type_rates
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

# The stamps every entry of one library shares (S2.8: one profile per library, and one
# profile gives one set of rates).
LIBRARY_WIDE = ("Fabrication", "Layers", "LimitForm", "Exponents", "ConvergenceBar")
# A rate equals the profile's own within this (the solver refines it to full precision).
RATE_TOLERANCE = 1e-12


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


def _same_rate(given, own):
    """A (rate, point) pair equals the profile's own: the same point, the rate within
    RATE_TOLERANCE (None, a converged type, only as None)."""
    if not isinstance(given, (tuple, list)) or len(given) != 2:
        return False
    (rate, point), (own_rate, own_point) = given, own
    if point != own_point or (rate is None) != (own_rate is None):
        return False
    return rate is None or abs(rate - own_rate) <= RATE_TOLERANCE


def entry_stamps(
    process, *, limit_form, levels_um, rates, convergence, check, thin_leg, builder
):
    """The stamps of one entry: rates {type: (rate, point)} as exponents.type_rates gives
    them, each equal to the profile's own (else STAMP); convergence the model's
    convergence.model_record; check the third-level check's check.check_model where it was
    built, else None; builder: the builder's own records."""
    from .forms import check_levels

    levels = check_levels(limit_form, levels_um)
    if sorted(rates) != sorted(INTERFACE_TYPES):
        raise StampRefused(
            "Exponents must name exactly %s, got %s" % (INTERFACE_TYPES, rates)
        )
    own = type_rates(process)
    differ = [t for t in INTERFACE_TYPES if not _same_rate(rates[t], own[t])]
    if differ:
        raise StampRefused(
            "Exponents differ from the profile's in %s: given %s, the profile's %s"
            % (", ".join(differ), [rates[t] for t in differ], [own[t] for t in differ])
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
        "ConvergenceBar": convergence_bar(convergence),
        "Convergence": convergence_field(convergence),
        "Check": None if check is None else check_field(check),
        "ThinLeg": thin_leg,
        "Builder": dict(builder),
    }


def _number(x):
    """A JSON-safe number: None for an infinite or undefined value."""
    return float(x) if x is not None and math.isfinite(x) else None


def convergence_bar(record):
    return {
        "EpsConv": record["eps_conv"],
        "RMax": record["r_max"],
        "GradedTypes": list(record["graded_types"]),
    }


def convergence_field(record):
    """The convergence record's stamp: per type the summed numbers and the verdict."""
    types = {}
    for t in INTERFACE_TYPES:
        rec = record["types"][t]
        s = rec["summed"]
        types[t] = {
            "Delta": _number(s["delta"][0]),
            "R": _number(s["r"][0]),
            "BConv": _number(s["b_conv"][0]),
            "HMove": _number(s["h_move"][0]),
            "Converged": rec["converged"],
            "Graded": t in record["graded_types"],
            "DrivesRefused": rec["per_drive"]["n_refused"],
            "Drives": rec["per_drive"]["n"],
        }
    return {
        "Orders": list(record["orders"]),
        "Levels": [record["coarse_um"], record["finest_um"]],
        "Types": types,
        "Refused": list(record["refused_types"]),
        "NotConvergedUngraded": list(record["not_converged_ungraded"]),
    }


def check_field(record):
    """The third-level check's stamp: per type its state, summed verdict and error."""
    return {
        t: {
            "State": r["state"],
            "Pass": r["pass"],
            "Bar": r["bar"],
            "Error": _number(r.get("error")),
            "DrivesPassed": r.get("per_drive_passed"),
            "Drives": r.get("n"),
        }
        for t, r in record.items()
    }


def library_stamps(entry):
    """The library-wide part of an entry's stamps (the library's index carries it once)."""
    missing = [key for key in LIBRARY_WIDE if key not in entry]
    if missing:
        raise StampRefused("the entry's stamps miss %s" % missing)
    return {key: entry[key] for key in LIBRARY_WIDE}


def _same_exponents(mine, theirs):
    """Two stamped Exponents agree: the same types, and per type _same_rate."""
    if sorted(mine) != sorted(theirs):
        return False
    pairs = [((mine[t]["Rate"], mine[t]["Point"]), theirs[t]) for t in mine]
    return all(_same_rate(m, (o["Rate"], o["Point"])) for m, o in pairs)


def refuse_other_library(entry, library):
    """Publish check: an entry stamped otherwise than its library is refused (STAMP); the
    exponents agree within RATE_TOLERANCE, every other library-wide stamp exactly."""
    mine, theirs = library_stamps(entry), library_stamps(library)
    differ = [
        key
        for key in LIBRARY_WIDE
        if not (
            _same_exponents(mine[key], theirs[key])
            if key == "Exponents"
            else mine[key] == theirs[key]
        )
    ]
    if differ:
        raise StampRefused("the entry differs from its library in %s" % ", ".join(differ))
    return entry
