# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The profile and the process of a library build (spec S2.8; decision 2388).

The five profile parameters (MetalThickness, OveretchDepth, SidewallAngle,
TopRoundingRadius, BottomRoundingRadius), the substrate permittivity and the three interface
layers are inputs of every build and are stamped on every entry. A profile is validated in
the ranges of the product's corner coupon (examples/cpw3d_surface/corner_coupon/
mesh_corner_coupon.jl): an invalid profile cannot be constructed. A profile that a builder
does not draw, and a flip chip whose two chips differ in profile or substrate, are refused
by name with the cause PROFILE, never built with another profile. Lengths are in um.
"""

import math
from dataclasses import dataclass

INTERFACE_TYPES = ("SA", "MS", "MA")


class ProfileRefused(ValueError):
    """A process the build does not take: the NOT BUILT cause PROFILE, never built."""

    cause = "PROFILE"

    def __init__(self, reason):
        super().__init__("PROFILE: " + reason)
        self.reason = reason


def _finite(name, value):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ProfileRefused("%s must be a number, got %r" % (name, value))
    if not math.isfinite(value):
        raise ProfileRefused("%s must be finite, got %r" % (name, value))
    return float(value)


@dataclass(frozen=True)
class Profile:
    """The cross-section of the metal film and its etch, in um and degrees."""

    metal_thickness_um: float
    overetch_depth_um: float
    sidewall_angle_deg: float
    top_rounding_radius_um: float
    bottom_rounding_radius_um: float

    def __post_init__(self):
        for name in self.__dataclass_fields__:
            object.__setattr__(self, name, _finite(name, getattr(self, name)))
        t, oe = self.metal_thickness_um, self.overetch_depth_um
        if not t > 0.0:
            raise ProfileRefused("metal_thickness_um must be positive, got %r" % t)
        if not oe >= 0.0:
            raise ProfileRefused("overetch_depth_um cannot be negative, got %r" % oe)
        if not 0.0 < self.sidewall_angle_deg <= 90.0:
            raise ProfileRefused(
                "sidewall_angle_deg must be in (0, 90], got %r" % self.sidewall_angle_deg
            )
        if not 0.0 <= self.top_rounding_radius_um < t:
            raise ProfileRefused(
                "top_rounding_radius_um must lie in [0, metal_thickness_um), got %r"
                % self.top_rounding_radius_um
            )
        if not 0.0 <= self.bottom_rounding_radius_um <= oe:
            raise ProfileRefused(
                "bottom_rounding_radius_um must lie in [0, overetch_depth_um], got %r"
                % self.bottom_rounding_radius_um
            )

    @property
    def vertical(self):
        return self.sidewall_angle_deg == 90.0

    @property
    def sharp(self):
        return self.top_rounding_radius_um == 0.0 and self.bottom_rounding_radius_um == 0.0


@dataclass(frozen=True)
class Layer:
    """One interface layer: its thickness (um) and relative permittivity."""

    thickness_um: float
    permittivity: float

    def __post_init__(self):
        for name in ("thickness_um", "permittivity"):
            value = _finite(name, getattr(self, name))
            if not value > 0.0:
                raise ProfileRefused("layer %s must be positive, got %r" % (name, value))
            object.__setattr__(self, name, value)


@dataclass(frozen=True)
class Process:
    """The profile, the substrate permittivity and the layers: one per library (S2.8)."""

    profile: Profile
    substrate_permittivity: float
    layers: tuple

    def __post_init__(self):
        if not isinstance(self.profile, Profile):
            raise ProfileRefused("profile must be a Profile, got %r" % (self.profile,))
        eps = _finite("substrate_permittivity", self.substrate_permittivity)
        if not eps > 1.0:
            # At 1 the etch foot is a homogeneous wedge with no singular root to solve.
            raise ProfileRefused("substrate_permittivity must exceed 1, got %r" % eps)
        object.__setattr__(self, "substrate_permittivity", eps)
        layers = dict(self.layers)
        if sorted(layers) != sorted(INTERFACE_TYPES):
            raise ProfileRefused(
                "layers must name exactly %s, got %s"
                % (list(INTERFACE_TYPES), sorted(layers))
            )
        for name, layer in layers.items():
            if not isinstance(layer, Layer):
                raise ProfileRefused("layer %s must be a Layer, got %r" % (name, layer))
        object.__setattr__(self, "layers", tuple((k, layers[k]) for k in INTERFACE_TYPES))

    def layer(self, interface_type):
        return dict(self.layers)[interface_type]


PROCESS_OF_RECORD = Process(
    Profile(0.1, 0.05, 90.0, 0.0, 0.0),
    11.45,
    {"SA": Layer(0.002, 4.0), "MS": Layer(0.002, 11.45), "MA": Layer(0.002, 10.0)},
)
# THE MATCHING RADIUS R IN MICROMETRES (rulings P6-R93, P10BC-R134): the library radius of version 1; the product's class
# statement reads at this radius only (palace/models/identificationv2statementstage.cpp, ProfileAccepted). A LITERAL, never
# the result of an arithmetic: the builders' one definition; a problem or a store index whose R is not this double (type
# and bits) is refused by the word MATCHING-RADIUS (devcut.entry).
MATCHING_RADIUS_UM = 1.9


@dataclass(frozen=True)
class Drawn:
    """What a builder draws of a profile; whatever it does not draw it refuses by name."""

    builder: str
    sloped_wall: bool
    top_rounding: bool
    bottom_rounding: bool


def refuse_undrawn(process, drawn):
    """Return the process if the builder draws it; else refuse it with the cause PROFILE."""
    p = process.profile
    missing = []
    if not p.vertical and not drawn.sloped_wall:
        missing.append("SidewallAngle %r deg (no sloped wall)" % p.sidewall_angle_deg)
    if p.top_rounding_radius_um > 0.0 and not drawn.top_rounding:
        missing.append(
            "TopRoundingRadius %r um (no top rounding)" % p.top_rounding_radius_um
        )
    if p.bottom_rounding_radius_um > 0.0 and not drawn.bottom_rounding:
        missing.append(
            "BottomRoundingRadius %r um (no bottom rounding)" % p.bottom_rounding_radius_um
        )
    if missing:
        raise ProfileRefused(
            "the builder %s does not draw %s" % (drawn.builder, "; ".join(missing))
        )
    return process


def one_process(own, facing):
    """The one process of a flip chip: its two chips must agree, else the cause PROFILE."""
    if own == facing:
        return own
    differ = [
        name
        for name in ("profile", "substrate_permittivity", "layers")
        if getattr(own, name) != getattr(facing, name)
    ]
    raise ProfileRefused(
        "the two chips of the flip chip differ in %s: one profile per library (S2.8)"
        % ", ".join(differ)
    )
