```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Extracting Fields in the Radiation Zone

When run in the [`Driven` or `Eigenmode` modes](../guide/problem.md), *Palace*
can extrapolate fields from the near-field region (being simulated) to the
far-field zone. This capability can be used to study the radiative properties of
a system.

The mathematical details on how this is accomplished are available in the
[reference](../reference.md#Far-field-extraction). The key points are as
follows:

  - Computing fields requires evaluation of surface integrals, so users must
    specify a surface of integration (more on this later).
  - For the result to be physically accurate, it is important to properly model
    the propagation of waves to infinity. This can be accomplished by enclosing
    the system inside a sphere or box and applying
    [`config["Boundaries"]["Absorbing"]` boundary
    conditions](../config/reference.md#config-boundaries-absorbing).
  - The result is provided as complex vectors ``r \mathbf{E}(\theta, \phi)``,
    where ``(\theta, \phi)`` identify a point on sphere at infinite distance and
    the result is defined up to a global phase.

*Palace* outputs ``r\mathbf{E}`` because this is a well-defined, finite quantity
(``\mathbf{E}`` itself goes to zero at infinity as 1/r). You can also think of
this as the electric field measured at a distance of one unit of length. With
this output, you can immediately compute various quantities of interest. For
instance, in vacuum, ``|r\mathbf{E}|^2/(2Z_0)``, with ``Z_0`` the impedance of free space,
is the time-averaged power radiated per unit solid angle (W/sr), and its integral over all
directions is the radiated power. For another homogeneous exterior, use the wave impedance
``Z`` of that medium given below in place of ``Z_0``.

!!! warning "Limitations"

    *Palace* only supports propagation of fields to infinity when the integration
    surface

     1. is closed and encloses all sources and scatterers
     2. is an external boundary, or an interior surface in a homogeneous medium or on
        the inner side of a perfectly matched layer (no surface source on it)
     3. does not cross anisotropic materials
     4. bounds a homogeneous exterior, approximated as lossless

    On an interior surface (for example a box around the radiating structure, inside the
    physical region terminated by a PML), the fields of each face are taken from the side
    facing the center of the bounding box of the surface, as on an external boundary. An
    interior surface must be closed, every face must face that center, and both sides of
    each face must have the same isotropic material.

    With [periodic boundaries](../config/reference.md#config-boundaries-periodic), the
    far field is that of the unit cell. The far field of the infinite structure is
    concentrated on the directions ``\hat{\bm{r}}_{mn}`` of its propagating Floquet
    orders, where this gives their amplitudes: for a surface across the cell, closed
    through the periodic boundaries (for example its top face over the structure, and its
    bottom face too if the structure radiates on both sides), the order ``(m, n)`` has the
    amplitude ``|\bm{E}_{mn}| = \lambda\,|r\bm{E}(\hat{\bm{r}}_{mn})| / (A\cos\theta_{mn})``,
    with ``A`` the area of the cell and ``\theta_{mn}`` the angle between
    ``\hat{\bm{r}}_{mn}`` and the normal of the surface. An interior surface across the
    cell needs a plane on each side of the structure: a single plane has no side facing
    the center of its bounding box. A structure on a ground plane at the bottom of the
    cell radiates on one side only: the surface is then the top boundary of the cell,
    where the domain ends with a Floquet port or an absorbing boundary rather than a
    PML. A plane above the structure together with the ground plane would enclose what
    lies above the ground, and give its far field as if the ground were absent.
    A closed surface inside the cell gives the far field
    of what it encloses only, as if the rest of the cell were the exterior medium, and
    must not cross the periodic boundaries. Between the Floquet directions, the far field
    depends on the surface. The surface must not lie on the periodic boundaries. With a
    [Floquet wave vector](../config/reference.md#config-boundaries-periodic-floquetwavevector)
    ``\bm{k}_F``, the computed fields are the periodic envelopes
    ``\bm{E}\,e^{i\bm{k}_F\cdot\bm{x}}`` of the physical fields ``\bm{E}``, and the integral
    takes the physical fields.

    For frequency-dependent exterior materials, the wave speed uses
    ``\operatorname{Re}\epsilon(i\operatorname{Re}\omega)``, which must be positive
    next to the integration surface. This retains the existing lossless-exterior
    approximation; it does not model attenuation through an infinite lossy medium.

## Setup

A typical setup consists of starting from the system under consideration and
enclosing the system inside an outer boundary (typically a sphere or a box), if
it is not already. Then, we set `"Absorbing" ` boundary conditions on this
surface and choose it as the surface for the integration. For best accuracy, it
is a good idea to make sure that this outer boundary is meshed finely enough to
resolve the expected wavelength.

Turning on far-field extraction requires activating the feature in the
configuration JSON file. To do so, we look at the `"FarField"` section under
`"Postprocessing"` in `"Boundaries"`. Here, we need to specify the identifier of
the integration surface in `"Attributes"` and specify how we want to sample the
sphere at infinity. As in many other parts of *Palace*, `"Attributes"` expects a
vector, as it can happen the boundary is split in multiple pieces.

Once we define the surface of integration, we need to specify where we want to
evaluate target far-field points. The simplest way to do this is by setting
`"NSample"`, so that the far-field sphere is uniformly sampled with `NSample`
points. (Note that uniform on a sphere means that the polar angle ``\theta`` of
the sampled points is not uniformly distributed, to avoid bunching of points on
the poles.)

Often, uniform sampling on the far-field sphere might be a good first step, but
not the best way to accurately capture the radiative properties (e.g., when the
radiation is highly directional). In this case, you can specify at what angles
``\theta, \phi`` you want to evaluate the fields. This is done by passing
2-vectors to the `"ThetaPhis"` array with the angular coordinates of your
choosing (in degrees).

This can be combined with scripts to target specific regions. For instance, the
following Python code produces the required `"ThetaPhis"` section to sample over
the xy plane:

```python
import json
dphi = 1  # degree
print(json.dumps({"ThetaPhis": [[90.0, p] for p in range(0, 361, dphi)]}))
```

Both `"NSample"` and `"ThetaPhis"` can be specified simultaneously and the
results will be combined and duplicates removed.

## Output

Once a simulation is run, *Palace* generates a CSV file named `farfield-rE.csv`
in the folder specified by the
[`config["Problem"]["Output"]`](../config/reference.md#config-problem)
configuration.

The CSV contains a header line that describes the columns, and one row for each
``(\theta, \phi)`` pair (per excitation, for driven simulations with multiple
port excitations). The columns are:

  - `f (GHz)` : Frequency (driven). For eigenmode simulations this is replaced
    by `m` (mode index) followed by `f_re (GHz)` and `f_im (GHz)`.
  - `exc` : Excitation index. Constant for single-excitation simulations; varies
    across rows in multi-port driven port sweeps so each row uniquely identifies
    a `(frequency, angle, excitation)` triple.
  - `theta (deg.)` : Polar angle in degrees
  - `phi (deg.)` : Azimuthal angle in degrees
  - `r*Re{E_x} (V)`, `r*Im{E_x} (V)` : Real and imaginary parts of ``r E_x`` component
  - `r*Re{E_y} (V)`, `r*Im{E_y} (V)` : Real and imaginary parts of ``r E_y`` component
  - `r*Re{E_z} (V)`, `r*Im{E_z} (V)` : Real and imaginary parts of ``r E_z`` component

All field values are in SI units.

To obtain the magnetic fields, you can assume that propagation occurs in free
space, so that

```math
r \mathbf{H}_p(\mathbf{r}_0) = \frac{\mathbf{r}_0 \times r \mathbf{E}_p(\mathbf{r}_0)}{Z_0}
```

with ``Z_0`` the impedance of free space. For another homogeneous exterior, use its
lossless-approximation impedance ``Z=\sqrt{\mu/\operatorname{Re}\epsilon}`` at the
solution frequency instead.

This type of output can be processed by several different packages and
languages. For instance, see the [antenna example](../examples/antenna.md) for
an example of a [Julia](https://julialang.org/) script that plots antenna
patterns.

## Radar cross section

For the excitations of a driven simulation with an incident plane wave
([`config["Domains"]["PlaneWave"]`](../config/reference.md#config-domains)),
the far field is the scattered field of the plane wave, and *Palace* also writes
its radar cross section

```math
\sigma(\theta, \phi) = 4 \pi \frac{|r \mathbf{E}_s(\mathbf{r}_0)|^2}{|E_0|^2}
```

where ``E_0`` is the amplitude of the incident electric field. The far field is
computed from the scattered field, which *Palace* reconstructs everywhere, so the
far-field surface may lie anywhere in the background material around the scatterer.
See [Plane Wave Excitation and Radar Cross Section](planewave.md) for the setup and
the [coated sphere example](../examples/rcs_coated_sphere.md). The radar cross section is
not written on periodic cells, where the scattered field of the infinite structure is a
set of Floquet orders.

`farfield-rcs.csv` has the rows of `farfield-rE.csv` (when `"ThetaPhis"` or `"NSample"`
give any direction) for the excitations with a plane wave, with the columns:

  - `f (GHz)`, `exc`, `theta (deg.)`, `phi (deg.)` : As in `farfield-rE.csv`
  - `sigma (m²)` : Bistatic radar cross section, ``\sigma = \sigma_\theta + \sigma_\phi``
  - `sigma_theta (m²)`, `sigma_phi (m²)` : Contributions of the ``\hat{\theta}`` and
    ``\hat{\phi}`` components of the far field

`rcs-monostatic.csv` has one row per frequency, with the radar cross section in
the backscattering direction ``-\hat{\mathbf{k}}`` of each excitation with a plane wave (added
automatically to the far-field directions, also without `"ThetaPhis"`):

  - `sigma[i] (m²)` : Monostatic radar cross section of excitation `i`
  - `sigma_co[i] (m²)`, `sigma_cross[i] (m²)` : Contributions of the far field
    components along the incident polarization ``\hat{\mathbf{p}}`` and along
    ``\hat{\mathbf{k}} \times \hat{\mathbf{p}}``

The excitation suffix `[i]` is omitted for a single excitation. In decibels
relative to one square meter, ``\sigma_\mathrm{dBsm} = 10 \log_{10}(\sigma / 1\,\mathrm{m}^2)``.
