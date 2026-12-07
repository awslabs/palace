```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Overview

Some examples of using *Palace*, including configuration and mesh files, can be found in
the [`examples/`](https://github.com/awslabs/palace/blob/main/examples) directory of the
source code. The following sections provide complete tutorials for each of the available
example applications.

The regression testing suite keeps its own fixture namespace and reference data under
[`test/data/regression/`](https://github.com/awslabs/palace/blob/main/test/data/regression/).
Shared example inputs may be symlinked there in the source tree to avoid duplication, but
installed test data is self-contained and does not depend on source-tree examples.

## Contents

  - [Capacitance Matrix for Two Spheres](spheres.md)
  - [Inductance Matrix for a Pair of Concentric Rings](rings.md)
  - [Dipole Antenna and Radiation Fields](antenna.md)
  - [Microstrip Patch Antenna](patch_antenna.md)
  - [Radar Cross Section of a Coated Sphere](rcs_coated_sphere.md)
  - [Eigenmodes of a Cylinder](cylinder.md)
  - [Signal Propagation in a Coaxial Cable](coaxial.md)
  - [Crosstalk Between Coplanar Waveguides](cpw.md)
  - [Dispersive Microstrip](microstrip.md)
  - [2D Coplanar Waveguide Mode Analysis](cpw2d.md)
  - [Picosecond Pulses on a Superconducting Line](superconducting_line.md)
  - [Floquet Ports for a Dielectric Grating](dielectric_grating.md)
  - [Flux Trapping Analysis](circular_hole.md)
