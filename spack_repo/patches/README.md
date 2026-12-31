<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->

# Spack Package Patches

This directory contains patches for upstream
[spack-packages](https://github.com/spack/spack-packages) required for Palace to
build correctly. These patches address upstream issues, apply urgent fixes
before PRs are merged, and ensure CI stability.

The patches of the sources of the dependencies are not here: the ones that Palace needs
are in its recipe (`spack_repo/local`), and the others in `spack_repo/optional`.

Generate patches using `git diff` with the `.diff` extension:

```bash
git diff > package-name-description.diff
```

Please remove outdated patches if you find any (e.g., when upstream PRs are
merged). To this end, we recommend including the PR number to the name of the
file, e.g., `pr2580.diff`.

Patches of Spack itself are in `spack/`, and are applied to the Spack of the
container build (`.github/actions/build-container/spack_env/PalaceDockerfile`).
