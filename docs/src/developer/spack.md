```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Working with Spack

[Spack](https://spack.io/) is a multi-platform package manager designed to
handle the complexity of building scientific software with multiple versions,
configurations, and dependencies. While Spack is commonly used to install
*Palace* as an end user would, it's also a powerful tool for active development.
One of the main reasons you might consider doing so is that Spack makes
co-development of multiple packages straightforward, e.g., allowing you to point
to local copies of both *Palace* and MFEM simultaneously. This guide walks you
through both using Spack to develop *Palace* itself and working on *Palace*'s
Spack package recipe.

The macOS section below includes a complete setup. The remaining sections
assume you already have Spack installed and understand the basics of how it
works. If you're completely new to Spack, start with the [official
tutorials](https://spack-tutorial.readthedocs.io/en/latest/index.html) to learn
about specs, variants, and environments.

## Developing Palace with Spack Environments

The recommended approach for developing *Palace* with Spack is to use Spack
environments. An environment is essentially a self-contained workspace defined
by a `spack.yaml` file that specifies exactly what you want to build and how you
want to build it. This keeps your development setup isolated and reproducible.

To get started, create a dedicated directory for your environment. You might
call it something like `palace_spack` or `palace_dev`. Inside this directory,
create a `spack.yaml` file with the following content:

```yaml
spack:
  specs:
  - palace@develop
  develop:
    palace:
      spec: palace@=develop
      path: ~/repos/palace
```

The `path` field should point to wherever you've cloned the *Palace* repository
on your system. The `specs` section defines what you want to install, and you
can customize this with variants. Spack's variant system is quite flexible, so
you can enable or disable features as needed for your development work. To also
build the unit tests, concretize and install with `--test root`, which builds
MFEM with exceptions, as the tests need.

Before running the installation, it's sometimes worth taking advantage of
packages that are already installed on your system. Spack calls these "external
packages," and finding them can significantly speed up your build times. You can
scan for them by running:

```sh
spack -e palace_spack external find --all
```

This command will modify your `spack.yaml` file to include references to system
packages like compilers, MPI implementations, and common libraries. Spack will
then use these instead of building them from scratch, which can save hours on
the first build.

!!! note "Risks of using externals"

    While using external packages can save hours of compilation time, Spack
    does not always handle them correctly, and incompatibilities are possible.
    If you find issues, you can try removing the external packages and letting
    Spack compile everything.

Now you're ready to install *Palace* by running:

```sh
spack -e palace_spack install 
```

Be prepared for this first installation to take some time, potentially a few
hours depending on your system and what needs to be built. Spack is building not
just *Palace* but all of its dependencies from source. Spack caches everything
it builds, so subsequent installations will be much faster. Even if you change
variants or make other modifications to your environment, Spack is smart enough
to only rebuild what's actually affected by your changes.

!!! note "Failing installation?"

    The commands above install *Palace* using the public version of
    `spack-packages` (the recipes used to describe how packages need to be
    compiled). It is often the case that the public version lags behind the
    development version, leading to compilation failures. If that is the case,
    follow the instructions in [Developing Palace's Package
    Recipe](#Developing-Palace's-Package-Recipe) to install *Palace* with the
    local recipe.

Once the installation completes, you can activate the environment and load
*Palace* into your shell:

```sh
spack env activate palace_spack
spack load palace
```

After this, the `palace` command will be available in your terminal. Whenever
you make changes to the *Palace* source code, you can rebuild by simply running
`spack install` again from within the environment. Spack will detect what's
changed and recompile only what's necessary.

The beauty of this development mode is that it extends to other packages as
well. If you need to modify MFEM alongside *Palace*, you can add another entry
to the `develop` section of your `spack.yaml` pointing to your local MFEM
checkout. Spack will then manage both packages in development mode, rebuilding
each as needed when you make changes.

## Developing Palace with Spack on macOS

Using Spack on macOS requires some attention as several of the packages macOS
come with cannot be used to compile Palace. In this section, we present a recipe
to get a working configuration.

!!! warning "Pre-existing Spack configuration"

    In the following, we use Spack enviroments to fully capture the configuration
    needed to identify a Spack set up. Spack normally merges an environment with
    configuration from `~/.spack` and `/etc/spack`. Do not use this setup with
    global Spack configuration: existing compiler, provider, package, or repository
    settings can conflict with the environment or change its concretization.
    Either remove those configuration files or, as shown above, export
    `SPACK_DISABLE_LOCAL_CONFIG=true` before running any `spack` command. Keep
    it exported in every shell used with this environment.

Assuming you have [Homebrew](https://brew.sh/) and the Xcode command-line tools,
install `Spack`:

```sh
git clone -c feature.manyFiles=true https://github.com/spack/spack.git
cd spack
git checkout releases/v1.2
source share/spack/setup-env.sh
export SPACK_DISABLE_LOCAL_CONFIG=true
```

Copy the macOS environment used by CI into a development directory:

```sh
mkdir -p ~/spack-environments/palace
cp ~/repos/palace/docs/src/developer/spack/spack.yaml \
  ~/spack-environments/palace/spack.yaml
cd ~/spack-environments/palace
```

The checked-in [`spack.yaml`](spack/spack.yaml) is included below:

```@eval
import Markdown
path = joinpath("spack", "spack.yaml")
Markdown.parse("```yaml\n$(read(path, String))\n```")
```

Run the checked-in [`setup-macos.sh`](spack/setup-macos.sh) script from the
environment directory. It installs or upgrades the Homebrew compiler and build
tools, then registers them with Spack:

```@eval
import Markdown
path = joinpath("spack", "setup-macos.sh")
Markdown.parse("```bash\n$(read(path, String))\n```")
```

```sh
~/repos/palace/docs/src/developer/spack/setup-macos.sh
spack -e . develop --path=~/repos/palace palace@develop
```

!!! note "Using Palace's local package recipe"

    The commands above use the public `builtin.palace` recipe. To use the recipe
    from your *Palace* checkout instead, register the local repository within the
    environment and select `local.palace` explicitly:

    ```sh
    spack -e . repo add --scope="env:$(pwd)" ~/repos/palace/spack_repo/local
    spack -e . develop --path=~/repos/palace local.palace@develop
    ```

    The environment scope keeps the repository registration out of your global
    Spack configuration.

The script discovers the concrete Homebrew versions and adds them to your copy
of `spack.yaml`. It is safe to re-run: `brew install` leaves current packages
alone and upgrades outdated ones. GNU Make and GNU sed remain Spack-built
because Homebrew installs them as `gmake` and `gsed`, while Spack expects `make`
and `sed`.

Concretize and install the environment, then load *Palace*:

```sh
spack -e . concretize -f
spack -e . install
spack env activate .
spack load palace
```

!!! note "Building the Enzyme-backed tests"

    The optional `+enzyme` variant requires upstream LLVM instead of the
    default GCC C/C++ toolchain:

    ```sh
    brew install llvm@19
    spack -e . compiler find "$(brew --prefix llvm@19)/bin"
    ```

    Add `+enzyme` to the Palace spec, require `llvm@19` for `c` and `cxx`, and
    keep `gcc` for `fortran`. Then build with:

    ```sh
    spack -e . concretize -f --test root
    spack -e . install --test root
    ```

## Developing Palace's Package Recipe

Beyond developing *Palace* itself, you might need to work on *Palace*'s Spack
package recipe (the `package.py` file that tells Spack how to build *Palace*).
This is particularly relevant if you're adding new dependencies, changing build
options, or preparing a new release.

The first step is to add *Palace*'s Spack repository to your Spack
configuration. Assuming your *Palace* checkout is in `~/repos/palace`, you would
run:

```sh
spack repo add ~/repos/palace/spack_repo/local
```

You should see a confirmation message like `==> Added repo with namespace 'local'.` The namespace `local` is significant because it allows you to
distinguish between your development version of the package and the official one
in Spack's built-in repository. When you refer to `local.palace`, you're
explicitly using the recipe from your personal repository, while
`builtin.palace` refers to the official recipe that ships with Spack.

To verify that everything is working, try making a small change to the package
file. For example, you could edit `spack_repo/local/packages/palace/package.py`
and change the docstring to all capital letters. Then run:

```sh
spack info local.palace | head -n 4
```

You should see your modified docstring. Compare this with the output of `spack info builtin.palace | head -n 4` to see the difference between your local
version and the official one.

A shortcut to end the `package.py` is calling `spack edit local.palace`, which
will open the file with your `$EDITOR`.

One important detail is that the `local` repository takes priority over
`builtin`. This means that if you just run `spack info palace` without a prefix,
Spack will use your local version. While this is convenient, we'll continue
using the explicit `local.` prefix in examples for clarity.

#### Dependencies Patched by Palace

There's currently a known issue in Spack that affects packages that patch their
dependencies when they come from non-builtin repositories (see the [bug
report](https://github.com/spack/spack/issues/51505)): Spack looks for the
patched dependency in the same repository, and fails when it is not there.
*Palace* patches MFEM, so the local repository also contains an MFEM package.
It derives from the built-in recipe and adds nothing, so it needs no
maintenance:

```python
from spack_repo.builtin.packages.mfem.package import Mfem as BuiltinMfem

from spack.package import *


class Mfem(BuiltinMfem):
    """MFEM, in this repository so that Palace can apply its patches to it."""
```

When you add a patch to another dependency of *Palace*, add a package like this
one for that dependency as well. You can check that Spack finds it with

```sh
spack info local.mfem | head -n 4
```

#### Where to Put a Patch

Does *Palace* work without the patch, with the dependency versions of `spack-packages`?

  - **No**: it does not build, crashes, or gives wrong results. Put the patch in the recipe,
    `spack_repo/local/packages/palace/package.py`.
  - **Yes**: the patch makes it faster, for example. Put the patch in the package of the
    dependency in `spack_repo/optional`.

The recipe is also the one of `spack-packages`, where its patches change the dependency
for every other package in the environment, so it has to carry as few as possible. In both
cases, add the patch to the superbuild too (`cmake/External*.cmake`).

The `build-test-x64-gcc-recipe` job of the `Spack` workflow builds and tests *Palace*
without the optional patches. If it fails with your change and the other jobs pass, *Palace*
needs a patch that is in `spack_repo/optional`: move it to the recipe.

#### Optional Patches of the Dependencies

The other CI jobs and the containers use the optional patches. To use them in your
environment, list `spack_repo/optional` in `spack.yaml`, before the local repository so
that it takes precedence:

```yaml
spack:
  specs:
    - local.palace@develop
  repos:
    - ~/repos/palace/spack_repo/optional
    - ~/repos/palace/spack_repo/local
```

Spack sorts the patches of a dependency by the name of the package that declares them. The
patches of `hypre`, `libxsmm` and `mfem` in `spack_repo/optional` apply before those of the
recipe, and the ones of `strumpack` and `superlu_dist` after them.

#### Dependency Versions

The Spack CI jobs build the dependency versions of the superbuild, in
`cmake/ExternalGitTags.cmake`, without requiring them in the recipe: they come
from the `spack-packages` commit that CI pins, and from the patches in
`spack_repo/patches`, which add the versions that `spack-packages` lacks. After
they concretize, the jobs check that every dependency has the version of the
superbuild (`scripts/check-spack-versions` lists the differences that it
allows), so a change of the pin or of a tag of the superbuild has to update the
other side as well. To check an environment locally:

```sh
spack -e . concretize -f --test root
scripts/check-spack-versions spack.lock
```

## Iterating on Package Changes

With your local repository configured, you can now iterate on *Palace*'s
`package.py` file. After making changes, you can test them by installing
*Palace* again. You can also use `spack spec local.palace@develop` to see how
Spack would resolve dependencies without actually building anything, which is
useful for catching errors early.

### Working with source code patches

*Palace* requires some patches in some of the dependencies (primarily MFEM).
See [Where to Put a Patch](@ref "Where to Put a Patch") to add one. Spack handles
the patches, but there are a few common pitfalls.

First, patches are evaluated at concretization. This is because patches are
embedded in the hash, which is computed at concretization. If you are iterating
on patches, make sure to re-concretize your environment.

Second, *Palace* depends on a specific commit of MFEM (defined in the
`package.py` or in the `ExternalGitTags.cmake`). `spack develop mfem` does not
respect this commit restriction. In most cases, this means that you have to
manually git checkout the specific hash for mfem in the mfem folder so that
patches apply cleanly.

### Working with patches for `package.py` files

When working with Spack, it sometimes happens that we find problems in upstream
`package.py` files. When this happens, we open pull requests to
[`spack-packages`](https://github.com/spack/spack-packages) to fix the issue.
However, having those pull requests merged can take weeks. To ensure that our
continuous integration works, we manually apply those PR as part setting Spack
up in our runners (the `setup-runner` workflow).

If you are working with Spack and *Palace* locally, you might need to apply the
same patches. To apply a patch in `spack_repo/patches`:

```bash
cd $(spack location --repo builtin)
git apply /path/to/palace/spack_repo/patches/prNUM.diff
```

Note that if you do so, your `builtin` repository will no longer
be clean and you will not be able to update `spack-packages` as easily.

Instead, if you some patches applied and need to upgrade the recipes, the
easiest way is probably to remove all the patches and re-apply the ones you need:

```bash
cd $(spack location --repo builtin)
git fetch
git reset --hard origin/develop
# Apply relevant patches
```

It is often the case that patches are required for uncommon build
configurations, so you might not need all of them.
