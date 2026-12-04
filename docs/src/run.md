```@raw html
<!---
Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
SPDX-License-Identifier: Apache-2.0
--->
```

# Running *Palace*

Once installed into a directory `<INSTALL_DIR>`, a parallel simulation using *Palace* can
be started with the following command:

```bash
<INSTALL_DIR>/bin/palace -np <NUM_PROCS> config.json
```

where

  - The installed [`palace`](https://github.com/awslabs/palace/blob/main/scripts/palace)
    script wraps a call to the desired MPI launcher (`mpirun` by default).
  - `<NUM_PROCS>` is the number of MPI processes to use for the simulation.
  - `config.json` is the JSON format configuration file used to specify the simulation
    parameters. The structure of this configuration file is outlined in detail in the
    section [Configuration File](config/config.md).

A full list of available script options is available using the `-h` or `--help` flag.

During the course of a simulation, the solver will write a number of useful statistics and
logging information to standard output. It is often helpful to save this information to a
file, for example with:

```bash
<INSTALL_DIR>/bin/palace ... | tee log.out
```

Of course, the interested user can explicitly run the *Palace* binary in parallel,
supplying options directly to their MPI launcher of choice, as:

```bash
<MPI_RUN> [OPTIONS] <INSTALL_DIR>/bin/palace-<ARCH>.bin config.json
```

where `<MPI_RUN>` is the MPI launcher command, `[OPTIONS]` is a list of command line options
passed to the MPI launcher, and `<ARCH>` is the machine architecture (`x86_64` or
`arm64`).

## Environment variables

The following environment variables, set for all MPI processes, adjust how *Palace* and its
sparse direct solver STRUMPACK run. The defaults suit most simulations, and the variables
are meant for troubleshooting and performance tuning: apart from the STRUMPACK settings
marked below, which change the factorization or its accuracy, they do not change the
results.

The STRUMPACK variables below exist only when STRUMPACK is built with the patches of
*Palace*, which the CMake superbuild and the Spack package of `palace@develop` apply.

  - `STRUMPACK_SI_MAX_COND` (changes the accuracy): the selective inversion is chosen by
    [`config["Solver"]["Linear"]["STRUMPACKSelectiveInversion"]`](config/reference.md#config-solver-linear-strumpackselectiveinversion),
    on by default for eigenmode, boundary mode and transient simulations and off for driven,
    electrostatic and magnetostatic ones, and has no effect with `"STRUMPACK-MP"`. With it,
    the solve phase replaces the triangular solves of a distributed separator block by a
    product with its explicit inverse only if the 1-norm condition number κ of the block,
    computed with the inverse, is at most this value, since a solve with the inverse is
    accurate to about u κ, with u the unit round-off; the processes of each front take the
    same decision. Default `9.0e10` (u κ ≤ `1e-5` in double precision). Lower values keep
    more triangular solves, which are slower; higher values invert more blocks, which can
    make the sparse direct solves of ill-conditioned matrices less accurate and increase the
    iterations of the Krylov solver they precondition. Any value below `1` skips the
    inversion entirely, so that `STRUMPACK_SI_MAX_COND=0` costs the same as
    `"STRUMPACKSelectiveInversion": false`.
  - `STRUMPACK_SI_VERBOSE`: a positive value prints, after each factorization, how many
    distributed fronts were inverted, the distribution of their condition numbers by decade,
    and up to 12 of the blocks kept with triangular solves. Off by default.

## Singularity/Apptainer

Assuming *Palace* was built using Singularity/Apptainer to `palace.sif`, running:

```bash
singularity run palace.sif <ARGS...>
```

corresponds to running a *Palace* simulation with command line arguments `<ARGS...>` using:

```bash
<INSTALL_DIR>/bin/palace <ARGS...>
```

as described above.
