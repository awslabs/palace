#!/bin/bash

# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Usage: apply.sh DIR PATCH_DIR
#
# Apply the patches PATCH_DIR/*.diff to the git repository that contains DIR, for example
# spack_repo/patches to "$(spack location --repo builtin)". A patch that is already applied
# is skipped, and a patch that does not apply is an error.

set -eu -o pipefail
shopt -s nullglob

if [[ $# -ne 2 || -z $1 || -z $2 ]]; then
    echo "Usage: $0 DIR PATCH_DIR" >&2
    exit 2
fi
# git apply takes the paths of a patch from the top of the repository, but only patches the
# files under its working directory.
repo=$(git -C "$1" rev-parse --show-toplevel)
patch_dir=$(cd "$2" && pwd)

for patch in "$patch_dir"/*.diff; do
    if error=$(git -C "$repo" apply --check "$patch" 2>&1); then
        echo "Applying $patch"
        git -C "$repo" apply "$patch"
    elif git -C "$repo" apply --check --reverse "$patch" 2>/dev/null; then
        echo "Already applied: $patch"
    else
        echo "Error: $patch does not apply to $repo:" >&2
        echo "$error" >&2
        exit 1
    fi
done
