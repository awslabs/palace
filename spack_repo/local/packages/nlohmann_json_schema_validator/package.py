# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

from spack_repo.builtin.packages.nlohmann_json_schema_validator.package import (
    NlohmannJsonSchemaValidator as BuiltinNlohmannJsonSchemaValidator,
)

from spack.package import *


class NlohmannJsonSchemaValidator(BuiltinNlohmannJsonSchemaValidator):
    """json-schema-validator, in this repository so that Palace can build the version of the
    superbuild, which spack-packages does not have yet."""

    version("2.4.1", sha256="0c8bf7ba59bd50e312d82da4bab1d49cf3e2211cfbd659472f9c90505d2a4e4c")
