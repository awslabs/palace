# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

CLANG_FORMAT ?= clang-format
JULIA ?= julia

.PHONY: format format-cpp format-jl docs docs-mms-data docs-mms-plots docs-mms-refresh \
	docs-generate-config docs-generate-schema-compatibility tests

# Style/format
format: format-cpp format-jl

format-cpp:
	./scripts/format-source -cpp --clang-format $(CLANG_FORMAT)

format-jl:
	./scripts/format-source -jl --julia $(JULIA)

# Documentation
docs:
	$(RM) -r docs/build
	$(JULIA) --project=docs -e 'using Pkg; Pkg.instantiate()'
	$(JULIA) --project=docs --color=yes docs/make.jl

# MMS verification snapshot. MMS_PROBLEMS selects a subset, e.g.
# `make docs-mms-refresh BUILD_DIR=build MMS_PROBLEMS="magnetostatic driven"`.
MMS_PROBLEMS ?= electrostatic magnetostatic driven
MMS_PROBLEM_ARGS = $(foreach problem,$(MMS_PROBLEMS),--problem $(problem))

docs-mms-data:
	$(JULIA) --project=examples docs/generate_mms_data.jl \
	  --test-exe "$(BUILD_DIR)/palace-build/test/unit/palace-unit-tests" \
	  --data-dir "$(abspath docs/src/assets/verification)" $(MMS_PROBLEM_ARGS)

docs-mms-plots:
	$(JULIA) --project=examples docs/generate_mms_plots.jl $(MMS_PROBLEM_ARGS)

docs-mms-refresh: docs-mms-data
	$(MAKE) docs-mms-plots

docs-generate-config:
	$(JULIA) --project=docs --color=yes docs/generate_config_docs.jl

docs-generate-schema-compatibility:
	$(JULIA) --project=docs --color=yes docs/generate_schema_compatibility.jl

# Tests
#
# Runs the [Regression] cases against an existing CMake build tree.
# Override BUILD_DIR if your build lives elsewhere; PALACE_TESTS_NUMPROC
# (default 2, set in test/unit/CMakeLists.txt) controls per-case rank count.
BUILD_DIR ?= build
tests:
	cd $(BUILD_DIR)/palace-build/test/unit && ctest -L "^regression$$" --output-on-failure
