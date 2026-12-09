# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#=
# MMS documentation data generator

Run the serial analytic method-of-manufactured-solutions (MMS) tests of one or more
problems with structured reporting enabled, validate the records, and write the CSVs
consumed by `generate_mms_plots.jl`.

From the repository root:

```bash
julia --project=examples docs/generate_mms_data.jl \
  --test-exe build/palace-build/test/unit/palace-unit-tests
```

By default every problem (electrostatic, magnetostatic, driven) is regenerated. Use
`--problem <name>` (repeatable) to select some of them, and `--data-dir <dir>` to write
`<problem>_mms.csv` somewhere other than `docs/src/assets/verification` (the same flag
tells `generate_mms_plots.jl` where to read them).
=#

using CSV
using DataFrames

const DOCS_DIR = @__DIR__

# Leading columns shared by every MMS_DATA record (see ReportMmsData in
# test/unit/test-mms-common.hpp); each problem appends its own two error columns.
const COMMON_COLUMNS = [
    "dataset",
    "solution",
    "element",
    "order",
    "resolution_kind",
    "resolution",
    "h",
    "primary_dofs"
]

# Per-problem description of the reported data. `datasets` gives the expected number of
# rows of each dataset, in the order the CSV is sorted by, so that a change in the test
# sweeps is caught here rather than silently producing a different figure. `elements`
# fixes the element sort order within a dataset.
const PROBLEMS = Dict(
    "electrostatic" => (
        filter="[electrostatic][mms][analytic]",
        errors=["potential_l2_error", "electric_l2_error"],
        datasets=[
            "cartesian-smooth" => 9,
            "curved-polynomial" => 3,
            "affine-polynomial" => 2
        ],
        elements=["hexahedron", "curved-tetrahedron", "tetrahedron"]
    ),
    # The potential error of the singular curl-curl problem is defined only up to a discrete
    # gradient and is reported but not asserted; the flux density error is the verified one.
    "magnetostatic" => (
        filter="[magnetostatic][mms][analytic]",
        errors=["potential_l2_error", "flux_density_l2_error"],
        datasets=["cartesian-smooth" => 18, "affine-polynomial" => 2],
        elements=["hexahedron", "tetrahedron"]
    ),
    # Order 3 of the driven sweeps runs on N = 4, 8 only, hence 8 rows per element.
    "driven" => (
        filter="[driven][mms][analytic]",
        errors=["electric_l2_error", "curl_l2_error"],
        datasets=[
            "mass-cartesian-smooth" => 16,
            "cartesian-smooth" => 16,
            "neumann-cartesian-smooth" => 16,
            "impedance-rlc-cartesian-smooth" => 16,
            "mass-affine-polynomial" => 2,
            "affine-polynomial" => 2,
            "neumann-affine-polynomial" => 2,
            "impedance-r-affine-polynomial" => 2,
            "impedance-rl-affine-polynomial" => 2,
            "impedance-rc-affine-polynomial" => 2,
            "impedance-rlc-affine-polynomial" => 2,
            "impedance-rlc-omega0.8-affine-polynomial" => 2
        ],
        elements=["hexahedron", "tetrahedron"]
    )
)
const PROBLEM_NAMES = ["electrostatic", "magnetostatic", "driven"]

default_test_exe() =
    joinpath(DOCS_DIR, "..", "build", "palace-build", "test", "unit", "palace-unit-tests")
default_data_dir() = joinpath(DOCS_DIR, "src", "assets", "verification")
output_filename(problem) = "$(problem)_mms.csv"

function collect_data(test_exe, problem)
    spec = PROBLEMS[problem]
    columns = [COMMON_COLUMNS; spec.errors]
    expected_rows = sum(last, spec.datasets)

    # An explicit tag selector also reaches the [Long] cases, which a bare invocation of
    # palace-unit-tests skips.
    command =
        addenv(`$test_exe $(spec.filter) --skip-benchmarks`, "PALACE_MMS_REPORT" => "1")
    output = read(pipeline(command, stderr=stderr), String)
    records = [
        line[(length("MMS_DATA,") + 1):end] for
        line in eachline(IOBuffer(output)) if startswith(line, "MMS_DATA,")
    ]
    length(records) == expected_rows ||
        error("Expected $expected_rows $problem MMS data rows, found $(length(records))")

    csv = join([join(columns, ","); records], "\n")
    data = CSV.read(IOBuffer(csv), DataFrame)
    names(data) == columns || error("Unexpected $problem MMS data columns")
    for (dataset, count_expected) in spec.datasets
        count(==(dataset), data.dataset) == count_expected ||
            error("Expected $count_expected $problem rows of dataset $dataset")
    end
    all(in(spec.elements), data.element) || error("Unexpected $problem MMS element")
    all(data.primary_dofs .> 0) || error("All DoF counts must be positive")
    # Every error must be finite. The convergence rows must also be positive (they are
    # plotted on log axes and differenced into rates), while an exactness check may
    # legitimately reproduce the polynomial to exactly zero.
    exact = endswith.(data.dataset, "affine-polynomial")
    for column in spec.errors
        values = data[!, column]
        all(isfinite, values) || error("All values of $column must be finite")
        all(values[exact] .>= 0) || error("Exactness values of $column must be nonnegative")
        all(values[.!exact] .> 0) || error("Convergence values of $column must be positive")
    end

    datasets = first.(spec.datasets)
    data.dataset_order = [findfirst(==(value), datasets) for value in data.dataset]
    data.element_order = [findfirst(==(value), spec.elements) for value in data.element]
    sort!(data, [:dataset_order, :order, :resolution, :element_order])
    select!(data, Not([:dataset_order, :element_order]))
    return data
end

function main(;
    test_exe=default_test_exe(),
    data_dir=default_data_dir(),
    problems=PROBLEM_NAMES
)
    isfile(test_exe) || error("Unit-test executable not found: $test_exe")
    mkpath(data_dir)
    paths = String[]
    for problem in problems
        haskey(PROBLEMS, problem) || error("Unknown MMS problem: $problem")
        data = collect_data(test_exe, problem)
        path = joinpath(data_dir, output_filename(problem))
        CSV.write(path, data)
        println("Wrote $problem MMS verification data to $path")
        push!(paths, path)
    end
    return paths
end

if abspath(PROGRAM_FILE) == @__FILE__
    let test_exe = default_test_exe(), data_dir = default_data_dir(), problems = String[]
        args = copy(ARGS)
        while !isempty(args)
            arg = popfirst!(args)
            if arg == "--test-exe"
                test_exe = popfirst!(args)
            elseif arg == "--data-dir"
                data_dir = popfirst!(args)
            elseif arg == "--problem"
                push!(problems, popfirst!(args))
            else
                error("Unknown argument: $arg")
            end
        end
        main(; test_exe, data_dir, problems=isempty(problems) ? PROBLEM_NAMES : problems)
    end
end
