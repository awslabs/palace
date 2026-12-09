# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

#=
# MMS documentation plot generator

Regenerate the method-of-manufactured-solutions (MMS) convergence figures from the
committed verification data:

```bash
julia --project=examples docs/generate_mms_plots.jl
```

Run `make docs-mms-data BUILD_DIR=<build-dir>` first to refresh the numerical data from the
Palace unit-test executable, or `make docs-mms-refresh BUILD_DIR=<build-dir>` to regenerate
both data and figures.

By default every problem (electrostatic, magnetostatic, driven) is plotted. Use
`--problem <name>` (repeatable) to select some of them, `--data-dir <dir>` to read the
`<problem>_mms.csv` files from another directory, and `--out-dir <dir>` to write the SVGs
somewhere other than `docs/src/assets/verification`.
=#

using CSV
using CairoMakie
using DataFrames

const DOCS_DIR = @__DIR__
const PROBLEM_NAMES = ["electrostatic", "magnetostatic", "driven"]

default_data_dir() = joinpath(DOCS_DIR, "src", "assets", "verification")
default_outdir() = joinpath(DOCS_DIR, "src", "assets", "verification")
data_filename(problem) = "$(problem)_mms.csv"

const ORDER_COLORS = Dict(1 => "#2166ac", 2 => "#d6604d", 3 => "#1b7837")
const CURVED_COLOR = "#6a3d9a"
const HEX_COLOR = "#b2182b"
const TET_COLOR = "#006837"

function mms_theme()
    return Theme(
        fontsize=18,
        Axis=(
            xgridcolor=(:black, 0.12),
            ygridcolor=(:black, 0.12),
            rightspinevisible=false,
            topspinevisible=false,
            xminorticksvisible=true,
            yminorticksvisible=true,
            xticklabelsize=17,
            yticklabelsize=17,
            xlabelsize=19,
            ylabelsize=19,
            titlesize=21
        ),
        Legend=(framevisible=false, labelsize=16, patchsize=(25, 20), rowgap=3)
    )
end

expected_power(order, field) = field == :potential ? order + 1 : order

function reference_error(dofs, error, order, field)
    power = expected_power(order, field)
    return error[1] .* (dofs ./ dofs[1]) .^ (-power / 3)
end

function make_axis(fig, col, title, ylims)
    ax = Axis(
        fig[1, col];
        title,
        xlabel="Global H1 degrees of freedom",
        ylabel="Absolute L2 error",
        xscale=log10,
        yscale=log10
    )
    xlims!(ax, 90, 1.6e5)
    ylims!(ax, ylims...)
    return ax
end

function plot_series!(ax, dofs, error; color, marker, label=nothing)
    scatterlines!(
        ax,
        dofs,
        error;
        color,
        marker,
        markersize=12,
        strokecolor=:white,
        strokewidth=1,
        linewidth=2.5,
        label
    )
    return
end

function plot_reference!(ax, dofs, error, order, field, color)
    lines!(
        ax,
        dofs,
        reference_error(dofs, error, order, field);
        color,
        linestyle=:dot,
        linewidth=2
    )
    return
end

function plot_affine_inset!(fig, col, affine, field)
    points = [
        (x, element, color, marker) for (x, element, color, marker) in
        ((1, "hexahedron", HEX_COLOR, :rect), (2, "tetrahedron", TET_COLOR, :utriangle))
    ]
    # Exactness errors only have to stay below the test bound, so a refresh can move them.
    # Clamp an exact zero, which a log axis cannot show, to the double-precision rounding
    # level, and widen the default decades (1e-14 to 1e-13 for V, 1e-13 to 1e-12 for E)
    # only when an error falls outside them, so that the marker is never clipped.
    errors = map(points) do (_, element, _, _)
        row = only(eachrow(filter(row -> row.element == element, affine)))
        error = field == :potential ? row.potential_l2_error : row.electric_l2_error
        return max(error, eps(Float64))
    end
    lo, hi = field == :potential ? (-14, -13) : (-13, -12)
    lo = min(lo, floor(Int, log10(minimum(errors))))
    hi = max(hi, ceil(Int, log10(maximum(errors))))
    yticks = (exp10.(lo:hi), ["1e$d" for d = lo:hi])
    inset = Axis(
        fig[1, col];
        width=Relative(0.30),
        height=Relative(0.28),
        halign=0.97,
        valign=0.96,
        tellwidth=false,
        tellheight=false,
        title="affine p = 2",
        titlesize=12,
        xgridvisible=false,
        ygridcolor=(:black, 0.10),
        xticks=([1, 2], ["hex", "tet"]),
        xticklabelsize=11,
        yticks,
        yticklabelsize=10,
        xminorticksvisible=false,
        yminorticksvisible=false,
        rightspinevisible=true,
        topspinevisible=true,
        backgroundcolor=(:white, 0.94),
        yscale=log10
    )

    for ((x, _, color, marker), error) in zip(points, errors)
        scatter!(inset, [x], [error]; color, marker, markersize=11)
    end

    xlims!(inset, 0.5, 2.5)
    ylims!(inset, exp10(lo), exp10(hi))
    translate!(inset.blockscene, 0, 0, 100)
    return inset
end

function plot_convergence(data, outdir)
    smooth = filter(row -> row.dataset == "cartesian-smooth", data)
    curved = sort(filter(row -> row.dataset == "curved-polynomial", data), :primary_dofs)
    affine = filter(row -> row.dataset == "affine-polynomial", data)
    fig = Figure(size=(1150, 520), figure_padding=(8, 18, 8, 8))
    ax_v = make_axis(fig, 1, "(a) Potential V", (1e-6, 1.0))
    ax_e = make_axis(fig, 2, "(b) Electric field E = -grad V", (1e-4, 10.0))

    for order = 1:3
        rows = sort(filter(row -> row.order == order, smooth), :primary_dofs)
        dofs = Float64.(rows.primary_dofs)
        potential = Float64.(rows.potential_l2_error)
        electric = Float64.(rows.electric_l2_error)
        color = ORDER_COLORS[order]

        plot_series!(
            ax_v,
            dofs,
            potential;
            color,
            marker=:rect,
            label="smooth Cartesian, p = $order"
        )
        plot_reference!(ax_v, dofs, potential, order, :potential, color)
        plot_series!(ax_e, dofs, electric; color, marker=:rect)
        plot_reference!(ax_e, dofs, electric, order, :electric, color)
    end

    dofs = Float64.(curved.primary_dofs)
    potential = Float64.(curved.potential_l2_error)
    electric = Float64.(curved.electric_l2_error)
    plot_series!(
        ax_v,
        dofs,
        potential;
        color=CURVED_COLOR,
        marker=:diamond,
        label="curved cylinder, p = 2"
    )
    plot_reference!(ax_v, dofs, potential, 2, :potential, CURVED_COLOR)
    plot_series!(ax_e, dofs, electric; color=CURVED_COLOR, marker=:diamond)
    plot_reference!(ax_e, dofs, electric, 2, :electric, CURVED_COLOR)

    plot_affine_inset!(fig, 1, affine, :potential)
    plot_affine_inset!(fig, 2, affine, :electric)
    axislegend(ax_v; position=:lb)
    Label(
        fig[2, 1:2],
        "Dotted guides start at each coarsest point; expected slopes are " *
        "-(p+1)/3 for V and -p/3 for E.";
        fontsize=16,
        color=(:black, 0.62),
        padding=(0, 0, 0, 0)
    )
    colgap!(fig.layout, 35)
    rowsize!(fig.layout, 2, 30)

    save(joinpath(outdir, "electrostatic-mms-convergence.svg"), fig)
    return fig
end

# H(curl) figures. On Nédélec spaces of order p both the field and its curl converge as
# O(h^p) in L2 for smooth solutions, so every guide below has slope -p/3 against the global
# number of Nédélec unknowns (N_dof = O(h^-3) in three dimensions). Order is encoded by
# color as in the electrostatic figure, and the element type by marker and line style.

const ELEMENT_STYLES =
    (("hexahedron", "hex", :rect, :solid), ("tetrahedron", "tet", :utriangle, :dash))

function make_hcurl_axis(
    fig,
    row,
    col,
    title,
    ylabel;
    xlabel="Global Nédélec degrees of freedom",
    xmax=6e5
)
    ax = Axis(fig[row, col]; title, xlabel, ylabel, xscale=log10, yscale=log10)
    xlims!(ax, 200, xmax)
    return ax
end

function plot_hcurl_series!(ax, rows, column, order; marker, linestyle)
    rows = sort(rows, :primary_dofs)
    dofs = Float64.(rows.primary_dofs)
    error = Float64.(rows[!, column])
    color = ORDER_COLORS[order]
    scatterlines!(
        ax,
        dofs,
        error;
        color,
        marker,
        linestyle,
        markersize=11,
        strokecolor=:white,
        strokewidth=1,
        linewidth=2.2
    )
    lines!(
        ax,
        dofs,
        error[1] .* (dofs ./ dofs[1]) .^ (-order / 3);
        color=(color, 0.7),
        linestyle=:dot,
        linewidth=1.6
    )
    return
end

function plot_hcurl_sweeps!(ax, smooth, column)
    for order = 1:3, (element, _, marker, linestyle) in ELEMENT_STYLES
        rows = filter(row -> row.order == order && row.element == element, smooth)
        isempty(rows) || plot_hcurl_series!(ax, rows, column, order; marker, linestyle)
    end
    return
end

# Legend entries shared by the H(curl) figures: one per order (color) and one per element
# (marker and line style).
function hcurl_legend!(position)
    orders = [LineElement(color=ORDER_COLORS[order], linewidth=2.5) for order = 1:3]
    elements = [
        [
            MarkerElement(marker=marker, color=:gray30, markersize=11),
            LineElement(color=:gray30, linestyle=linestyle, linewidth=2)
        ] for (_, _, marker, linestyle) in ELEMENT_STYLES
    ]
    Legend(
        position,
        [orders, elements],
        [["p = $order" for order = 1:3], [label for (_, label, _, _) in ELEMENT_STYLES]],
        ["Order", "Element"];
        orientation=:horizontal,
        titleposition=:left,
        nbanks=1
    )
    return
end

# Magnetostatic: flux density error B = curl A on hexahedra and tetrahedra (the potential
# error of the singular problem is not plotted, since A is only determined up to a discrete
# gradient), with an inset showing the polynomial exactness checks.
function plot_magnetostatic(data, outdir)
    smooth = filter(row -> row.dataset == "cartesian-smooth", data)
    affine = filter(row -> row.dataset == "affine-polynomial", data)
    fig = Figure(size=(1150, 560), figure_padding=(8, 18, 8, 8))
    ylabel = "Absolute L2 error of B"
    for (col, (element, label, _, _)) in enumerate(ELEMENT_STYLES)
        elements = label == "hex" ? "hexahedra" : "tetrahedra"
        title = "($(('a', 'b')[col])) Flux density B = curl A, $elements"
        ax = make_hcurl_axis(fig, 1, col, title, ylabel)
        ylims!(ax, 5e-5, 3.0)
        plot_hcurl_sweeps!(
            ax,
            filter(row -> row.element == element, smooth),
            :flux_density_l2_error
        )

        row = only(eachrow(filter(row -> row.element == element, affine)))
        # The exactness errors only have to stay below the test bound (1e-10), so take the
        # inset range from the data: the decades just below and above the error, so that the
        # marker is never clipped after a refresh. Clamp an exact zero, which a log axis
        # cannot show, to the smallest double-precision rounding level.
        error = max(row.flux_density_l2_error, eps(Float64))
        decades = (floor(Int, log10(error)) - 1):ceil(Int, log10(error))
        inset = Axis(
            fig[1, col];
            width=Relative(0.27),
            height=Relative(0.26),
            halign=0.97,
            valign=0.96,
            tellwidth=false,
            tellheight=false,
            title="polynomial, p = $(row.order)",
            titlesize=12,
            xgridvisible=false,
            ygridcolor=(:black, 0.10),
            xticks=([1], [label]),
            xticklabelsize=11,
            yticks=(exp10.(decades), ["1e$d" for d in decades]),
            yticklabelsize=10,
            xminorticksvisible=false,
            yminorticksvisible=false,
            rightspinevisible=true,
            topspinevisible=true,
            backgroundcolor=(:white, 0.94),
            yscale=log10
        )
        color = label == "hex" ? HEX_COLOR : TET_COLOR
        marker = label == "hex" ? :rect : :utriangle
        scatter!(inset, [1], [error]; color, marker, markersize=11)
        xlims!(inset, 0.5, 1.5)
        ylims!(inset, exp10(first(decades)), exp10(last(decades)))
        translate!(inset.blockscene, 0, 0, 100)
    end
    hcurl_legend!(fig[2, 1:2])
    Label(
        fig[3, 1:2],
        "Dotted guides start at each coarsest point; the expected slope is -p/3.";
        fontsize=16,
        color=(:black, 0.62),
        padding=(0, 0, 0, 0)
    )
    colgap!(fig.layout, 35)
    rowsize!(fig.layout, 3, 24)

    save(joinpath(outdir, "magnetostatic-mms-convergence.svg"), fig)
    return fig
end

# Driven: field (top row) and curl (bottom row) errors of the four driven problems. The
# curl of the mass projection is reported but not asserted, which the column title notes.
const DRIVEN_PROBLEMS = (
    ("mass-cartesian-smooth", "Mass projection"),
    ("cartesian-smooth", "PEC problem"),
    ("neumann-cartesian-smooth", "Neumann face"),
    ("impedance-rlc-cartesian-smooth", "Impedance face (RLC)")
)

function plot_driven(data, outdir)
    fig = Figure(size=(1700, 860), figure_padding=(8, 18, 8, 8))
    for (col, (dataset, title)) in enumerate(DRIVEN_PROBLEMS)
        smooth = filter(row -> row.dataset == dataset, data)
        letter = 'a' + (col - 1)
        ax_e = make_hcurl_axis(
            fig,
            1,
            col,
            "($letter) $title",
            col == 1 ? "Absolute L2 error of E" : "";
            xlabel="",
            xmax=3e5
        )
        ylims!(ax_e, 3e-5, 1.0)
        plot_hcurl_sweeps!(ax_e, smooth, :electric_l2_error)

        curl_title =
            dataset == "mass-cartesian-smooth" ? "($(letter + 4)) curl E, reported only" :
            "($(letter + 4)) curl E"
        ax_c = make_hcurl_axis(
            fig,
            2,
            col,
            curl_title,
            col == 1 ? "Absolute L2 error of curl E" : "";
            xmax=3e5
        )
        ylims!(ax_c, 2e-4, 5.0)
        plot_hcurl_sweeps!(ax_c, smooth, :curl_l2_error)
        linkxaxes!(ax_e, ax_c)
        hidexdecorations!(ax_e; grid=false, minorgrid=false, ticks=false, minorticks=false)
    end
    hcurl_legend!(fig[3, 1:4])
    Label(
        fig[4, 1:4],
        "Dotted guides start at each coarsest point; the expected slope is -p/3 " *
        "for E and curl E.";
        fontsize=16,
        color=(:black, 0.62),
        padding=(0, 0, 0, 0)
    )
    colgap!(fig.layout, 28)
    rowsize!(fig.layout, 4, 24)

    save(joinpath(outdir, "driven-mms-convergence.svg"), fig)
    return fig
end

const PLOTTERS = Dict(
    "electrostatic" => plot_convergence,
    "magnetostatic" => plot_magnetostatic,
    "driven" => plot_driven
)

function main(;
    data_dir=default_data_dir(),
    outdir=default_outdir(),
    problems=PROBLEM_NAMES
)
    set_theme!(mms_theme())
    mkpath(outdir)
    for problem in problems
        haskey(PLOTTERS, problem) || error("Unknown MMS problem: $problem")
        data = CSV.read(joinpath(data_dir, data_filename(problem)), DataFrame)
        PLOTTERS[problem](data, outdir)
        println("Wrote $problem MMS convergence SVG to $outdir")
    end
    return outdir
end

if abspath(PROGRAM_FILE) == @__FILE__
    let data_dir = default_data_dir(), outdir = default_outdir(), problems = String[]
        args = copy(ARGS)
        while !isempty(args)
            arg = popfirst!(args)
            if arg == "--data-dir"
                data_dir = popfirst!(args)
            elseif arg == "--out-dir"
                outdir = popfirst!(args)
            elseif arg == "--problem"
                push!(problems, popfirst!(args))
            else
                error("Unknown argument: $arg")
            end
        end
        main(; data_dir, outdir, problems=isempty(problems) ? PROBLEM_NAMES : problems)
    end
end
