# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# THE MESH WORKER of the device-cut builder (design note P10b+c 4.1, 4.6-4.7; ported from
# the builders' tools/v3/worker.jl): ONE Julia process meshes many attempts. Jobs on stdin,
# one a line: "DIR TAG RADIAL TANGENTIAL LC_FINE LC_FAR VCZ_RATIO B11 [VZ [CW [LAW [LADDER]]]]"
# (devcut.mesh writes every number in full precision; the values PARSED here are the ones recorded; B11 = 0 | 1: P10c's
# rule B11, the window mesher's keyword gap_stations, off | on; VZ = 0 | 1, absent = 0: P10b-3
# rule VERTEX-ZONE, the thick leg reads DIR/pset-*.vz.json (devcut.vzone) in place of
# DIR/pset-*.json; the thin leg never; CW = 0 | 1, absent = 0, only after VZ: P10b-3 rule
# CAPPED-CELL-WIDTH, the thick leg's keyword capped_cell_width; LAW = today | nested, absent =
# today, only after CW: ruling NL-R7's row law, the window mesher's keyword row_law; LADDER = the
# vertex ladder's r in um, absent = NaN (the radial row), only after LAW: the ladder held at the
# base level, the keyword vertex_ladder_um; GAP = the 13th (below); ZMAX = the 14th, absent = NaN, only after
# GAP (NaN = none): ruling P10BC-R85 (2)'s wall bound in um, the window mesher's keyword z_interval_max_um; CAP = the
# 15th, absent = NaN, only after ZMAX: ruling P10BC-R100's cap ladder, the region's plan size max in um, the window
# mesher's keyword region_size_max_um, the thick leg only; WALL_END = the 16th, absent = NaN, only after CAP: rulings
# BF-R11, R14's wall-end bound in um (the builder's retry), the window mesher's keyword wall_end_extent_um, the thick
# leg only). For each job:
#   thick: the repository's window mesher (cpw3d_surface/window_validation) with the thick
#          options of record (graded sweep, alpha 1, beta 3, mirrored step-face z grading,
#          vertex-column grading, rule F3's vertex-column z ratio from the job line). A
#          TWO-PLANE cut (DIR/pset-plane-L1.json exists) is meshed ONCE PER PLANE ->
#          DIR/thick-TAG-plane-<P>.msh2, cross-plane snap 1e-6 um (devcut.join joins them);
#          a one-plane cut -> DIR/thick-TAG.msh2 (+ its manifest .json).
#   thin:  the repository's thin window mesher (surface_response_identification/
#          mesh_thin_window.jl) -> DIR/thin-TAG.msh2
# and writes DIR/mesh-TAG.json {thick|thin: {ok, error, wall_s, hwm_mb}, thick_planes};
# prints "DONE DIR TAG". At start it prints "GMSH_LIB <dir>", "GMSH_LIBPATH <paths>", "GMSH_VERSION <api>" and
# "GMSH_JLL <version>": the ONE pinned Gmsh (window_validation's Project.toml), whose Python module devcut.join uses.
#     julia --project=<examples/cpw3d_surface/window_validation> mesher.jl
# (devcut.mesh starts the same worker compiled once: mesher_image.jl, the package DevcutMeshWorker of that project)
const M = joinpath(@__DIR__, "..", "..", "cpw3d_surface", "window_validation")
include(joinpath(M, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
include(
    joinpath(
        @__DIR__,
        "..",
        "..",
        "surface_response_identification",
        "mesh_thin_window.jl"
    )
)
import Gmsh
import JSON

const SNAP_PER_PLANE_UM = 1.0e-6

function reset_hwm()
    try
        open(io -> write(io, "5"), "/proc/self/clear_refs", "w")
    catch
    end
end

function hwm_mb()
    for line in eachline("/proc/self/status")
        startswith(line, "VmHWM:") && return parse(Float64, split(line)[2]) / 1024.0
    end
    return NaN
end

function run_one(f)
    reset_hwm()
    t0 = time()
    err = nothing
    try
        f()
    catch e
        err = first(sprint(showerror, e), 800)
        try
            gmsh.isInitialized() == 1 && gmsh.finalize()
        catch
        end
    end
    return Dict(
        "ok" => err === nothing,
        "error" => err,
        "wall_s" => round(time() - t0, digits=3),
        "hwm_mb" => round(hwm_mb(), digits=1)
    )
end

# The thick options of record (the builders' worker.jl l.57-62, to the keyword): rule B8's
# LocalSizes boxes of the polygon set, no h-twin size at R and no vertex ladder (NaN: off),
# rule F3's vertex-column z ratio from the job line, rule B11 (gap_stations) from the job
# line, P10b-3 rule BAND-ROUNDOFF (collinear_roundoff) in every thick mesh:
# COLLINEAR_ROUNDOFF, recorded in every attempt's mesh record (the collision backstop alters
# no band that it passes).
const COLLINEAR_ROUNDOFF = true
# NL-R12, R13 (the nested-levels lane's copy, commits 2bec14c, d44812d): the B8 boxes' sizes (gap / 4, the cut's) kept
# at every level (FIXED: the junction-gap class's one recipe) or divided by GDIV (the gap check leg only: 2 at the base
# level, gap / 8; no per-level scaling); a size below the level's radial r is refused by name (GAP-BAND).
function gap_level_boxes(boxes, r, gdiv; fixed=false)  # FIXED: GDIV is 1 (the sizes kept)
    out = [(b[1], b[2], b[3], b[4], b[5] / gdiv) for b in boxes]
    small = [b[5] for b in out if b[5] < r]
    isempty(small) || error("NOT-BUILT GAP-BAND: gap size $(minimum(small)) um below the radial r $(r) um")
    return out
end

# THE FAR RECIPE'S TWO JOB TOKENS (devcut/mesh.py Worker.job; absent: today's recipe): the 17th, the far form of the
# cut (FAR_FORMS: "law", "faced-sheet", or "today": today's far mesh; far_plane_sizes); the 18th, the path of
# MODEL/slot-ends.json ("-": none), the cure's input: its ends are
# stations of the OWN plane's thick mesh (the plane at the claim's z; the one plane of a one-plane cut), never of the faced
# plane's or of the thin mesh.
const NO_ENDS = Tuple{Float64, Float64}[]
const FAR_TANGENTS = Dict{String, Any}()   # the far-mesh law's tangent check (far_law.jl) of each mesh file of a job
const FAR_FORMS = ("law", "faced-sheet", "today")   # devcut/recipe.py FAR_LAW, FAR_FACED_SHEET, FAR_TODAY
own_plane(d) = let f = JSON.parsefile(joinpath(d, "facts.json"))
    only(q["name"] for q in f["planes"] if abs(Float64(q["z"]) - Float64(f["claim_z"])) < 1.0e-6)
end
read_ends(path) = path == "-" ? NO_ENDS :
    [(Float64(q[1]), Float64(q[2])) for q in JSON.parsefile(path)["ends"]]
# THE FAR FORMS' SIZES OF ONE PLAN MESH (window_validation/far_law.jl: the law, far_sheet_factors): for the far form
# FORM of the cut in folder D, its plane PNAME meshed from the polygon set PTH at today's r and t: (the law of the mesh's
# stations, or nothing; the factor of its first row and vertex ladder; the factor of its column size; its record). The
# cap of tau: the region's plan size max (the 15th token: the recipe's cap ladder) or, absent, its first rung 2^(-1/2) R.
function far_plane_sizes(form, d, pname, pth, r, t, cap, gdiv, gfix, b11)
    form == "today" && return nothing, 1.0, 1.0, nothing
    f = JSON.parsefile(joinpath(d, "facts.json"))
    ps = JSON.parsefile(joinpath(d, "pset-thick.json"))
    R = Float64(ps["MatchingRadius"])
    dz = abs(only(Float64(q["z"]) for q in f["planes"] if q["name"] == pname) - Float64(f["claim_z"]))
    capl = isnan(cap) ? 2.0^(-0.5) * R : cap
    steps = [Float64(ps["Process"]["MetalThickness"])]   # (b): the film and the over-etch
    Float64(ps["Process"]["Overetch"]) > 0.0 && push!(steps, Float64(ps["Process"]["Overetch"]))
    sizes = [b[5] / (gfix || isnan(gdiv) ? 1.0 : gdiv) for b in read_local_boxes(pth)]   # (c): this mesh's gap boxes
    gap = get(only(q["narrowest"] for q in f["planes"] if q["name"] == pname), "gap", nothing)
    w = gap === nothing ? nothing : get(gap, "width", nothing)
    rowf, colf, film, band, ratio = PolygonWindowMesh.far_sheet_factors(form, dz, R, r, t, capl, steps, sizes,
                                                                        w === nothing ? nothing : Float64(w), b11)
    law = form == "law" ? (
        claim=[(Float64(q[1]), Float64(q[2])) for q in f["claim_pts"]], dz=dz, R=R,
        box=(Float64(ps["Box"]["X"][1]), Float64(ps["Box"]["Y"][1]), Float64(ps["Box"]["X"][2]), Float64(ps["Box"]["Y"][2])),
        cap=capl, t0=t) : nothing
    return law, rowf, colf, Dict("dz_um" => dz, "row_factor" => rowf, "size_ratio_at_sheet" => ratio,
                                 "row_factor_before_gap_band" => film, "row_factor_before_narrow_gap" => band,
                                 "narrowest_gap_um" => w, "column_factor" => colf)
end
function thick(pth, r, t, out, vcz; snap=NaN, b11=false, roundoff=false, cw=false, law=:today, ladder=NaN,
               gdiv=NaN, gfix=false, zmax=NaN, cap=NaN, wall_end=NaN, ends=NO_ENDS, far_law=nothing)
    PolygonWindowMesh.CURE_ENDS[] = ends   # the far recipe's cure: the owned stretches' ends in this mesh (none: today's)
    PolygonWindowMesh.CURE_RECORD[] = PolygonWindowMesh.CURE_ZERO
    PolygonWindowMesh.FAR_LAW[] = far_law   # the far-mesh law of this mesh (far_plane_sizes; nothing: none)
    PolygonWindowMesh.FAR_TANGENT[] = PolygonWindowMesh.FAR_TANGENT_ZERO
    try
        result = thick_mesh(pth, r, t, out, vcz; snap=snap, b11=b11, roundoff=roundoff, cw=cw, law=law, ladder=ladder,
                            gdiv=gdiv, gfix=gfix, zmax=zmax, cap=cap, wall_end=wall_end)
        far_law === nothing || (FAR_TANGENTS[out] = PolygonWindowMesh.FAR_TANGENT[])
        return result
    finally
        PolygonWindowMesh.CURE_ENDS[] = NO_ENDS
        PolygonWindowMesh.FAR_LAW[] = nothing
    end
end
function thick_mesh(pth, r, t, out, vcz; snap=NaN, b11=false, roundoff=false, cw=false, law=:today, ladder=NaN,
                    gdiv=NaN, gfix=false, zmax=NaN, cap=NaN, wall_end=NaN)
    return mesh_polygon_window(
        read_polygon_set(pth),
        r,
        t,
        out;
        band_mode=:own,
        sweep=:graded,
        alpha=1.0,
        beta=3.0,
        region_grading=true,
        step_face_z_grading=:mirrored,
        vertex_column_grading=true,
        port_faces=read_port_faces(pth),
        cross_plane_snap_um=snap,
        verbose=false,
        local_boxes=isnan(gdiv) && !gfix ? read_local_boxes(pth) :
                    gap_level_boxes(read_local_boxes(pth), r, gfix ? 1.0 : gdiv; fixed=gfix),
        size_at_R_um=NaN,
        vertex_ladder_um=ladder,
        vertex_column_z_ratio=vcz,
        gap_stations=b11,
        collinear_roundoff=roundoff,
        capped_cell_width=cw,
        row_law=law,
        z_interval_max_um=zmax,
        region_size_max_um=cap,
        wall_end_extent_um=wall_end
    )
end

function gmsh_library()
    jll = only(m for m in values(Base.loaded_modules) if nameof(m) == :gmsh_jll)
    lib = dirname(Gmsh.gmsh.lib)
    return lib, jll.LIBPATH[], Gmsh.gmsh.GMSH_API_VERSION, pkgversion(jll)
end

"""ONE JOB of the worker: its LINE (the tokens above); a line of another count is ignored (nothing written)."""
function run_job(line)
    parts = split(strip(line))
    length(parts) in 8:19 || return nothing  # tokens 11-19: the row law, the vertex ladder's r, the gap field, zmax, cap, the wall end, the far form, the cure's ends, the cure's fold r
    d, tag = parts[1], parts[2]
    r, t, lcf, lcfar, vcz = parse.(Float64, parts[3:7])
    b11 = parse(Int, parts[8]) == 1
    vz = length(parts) >= 9 && parse(Int, parts[9]) == 1
    cw = length(parts) >= 10 && parse(Int, parts[10]) == 1
    law = length(parts) >= 11 ? Symbol(parts[11]) : :today
    ladder = length(parts) >= 12 ? parse(Float64, parts[12]) : NaN
    gfix = length(parts) >= 13 && parts[13] == "fixed"  # the 13th: the junction-gap class's gap field, absent = none
    gdiv = length(parts) >= 13 && !gfix ? parse(Float64, parts[13]) : NaN  # "NaN": none
    zmax = length(parts) >= 14 ? parse(Float64, parts[14]) : NaN  # the 14th: P10BC-R85 (2)'s wall bound (um)
    cap = length(parts) >= 15 ? parse(Float64, parts[15]) : NaN  # the 15th: P10BC-R100's region plan size max (um)
    wall_end = length(parts) >= 16 ? parse(Float64, parts[16]) : NaN  # the 16th: BF-R11, R14's wall-end bound (um)
    far = length(parts) >= 17 ? String(parts[17]) : nothing   # the 17th: the far recipe's form (absent: today's recipe)
    far === nothing || far in FAR_FORMS || error("the far form $(far) is not one of $(FAR_FORMS)")
    ends = length(parts) >= 18 ? read_ends(parts[18]) : NO_ENDS   # the 18th: the cure's ends (the far recipe)
    fold_r = length(parts) >= 19 ? parse(Float64, parts[19]) : NaN   # the 19th: the attempt's r for the cure's fold where
    PolygonWindowMesh.CURE_FOLD_R_UM[] = fold_r                       # it is not the ladder's r (far_law.jl); NaN: the ladder's
    thickset = name -> joinpath(d, vz ? replace(name, r"\.json$" => ".vz.json") : name)
    rec = Dict{String, Any}(
        "radial_um" => r,
        "tangential_um" => t,
        "lc_fine_um" => lcf,
        "lc_far_um" => lcfar,
        "mesher" => "window_validation",
        "vertex_column_z_ratio" => vcz,
        "gap_stations" => b11,
        "collinear_roundoff" => COLLINEAR_ROUNDOFF,
        "vertex_zones" => vz,
        "capped_cell_width" => cw,
        "row_law" => string(law),
        "vertex_ladder_um" => isnan(ladder) ? nothing : ladder,
        "gap_field" => gfix ? "fixed" : isnan(gdiv) ? nothing : gdiv,
        (isnan(zmax) ? () : ("z_interval_max_um" => zmax,))...,
        (isnan(cap) ? () : ("region_size_max_um" => cap,))...,
        (isnan(wall_end) ? () : ("wall_end_extent_um" => wall_end,))...,
        (far === nothing ? () : ("far_form" => far, "cure_ends" => length(ends)))...
    )
    planes = [p for p in ("L1", "L2") if isfile(joinpath(d, "pset-plane-$(p).json"))]
    far_sizes = far === nothing ? Dict{String, Any}() : Dict{String, Any}(   # the far recipe's sizes of each plan mesh
        p => far_plane_sizes(far, d, p, thickset(length(planes) == 2 ? "pset-plane-$(p).json" : "pset-thick.json"),
                             r, t, cap, gdiv, gfix, b11) for p in (length(planes) == 2 ? planes : [own_plane(d)]))
    sizes_of(p) = get(far_sizes, p, (nothing, 1.0, 1.0, nothing))   # (the law, the row factor, the column factor, record)
    far in ("law", "faced-sheet") && (rec["far_planes"] = Dict(p => v[4] for (p, v) in far_sizes))
    if length(planes) == 2
        rec["thick_planes"] = Dict(
            p => run_one(
                () -> thick(
                    thickset("pset-plane-$(p).json"),
                    r * sizes_of(p)[2],   # the far recipe's row factor (1: today's)
                    t * sizes_of(p)[3],   # its column factor (1: today's)
                    joinpath(d, "thick-$(tag)-plane-$(p).msh2"),
                    vcz;
                    snap=SNAP_PER_PLANE_UM,
                    b11=b11,
                    roundoff=COLLINEAR_ROUNDOFF,
                    cw=cw,
                    law=law,
                    ladder=ladder * sizes_of(p)[2],
                    gdiv=gdiv,
                    gfix=gfix,
                    zmax=zmax,
                    cap=cap,
                    wall_end=wall_end,
                    ends=(isempty(ends) || p != own_plane(d) ? NO_ENDS : ends),   # the own plane's mesh alone
                    far_law=sizes_of(p)[1]
                )
            ) for p in planes
        )
        ok = all(v["ok"] for v in values(rec["thick_planes"]))
        rec["thick"] = Dict(
            "ok" => ok,
            "error" =>
                ok ? nothing :
                join(
                    [
                        string(p, ": ", v["error"]) for
                        (p, v) in rec["thick_planes"] if !v["ok"]
                    ],
                    "; "
                ),
            "wall_s" => sum(v["wall_s"] for v in values(rec["thick_planes"])),
            "hwm_mb" => maximum(v["hwm_mb"] for v in values(rec["thick_planes"])),
            "per_plane" => true
        )
    else
        rec["thick"] = run_one(
            () -> thick(
                thickset("pset-thick.json"),
                r,
                t,
                joinpath(d, "thick-$(tag).msh2"),
                vcz;
                b11=b11,
                roundoff=COLLINEAR_ROUNDOFF,
                cw=cw,
                law=law,
                ladder=ladder,
                gdiv=gdiv,
                gfix=gfix,
                zmax=zmax,
                cap=cap,
                wall_end=wall_end,
                ends=ends,
                far_law=(far === nothing ? nothing : sizes_of(own_plane(d))[1])   # one plan mesh: the own plane's
            )
        )
    end
    isempty(FAR_TANGENTS) || (rec["far_tangent"] =   # the far-mesh law's tangent check of each thick mesh file
        Dict(basename(k) => Dict(string(a) => b for (a, b) in pairs(v)) for (k, v) in FAR_TANGENTS))
    empty!(FAR_TANGENTS)
    rec["thin"] = run_one(
        () -> mesh_thin_window(
            joinpath(d, "pset-thin.json"),
            joinpath(d, "chip.json"),
            joinpath(d, "thin-$(tag).msh2"),
            lcf,
            lcfar
        )
    )
    open(io -> JSON.print(io, rec, 1), joinpath(d, "mesh-$(tag).json"), "w")
    println("DONE $(d) $(tag)")
    flush(stdout)
end

"""THE WORKER: its start lines (MESHER, the pinned Gmsh's, and MESHER_IMAGE when it runs from the compiled image, the
module DevcutMeshWorker), READY, then one job a line of stdin."""
function serve()
    println("MESHER ", M)
    let (lib, path, version, jll_version) = gmsh_library()
        println("GMSH_LIB ", lib)
        println("GMSH_LIBPATH ", path)
        println("GMSH_VERSION ", version)
        println("GMSH_JLL ", jll_version)
    end
    isdefined(@__MODULE__, :image_line) && println(image_line())
    println("READY")
    flush(stdout)
    for line in eachline(stdin)
        run_job(line)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__  # run as a script: the fresh process that compiles it all
    serve()
end
