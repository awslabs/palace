# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

# Run with `julia --project make.jl` from within the `docs` folder.
# Output HTML is saved to the `build` folder.

using Documenter

# For tagged releases, rewrite GitHub links in the documentation source files to point to
# the tagged version instead of the main branch. This ensures that users consulting the
# documentation for a specific release are directed to the correct version of example files,
# configuration files, and other source code.
const PALACE_REPO_URL = "https://github.com/awslabs/palace"

function get_git_ref()
    # In GitHub Actions, GITHUB_REF_TYPE is "tag" for tag pushes and GITHUB_REF_NAME is the
    # tag name (e.g., "v0.13.0"). For branch pushes, GITHUB_REF_TYPE is "branch".
    ref_type = get(ENV, "GITHUB_REF_TYPE", "branch")
    ref_name = get(ENV, "GITHUB_REF_NAME", "main")
    if ref_type == "tag"
        return ref_name
    end
    return "main"
end

"""
    rewrite_github_links(src_dir, git_ref)

Replace GitHub links pointing to the `main` branch with links to `git_ref` in all Markdown
files under `src_dir`. Handles both file links (`blob/main`) and directory links
(`tree/main`). Does nothing when `git_ref` is `"main"`.
"""
function rewrite_github_links(src_dir, git_ref)
    git_ref == "main" && return  # Nothing to do for dev builds
    patterns = [
        "$PALACE_REPO_URL/blob/main" => "$PALACE_REPO_URL/blob/$git_ref",
        "$PALACE_REPO_URL/tree/main" => "$PALACE_REPO_URL/tree/$git_ref"
    ]
    for (root, dirs, files) in walkdir(src_dir)
        for file in files
            endswith(file, ".md") || continue
            filepath = joinpath(root, file)
            content = read(filepath, String)
            new_content = content
            for (old, new) in patterns
                new_content = replace(new_content, old => new)
            end
            if new_content != content
                write(filepath, new_content)
                @info "Rewrote GitHub links in $filepath to point to $git_ref"
            end
        end
    end
end

# Auto-generate configuration reference documentation from JSON schemas.
include(joinpath(@__DIR__, "generate_config_docs.jl"))
generate_all()
@info "Configuration documentation generated from JSON schemas."

# Generate the human-readable schema compatibility table from its JSON source.
include(joinpath(@__DIR__, "generate_schema_compatibility.jl"))
generate_schema_compatibility_table()

# Draw the superconducting coaxial line schematic used by examples/coaxial.md.
include(joinpath(@__DIR__, "generate_coaxial_schematic.jl"))
generate_coaxial_schematic()

# Draw the Lorentz-filled cavity schematic used by examples/cylinder.md.
include(joinpath(@__DIR__, "generate_cavity_schematic.jl"))
generate_cavity_schematic()

# Draw the dispersive microstrip schematic used by examples/microstrip.md.
include(joinpath(@__DIR__, "generate_microstrip_schematic.jl"))
generate_microstrip_schematic()

# Draw the silicon carbide half-space schematic used by examples/dielectric_grating.md.
include(joinpath(@__DIR__, "generate_sic_schematic.jl"))
generate_sic_schematic()

# Draw the diagrams of the extruded PML used by guide/boundaries.md.
include(joinpath(@__DIR__, "generate_pml_diagrams.jl"))
generate_pml_diagrams()

git_ref = get_git_ref()
@info "Building documentation with GitHub links pointing to: $git_ref"
rewrite_github_links(joinpath(@__DIR__, "src"), git_ref)

makedocs(
    format=Documenter.HTML(
        # Always use clean URLs so that raw HTML works, view local builds using a local
        # HTTP server with `python3 -m http.server`, for example
        prettyurls=true,
        sidebar_sitename=false,
        collapselevel=2,
        assets=["assets/favicon.ico", "assets/config.css"],
        # Auto-generated from the JSON schema, so exempt from the page size limit.
        # reference.md (written by hand) is exempt as well: it carries the thin-metal
        # surface-response reference (> 200 KiB).
        size_threshold_ignore=["config/reference.md", "reference.md"]
    ),
    sitename="Palace",
    authors="The Palace Developers and Maintainers, palace-maint@amazon.com",
    pages=[
        "Home" => "index.md",
        "Quick Start" => "quick.md",
        "install.md",
        "run.md",
        "User Guide" => Any[
            "guide/guide.md",
            "guide/problem.md",
            "guide/model.md",
            "guide/boundaries.md",
            "guide/postprocessing.md",
            "guide/parallelism.md"
        ],
        "Configuration File" => Any["config/config.md", "config/reference.md"],
        "Features" => Any[
            "features/farfield.md",
            "features/planewave.md",
            "features/adaptive_driven_solver.md",
            "features/circuit_extraction.md",
            "features/sensitivity.md"
        ],
        "Examples" => Any[
            "examples/examples.md",
            "examples/spheres.md",
            "examples/rings.md",
            "examples/antenna.md",
            "examples/patch_antenna.md",
            "examples/rcs_coated_sphere.md",
            "examples/transmon.md",
            "examples/cylinder.md",
            "examples/coaxial.md",
            "examples/cpw.md",
            "examples/microstrip.md",
            "examples/cpw2d.md",
            "examples/superconducting_line.md",
            "examples/dielectric_grating.md",
            "examples/circular_hole.md"
        ],
        "faq.md",
        "For Developers" => Any[
            "developer/notes.md",
            "developer/testing.md",
            "developer/verification.md",
            "developer/spack.md",
            "developer/tutorial_add_new_unit_test.md",
            "developer/tutorial_gpu_profiling.md",
            "developer/surface_response_roadmap.md"
        ],
        "reference.md"
    ]
)

# Concurrent deployments race to push gh-pages, and the loser's --force-with-lease push is
# rejected. Each deploydocs call clones gh-pages afresh, so retry.
for attempt = 1:5
    try
        deploydocs(
            repo="github.com/awslabs/palace.git",
            devbranch="main",
            push_preview=true,
            forcepush=true
        )
        break
    catch e
        (e isa ProcessFailedException && attempt < 5) || rethrow()
        @warn "Failed to push gh-pages (attempt $attempt), retrying" exception=e
        sleep(10 * attempt)
    end
end
