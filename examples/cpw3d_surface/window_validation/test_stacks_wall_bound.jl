# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
# P10BC-R97 (1), R99: the wall bound on the band's stacks (graded_sweep.jl `graded_stacks(...; wall_bound)`): the levels Z_K's
# bounded superset adds are added to every band stack Z_0..Z_K. Off: the stacks as before at every rung of the depth ladder;
# on with Z_K within the bound: as before; on at the deeper rungs: every interval of every band stack within the bound, the
# stacks nested, the ladder and the ranges unchanged, and the same levels added at corner levels r and r/2 (the nested row
# law: NL-R7, NL-R11).
#     julia --project=. test_stacks_wall_bound.jl
include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
using Test
const G = PolygonWindowMesh
const RM = 1.9   # um: the matching radius; the box face at RUNG x R from the plane, the bound 1 R

# a graded master list: fine at the film, steps of at most 1.8 um beyond (R85 (2): <= 1 R), the box faces at -D and D with a master level
# 0.28 um inside each (B3's review: the face 10.28 um, 0.28 um above the level 10.0), which Z_K's thinning drops; FACE: that
# level's distance inside the face (B2's review MINOR-2: 0.12 um, which Z_(K-1) drops too)
function master(D, face=0.28)
    up = [0.1 + 0.01 * (2.0^k - 1.0) for k = 0:20 if 0.1 + 0.01 * (2.0^k - 1.0) < 2.0]
    dn = [-0.05 - 0.01 * (2.0^k - 1.0) for k = 0:20 if -0.05 - 0.01 * (2.0^k - 1.0) > -2.0]
    top = [D - face - 1.8 * k for k = 0:100 if D - face - 1.8 * k > 2.0]   # 1.8-um steps down from the level by the face
    far = vcat([z for z = 2.0:0.9:(minimum(top) - 0.5)], reverse(top))
    return sort(unique(vcat(-D, -reverse(far), dn, 0.0, up, far, D)))
end

stacks(D, heights, bound) = G.graded_stacks(master(D), [-0.05, 0.0, 0.1, -D, D], heights, 1.0, 3.0, (-0.05, 0.1), 30.0;
                                            wall_bound=bound)

@testset "graded_stacks(wall_bound) over the depth ladder" begin
    hr, h2 = G.band_heights(0.01, 2.0, 7; row_law=:nested), G.band_heights(0.005, 2.0, 8; row_law=:nested)
    added = 0
    for rung = 3.0:0.5:10.0
        D = rung * RM
        zs, off = master(D), stacks(D, hr, NaN)
        plain = G.graded_stacks(zs, [-0.05, 0.0, 0.1, -D, D], hr, 1.0, 3.0, (-0.05, 0.1), 30.0)
        @test off.levels == plain.levels && off.ranges == plain.ranges            # off: as before
        @test stacks(D, hr, 100.0).levels == plain.levels                          # Z_K within the bound: as before
        on, K = stacks(D, hr, RM), off.rows + 1
        @test on.ranges == off.ranges && on.levels[(K + 1):end] == off.levels[(K + 1):end]   # ranges, ladder unchanged
        @test all(maximum(diff(zs[l])) <= RM + 1.0e-9 for l in on.levels[1:K])                 # every band stack bounded
        @test all(issubset(on.levels[k + 1], on.levels[k]) for k = 1:(length(on.levels) - 1))  # nested, ladder included
        add = setdiff(on.levels[K], off.levels[K])
        @test all(issetequal(setdiff(on.levels[k], off.levels[k]), setdiff(add, off.levels[k])) for k = 1:K)
        on2, off2 = stacks(D, h2, RM), stacks(D, h2, NaN)
        @test setdiff(on2.levels[on2.rows + 1], off2.levels[on2.rows + 1]) == add  # the same levels at r / 2 (nested law)
        added += length(add)
    end
    @test added > 0   # the ladder's deeper rungs do need the bound on this master list
end

# B2's review MINOR-2: on the first master list every level the bound adds is already in Z_0..Z_(K-1), so 'added to every band
# stack' is not discriminated there; here the level 0.12 um inside the face is dropped by Z_(K-1) too (its spacing 0.16 um):
# the levels the bound adds are absent from a band stack below Z_K and must be in every band stack Z_0..Z_K, nested
@testset "graded_stacks(wall_bound) adds to every band stack" begin
    hr, absent = G.band_heights(0.01, 2.0, 7; row_law=:nested), 0
    for rung = 3.0:0.5:10.0
        D = rung * RM
        zs = master(D, 0.12)
        f = b -> G.graded_stacks(zs, [-0.05, 0.0, 0.1, -D, D], hr, 1.0, 3.0, (-0.05, 0.1), 30.0; wall_bound=b)
        off, on = f(NaN), f(RM)
        K = off.rows + 1
        add = setdiff(on.levels[K], off.levels[K])
        absent += count(k -> !issubset(add, off.levels[k]), 1:(K - 1))
        @test all(issubset(add, on.levels[k]) for k = 1:K)                                    # in every band stack
        @test all(issubset(on.levels[k + 1], on.levels[k]) for k = 1:(length(on.levels) - 1))  # nested, ladder included
        @test all(maximum(diff(zs[l])) <= RM + 1.0e-9 for l in on.levels[1:K])                 # every band stack bounded
    end
    @test absent > 0   # this master list discriminates: a level the bound adds is absent from a band stack below Z_K
end
