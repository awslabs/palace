# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
#
# P10b-3 rule BAND-ROUNDOFF (lane idv2-p10b3 FIX-NOTE s.3): the band collision backstop
# (structured_band.jl check_band_collisions -> segments_touch) with the keyword
# `collinear_roundoff`. The smallest set that shows the fault: two band triangles holding the
# pair of edges that the device-cut builder's DESIGN-C compound m198 reported as a collision at
# its base attempt (their end points as the error printed them): the two edges lie on ONE line
# and do not meet, and the four orientation determinants of segments_cross are round-off of
# alternating sign. Without the keyword the backstop refuses the pair (today's behaviour, bit
# for bit); with it the pair passes; a true crossing at a small angle and an overlapping
# collinear pair are still refused with it. The bound is segments_touch's own on-segment
# tolerance (1e-9 of the longer edge): half and twice give the same verdicts (touch_scaled).

using Test

include(joinpath(@__DIR__, "PolygonWindowMesh.jl"))
using .PolygonWindowMesh
const PWM = PolygonWindowMesh

# m198's reported pair (base attempt, partition 2)
const A = (0.06977219945898097, 0.5604139253666313)
const B = (0.15949447580332052, 0.7770226814407281)
const C = (0.4286613048363393, 1.4268489496630188)
const D = (0.5183835811806788, 1.6434577057371156)

# a band triangle on each edge, its apex off the line on one side (the band's rows)
apex(p, q, h) = begin
    n = (-(q[2] - p[2]), q[1] - p[1])
    s = h / hypot(n...)
    ((p[1] + q[1]) / 2 + s * n[1], (p[2] + q[2]) / 2 + s * n[2])
end
pair(p, q, r, s) = [(p, q, apex(p, q, 0.05)), (r, s, apex(r, s, 0.05))]

# segments_touch with the keyword on and its bound scaled by `factor` (the rule at half / twice)
function touch_scaled(a, b, c, d, factor)
    tol = factor * 1.0e-9 * max(PWM.point_distance(a, b), PWM.point_distance(c, d))
    off(p, u, v) = abs(PWM.orient(u, v, p)) > tol * PWM.point_distance(u, v)
    PWM.segments_cross(a, b, c, d) &&
        off(a, c, d) &&
        off(b, c, d) &&
        off(c, a, b) &&
        off(d, a, b) &&
        return true
    on(p, u, v) = begin
        abs(PWM.orient(u, v, p)) <= tol * PWM.point_distance(u, v) || return false
        w = (p[1] - u[1]) * (v[1] - u[1]) + (p[2] - u[2]) * (v[2] - u[2])
        t = w / PWM.point_distance(u, v)^2
        return -1.0e-9 < t < 1.0 + 1.0e-9
    end
    return on(a, c, d) || on(b, c, d) || on(c, a, b) || on(d, a, b)
end

@testset "BAND-ROUNDOFF: m198's collinear disjoint pair" begin
    # the fault: the four orientations are round-off of alternating sign: a 'crossing'
    o = (PWM.orient(C, D, A), PWM.orient(C, D, B), PWM.orient(A, B, C), PWM.orient(A, B, D))
    @test all(x -> abs(x) < 1.0e-15, o)
    @test PWM.segments_cross(A, B, C, D)
    @test PWM.segments_touch(A, B, C, D)                            # today: a collision
    @test !PWM.segments_touch(A, B, C, D; collinear_roundoff=true)  # the rule: none
    tri = pair(A, B, C, D)
    @test_throws ErrorException PWM.check_band_collisions(tri, 5.0, "test")
    @test PWM.check_band_collisions(tri, 5.0, "test"; collinear_roundoff=true) > 0
    for f in (0.5, 1.0, 2.0)
        @test !touch_scaled(A, B, C, D, f)
    end
end

@testset "BAND-ROUNDOFF: true collisions are still refused" begin
    # a true crossing at 1e-4 rad about the midpoint of A-B
    m = ((A[1] + B[1]) / 2, (A[2] + B[2]) / 2)
    L = PWM.point_distance(A, B)
    u = ((B[1] - A[1]) / L, (B[2] - A[2]) / L)
    t = (u[1] - 1.0e-4 * u[2], u[2] + 1.0e-4 * u[1])
    P, Q = (m[1] - 0.1 * t[1], m[2] - 0.1 * t[2]), (m[1] + 0.1 * t[1], m[2] + 0.1 * t[2])
    @test PWM.segments_touch(A, B, P, Q; collinear_roundoff=true)
    @test_throws ErrorException PWM.check_band_collisions(
        pair(A, B, P, Q),
        5.0,
        "test";
        collinear_roundoff=true
    )
    # an overlapping collinear pair (the second edge starts inside the first)
    E = (A[1] + 0.5 * (B[1] - A[1]), A[2] + 0.5 * (B[2] - A[2]))
    @test PWM.segments_touch(A, B, E, C; collinear_roundoff=true)
    for f in (0.5, 1.0, 2.0)
        @test touch_scaled(A, B, P, Q, f) && touch_scaled(A, B, E, C, f)
    end
end
