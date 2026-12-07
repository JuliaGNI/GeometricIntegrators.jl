using GeometricIntegrators
using GeometricIntegrators.SPARK: TableauVSPARKGLRKpInternal
using GeometricProblems.LotkaVolterra2d
using Test

# The trajectories of the projected VPRK methods of release v0.11.4, which
# `scripts/legacy_vprk_v0114/generate.jl` computes on Julia 1.10 and writes to the data file.
include("../helpers/legacy_vprk_v0114.jl")

# The Lotka-Volterra 2d problem of `test/projections/projections_vprk_tests.jl`, as the
# generator integrates it: Δt = 0.01, 10 steps.
const q₀ = [1.0, 1.0]
const params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)
const timespan = (0.0, 0.1)
const timestep = 0.01
const ode = odeproblem(q₀; timespan, timestep, parameters = params)
const iode = iodeproblem(q₀; timespan, timestep, parameters = params)
const idae = idaeproblem(q₀; timespan, timestep, parameters = params)

# The bound of the final-value error against Gauss(8) for every method that v0.11.4 runs: the
# bound of v0.11.4's own test where it is 1E-15 or above, 4E-15 where v0.11.4's test is tighter
# (the round-off of Gauss(8)), and twice the error of v0.11.4, rounded up, for the tableaus that
# v0.11.4 does not test. That error is v0.11.4's `relative_maximum_error`, max_k |Δ_k / ref_k|,
# which is never smaller than the error that this file tests.
const FINAL_VALUE_BOUNDS = Dict(
    "VPRKpInternal(VPRKGauss(1))" => 2e-6,
    "VPRKpInternal(VPRKGauss(2))" => 1e-11,
    "VPRKpInternal(VPRKGauss(3))" => 4e-12,
    "VPRKpInternal(VPRKGauss(4))" => 4e-15,
    "VPRKpInternal(VPRKLobattoIIIAIIIB(2))" => 5e-6,
    "VPRKpInternal(VPRKLobattoIIIBIIIA(2))" => 2e-6,
    "VPRKpInternal(VPRKRadauIIB(2))" => 6e-9,
    "VPRKpLegendre(VPRKGauss(1))" => 1e-6,
    "VPRKpLegendre(VPRKGauss(2))" => 1e-11,
    "VPRKpLegendre(VPRKGauss(3))" => 4e-15,
    "VPRKpLegendre(VPRKLobattoIIIAIIIB(2))" => 4e-6,
    "VPRKpLegendre(VPRKLobattoIIIBIIIA(2))" => 2e-6,
    "VPRKpLegendre(VPRKRadauIIA(2))" => 2e-8,
    "VPRKpLegendre(VPRKRadauIIB(2))" => 7e-9,
    "DegenerateVPRK(VPRKGauss(1))" => 2e-5,
    "DegenerateVPRK(VPRKGauss(2))" => 4e-7,
    "DegenerateVPRK(VPRKGauss(3))" => 2e-10)

# The step-wise controls, absolute per component and point: VSPARK differs from v0.11.4's
# VPRKpInternal by at most 9 eps, DVRK from v0.11.4's DegenerateVPRK by at most 30 eps, at the
# final point (measured on Julia 1.13); the bounds keep a margin of 3.5 and 4. The points of a
# solution are indexed 0:10, the points of the data 1:11.
const VSPARK_BOUND = 32eps()
const DVRK_BOUND = 128eps()

@testset "The data of v0.11.4" begin
    @test Set(keys(LEGACY_VPRK_V0114)) == Set(keys(FINAL_VALUE_BOUNDS))
    @test LEGACY_VPRK_V0114_FAILS == ["VPRKpInternal(VPRKRadauIIA(2))"]

    for (name, d) in LEGACY_VPRK_V0114
        @testset "$name" begin
            @test length(d.q) == length(d.p) == 11
            @test all(x -> length(x) == 2, d.q)
            @test all(x -> length(x) == 2, d.p)
            @test isapprox(d.q[1], q₀; rtol = 8eps())
            @test isapprox(d.p[1], q₀; rtol = 8eps())
        end
    end
end

@testset "Final values of v0.11.4 against Gauss(8)" begin
    ref = integrate(ode, Gauss(8)).q[end]
    for (name, bound) in FINAL_VALUE_BOUNDS
        q = LEGACY_VPRK_V0114[name].q
        @testset "$name" begin
            @test maximum(abs, q[end] .- ref) / maximum(abs, ref) < bound
        end
    end
end

@testset "VSPARK reproduces VPRKpInternal of v0.11.4 at every point" begin
    for s in 1:4
        d = LEGACY_VPRK_V0114["VPRKpInternal(VPRKGauss($s))"]
        sol = integrate(idae, TableauVSPARKGLRKpInternal(s))
        @test eachindex(sol.q) == eachindex(sol.p) == 0:10
        for n in 1:11
            @test maximum(abs, sol.q[n - 1] .- d.q[n]) ≤ VSPARK_BOUND
            @test maximum(abs, sol.p[n - 1] .- d.p[n]) ≤ VSPARK_BOUND
        end
    end
end

@testset "DVRK reproduces DegenerateVPRK of v0.11.4 at every point" begin
    for s in 1:3
        d = LEGACY_VPRK_V0114["DegenerateVPRK(VPRKGauss($s))"]
        sol = integrate(iode, DVRK(Gauss(s)))
        @test eachindex(sol.q) == eachindex(sol.p) == 0:10
        for n in 1:11
            @test maximum(abs, sol.q[n - 1] .- d.q[n]) ≤ DVRK_BOUND
            @test maximum(abs, sol.p[n - 1] .- d.p[n]) ≤ DVRK_BOUND
        end
    end
end
