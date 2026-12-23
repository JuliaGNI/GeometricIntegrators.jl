using GeometricIntegrators
using GeometricEquations: functions, parameters
using GeometricIntegratorsBase: GeometricIntegratorsBase, cache, current, history,
                                initial_guess!, initmethod, nlsolution, residual!, reset!,
                                solutionstep, solversize
using GeometricProblems.LotkaVolterra2d
using Logging: NullLogger, with_logger
using RungeKutta: PartitionedTableau
using RungeKutta.Tableaus: TableauGauss, TableauRadauIIA
using Test

import GeometricSolutions: ReturnCode

# The trajectories of release v0.11.4, written by `scripts/legacy_vprk_v0114/generate.jl`.
include("../../helpers/legacy_vprk_v0114.jl")

# The Lotka-Volterra 2d problem of `test/projections/projections_vprk_tests.jl`.
const q₀ = [1.0, 1.0]
const params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)
const timespan = (0.0, 0.1)
const timestep = 0.01
const ode = odeproblem(q₀; timespan, timestep, parameters = params)
const iode = iodeproblem(q₀; timespan, timestep, parameters = params)
const lode = lodeproblem(q₀; timespan, timestep, parameters = params)

# The tableaus that v0.11.4 ran, each with its number of stages and the bound of its final-value
# error in `test/verification/legacy_vprk_reference_tests.jl`.
const CASES = [
    ("VPRKGauss(1)", VPRKGauss(1), 1, 1e-6),
    ("VPRKGauss(2)", VPRKGauss(2), 2, 1e-11),
    ("VPRKGauss(3)", VPRKGauss(3), 3, 4e-15),
    ("VPRKLobattoIIIAIIIB(2)", VPRKLobattoIIIAIIIB(2), 2, 4e-6),
    ("VPRKLobattoIIIBIIIA(2)", VPRKLobattoIIIBIIIA(2), 2, 2e-6),
    ("VPRKRadauIIA(2)", VPRKRadauIIA(2), 2, 2e-8),
    ("VPRKRadauIIB(2)", VPRKRadauIIB(2), 2, 7e-9)]

# The step-wise bound against v0.11.4, absolute per component and point. The largest difference
# is 7 eps (measured on aarch64 with Julia 1.13), so the margin is above 4.
const LEGACY_BOUND = 32eps()

maxdiff(a, b) = maximum(abs, a .- b)

# q and p of two solutions agree at every point up to round-off
function agree(a, b)
    eachindex(a.q) == eachindex(b.q) &&
        all(isapprox(a.q[n], b.q[n]; rtol = 8eps()) &&
                isapprox(a.p[n], b.p[n]; rtol = 8eps()) for n in eachindex(b.q))
end

const reference = integrate(ode, Gauss(8)).q[end]
const gauss2 = integrate(iode, VPRKpLegendre(VPRKGauss(2)))

@testset "VPRKpLegendre($label)" for (label, method, S, bound) in CASES
    sol = integrate(iode, VPRKpLegendre(method))
    legacy = LEGACY_VPRK_V0114["VPRKpLegendre($label)"]
    ϑ = zeros(2)
    # the default `f_abstol` of a system of (3S+2)D unknowns, times two
    constraint_bound = 2 * max(8, (3S + 2) * 2) * eps()

    @test sol.retcode == ReturnCode.Success
    @test maxdiff(sol.q[end], reference) / maximum(abs, reference) < bound
    # the points of a solution are indexed 0:10, the points of the data 1:11
    @test eachindex(sol.q) == 0:10
    for n in eachindex(sol.q)
        @test maxdiff(sol.q[n], legacy.q[n + 1]) ≤ LEGACY_BOUND
        @test maxdiff(sol.p[n], legacy.p[n + 1]) ≤ LEGACY_BOUND
        functions(iode).ϑ(ϑ, sol.t[n], sol.q[n], zeros(2), parameters(iode))
        @test maxdiff(sol.p[n], ϑ) ≤ constraint_bound
    end
end

@testset "The forms of the method and of the problem" begin
    @test agree(integrate(iode, VPRKpLegendre(Gauss(2))), gauss2)
    @test agree(integrate(iode, VPRKpLegendre(TableauGauss(2))), gauss2)
    @test agree(integrate(lode, VPRKpLegendre(VPRKGauss(2))), gauss2)
    @test !hasmethod(VPRKpLegendre, Tuple{})

    int = GeometricIntegrator(iode, VPRKpLegendre(VPRKGauss(2)))
    @test agree(integrate(int), gauss2)
    @test agree(integrate(int), gauss2)
end

@testset "Properties" begin
    for (_, method, S, _) in CASES
        m = initmethod(VPRKpLegendre(method), iode)
        @test m isa VPRKpLegendre
        @test solversize(m, iode) == (3S + 2) * 2
        @test GeometricIntegratorsBase.default_options(m, iode).f_abstol ==
              max(8, (3S + 2) * 2) * eps()
    end
    m = VPRKpLegendre(VPRKGauss(2))
    @test order(m) == 4
    @test isexplicit(m) == false
    @test isimplicit(m) == true
    @test isiodemethod(m) && islodemethod(m)
end

@testset "Non-finite initial values" for x in (NaN, Inf)
    problem = iodeproblem([x, 1.0]; timespan, timestep, parameters = params)
    # the step loop warns about the failed solve
    sol = with_logger(() -> integrate(problem, VPRKpLegendre(VPRKGauss(2))), NullLogger())
    @test sol.retcode == ReturnCode.Unstable
end

@testset "Single precision" begin
    iode32 = iodeproblem(Float32.(q₀); timespan = Float32.(timespan),
        timestep = Float32(timestep), parameters = map(Float32, params))
    # round-off of a few eps per step over 10 steps, the bound of `projections_vprk_tests.jl`
    for method in (VPRKpLegendre(VPRKGauss(2)), VPRKpLegendre(VPRKGauss(2), Float32),
        VPRKpLegendre(Gauss(2), Float32))
        sol = integrate(iode32, method)
        @test sol.retcode == ReturnCode.Success
        @test eltype(sol.q[end]) == Float32
        @test maximum(maxdiff(sol.q[n], gauss2.q[n]) for n in eachindex(gauss2.q)) <
              40eps(Float32)
    end
    # a held tableau keeps its element type
    @test_throws r"^ArgumentError: the tableau of VPRK has the element type Float64 and the problem has the time type Float32" integrate(
        iode32, VPRKpLegendre(VPRK(VPRKGauss(2))))
end

# The residual against the equations of the method, on inputs where no two terms coincide: ϑ and
# f depend on t, q and v, the weights and the nodes of the two parts of the tableau differ, and
# x is no solution. The unknowns are Yᵢ, Zᵢ, Vᵢ for each stage i, then q and p.
@testset "The residual in $D dimensions" for D in (1, 2)
    function ϑ(p, t, q, v, params)
        for k in eachindex(p)
            p[k] = (1 + t) * q[k]^2 + k * v[k]
        end
    end
    function f(f, t, q, v, params)
        for k in eachindex(f)
            f[k] = sin(t) + q[k] * v[k] + k
        end
    end
    S = 3
    h = 0.5
    tab = PartitionedTableau(TableauGauss(S), TableauRadauIIA(S))
    problem = IODEProblem(ϑ, f, (0.0, 1.0), h, fill(0.3, D), fill(0.7, D);
        v̄ = (v, t, q, p, params) -> (v .= 0), f̄ = f)
    int = GeometricIntegrator(problem, VPRKpLegendre(VPRK(tab)))
    @test length(nlsolution(int)) == (3S + 2) * D

    x = [sin(3.0i) for i in 1:((3S + 2) * D)]
    # t is the time at the end of the step, q and p are the solution at its start
    sol = (t = 0.9, q = [0.4, -0.6][1:D], p = [0.8, 0.5][1:D])
    ṽ = [1.3, -0.2][1:D]
    cache(int).ṽ .= ṽ

    evaluate(g, args...) = (y = zeros(D); g(y, args..., NamedTuple()); y)
    block(i) = x[(D * (i - 1) + 1):(D * i)]
    Y, Z, V = [block(3i - 2) for i in 1:S], [block(3i - 1) for i in 1:S],
    [block(3i) for i in 1:S]
    q, p = block(3S + 1), block(3S + 2)
    a, ā, b, b̄, c, c̄ = tab.q.a, tab.p.a, tab.q.b, tab.p.b, tab.q.c, tab.p.c
    t = [sol.t - h + h * c[i] for i in 1:S]
    Q, P = [sol.q + h * Y[i] for i in 1:S], [sol.p + h * Z[i] for i in 1:S]
    Φ = [evaluate(ϑ, t[i], Q[i], V[i]) for i in 1:S]
    F = [evaluate(f, t[i], Q[i], V[i]) for i in 1:S]
    expected = vcat(
        [Y[i] - sum(a[i, j] * V[j] for j in 1:S) for i in 1:S]...,
        [Z[i] - sum(ā[i, j] * F[j] for j in 1:S) for i in 1:S]...,
        [sum(b̄[j] * c̄[j]^(i - 1) * (Φ[j] - P[j]) for j in 1:S) for i in 1:(S - 1)]...,
        evaluate(ϑ, sol.t, q, ṽ) - p,
        sol.q - q + h * sum(b[j] * V[j] for j in 1:S),
        sol.p - p + h * sum(b̄[j] * F[j] for j in 1:S))

    # The working type, and another type, for which the solver evaluates the Jacobian on a cache
    # of its own: the extrapolated velocity comes from the cache of the working type.
    for T in (Float64, BigFloat)
        r = zeros(T, length(x))
        residual!(r, T.(x), sol, NamedTuple(), int)
        # round-off of sums of about ten terms of size up to 10
        @test maxdiff(r, expected) < 256eps()
    end
end

@testset "The initial guess" begin
    # The guess fills every unknown from the extrapolation, so its residual is the error of the
    # extrapolation, 9.7e-7 as measured, far below the size 1 of the unknowns.
    int = GeometricIntegrator(iode, VPRKpLegendre(VPRKGauss(2)))
    step = solutionstep(int, gauss2[0])
    reset!(step, timestep)
    initial_guess!(current(step), history(step), parameters(iode), int)
    x = nlsolution(int)
    r = zero(x)
    residual!(r, x, current(step), parameters(iode), int)
    @test maximum(abs, r) < 1e-5
    # the velocity at the end of the step, against a difference quotient of first order in Δt
    @test maxdiff(cache(int).ṽ, (gauss2.q[1] - gauss2.q[0]) / timestep) < timestep
end
