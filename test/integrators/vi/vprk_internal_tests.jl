using GeometricIntegrators
using GeometricIntegrators.SPARK: TableauVSPARKInternalProjection
using GeometricEquations: functions, parameters
using GeometricIntegratorsBase: GeometricIntegratorsBase, cache, current, history,
                                initial_guess!, initmethod, nlsolution, nullvector,
                                residual!, reset!, solutionstep, solversize, update!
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
const idae = idaeproblem(q₀; timespan, timestep, parameters = params)

# The tableaus that v0.11.4 ran, each with its number of stages, the bound of its final-value
# error in `test/verification/legacy_vprk_reference_tests.jl` and its R(∞).
const CASES = [
    ("VPRKGauss(1)", VPRKGauss(1), 1, 2e-6, -1),
    ("VPRKGauss(2)", VPRKGauss(2), 2, 1e-11, 1),
    ("VPRKGauss(3)", VPRKGauss(3), 3, 4e-12, -1),
    ("VPRKGauss(4)", VPRKGauss(4), 4, 4e-15, 1),
    ("VPRKLobattoIIIAIIIB(2)", VPRKLobattoIIIAIIIB(2), 2, 5e-6, -1),
    ("VPRKLobattoIIIBIIIA(2)", VPRKLobattoIIIBIIIA(2), 2, 2e-6, -1),
    ("VPRKRadauIIB(2)", VPRKRadauIIB(2), 2, 6e-9, 1)]

# The step-wise bound against v0.11.4, absolute per component and point. The largest difference
# is 9 eps (measured on aarch64 with Julia 1.13), so the margin is 3.5.
const LEGACY_BOUND = 32eps()

# The step-wise bound against VSPARK: twice the bound against v0.11.4, which VSPARK also meets.
# `test/verification/legacy_vprk_reference_tests.jl` tests that for the Gauss tableaus only.
const VSPARK_BOUND = 64eps()

maxdiff(a, b) = maximum(abs, a .- b)

# q and p of two solutions agree at every point up to round-off
function agree(a, b)
    eachindex(a.q) == eachindex(b.q) &&
        all(isapprox(a.q[n], b.q[n]; rtol = 8eps()) &&
                isapprox(a.p[n], b.p[n]; rtol = 8eps()) for n in eachindex(b.q))
end

const reference = integrate(ode, Gauss(8)).q[end]
const gauss2 = integrate(iode, VPRKpInternal(VPRKGauss(2)))

@testset "VPRKpInternal($label)" for (label, method, S, bound, R∞) in CASES
    sol = integrate(iode, VPRKpInternal(method))
    legacy = LEGACY_VPRK_V0114["VPRKpInternal($label)"]
    ϑ = zeros(2)
    # the default `f_abstol` of a system of (S+1)D unknowns, times two
    constraint_bound = 2 * max(8, (S + 1) * 2) * eps()

    # the internal projection of VSPARK, a second implementation, which integrates the IDAE
    tab = tableau(method)
    vspark = integrate(idae,
        TableauVSPARKInternalProjection(:pInternal, tab.q, tab.p, nullvector(method); R∞))

    @test sol.retcode == ReturnCode.Success
    @test vspark.retcode == ReturnCode.Success
    @test maxdiff(sol.q[end], reference) / maximum(abs, reference) < bound
    # the points of a solution are indexed 0:10, the points of the data 1:11
    @test eachindex(sol.q) == 0:10
    for n in eachindex(sol.q)
        @test maxdiff(sol.q[n], legacy.q[n + 1]) ≤ LEGACY_BOUND
        @test maxdiff(sol.p[n], legacy.p[n + 1]) ≤ LEGACY_BOUND
        @test maxdiff(sol.q[n], vspark.q[n]) ≤ VSPARK_BOUND
        @test maxdiff(sol.p[n], vspark.p[n]) ≤ VSPARK_BOUND
        functions(iode).ϑ(ϑ, sol.t[n], sol.q[n], zeros(2), parameters(iode))
        @test maxdiff(sol.p[n], ϑ) ≤ constraint_bound
    end
end

@testset "The forms of the method and of the problem" begin
    @test agree(integrate(iode, VPRKpInternal(Gauss(2))), gauss2)
    @test agree(integrate(iode, VPRKpInternal(TableauGauss(2))), gauss2)
    @test agree(integrate(lode, VPRKpInternal(VPRKGauss(2))), gauss2)
    @test !hasmethod(VPRKpInternal, Tuple{})
    # the keyword goes to the projection, not to VPRK
    @test initmethod(VPRKpInternal(Gauss(2); R∞ = 3), iode).R∞ == 3

    int = GeometricIntegrator(iode, VPRKpInternal(VPRKGauss(2)))
    @test agree(integrate(int), gauss2)
    @test agree(integrate(int), gauss2)
end

@testset "Properties" begin
    for (_, method, S, _, R∞) in CASES
        m = initmethod(VPRKpInternal(method), iode)
        @test m isa VPRKpInternal
        @test m.R∞ ≈ R∞ atol = 32eps()
        @test solversize(m, iode) == (S + 1) * 2
        @test GeometricIntegratorsBase.default_options(m, iode).f_abstol ==
              max(8, (S + 1) * 2) * eps()
    end
    m = VPRKpInternal(VPRKGauss(2))
    @test order(m) == 4
    @test isexplicit(m) == false
    @test isimplicit(m) == true
    @test isiodemethod(m) && islodemethod(m)
end

@testset "The projection parameter" begin
    # on Lobatto IIIA-IIIB, whose R(∞) is -1, another parameter gives another solution
    default = integrate(iode, VPRKpInternal(VPRKLobattoIIIAIIIB(2)))
    given = integrate(iode, VPRKpInternal(VPRKLobattoIIIAIIIB(2); R∞ = 1))
    @test default.retcode == ReturnCode.Success
    @test given.retcode == ReturnCode.Success
    @test maxdiff(default.q[end], given.q[end]) > 1e-7

    # R(∞) of Radau IIA is 0, which makes the step singular; the step loop warns
    singular = with_logger(
        () -> integrate(iode, VPRKpInternal(VPRKRadauIIA(2))), NullLogger())
    @test singular.retcode != ReturnCode.Success
    @test integrate(iode, VPRKpInternal(VPRKRadauIIA(2); R∞ = 1)).retcode ==
          ReturnCode.Success

    # R(∞) of the pair is no single value, so the constructor needs the parameter
    pair = VPRK(PartitionedTableau(TableauGauss(3), TableauRadauIIA(3)))
    @test_throws r"^ArgumentError: the projection parameters R\(∞\) of the tableaus q and p .* VPRKpInternal$" VPRKpInternal(pair)
    @test VPRKpInternal(pair; R∞ = 1).R∞ == 1

    # the default is computed from the tableau in the time type, not converted from Float64,
    # where it is 1 - 1.1e-16
    iodebig = iodeproblem(big.(q₀); timespan = big.(timespan), timestep = big(timestep),
        parameters = map(big, params))
    @test initmethod(VPRKpInternal(VPRKGauss(2)), iodebig).R∞ ≈ 1 atol = 1024eps(BigFloat)
end

@testset "Non-finite initial values" for x in (NaN, Inf)
    problem = iodeproblem([x, 1.0]; timespan, timestep, parameters = params)
    # the step loop warns about the failed solve
    sol = with_logger(() -> integrate(problem, VPRKpInternal(VPRKGauss(2))), NullLogger())
    @test sol.retcode == ReturnCode.Unstable
end

@testset "Single precision" begin
    iode32 = iodeproblem(Float32.(q₀); timespan = Float32.(timespan),
        timestep = Float32(timestep), parameters = map(Float32, params))
    # round-off of a few eps per step over 10 steps, the bound of `projections_vprk_tests.jl`
    for method in (VPRKpInternal(VPRKGauss(2)), VPRKpInternal(VPRKGauss(2); R∞ = 1.0),
        VPRKpInternal(VPRKGauss(2), Float32), VPRKpInternal(Gauss(2), Float32))
        sol = integrate(iode32, method)
        @test sol.retcode == ReturnCode.Success
        @test eltype(sol.q[end]) == Float32
        @test maximum(maxdiff(sol.q[n], gauss2.q[n]) for n in eachindex(gauss2.q)) <
              40eps(Float32)
        # the parameter follows the time type of the problem, as the tableau does
        @test initmethod(method, iode32).R∞ isa Float32
    end
    # a held tableau keeps its element type
    @test_throws r"^ArgumentError: the tableau of VPRK has the element type Float64 and the problem has the time type Float32" integrate(
        iode32, VPRKpInternal(VPRK(VPRKGauss(2))))
end

# The residual and the update against the equations of the method, on inputs where no two terms
# coincide: ϑ, f and g depend on t, q and v, the weights and the nodes of the two parts of the
# tableau differ, and x is no solution. The unknowns are V₁, …, V_S, then λ.
@testset "The equations in $D dimensions, null vector $d" for D in (1, 2),
    d in (nothing, [0.5, -2.0, 0.7])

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
    function g(g, t, q, v, λ, params)
        for k in eachindex(g)
            g[k] = (cos(t) + q[k]) * λ[k] + k * v[k]
        end
    end
    S = 3
    h = 0.5
    R = 0.3
    tab = PartitionedTableau(TableauGauss(S), TableauRadauIIA(S))
    problem = IODEProblem(ϑ, f, g, (0.0, 1.0), h, fill(0.3, D), fill(0.7, D);
        v̄ = (v, t, q, p, params) -> (v .= 0), f̄ = f)
    int = GeometricIntegrator(problem, VPRKpInternal(VPRK(tab, d); R∞ = R))
    @test length(nlsolution(int)) == (S + 1) * D

    x = [sin(3.0i) for i in 1:((S + 1) * D)]
    # t is the time at the end of the step, q and p are the solution at its start
    sol = (t = 0.9, q = [0.4, -0.6][1:D], p = [0.8, 0.5][1:D])
    ṽ = [1.3, -0.2][1:D]
    cache(int).ṽ .= ṽ

    evaluate(g, args...) = (y = zeros(D); g(y, args..., NamedTuple()); y)
    block(i) = x[(D * (i - 1) + 1):(D * i)]
    V, λ = [block(i) for i in 1:S], block(S + 1)
    a, ā, b, b̄, c = tab.q.a, tab.p.a, tab.q.b, tab.p.b, tab.q.c
    t = [sol.t - h + h * c[i] for i in 1:S]
    Q = [sol.q + h * sum(a[i, j] * V[j] for j in 1:S) + h * λ for i in 1:S]
    P = [evaluate(ϑ, t[i], Q[i], V[i]) for i in 1:S]
    F = [evaluate(f, t[i], Q[i], V[i]) for i in 1:S]
    G = sum(b[j] * evaluate(g, t[j], Q[j], V[j], λ) for j in 1:S)
    q = sol.q + h * sum(b[j] * V[j] for j in 1:S) + h * (1 + R) * λ
    p = sol.p + h * sum(b̄[j] * F[j] for j in 1:S) + h * (1 + R) * G
    stages = [sol.p - P[i] + h * sum(ā[i, j] * F[j] for j in 1:S) + h * G for i in 1:S]
    if !isnothing(d)
        # the multiplier μ of the null vector is eliminated by the equation of the second stage
        μ = b̄[2] / d[2] * stages[2]
        stages = [i == 2 ? sum(d[j] * V[j] for j in 1:S) : stages[i] - d[i] / b̄[i] * μ
                  for i in 1:S]
    end
    expected = vcat(stages..., p - evaluate(ϑ, sol.t, q, ṽ))

    # The working type, and another type, for which the solver evaluates the Jacobian on a cache
    # of its own: the extrapolated velocity comes from the cache of the working type.
    @test length(methods(GeometricIntegrators.Integrators.residual_correction!)) == 1
    for T in (Float64, BigFloat)
        r = zeros(T, length(x))
        residual!(r, T.(x), sol, NamedTuple(), int)
        # round-off of sums of about ten terms of size up to 100
        @test maxdiff(r, expected) < 256eps()
        if !isnothing(d)
            @test maxdiff(cache(int, T).μ, μ) < 256eps()
        end
    end

    # vectors of unequal lengths are refused, whichever of the two is too long
    N = length(x)
    for (nb, nx) in ((N, N + 1), (N + 1, N))
        @test_throws r"^AssertionError: axes\(x\) == axes\(b\)" residual!(
            zeros(nb), zeros(nx), sol, NamedTuple(), int)
    end

    # The cache holds the stages of another vector, so the update must evaluate those of x.
    residual!(zero(x), 2x, sol, NamedTuple(), int)
    update!(sol, NamedTuple(), x, int)
    @test maxdiff(sol.q, q) < 256eps()
    @test maxdiff(sol.p, p) < 256eps()
end

@testset "The initial guess" begin
    # The guess has the extrapolated velocities and λ = 0, so its residual is the error of the
    # extrapolation, far below the size 1 of the velocities.
    int = GeometricIntegrator(iode, VPRKpInternal(VPRKGauss(2)))
    step = solutionstep(int, gauss2[0])
    reset!(step, timestep)
    x = nlsolution(int)
    x .= NaN
    initial_guess!(current(step), history(step), parameters(iode), int)
    @test all(iszero, x[5:6])
    r = zero(x)
    residual!(r, x, current(step), parameters(iode), int)
    @test maximum(abs, r) < 1e-5
    # The velocities at the stages c₁ < c₂ and at the end of the step, against difference
    # quotients of second and of first order in Δt.
    v = (gauss2.q[1] - gauss2.q[0]) / timestep
    @test maxdiff((x[1:2] + x[3:4]) / 2, v) < timestep^2
    @test maxdiff(x[1:2], x[3:4]) > timestep / 10
    @test maxdiff(cache(int).ṽ, v) < timestep
end
