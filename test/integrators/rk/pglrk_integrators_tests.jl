using GeometricIntegrators
using GeometricEquations
using GeometricSolutions
using Test

import GeometricIntegratorsBase as GIB
import GeometricSolvers as GS

using GeometricIntegrators.Integrators: pglrk_step_status, pglrk_itp_options

# The pendulum v = (q₂, −sin q₁), an ODE with the energy h = q₂²/2 − cos q₁ as its invariant,
# q₀ = (1, 0.5), Δt = 0.1 unless `dt` is given.
pend_v!(v, t, q, params) = (v[1] = q[2]; v[2] = -sin(q[1]); nothing)
pend_h(t, q, params) = q[2]^2 / 2 - cos(q[1])
function pendulum(T = Float64; h = pend_h, n = 20, dt = T(1) / 10)
    ODEProblem(pend_v!, (zero(T), T(n) * dt), dt, T[1, 1 // 2]; invariants = (h = h,))
end

function energy_error(sol, h)
    maximum(abs(h(0, q, nothing) - h(0, sol.q[0], nothing)) for q in sol.q)
end
nfallback(int) = GIB.cache(int).nfallback
statuses(sol) = Vector{GS.SolverStatus{Float64}}(undef, ntime(sol))

# `ftol = 8eps·max(|h₀|, 1) ≈ 1.8e-15` is the residual that ITP accepts; the bound 1e-12 leaves
# room for the tolerance of the stage solve at the accepted λ, and fails when `ftol` grows by 1e6.
# The final solve at the accepted λ repeats the stage solve of that trial λ from the same start,
# so the energy error of a step is the residual that ITP accepted: within `ftol` by its residual
# test, or within the slope of the residual times the width `16eps·λmax` of its width stop, far
# below `ftol`. The bound `2ftol` holds for both. A looser `f_reltol` or `x_reltol` of ITP leaves
# the energy error of this fixture unchanged, so the testset "the options of ITP" checks both.
@testset "$(rpad("PGLRK: a root in the bracket at every step",80))" begin
    prob = pendulum()
    int = GeometricIntegrator(prob, PGLRK(3))
    sol = GeometricSolution(prob)
    integrate!(sol, int)
    @test sol.retcode === GeometricSolutions.ReturnCode.Success
    @test nfallback(int) == 0
    @test energy_error(sol, pend_h) ≤ 1e-12
    ftol = 8eps() * max(abs(pend_h(0, sol.q[0], nothing)), 1)
    @test energy_error(sol, pend_h) ≤ 2ftol
end

# With λmax = 1e-14 the energy residual has one sign on the bracket, so ITP returns NOBRACKET: the
# step falls back to λ = 0, the plain Gauss step, and returns the status of its stage solves, never
# the interval status (GeometricIntegratorsBase refuses NOBRACKET as a step status). PGLRK's
# coefficients at λ = 0 equal Gauss's to 2e-15 (`pglrk_coefficients_tests.jl`), so the solutions
# agree to the stage solves' tolerance; 1e-12 bounds that. With λmax = 1 the residual has one sign
# on the wide bracket too, and ITP's end ±1 is far from λ = 0, so only this run fails when the step
# keeps ITP's x after NOBRACKET; a step at ±1e-14 differs from Gauss's by less than 1e-12.
@testset "$(rpad("PGLRK: no root in the bracket",80))" begin
    prob = pendulum()
    gauss = integrate(prob, Gauss(3))
    for λmax in (1e-14, 1.0)
        int = GeometricIntegrator(prob, PGLRK(3; λmax = λmax))
        sol = GeometricSolution(prob)
        rec = statuses(sol)
        integrate!(sol, int; record = rec)
        @test sol.retcode === GeometricSolutions.ReturnCode.Success
        @test nfallback(int) == 20
        @test maximum(maximum(abs.(sol.q[n] - gauss.q[n])) for n in 1:20) ≤ 1e-12
        @test all(s.code == GS.SUCCESS && s.iterations ≥ 1 for s in rec)
    end
end

# An energy that is NaN at its `NANAT[]`-th call after h₀ in each step: 2 is the lower end −λmax,
# which ITP evaluates first, and 1 the probe at λ = 0. The calls of h in one step are h₀ (on the
# problem's own initial q, which resets the count), the probe at λ = 0, then ITP's ends. A NaN
# residual fails the step: the run ends with Unstable before the step is copied, and the step is
# no fall-back.
const ICQ = Ref{Any}(nothing)
const CALLS = Ref(0)
const NANAT = Ref(2)
function h_nan(t, q, params)
    q === ICQ[] && (CALLS[] = 0; return pend_h(t, q, params))
    CALLS[] += 1
    CALLS[] == NANAT[] ? oftype(q[1], NaN) : pend_h(t, q, params)
end

@testset "$(rpad("PGLRK: a non-finite energy residual at a bracket end",80))" begin
    for nanat in (2, 1)
        NANAT[] = nanat
        prob = pendulum(; h = h_nan)
        ICQ[] = initial_conditions(prob).q
        int = GeometricIntegrator(prob, PGLRK(3))
        sol = GeometricSolution(prob)
        q₁ = copy(sol.q[1])
        @test_logs (:warn,) match_mode=:any integrate!(sol, int)
        @test sol.retcode === GeometricSolutions.ReturnCode.Unstable
        @test sol.stats.nnonfinite == 1
        @test sol.stats.naccept == 0
        @test nfallback(int) == 0
        @test isequal(sol.q[1], q₁)
    end
end

# An energy that is NaN, Inf or −Inf on the problem's initial q, so that h₀ and the residual at
# every λ are not finite: the step fails at the probe at λ = 0, before ITP's options are built.
const H₀ = Ref(NaN)
h_start(t, q, params) = q === ICQ[] ? oftype(q[1], H₀[]) : pend_h(t, q, params)

@testset "$(rpad("PGLRK: a non-finite reference energy",80))" begin
    for h₀ in (NaN, Inf, -Inf)
        H₀[] = h₀
        prob = pendulum(; h = h_start)
        ICQ[] = initial_conditions(prob).q
        int = GeometricIntegrator(prob, PGLRK(3))
        sol = GeometricSolution(prob)
        @test_logs (:warn,) match_mode=:any integrate!(sol, int)
        @test sol.retcode === GeometricSolutions.ReturnCode.Unstable
        @test sol.stats.nnonfinite == 1
        @test sol.stats.naccept == 0
        @test nfallback(int) == 0
    end
end

# The linear oscillator with h = (q₁² + q₂²)/2 + q₁q₂, which the flow does not conserve, in a
# bracket without a root: each step solves the stage equations four times (the probe at λ = 0,
# ITP's two ends, the final solve at λ = 0), each in one Newton iteration because the stage
# system is linear. Each solve evaluates h once; the h₀ call on the initial q is not counted.
osc_v!(v, t, q, params) = (v[1] = q[2]; v[2] = -q[1]; nothing)
osc_h(t, q, params) = (q[1]^2 + q[2]^2) / 2 + q[1] * q[2]
const OSCQ = Ref{Any}(nothing)
const NSOLVES = Ref(0)
function h_count(t, q, params)
    q === OSCQ[] || (NSOLVES[] += 1)
    osc_h(t, q, params)
end

@testset "$(rpad("PGLRK: the step counts every stage solve",80))" begin
    osc = ODEProblem(osc_v!, (0.0, 1.0), 0.1, [1.0, 0.5]; invariants = (h = h_count,))
    OSCQ[] = initial_conditions(osc).q
    int = GeometricIntegrator(osc, PGLRK(3; λmax = 1e-14))
    sol = GeometricSolution(osc)
    rec = statuses(sol)
    NSOLVES[] = 0
    integrate!(sol, int; record = rec)
    @test sol.retcode === GeometricSolutions.ReturnCode.Success
    @test all(s.iterations == 4 for s in rec)
    @test NSOLVES[] == 40
    @test sol.stats.nnonliniter == 40
    @test nfallback(int) == 10
end

# The step's status merges the probes and the final solve: the counts are summed, and the code
# is the final solve's unless the folded probes end the step (NONFINITE or SINGULAR).
@testset "$(rpad("PGLRK: the code of the step's status",80))" begin
    # `sf` step-rule failures, `jv` Jacobian–vector products and the residual norm `fn`,
    # distinct in the probes and the final solve, so that a count taken from one of them alone
    # differs from the sum, and the larger residual norm of the probes differs from the final's
    function st(code, it, sf, jv, fn)
        GS.SolverStatus{Float64}(
            code, Int16(it + 1), Int32(it), fn, Float64(it), Int32(sf),
            false, false, Int16(jv), Int32(-1), NaN, NaN, NaN, false, false)
    end

    s = pglrk_step_status(st(GS.MAXITERS, 3, 2, 7, 0.5), st(GS.SUCCESS, 1, 1, 3, 0.25))
    @test s.code == GS.SUCCESS
    @test s.iterations == 4
    @test s.f_calls == 6
    @test s.step_failures == 3
    @test s.jvp_calls == 10
    @test s.stepnorm == 1
    @test s.fnorm == 0.25

    s = pglrk_step_status(st(GS.SINGULAR, 1, 1, 5, 0.5), st(GS.SUCCESS, 1, 4, 2, 0.25))
    @test s.code == GS.SINGULAR
    @test s.iterations == 2
    @test s.step_failures == 5
    @test s.jvp_calls == 7

    s = pglrk_step_status(st(GS.SUCCESS, 2, 3, 4, 0.75), st(GS.MAXITERS, 5, 2, 6, 0.125))
    @test s.code == GS.MAXITERS
    @test s.iterations == 7
    @test s.step_failures == 5
    @test s.jvp_calls == 10
    @test s.stepnorm == 5
    @test s.fnorm == 0.125
end

# The options of ITP, in the working type: `ftol` is the only bound of the residual test, and the
# width tolerance is 8eps relative to the bracket. A looser `f_reltol` or `x_reltol` lets ITP stop
# at a λ whose energy residual exceeds `ftol`.
@testset "$(rpad("PGLRK: the options of ITP",80))" begin
    for T in (Float64, Float32)
        ftol = 8eps(T) * T(1.5)
        o = pglrk_itp_options(ftol)
        @test o isa GS.Options{T}
        @test o.f_abstol === ftol
        @test o.f_reltol === zero(T)
        @test o.x_abstol === zero(T)
        @test o.x_reltol === 8eps(T)
    end
end

# A record whose entries keep the type of the status that the step returns, before any
# conversion to the element type of the record.
struct StatusTypes{T} <: AbstractVector{GS.SolverStatus{T}}
    types::Vector{DataType}
end
StatusTypes{T}(n::Int) where {T} = StatusTypes{T}(fill(Nothing, n))
Base.size(r::StatusTypes) = size(r.types)
Base.getindex(r::StatusTypes, n::Int) = error("StatusTypes keeps types only")
Base.setindex!(r::StatusTypes, s, n::Int) = (r.types[n] = typeof(s); s)

@testset "$(rpad("PGLRK: λmax and Float32",80))" begin
    # s = 3, so that the assertion s ≥ 3 of `CoefficientsPGLRK` does not fire first
    @test_throws "λmax must be positive" PGLRK(3; λmax = 0.0)
    @test_throws AssertionError PGLRK(3; λmax = 0.0)
    # λmax is positive in the element type of the coefficients: 1e-50 rounds to 0 in Float32
    @test_throws "λmax must be positive" PGLRK(3, Float32; λmax = 1e-50)
    @test PGLRK(3, Float32; λmax = 1e-30).λmax === 1.0f-30
    # the bracket [-λmax, +λmax] needs a finite width in the element type of the coefficients
    for (T, λmax) in ((Float64, Inf), (Float64, floatmax()), (Float32, floatmax(Float32)),
        (Float32, 1e300))
        @test_throws "2λmax must be finite" PGLRK(3, T; λmax = λmax)
    end
    @test PGLRK(3; λmax = floatmax() / 4).λmax == floatmax() / 4

    # ftol = 8eps(Float32) ≈ 9.5e-7, and the Float32 stage solve's own tolerance
    prob = pendulum(Float32; n = 10)
    int = GeometricIntegrator(prob, PGLRK(3, Float32))
    sol = GeometricSolution(prob)
    rec = StatusTypes{Float32}(ntime(sol))
    integrate!(sol, int; record = rec)
    @test sol.retcode === GeometricSolutions.ReturnCode.Success
    @test eltype(sol.q[end]) === Float32
    @test all(==(GS.SolverStatus{Float32}), rec.types)
    @test energy_error(sol, pend_h) ≤ 1.0f-5

    # At Δt = 0.8, plain Gauss drifts above ftol, so ITP runs in Float32: more than two calls of h
    # per step (h₀ and the probe at λ = 0 alone are two), and a root on some steps.
    hcalls = Ref(0)
    prob = pendulum(Float32; n = 10, dt = 0.8f0,
        h = (t, q, params) -> (hcalls[] += 1; pend_h(t, q, params)))
    int = GeometricIntegrator(prob, PGLRK(3, Float32))
    sol = GeometricSolution(prob)
    rec = StatusTypes{Float32}(ntime(sol))
    hcalls[] = 0
    integrate!(sol, int; record = rec)
    @test sol.retcode === GeometricSolutions.ReturnCode.Success
    @test eltype(sol.q[end]) === Float32
    @test all(==(GS.SolverStatus{Float32}), rec.types)
    @test hcalls[] > 2 * ntime(sol)
    @test nfallback(int) < ntime(sol)
end
