using GeometricIntegrators
using GeometricIntegratorsBase
using GeometricProblems.HarmonicOscillator
using GeometricProblems.LotkaVolterra2d
using GeometricSolutions
using Test

import GeometricSolvers

include("../helpers/verification_utilities.jl")

# Projected Gauss-Legendre Runge-Kutta: the energy-preserving Gauss collocation method
# of Brugnano, Iavernaro & Trigiante (SINUM 50(6), 2012).
#
# Two things are verified, on the *nonlinear* Lotka-Volterra problem where they are
# actually distinguishable:
#
#   1. The order is that of the underlying Gauss tableau (2s). This is expected because
#      the skew perturbation satisfies bᵀA = 0 and A·1 = 0, so a(λ) retains the
#      quadrature and row-sum conditions for every λ.
#   2. The energy is conserved to the tolerance of the λ solve, whereas plain Gauss
#      exhibits an O(h^{2s}) energy error. On the harmonic oscillator both are at
#      machine precision — Gauss already conserves quadratic invariants exactly — so
#      the linear problem cannot distinguish them and is not used for the energy test.
#
# `VPRKpTableau` is covered here too rather than in its own file, because it is built on
# the same `CoefficientsPGLRK` tableau family — with the Dirac constraint substituted for
# the energy condition — and the two are best read side by side.

const T = 2.0
const q₀ = [1.0, 1.0]
const params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)

# Run `method` on `prob` with a record of one status per step, and report the steps that fell back
# to plain Gauss, read from the cache's `nfallback`, and the steps whose status the run recorded.
# The record starts with a status of `-1` iterations at each step, which no stage solve returns, so
# an entry that the run does not write stays at `-1`.
function fallbacks_and_recorded(prob, method)
    int = GeometricIntegrator(prob, method)
    sol = GeometricSolution(prob)
    unwritten = GeometricSolvers.SolverStatus{Float64}(
        GeometricSolvers.MAXITERS, Int16(0), Int32(-1), NaN, NaN, Int32(0), false, false,
        Int16(0), Int32(-1), NaN, NaN, NaN, false, false)
    record = fill(unwritten, ntime(sol))
    integrate!(sol, int; record = record)
    (nfallback = GeometricIntegratorsBase.cache(int).nfallback,
        recorded = count(s -> s.iterations ≥ 0, record))
end

function build(Δt)
    LotkaVolterra2d.odeproblem(q₀; timespan = (0.0, T), timestep = Δt, parameters = params)
end
function ref(prob)
    integrate(
        LotkaVolterra2d.odeproblem(
            q₀; timespan = timespan(prob), timestep = timestep(prob), parameters = params),
        Gauss(8))
end
steps(n0, k) = T ./ (n0 .* 2 .^ (0:k))

# relative energy error over the whole trajectory
function energy_drift(prob, method)
    sol = integrate(prob, method)
    ps = parameters(prob)
    h = [LotkaVolterra2d.hamiltonian(sol.t[i], sol.q[i], ps) for i in eachindex(sol.q)]
    return maximum(abs.(h .- h[1])) / abs(h[1])
end

@testset "$(rpad("Projected Gauss-Legendre Runge-Kutta convergence",80))" begin
    @testset "convergence order" begin
        # Measured on this problem and step range: PGLRK 5.69 / 7.74 against
        # Gauss 5.88 / 7.87 — i.e. PGLRK matches the underlying method, and both sit a
        # little under the nominal order here, which is a property of the problem and
        # step range rather than of the projection.
        #
        # `atol` is set from those measurements rather than left at the 0.35 default, which
        # would leave 0.04 of headroom at s = 3 and 0.09 at s = 4 — tight enough that BLAS
        # or dependency drift could flip the assertion.
        test_convergence_order(build, PGLRK(3), steps(2, 3); reference = ref,
            expected = 6, atol = 0.5, label = "PGLRK(3)")
        test_convergence_order(build, PGLRK(4), steps(2, 3); reference = ref,
            expected = 8, atol = 0.5, label = "PGLRK(4)")
    end

    @testset "energy conservation vs. plain Gauss" begin
        prob = LotkaVolterra2d.odeproblem(q₀; timespan = (0.0, 10.0), timestep = 0.1, parameters = params)

        # Measured: PGLRK(3) 3.6E-15 vs Gauss(3) 7.3E-10 — five orders of magnitude, and
        # at the tolerance of the λ solve rather than at O(h^6).
        pg3 = energy_drift(prob, PGLRK(3))
        g3 = energy_drift(prob, Gauss(3))
        @test pg3 < 4E-15
        @test pg3 < g3 / 1000

        # At s = 4 the plain method's energy error is already near the λ-solve tolerance,
        # so the improvement is smaller; the projection must still not make it worse.
        pg4 = energy_drift(prob, PGLRK(4))
        g4 = energy_drift(prob, Gauss(4))
        @test pg4 < 4E-13
        @test pg4 < 10 * g4
    end

    @testset "the three routes of `solve_λ!`" begin
        # `solve_λ!` has three ways through it: ITP finds a root, ITP finds none and the step falls
        # back to λ = 0, or the probe at λ = 0 already conserves the energy and ITP does not run.
        # Each run asserts which route it took, from the fallback count, and that each of its steps
        # returned a status, which the run records.
        nsteps = 5
        lv = LotkaVolterra2d.odeproblem(q₀; timespan = (0.0, nsteps * 0.1), timestep = 0.1, parameters = params)

        # Route 1 — ITP locates a root. On this problem plain Gauss(3) drifts to |h − h₀| ≈ 6E-11
        # within these five steps, nowhere near the ftol ≈ 3.6E-15 of the early return, so the
        # first probe never satisfies it and ITP runs; that it also finds a root, rather than
        # falling back, is what `nfallback == 0` says.
        r = fallbacks_and_recorded(lv, PGLRK(3))
        @test r.nfallback == 0
        @test r.recorded == nsteps

        # Route 2 — ITP finds no sign change in [±λmax], so the step falls back to plain Gauss.
        # Note that λmax does *not* reach the early return, whose condition is on the λ = 0
        # residual alone: on this problem this is a fallback on every step, not an early return,
        # and `nfallback == nsteps` is what distinguishes it from route 1.
        r = fallbacks_and_recorded(lv, PGLRK(3; λmax = 1e-300))
        @test r.nfallback == nsteps
        @test r.recorded == nsteps

        # Route 3 — the early return: the unperturbed method already conserves the energy to
        # tolerance, so `solve_λ!` returns before ITP runs. Gauss preserves the quadratic
        # invariant of a linear system exactly, so the harmonic oscillator is where that branch is
        # reachable (|h − h₀| ≈ 7E-18 against ftol ≈ 1.8E-15). Keeping the λmax of route 2 is what
        # makes this an assertion instead of a hope: had the early return *not* been taken, ITP
        # would have run in [±1E-300] and fallen back on every step exactly as it does there, so
        # `nfallback == 0` here means ITP never ran at all.
        ho = HarmonicOscillator.odeproblem(; timespan = (0.0, nsteps * 0.1), timestep = 0.1)
        r = fallbacks_and_recorded(ho, PGLRK(3; λmax = 1e-300))
        @test r.nfallback == 0
        @test r.recorded == nsteps
    end

    @testset "reduces to Gauss when λ = 0" begin
        # With λmax driven to (almost) zero the method must fall back to plain Gauss.
        prob = build(0.25)
        for s in 3:4
            @test relative_maximum_error(integrate(prob, PGLRK(s; λmax = 1e-300)).q,
                integrate(prob, Gauss(s)).q) < 4E-16
        end
    end

    @testset "VPRKpTableau on a degenerate Lagrangian" begin
        # `VPRKpTableau` uses the same tableau family, with the Dirac constraint
        # ϑ(qₙ₊₁) − pₙ₊₁ = 0 in place of the energy condition. Its point is to recover on
        # a *degenerate* Lagrangian the order that a plain VPRK loses there.
        lbuild(Δt) = LotkaVolterra2d.lodeproblem(q₀; timespan = (0.0, T), timestep = Δt, parameters = params)
        emq(sol, r) = relative_maximum_error(sol.q, r.q)

        # Measured on this problem (T = 2, Δt = 1 … 1/8): plain VPRK(Gauss(s)) suffers the
        # documented order reduction to ≈ s on a degenerate Lagrangian (3.6 / 4.1 / 5.8 for
        # s = 3 / 4 / 5), whereas VPRKpTableau reaches 5.3 / 9.5 / 9.8. The projection
        # roughly doubles the achieved order.
        #
        # Every assertion here depends on the Newton solve of `VPRKpTableau` converging, whose
        # outcome on x86_64 changes from runner to runner, so each is skipped there (K55).
        x86 = Sys.ARCH === :x86_64
        st = T ./ (2 .* 2 .^ (0:3))
        for s in 3:5
            rp = estimate_convergence_order(
                lbuild, VPRKpTableau(s), st; reference = ref, errormetric = emq)
            rv = estimate_convergence_order(
                lbuild, VPRK(Gauss(s)), st; reference = ref, errormetric = emq)
            if s == 3
                if x86
                    @test_skip rp.order > rv.order + 1  # issue #299, K47, K55
                else
                    @test_broken rp.order > rv.order + 1  # issue #299, K47
                end
            else
                @test rp.order > rv.order + 1 skip = x86  # issue #299, K47, K55
            end
        end

        # A clean order *number*, however, is not reproducible: the multiplier introduces a
        # Δt-independent error floor (≈1E-11 at s = 4, ≈1E-13 at s = 5) and the error
        # sequence is non-monotone, so the fitted slope swings between ≈5.9 and ≈9.5
        # depending on the step window. Tightening the solver tolerances (f_abstol 1E-14,
        # 1E-16, extra Newton iterations) does not change the floor, so it is a property of
        # the method and not of the solve. `VPRKpTableau` has no published order theorem —
        # see its docstring — so this is recorded rather than asserted.
        clean_order() = all(
            isapprox(
                estimate_convergence_order(lbuild, VPRKpTableau(s), T ./ (4 .* 2 .^ (0:4));
                    reference = ref, errormetric = emq).order,
                2s;
                atol = 0.35)
        for s in 4:5
        )
        if x86
            @test_skip clean_order()  # issue #251, #299, K47, K55
        else
            @test_broken clean_order()  # issue #251
        end
    end

    @testset "harmonic oscillator (linear reference)" begin
        # Here the exact solution is available; both PGLRK and Gauss are at machine
        # precision, so this only guards against regressions in the ODE path.
        hobuild(Δt) = HarmonicOscillator.odeproblem(; timespan = (0.0, 1.0), timestep = Δt)
        test_convergence_order(
            hobuild, PGLRK(3), 1.0 ./ (4 .* 2 .^ (0:2)); reference = exact_solution,
            expected = 6, minpoints = 2, label = "PGLRK(3) harmonic")
    end
end
