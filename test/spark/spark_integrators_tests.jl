using GeometricIntegrators
using GeometricIntegrators.SPARK
using GeometricProblems.LotkaVolterra2d
using LinearAlgebra
using Logging
using RungeKutta
import GeometricIntegratorsBase
using Test

const t₀ = 0.0
const q₀ = [1.0, 1.0]
const params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)

const Δt = 0.01
const nt = 10
const tspan = (t₀, Δt * nt)

ode = odeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
hdae = hdaeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
idae = idaeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
pdae = pdaeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
ldae = ldaeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
ldae_slrk = ldaeproblem_slrk(q₀; timespan = tspan, timestep = Δt, parameters = params)

ref = integrate(ode, Gauss(8))

# Several known-broken / order-reduced SPARK methods below genuinely diverge, hit singular
# stage systems, or reduce order (see the "SPARK suite" section of docs/src/audit.md). The
# integration loop of GeometricIntegratorsBase warns at a failed step, naming the time step
# and the status code of GeometricSolvers; a step whose status is `SINGULAR` or `NONFINITE`
# ends the run, and the trajectory is valid up to the step before. These warnings are correct
# symptoms of the known-broken methods and are left in place.

# Where the mechanism is unambiguous, the known-broken cases below assert *why* each fails
# rather than merely that it is inaccurate, by the status code of the first step: a
# structurally singular stage system gives `SINGULAR`, where the LU factorisation meets an
# exact zero pivot, or `NONFINITE`, where the factorisation passes and the Newton step or
# the residual is not finite; which of the two a case gives depends on rounding, so both
# codes are accepted. An order-deficient/unstable method whose per-step
# solves are healthy gives `SUCCESS`. `step_status` drives one step manually and returns the
# `GeometricSolvers.SolverStatus` that `integrate!(solstep, int)` returns. The remaining
# cases are only *marginally* singular — they converge or fail depending on rounding — so
# neither assertion is reliable and they stay `@test_broken`.
import GeometricSolutions: ReturnCode
import GeometricSolvers
function step_status(prob, method)
    int = GeometricIntegrator(prob, method)
    ss = GeometricIntegratorsBase.solutionstep(int, GeometricIntegratorsBase.initialstate(prob))
    GeometricIntegratorsBase.reset!(ss, Δt)
    GeometricIntegratorsBase.integrate!(ss, int)
end
issingular(status) = status.code in (GeometricSolvers.SINGULAR, GeometricSolvers.NONFINITE)

@testset "$(rpad("SLRK integrators",80))" begin
    sol = integrate(ldae_slrk, SLRKLobattoIIIAB(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(ldae_slrk, SLRKLobattoIIIAB(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae_slrk, SLRKLobattoIIIAB(4))
    @test relative_maximum_error(sol.q, ref.q) < 1E-15

    sol = integrate(ldae_slrk, SLRKLobattoIIIBA(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(ldae_slrk, SLRKLobattoIIIBA(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae_slrk, SLRKLobattoIIIBA(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(ldae_slrk, SLRKLobattoIIICC̄(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(ldae_slrk, SLRKLobattoIIICC̄(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae_slrk, SLRKLobattoIIICC̄(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(ldae_slrk, SLRKLobattoIIIC̄C(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(ldae_slrk, SLRKLobattoIIIC̄C(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae_slrk, SLRKLobattoIIIC̄C(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(ldae_slrk, SLRKLobattoIIID(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(ldae_slrk, SLRKLobattoIIID(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae_slrk, SLRKLobattoIIID(4))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    sol = integrate(ldae_slrk, SLRKLobattoIIIE(2))
    @test relative_maximum_error(sol.q, ref.q) < 4E-7

    sol = integrate(ldae_slrk, SLRKLobattoIIIE(3))
    @test relative_maximum_error(sol.q, ref.q) < 8E-12

    sol = integrate(ldae_slrk, SLRKLobattoIIIE(4))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15
end

@testset "$(rpad("SLRK stage-Jacobian conditioning (finding S10)",80))" begin

    # The null-vector multiplier μ must enter the primary-constraint residual row only.
    # Until the fifth pass it was added to the momentum-stage row as well; since that
    # row lives in Z-space (P = p + h·Z), the same coefficient there carries an extra
    # factor h, the two contributions combine to (1-h)·μ·dᵢ/b̄ᵢ, and the μ column of
    # the stage Jacobian drops out of the reduced system at Δt = 1 — making it exactly
    # singular there and ill-conditioned nearby.
    #
    # The integrator tests above run at Δt = 0.01, where this is invisible, and the
    # solver still converges at Δt = 0.99 either way, so only the conditioning of the
    # stage Jacobian discriminates. With this central-difference stencil, measured over
    # the twelve cases below:
    #
    #             |      Δt = 0.99      |        Δt = 1
    #   with bug  |  1.2e3 … 6.5e4      |  7.7e10 … 2.0e12
    #   fixed     |  2.1e1 … 1.6e3      |  2.1e1 … 2.6e3
    #
    # So it is the Δt = 1 row that carries the regression — every one of the twelve
    # breaches the 1e4 bound there — while at Δt = 0.99 only two of them do
    # (SLRKLobattoIIIC̄C(2) at 2.0e4 and SLRKLobattoIIICC̄(3) at 6.5e4). The Δt = 0.99
    # assertions are kept because the 1/(1-Δt) growth is the signature, but they are not
    # what makes the test fail. Worst case for the fixed code anywhere on
    # Δt ∈ {0.1, 0.5, 0.9, 0.99, 1.0} is 2.6e3, i.e. the bound clears it by a factor of
    # four. (The 1e11 is the stencil's noise floor standing in for an exactly singular
    # matrix — step 2 of `scripts/slrk_verification.jl` differentiates exactly and gets
    # 3.1e17. Either way the bound separates fixed from buggy by seven orders of
    # magnitude at Δt = 1, so the cheap stencil is enough for a regression test.)

    "central-difference stage Jacobian of `residual!` at the initial guess"
    function stage_jacobian(method, Δt)
        prob = ldaeproblem_slrk(q₀; timespan = (t₀, t₀ + 10Δt), timestep = Δt, parameters = params)
        int = GeometricIntegrator(prob, method)
        solstep = GeometricIntegratorsBase.solutionstep(int, GeometricIntegratorsBase.initialstate(prob))
        GeometricIntegratorsBase.reset!(solstep, Δt)

        sol = GeometricIntegratorsBase.current(solstep)
        prm = GeometricIntegratorsBase.parameters(solstep)
        GeometricIntegratorsBase.initial_guess!(sol, GeometricIntegratorsBase.history(solstep), prm, int)

        x = copy(GeometricIntegratorsBase.nlsolution(int))
        n = length(x)
        J = zeros(n, n)
        rp = zeros(n)
        rm = zeros(n)
        ε = 1e-7
        for j in 1:n
            xp = copy(x)
            xp[j] += ε
            xm = copy(x)
            xm[j] -= ε
            GeometricIntegratorsBase.residual!(rp, xp, sol, prm, int)
            GeometricIntegratorsBase.residual!(rm, xm, sol, prm, int)
            J[:, j] .= (rp .- rm) ./ (2ε)
        end
        J
    end

    for ctor in (SLRKLobattoIIIAB, SLRKLobattoIIIBA, SLRKLobattoIIICC̄,
            SLRKLobattoIIIC̄C, SLRKLobattoIIID, SLRKLobattoIIIE),
        s in (2, 3)

        for Δt in (0.99, 1.0)
            @test cond(stage_jacobian(ctor(s), Δt)) < 1E4
        end
    end
end

@testset "$(rpad("SPARK solver size (finding S18)",80))" begin

    # Two invariants that were both broken and both invisible.
    #
    # First: `solversize` must be the *same* generic function the rest of the package
    # extends. `src/SPARK.jl` did not import it from GeometricIntegratorsBase, so the ten
    # definitions in `src/spark/` built a second, unrelated function under the same name —
    # GeometricIntegratorsBase.solversize covered every non-SPARK method and raised a
    # MethodError on every SPARK one.
    #
    # Second: `solversize` must be the full length of the solver's unknown vector. The
    # null-vector multiplier μ contributes D unknowns, and that term used to be added by
    # the cache constructor rather than by `solversize`, so the length was defined in two
    # files at once with nothing checking they agreed. Before the fix the two differed by
    # exactly D for every method carrying a null vector — e.g. 16 against 18 for
    # SLRKLobattoIIID(2) and for TableauVSPARKLobattoIIIAB(2).

    @test GeometricIntegrators.SPARK.solversize === GeometricIntegratorsBase.solversize

    # one method per family; both null-vector branches, and the `true` branch on two
    # different families so it is not just an SLRK property
    solver_size_cases = (
        (idae, SPARKGLRK(1), false),
        (idae, VSPARK(SPARKGLRKLobattoIIIAIIIB(1)), false),
        (idae, TableauVSPARKGLRKpMidpoint(1), false),
        (idae, TableauVSPARKGLRKpSymmetric(2), false),
        (idae, TableauVSPARKLobattoIIIAB(2), true),
        (pdae, TableauHPARKGLRK(1), false),
        (ldae_slrk, SLRKLobattoIIID(2), true),
        (ldae_slrk, SLRKLobattoIIIAB(3), true)
    )

    for (prob, method, hasnull) in solver_size_cases
        int = GeometricIntegrator(prob, method)
        @test GeometricIntegrators.SPARK.hasnullvector(method) == hasnull
        @test GeometricIntegratorsBase.solversize(method, prob) ==
              length(GeometricIntegratorsBase.nlsolution(int))
    end
end

@testset "$(rpad("SPARK integrators",80))" begin
    sol = integrate(idae, SPARKGLRK(1))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(idae, SPARKGLRK(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(idae, SPARKGLVPRK(1))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(idae, SPARKGLVPRK(2))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, SPARKLobABC(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, SPARKLobABC(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(idae, SPARKLobABC(4))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    sol = integrate(idae, SPARKLobABD(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, SPARKLobABD(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(idae, SPARKLobABD(4))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    sol = integrate(idae, SPARKLobattoIIIAIIIB(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(idae, SPARKLobattoIIIAIIIB(4))
    @test relative_maximum_error(sol.q, ref.q) < 8E-10

    sol = integrate(idae, SPARKGLRKLobattoIIIAIIIB(1))
    @test relative_maximum_error(sol.q, ref.q) < 8E-4

    sol = integrate(idae, SPARKGLRKLobattoIIIAIIIB(2))
    @test relative_maximum_error(sol.q, ref.q) < 4E-4

    # order reduction: accuracy plateaus ~2E-4, does not improve with s
    sol = integrate(idae, SPARKGLRKLobattoIIIAIIIB(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-4

    sol = integrate(idae, SPARKGLRKLobattoIIIBIIIA(1))
    @test relative_maximum_error(sol.q, ref.q) < 4E-4

    sol = integrate(idae, SPARKGLRKLobattoIIIBIIIA(2))
    @test relative_maximum_error(sol.q, ref.q) < 4E-4

    # order reduction: accuracy plateaus ~2E-4, does not improve with s
    sol = integrate(idae, SPARKGLRKLobattoIIIBIIIA(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-4

    # --- known-broken (see docs/src/audit.md) ---
    # These are @test_broken rather than mechanism assertions because their stage systems
    # are only *marginally* singular: the LU either converges to an order-deficient answer
    # or zero-pivots depending on rounding, so neither `@test`(converged) nor `@test_throws`
    # is reliable — @test_broken robustly tolerates both.

    # order-deficient at s=2 (only order 1, meas 0.18)
    @test_broken relative_maximum_error(  # issue #245
        integrate(idae, SPARKLobattoIIIAIIIB(2)).q,
        ref.q) < 1E-6

    # SPARKLobattoIIIBIIIA diverges (non-finite at s=2; finite-but-wrong at s=3/s=4, meas 0.58 / 0.03)
    @test_broken relative_maximum_error(  # issue #245
        integrate(idae, SPARKLobattoIIIBIIIA(2)).q,
        ref.q) < 1E-6
    @test_broken relative_maximum_error(  # issue #245
        integrate(idae, SPARKLobattoIIIBIIIA(3)).q,
        ref.q) < 1E-6
    @test_broken relative_maximum_error(  # issue #245
        integrate(idae, SPARKLobattoIIIBIIIA(4)).q,
        ref.q) < 2E-10
end

@testset "$(rpad("VPARK integrators",80))" begin
    sol = integrate(idae, TableauSymplecticProjection(:glrk1ps, TableauGauss(1), TableauGauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, TableauSymplecticProjection(:glrk2ps, TableauGauss(2), TableauGauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(idae, TableauGausspSymplectic(1))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, TableauGausspSymplectic(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(idae, TableauLobattoIIIAIIIBpSymplectic(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(idae, TableauLobattoIIIAIIIBpSymplectic(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(idae, TableauLobattoIIIAIIIBpSymplectic(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(idae, TableauLobattoIIIBIIIApSymplectic(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, TableauLobattoIIIBIIIApSymplectic(3))
    @test relative_maximum_error(sol.q, ref.q) < 4E-11

    sol = integrate(idae, TableauLobattoIIIBIIIApSymplectic(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15
end

# TODO: Replace idae with ldae !!!

include("../helpers/rounding_sweep.jl")

# The error of `method` from each start of `perturbed_starts(q₀, 24)`, 50 starts, against Gauss(8)
# from the same start, where the run ends with `ReturnCode.Success`; `:singular` where a step
# ends the run with the status `SINGULAR` or `NONFINITE`, and `:failed` where the run ends with
# another return code. The keywords go to `integrate`.
function errors_over_starts(method; kwargs...)
    map(perturbed_starts(q₀, 24)) do q
        ode_q = odeproblem(q; timespan = tspan, timestep = Δt, parameters = params)
        idae_q = idaeproblem(q; timespan = tspan, timestep = Δt, parameters = params)
        sol = integrate(idae_q, method; kwargs...)
        sol.retcode === ReturnCode.Success ?
        relative_maximum_error(sol.q, integrate(ode_q, Gauss(8)).q) :
        sol.retcode in (ReturnCode.InternalLinearSolveFailed, ReturnCode.Unstable) ?
        :singular : :failed
    end
end

# An accepted outcome of `errors_over_starts`: an error below `tol`, or a run that ends on a
# singular or non-finite step, the mechanism of a singular stage system.
accepted(tol) = x -> x === :singular || (x isa Float64 && x < tol)

@testset "$(rpad("VSPARK integrators",80))" begin

    # converges to 2.7E-10, with every step solved and no warning (GeometricSolvers 0.1.6,
    # aarch64, Julia 1.13)
    sol = integrate(idae, VSPARK(SPARKLobABC(3)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-10

    sol = integrate(idae, VSPARK(SPARKLobABC(4)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-14

    # order-reduced vs s=4. With VSPARK's default, `Newton(; linsolve = SVDFactorization())`,
    # every one of the 50 starts of `errors_over_starts` gives 3.9E-6 with no warning
    # (GeometricSolvers 0.1.6, aarch64, Julia 1.13), and the bound of 8E-6 is about twice that
    # error. The first assertion counts a run that ends on a singular or non-finite step as an
    # accepted outcome, as for `SPARKLobattoIIIBIIIA(2)` below. K7 records the outcomes under
    # other solvers.
    outcomes = errors_over_starts(VSPARK(SPARKLobABD(3)))
    @test count(accepted(8E-6), outcomes) ≥ 3 * length(outcomes) / 4
    @test count(x -> x isa Float64 && x < 8E-6, outcomes) ≥ 3 * length(outcomes) / 4
    # With the LU factorisation of `Newton()`, every one of the 50 starts ends the run with
    # `ReturnCode.Unstable` (K45); a singular or non-finite step is an accepted outcome
    # (GeometricSolvers 0.1.6, aarch64, Julia 1.13).
    outcomes = errors_over_starts(VSPARK(SPARKLobABD(3)); solver = GeometricSolvers.Newton())
    @test count(accepted(8E-6), outcomes) ≥ 3 * length(outcomes) / 4

    # converges to 5.2E-12. Its residual floor is ~3e-15, the highest of the SPARK family,
    # but so is its solversize (48), so the sized default f_abstol ≈ 1.1e-14 still clears it
    # and the solve is silent.
    sol = integrate(idae, VSPARK(SPARKLobABD(4)))
    @test relative_maximum_error(sol.q, ref.q) < 8E-12

    sol = integrate(idae, VSPARK(SPARKLobattoIIIAIIIB(3)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(idae, VSPARK(SPARKLobattoIIIAIIIB(4)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(idae, VSPARK(SPARKLobattoIIIBIIIA(3)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    # The error is round-off; the order-6 truncation error is about 4E-17 here. It is 7.8E-16
    # to 1.8E-15 (3.5 to 8 eps) on aarch64, depending on the manifest, and 3.1E-15 (14 eps) in
    # CI's Downgrade job and both Windows jobs. The bound is the one of
    # `VSPARK(SPARKLobABC(4))` above.
    sol = integrate(idae, VSPARK(SPARKLobattoIIIBIIIA(4)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-14

    # The BIIIA s=2 stage system is **numerically singular**, exactly like the AIIIB partner
    # asserted singular below — the residual Jacobian at the first step has
    # σmin/σmax ≈ 5.7E-17/3.2, i.e. cond ≈ 5.6E16, against 8.5E16 for `SPARKLobattoIIIAIIIB(2)`
    # and 3.0E17 for `SPARKGLRK(2)`. Its σmin sits an order *below* the n·eps·σmax ≈ 1.8E-14
    # at which a 26×26 system stops having a numerical rank, so this is audit finding S8 for
    # the whole s = 2 family and not a case that happens to be better conditioned.
    #
    # Whether the factorisation lands on an exact zero pivot, on one of ~1E-17 or on a usable
    # one is a rounding accident, which a start a few ULPs away or another CPU changes. With
    # GeometricSolvers' `Newton()` and its LU factorisation, 29 of the 50 starts of
    # `errors_over_starts` give 8.7E-7 to 8.9E-7 and 21 end the run with `ReturnCode.Unstable`;
    # with VSPARK's default, whose linear solve is an SVD, all 50 give 8.9E-7
    # (GeometricSolvers 0.1.6, aarch64, Julia 1.13). So the test asserts the rate of the two
    # accepted outcomes, the answer and the mechanism.
    #
    # The margin is half of the starts. Because the stage system is numerically singular
    # (cond ≈ 5.6E16), the rate depends on the rounding of the CPU. K6 records the rates under
    # other solvers and CPUs.
    outcomes = errors_over_starts(VSPARK(SPARKLobattoIIIBIIIA(2)))
    @test count(accepted(1E-6), outcomes) ≥ length(outcomes) / 2

    # --- known-broken (see docs/src/audit.md) --- assert the mechanism per case.

    # Singular stage system at s=2 (the coinciding tableau pair). With an LU factorisation the
    # first step gives `SINGULAR` for SPARKGLRK(1) and SPARKLobattoIIIAIIIB(2) and `NONFINITE`
    # for SPARKGLRK(2). VSPARK's default solves by SVD, at the numerical rank: SPARKGLRK(1) and
    # SPARKGLRK(2) stop at `MAXITERS` after 100 iterations with residual norms of 1.1E-7 and
    # 3.2E-8, and SPARKLobattoIIIAIIIB(2) converges with `SUCCESS` in 2 iterations to 6.4E-16
    # (GeometricSolvers 0.1.6, aarch64, Julia 1.13).
    @test step_status(idae, VSPARK(SPARKGLRK(1))).code == GeometricSolvers.MAXITERS
    @test step_status(idae, VSPARK(SPARKGLRK(2))).code == GeometricSolvers.MAXITERS
    @test step_status(idae, VSPARK(SPARKLobattoIIIAIIIB(2))).code ==
          GeometricSolvers.SUCCESS
    # Singular stage systems at s = 2, both marginal, so kept as @test_broken. With VSPARK's
    # default solver, SPARKLobABC(2) ends with `ReturnCode.Success` at an error of 5.0E-4, and
    # SPARKLobABD(2) ends with `ReturnCode.Stalled` at 9.5E-2, after one `STALLED` step, at
    # n = 2 (GeometricSolvers 0.1.6, aarch64, Julia 1.13).
    @test_broken relative_maximum_error(  # issue #245
        integrate(idae, VSPARK(SPARKLobABC(2))).q,
        ref.q) < 1E-6
    @test_broken relative_maximum_error(  # issue #245
        integrate(idae, VSPARK(SPARKLobABD(2))).q,
        ref.q) < 1E-6

    sol = integrate(idae, VSPARK(SPARKGLRKLobattoIIIAIIIB(1)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, VSPARK(SPARKGLRKLobattoIIIAIIIB(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(idae, VSPARK(SPARKGLRKLobattoIIIAIIIB(3)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    sol = integrate(idae, VSPARK(SPARKGLRKLobattoIIIBIIIA(1)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, VSPARK(SPARKGLRKLobattoIIIBIIIA(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(idae, VSPARK(SPARKGLRKLobattoIIIBIIIA(3)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15
end

@testset "$(rpad("VSPARK integrators with projection on primary constraint",80))" begin

    ## VSPARKprimary Integrators ###

    sol = integrate(idae, TableauVSPARKGLRKpMidpoint(1))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, TableauVSPARKGLRKpMidpoint(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(idae, TableauVSPARKGLRKpSymplectic(1))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, TableauVSPARKGLRKpSymplectic(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(idae, TableauVSPARKGLRKpSymmetric(1))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(idae, TableauVSPARKGLRKpSymmetric(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(idae, TableauVSPARKLobattoIIIAIIIBpSymmetric(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(idae, TableauVSPARKLobattoIIIAIIIBpSymmetric(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(idae, TableauVSPARKLobattoIIIAIIIBpSymmetric(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(idae, TableauVSPARKLobattoIIIBIIIApSymmetric(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    # Was known-broken: the solve stalled at the residual floor and the method was no
    # more accurate than s = 2 (7.95E-7). The cause was the R∞ = -1^(s+1) precedence
    # bug in TableauVSPARKLobattoIIIBIIIApSymmetric, which pinned R∞ to -1 where s = 3
    # needs +1. With the sign right the solve converges and the error drops by four
    # orders of magnitude, to 1.89E-11 — matching its LobattoIIIBIIIApSymplectic(3)
    # counterpart exactly, as the two share the projection at this s.
    sol = integrate(idae, TableauVSPARKLobattoIIIBIIIApSymmetric(3))
    @test relative_maximum_error(sol.q, ref.q) < 4E-11

    sol = integrate(idae, TableauVSPARKLobattoIIIBIIIApSymmetric(4))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15
end

@testset "$(rpad("VSPARK integrators with projection on secondary constraint",80))" begin

    ## VSPARKsecondary Integrators ###

    sol = integrate(ldae, TableauVSPARKLobattoIIIAB(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(ldae, TableauVSPARKLobattoIIIAB(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae, TableauVSPARKLobattoIIIAB(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(ldae, TableauVSPARKLobattoIIIBA(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(ldae, TableauVSPARKLobattoIIIBA(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae, TableauVSPARKLobattoIIIBA(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(ldae, TableauVSPARKLobattoIIICC̄(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(ldae, TableauVSPARKLobattoIIICC̄(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae, TableauVSPARKLobattoIIICC̄(4))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    sol = integrate(ldae, TableauVSPARKLobattoIIIC̄C(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(ldae, TableauVSPARKLobattoIIIC̄C(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae, TableauVSPARKLobattoIIIC̄C(4))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    sol = integrate(ldae, TableauVSPARKLobattoIIID(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(ldae, TableauVSPARKLobattoIIID(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    sol = integrate(ldae, TableauVSPARKLobattoIIID(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(ldae, TableauVSPARKLobattoIIIE(2))
    @test relative_maximum_error(sol.q, ref.q) < 4E-7

    sol = integrate(ldae, TableauVSPARKLobattoIIIE(3))
    @test relative_maximum_error(sol.q, ref.q) < 8E-12

    sol = integrate(ldae, TableauVSPARKLobattoIIIE(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIAB(1))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIAB(2))
    @test relative_maximum_error(sol.q, ref.q) < 8E-12

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIAB(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIBA(1))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIBA(2))
    @test relative_maximum_error(sol.q, ref.q) < 8E-12

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIBA(3))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIICC̄(1))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIICC̄(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIICC̄(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIC̄C(1))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIC̄C(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIC̄C(3))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIID(1))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIID(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIID(3))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIE(1))
    @test relative_maximum_error(sol.q, ref.q) < 8E-7

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIE(2))
    @test relative_maximum_error(sol.q, ref.q) < 8E-12

    sol = integrate(ldae, TableauVSPARKGLRKLobattoIIIE(3))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15
end

@testset "$(rpad("HPARK integrators",80))" begin
    sol = integrate(pdae, TableauHPARKGLRK(1))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(pdae, TableauHPARKGLRK(2))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(pdae, TableauHPARKLobattoIIIAIIIB(4))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 2E-3
    # TODO: Check errors and large number of solver iterations !!!

    sol = integrate(pdae, TableauHPARKLobattoIIIBIIIA(4))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 4E-2
    # TODO: Check errors and large number of solver iterations !!!

    # --- known-broken (see docs/src/audit.md) ---

    # The per-step solves converge cleanly, but the method is unstable on this problem:
    # the trajectory grows instead of tracking the reference (meas 20.0 / 11.3 / 1.61 / 0.15;
    # with GeometricSolvers 0.1.6 the runs of LobattoIIIAIIIB(3) and LobattoIIIBIIIA(2) end
    # with `ReturnCode.Unstable` at n = 9, the first with a `NONFINITE` step and the second
    # with NaNs in the solution). The first step gives `SUCCESS`.
    @test step_status(pdae, TableauHPARKLobattoIIIAIIIB(2)).code == GeometricSolvers.SUCCESS
    @test step_status(pdae, TableauHPARKLobattoIIIAIIIB(3)).code == GeometricSolvers.SUCCESS
    @test step_status(pdae, TableauHPARKLobattoIIIBIIIA(2)).code == GeometricSolvers.SUCCESS
    @test step_status(pdae, TableauHPARKLobattoIIIBIIIA(3)).code == GeometricSolvers.SUCCESS
end

# TODO: Replace pdae with hdae !!!

@testset "$(rpad("HSPARK integrators",80))" begin

    # println("HSPARK(SPARKGLRK(1))")
    sol = integrate(pdae, HSPARK(SPARKGLRK(1)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    # println("HSPARK(SPARKGLRK(2))")
    sol = integrate(pdae, HSPARK(SPARKGLRK(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    # println("HSPARK(SPARKLobABC(2))")
    sol = integrate(pdae, HSPARK(SPARKLobABC(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    # println("HSPARK(SPARKLobABC(3))")
    sol = integrate(pdae, HSPARK(SPARKLobABC(3)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    # println("HSPARK(SPARKLobABC(4))")
    sol = integrate(pdae, HSPARK(SPARKLobABC(4)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15

    # println("HSPARK(SPARKLobABD(2))")
    sol = integrate(pdae, HSPARK(SPARKLobABD(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    # println("HSPARK(SPARKLobABD(3))")
    sol = integrate(pdae, HSPARK(SPARKLobABD(3)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-11

    # println("HSPARK(SPARKLobABD(4))")
    sol = integrate(pdae, HSPARK(SPARKLobABD(4)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-15

    # order reduction: accuracy plateaus ~2E-4, does not improve with s
    sol = integrate(pdae, HSPARK(SPARKGLRKLobattoIIIAIIIB(1)))
    @test relative_maximum_error(sol.q, ref.q) < 8E-4

    sol = integrate(pdae, HSPARK(SPARKGLRKLobattoIIIAIIIB(2)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-4

    sol = integrate(pdae, HSPARK(SPARKGLRKLobattoIIIAIIIB(3)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-4

    sol = integrate(pdae, HSPARK(SPARKGLRKLobattoIIIBIIIA(1)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-4

    sol = integrate(pdae, HSPARK(SPARKGLRKLobattoIIIBIIIA(2)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-4

    sol = integrate(pdae, HSPARK(SPARKGLRKLobattoIIIBIIIA(3)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-4

    # --- known-broken (see docs/src/audit.md) ---

    # Singular stage system (the coinciding Lobatto pair) at every s: the first step gives
    # `SINGULAR` in each of the six cases (GeometricSolvers 0.1.6, aarch64, Julia 1.13).
    @test issingular(step_status(pdae, HSPARK(SPARKLobattoIIIAIIIB(2))))
    @test issingular(step_status(pdae, HSPARK(SPARKLobattoIIIAIIIB(3))))
    @test issingular(step_status(pdae, HSPARK(SPARKLobattoIIIAIIIB(4))))
    @test issingular(step_status(pdae, HSPARK(SPARKLobattoIIIBIIIA(2))))
    @test issingular(step_status(pdae, HSPARK(SPARKLobattoIIIBIIIA(3))))
    @test issingular(step_status(pdae, HSPARK(SPARKLobattoIIIBIIIA(4))))
end

@testset "$(rpad("HSPARK integrators with projection on primary constraint",80))" begin

    ### HSPARKprimary Integrators ###

    sol = integrate(pdae, TableauHSPARKGLRKpSymmetric(1))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6
    # TODO: Check Errors !!!

    sol = integrate(pdae, TableauHSPARKGLRKpSymmetric(2))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6
    # TODO: Check Errors !!!

    sol = integrate(pdae, TableauHSPARKLobattoIIIAIIIBpSymmetric(2))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6
    # TODO: Check Errors !!!

    sol = integrate(pdae, TableauHSPARKLobattoIIIAIIIBpSymmetric(3))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6
    # TODO: Check Errors !!!

    sol = integrate(pdae, TableauHSPARKLobattoIIIAIIIBpSymmetric(4))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6
    # TODO: Check Errors !!!

    sol = integrate(pdae, TableauHSPARKLobattoIIIBIIIApSymmetric(2))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6
    # TODO: Check Errors !!!

    sol = integrate(pdae, TableauHSPARKLobattoIIIBIIIApSymmetric(3))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6
    # TODO: Check Errors !!!

    sol = integrate(pdae, TableauHSPARKLobattoIIIBIIIApSymmetric(4))
    # println(relative_maximum_error(sol.q, ref.q))
    @test relative_maximum_error(sol.q, ref.q) < 4E-6
    # TODO: Check Errors !!!

end

@testset "$(rpad("HSPARK integrators with projection on secondary constraint",80))" begin

    ### HSPARKsecondary Integrators ###

    # HSPARKsecondary is EXPERIMENTAL: a residual singularity in the ω secondary-constraint
    # block makes the stage system of every variant singular at every s, which is what is
    # asserted here. The first step gives `SINGULAR` for TableauHSPARKLobattoIIIAB(2),
    # TableauHSPARKLobattoIIIBA(2) and TableauHSPARKLobattoIIIE(2), and `NONFINITE` for the
    # other 21 (GeometricSolvers 0.1.6, aarch64, Julia 1.13). See the "SPARK submodule" pass
    # in docs/src/audit.md for the two implementation bugs fixed along the way (the
    # a_p_2 / a_p_3 shape in getTableauHSPARK, and the disabled null-vector residual that
    # left an unconstrained Jacobian row).
    for s in (2, 3, 4)
        @test issingular(step_status(hdae, TableauHSPARKLobattoIIIAB(s)))
        @test issingular(step_status(hdae, TableauHSPARKLobattoIIIBA(s)))
        @test issingular(step_status(hdae, TableauHSPARKLobattoIIID(s)))
        @test issingular(step_status(hdae, TableauHSPARKLobattoIIIE(s)))

        @test issingular(step_status(hdae, TableauHSPARKGLRKLobattoIIIAB(s)))
        @test issingular(step_status(hdae, TableauHSPARKGLRKLobattoIIIBA(s)))
        @test issingular(step_status(hdae, TableauHSPARKGLRKLobattoIIID(s)))
        @test issingular(step_status(hdae, TableauHSPARKGLRKLobattoIIIE(s)))
    end

    # TableauHSPARKLobattoIIIAB(2) ends the run at its first step, at the default options and
    # at one Newton iteration: the status `SINGULAR`, the return code
    # `InternalLinearSolveFailed` and one warning, which names the time step n = 1.
    for kw in ((;), (max_iterations = 1,))
        record = Vector{GeometricSolvers.SolverStatus{Float64}}(undef, nt)
        sol = @test_logs (:warn,
            r"^Nonlinear solver failed at timestep n=1: GeometricSolvers returned SINGULAR") min_level=Logging.Warn integrate(
            hdae, TableauHSPARKLobattoIIIAB(2); record = record, kw...)
        @test sol.retcode === ReturnCode.InternalLinearSolveFailed
        @test record[1].code == GeometricSolvers.SINGULAR
    end
end

@testset "$(rpad("SPARK methods in the time type of the problem",80))" begin
    # A SPARK method holds its tableau and keeps its element type: it integrates a problem of
    # that time type, and a problem of another time type is an error, not a conversion. A
    # factory builds the tableau in the type given as its last argument.
    T = Float32
    setup32 = (timespan = (zero(T), nt * (T(1) / 100)), timestep = T(1) / 100,
        parameters = map(T, params))
    q₀32 = T.(q₀)
    problems32 = (
        idae = idaeproblem(q₀32; setup32...), pdae = pdaeproblem(q₀32; setup32...),
        hdae = hdaeproblem(q₀32; setup32...), ldae = ldaeproblem(q₀32; setup32...),
        ldae_slrk = ldaeproblem_slrk(q₀32; setup32...))
    problems64 = (; idae, pdae, hdae, ldae, ldae_slrk)

    function mismatch(name, S, T)
        Regex("^ArgumentError: the tableau of $name has the element type $S and the problem " *
              "has the time type $T; build the method from a tableau of element type $T, or " *
              "from a factory and the type $T\$")
    end

    # One method of each family, built by a factory in the type `T`.
    families = (
        ("SPARKMethod", :idae, T -> SPARKGLRK(2, T)),
        ("VSPARK", :idae, T -> VSPARK(SPARKGLRKLobattoIIIAIIIB(1, T))),
        ("VPARK", :idae, T -> TableauGausspSymplectic(2, T)),
        ("VSPARKprimary", :idae, T -> TableauVSPARKGLRKpSymmetric(2, T)),
        ("VSPARKprimary", :idae, T -> TableauVSPARKLobABD(2, T)),
        ("VSPARKsecondary", :ldae, T -> TableauVSPARKLobattoIIID(2, T)),
        ("HPARK", :pdae, T -> TableauHPARKGLRK(1, T)),
        ("HSPARK", :pdae, T -> HSPARK(SPARKLobABC(2, T))),
        ("HSPARKprimary", :pdae, T -> TableauHSPARKGLRKpSymmetric(1, T)),
        ("HSPARKsecondary", :hdae, T -> TableauHSPARKLobattoIIID(2, T)),
        ("SLRK", :ldae_slrk, T -> SLRKLobattoIIID(2, T)))

    for (name, p, method) in families
        prob32, prob64 = problems32[p], problems64[p]
        @test_throws mismatch(name, Float64, T) integrate(prob32, method(Float64))
        @test_throws mismatch(name, T, Float64) integrate(prob64, method(T))

        # HSPARKsecondary is singular in every type (see the testset above): in `Float32` the
        # first step gives `NONFINITE` and ends the run with `ReturnCode.Unstable`
        # (GeometricSolvers 0.1.6, aarch64, Julia 1.13).
        if name == "HSPARKsecondary"
            @test integrate(prob32, method(T)).retcode in
                  (ReturnCode.InternalLinearSolveFailed, ReturnCode.Unstable)
            continue
        end

        # Each of the `nt` steps solves the stage equations to the rounding level of `T` and
        # adds a few `eps(T)` to the solution, which is of order one, so the `Float32` run stays
        # within `4 nt eps(T)` of the `Float64` run; the largest difference measured is
        # `6.9 eps(T)`, for HPARK. Weights of the `Float32` tableau that are off by
        # `eps(Float16)` move the solution of SPARKGLRK(2) by `8.8e-5`. An error in the stage
        # coefficients enters only at the order `Δt²` and is checked in spark_tableaus_tests.jl.
        sol32 = integrate(prob32, method(T))
        sol64 = integrate(prob64, method(Float64))
        @test eltype(sol32.q[end]) == T
        @test sol32.q[end] != sol32.q[begin]
        @test maximum(maximum(abs.(sol32.q[n] .- sol64.q[n])) for n in eachindex(sol64.q)) <
              4 * nt * eps(T)
    end

    # The null vector of a method has the element type of its tableau too.
    slrk32 = SLRKLobattoIIID(2, T)
    slrk = SLRK(slrk32.name, slrk32.o, slrk32.s, slrk32.q, slrk32.p, slrk32.q̃, slrk32.p̃,
        slrk32.ω, Float64.(slrk32.d))
    @test_throws r"^ArgumentError: the null vector of SLRK has the element type Float64 and the problem has the time type Float32; build the method from a null vector of element type Float32, or from a factory and the type Float32$" integrate(
        problems32.ldae_slrk, slrk)
end

# The step loop of GeometricIntegratorsBase copies the internal stages of the cache into the
# internal variables of the solution step, through `copy_internal_variables!`. Before the step
# the internal variables are set to NaN, which equals no value, because some cache fields stay
# zero on this problem (`Vi`, as `v` vanishes, and `Φi`, which HPARK and HSPARK do not write);
# a copy is exact, so each internal variable then equals its cache field.
function spark_step(prob, method)
    int = GeometricIntegrator(prob, method)
    ss = GeometricIntegratorsBase.solutionstep(int, GeometricIntegratorsBase.initialstate(prob))
    GeometricIntegratorsBase.reset!(ss, Δt)
    iv, c = GeometricIntegratorsBase.internal(ss), GeometricIntegratorsBase.cache(int)
    foreach(stages -> foreach(x -> fill!(x, NaN), stages), iv)
    status = GeometricIntegratorsBase.integrate!(ss, int)
    return status, iv, c
end

const SPARK_STEP_METHODS = (TableauHPARKGLRK(2), HSPARK(SPARKGLRK(2)))

@testset "$(rpad("Internal variables of a SPARK step",80))" begin
    for method in SPARK_STEP_METHODS
        status, iv, c = spark_step(pdae, method)
        @test status.code == GeometricSolvers.SUCCESS
        @test keys(iv) == (:Qi, :Pi, :Vi, :Φi, :Qp, :Pp, :Λp, :Φp)
        for k in (:Qi, :Pi, :Vi, :Φi, :Qp, :Pp, :Φp)
            @test iv[k] == getfield(c, k)
        end
        @test any(any(!iszero, Q) for Q in iv.Qi)
        @test any(any(!iszero, P) for P in iv.Pp)
    end
end

@testset "$(rpad("Multipliers of a SPARK step",80))" begin
    for method in SPARK_STEP_METHODS
        status, iv, c = spark_step(pdae, method)
        @test status.code == GeometricSolvers.SUCCESS
        @test iv.Λp == c.Λp
        @test any(any(!iszero, Λ) for Λ in iv.Λp)
    end
end

# The copy holds for every problem type that a SPARK method accepts, not only `PDAEProblem`:
# one method per family on an `IDAEProblem`, an `HDAEProblem` and an `LDAEProblem`.
@testset "$(rpad("Internal variables of a SPARK step on IDAE, HDAE and LDAE",80))" begin
    for (prob, method) in ((idae, SPARKGLRK(1)),
        (idae, TableauVSPARKGLRKpSymmetric(1)),
        (hdae, HSPARK(SPARKGLRK(1))),
        (ldae, VSPARK(SPARKGLRKLobattoIIIAIIIB(1))))
        status, iv, c = spark_step(prob, method)
        @test status.code == GeometricSolvers.SUCCESS
        @test keys(iv) == (:Qi, :Pi, :Vi, :Φi, :Qp, :Pp, :Λp, :Φp)
        for k in keys(iv)
            @test iv[k] == getfield(c, k)
        end
        @test any(any(!iszero, Q) for Q in iv.Qi)
    end
end

# The methods of `hasnullvector` and `components!` in `SPARK` extend the generic functions of
# GeometricIntegratorsBase, so `GeometricIntegratorsBase.hasnullvector(int)` reaches the method
# of a SPARK method. `SPARKGLRK` builds its tableau without a null vector, and the SLRK
# Lobatto factories pass `lobatto_nullvector`.
@testset "$(rpad("SPARK extends the generics of GeometricIntegratorsBase",80))" begin
    @test GeometricIntegrators.SPARK.hasnullvector ===
          GeometricIntegratorsBase.hasnullvector
    @test GeometricIntegrators.SPARK.components! === GeometricIntegratorsBase.components!

    @test GeometricIntegratorsBase.hasnullvector(GeometricIntegrator(pdae, SPARKGLRK(1))) ==
          false
    @test GeometricIntegratorsBase.hasnullvector(GeometricIntegrator(ldae_slrk,
        SLRKLobattoIIIAB(2))) == true
end
