using GeometricIntegrators
using GeometricEquations: DAEProblem, ODEProblem, SODEProblem
using Logging
using Test

import GeometricIntegrators.Integrators: cache, merge_status, subint
import GeometricIntegratorsBase: current, history, integrate_step!, parameters,
                                 solutionstep,
                                 solver, subints, withoutsolver
import GeometricProblems: HarmonicOscillator
import GeometricSolutions: ReturnCode
import GeometricSolvers
import RungeKutta: TableauCrouzeix

const GS = GeometricSolvers
const HO = HarmonicOscillator

# A status of the code `code` with `iterations` iterations, in `R`; the other fields are set so
# that the kept status of a merge shows in its `stepnorm`.
function status(code, iterations, ::Type{R} = Float64; f_calls = 1, fnorm = 0,
        stepnorm = iterations, step_failures = 0, jvp_calls = 0) where {R}
    GS.SolverStatus{R}(code, Int16(f_calls), Int32(iterations), R(fnorm), R(stepnorm),
        Int32(step_failures), false, false, Int16(jvp_calls), Int32(-1), R(NaN), R(NaN),
        R(NaN), false, false)
end

fold(statuses...) = foldl(merge_status, statuses; init = nothing)

# a record of the statuses of a run of `n` steps
record(::Type{R}, n = 10) where {R} = Vector{GS.SolverStatus{R}}(undef, n)

# a run whose warnings of failed steps are dropped
quiet(f) = with_logger(f, NullLogger())

@testset "$(rpad("merge_status",80))" begin
    for R in (Float64, Float32)
        s = fold(status(GS.SUCCESS, 1, R), status(GS.SUCCESS, 2, R))
        @test s isa GS.SolverStatus{R}
        @test s.code == GS.SUCCESS && s.iterations == 3 && s.stepnorm == 2

        s = fold(status(GS.MAXITERS, 3, R), status(GS.SUCCESS, 1, R))
        @test s isa GS.SolverStatus{R}
        @test s.code == GS.MAXITERS && s.iterations == 4 && s.stepnorm == 3

        s = fold(status(GS.SUCCESS, 1, R), status(GS.STALLED, 2, R), status(GS.MAXITERS, 1, R))
        @test s isa GS.SolverStatus{R}
        @test s.code == GS.STALLED && s.iterations == 4 && s.stepnorm == 2

        s = fold(status(GS.MAXITERS, 1, R), status(GS.NONFINITE, 0, R))
        @test s isa GS.SolverStatus{R}
        @test s.code == GS.NONFINITE && s.iterations == 1 && s.stepnorm == 0

        s = fold(status(GS.STALLED, 2, R), status(GS.SINGULAR, 1, R))
        @test s.code == GS.SINGULAR && s.iterations == 3 && s.stepnorm == 1

        s = fold(nothing, status(GS.SUCCESS, 1, R))
        @test s isa GS.SolverStatus{R}
        @test s.code == GS.SUCCESS && s.iterations == 1

        @test fold(status(GS.MAXITERS, 2, R), nothing) === status(GS.MAXITERS, 2, R)
        @test fold(nothing, nothing) === nothing

        s = merge_status(status(GS.SUCCESS, 1, R; f_calls = typemax(Int16)),
            status(GS.SUCCESS, 1, R; f_calls = 1))
        @test s.f_calls === typemax(Int16)
        s = merge_status(status(GS.SUCCESS, 1, R; f_calls = 3),
            status(GS.SUCCESS, 1, R; f_calls = 4))
        @test s.f_calls === Int16(7)
        @test s.iterations isa Int32

        # the Jacobian–vector products and the step-rule failures of both solves count, also
        # where the kept status is that of the first, failed solve
        s = merge_status(status(GS.MAXITERS, 1, R; jvp_calls = 5, step_failures = 2),
            status(GS.SUCCESS, 1, R; jvp_calls = 6, step_failures = 3))
        @test s.code == GS.MAXITERS
        @test s.jvp_calls === Int16(11) && s.step_failures === Int32(5)
        s = merge_status(status(GS.SUCCESS, 1, R; jvp_calls = typemax(Int16)),
            status(GS.SUCCESS, 1, R; jvp_calls = 1))
        @test s.jvp_calls === typemax(Int16)
        s = merge_status(status(GS.SUCCESS, 1, R; step_failures = typemax(Int32)),
            status(GS.SUCCESS, 1, R; step_failures = 1))
        @test s.step_failures === typemax(Int32)

        @test isnan(merge_status(status(GS.SUCCESS, 1, R; fnorm = 1.0),
            status(GS.SUCCESS, 1, R; fnorm = NaN)).fnorm)
        @test isnan(merge_status(status(GS.SUCCESS, 1, R; fnorm = NaN),
            status(GS.SUCCESS, 1, R; fnorm = 1.0)).fnorm)
        @test merge_status(status(GS.SUCCESS, 1, R; fnorm = 2.0),
            status(GS.SUCCESS, 1, R; fnorm = 1.0)).fnorm == 2
    end
end

@testset "$(rpad("DIRK",80))" begin
    # F-Osc: a linear problem, so each stage converges in one iteration
    ode = HO.odeproblem()
    int = GeometricIntegrator(ode, DIRK(TableauCrouzeix()))
    @test solver(int) isa GS.NonlinearSolver
    r = record(Float64)
    sol = integrate(int; record = r)
    @test sol.retcode == ReturnCode.Success
    @test all(s -> s.code == GS.SUCCESS && s.iterations == 2, r)
    @test sol.stats.nnonliniter == 20

    ode32 = HO.odeproblem(Float32.(HO.x₀); timespan = Float32.(HO.DEFAULT_TIMESPAN),
        timestep = Float32(HO.DEFAULT_TIMESTEP))
    int32 = GeometricIntegrator(ode32, DIRK(TableauCrouzeix(Float32)))
    # the status that one step returns, read without the typed record of a run, whose store
    # refuses a status of another type
    solstep = solutionstep(int32, integrate(int32)[0])
    status32 = integrate_step!(current(solstep), history(solstep), parameters(solstep), int32)
    @test status32 isa GS.SolverStatus{Float32}
    @test status32.code == GS.SUCCESS && status32.iterations == 2
    r32 = record(Float32)
    sol32 = integrate(int32; record = r32)
    @test sol32.retcode == ReturnCode.Success
    @test all(s -> s.code == GS.SUCCESS && s.iterations == 2, r32)
    @test eltype(sol32.q[end]) == Float32
    @test sol32.stats.nnonliniter == 20

    # a stage that stops at MAXITERS does not end the step: both stages are solved
    cubic = ODEProblem((v, t, q, params) -> v .= -q .^ 3, (0.0, 1.0), 0.1, [1.0])
    r = record(Float64)
    sol = quiet() do
        integrate(cubic, DIRK(TableauCrouzeix()); record = r, max_iterations = 1,
            f_abstol = 0.0, f_reltol = 0.0)
    end
    @test all(s -> s.code == GS.MAXITERS && s.iterations == 2, r)
    @test sol.retcode == ReturnCode.MaxIters
    @test sol.stats.naccept == 10

    # a stage that returns NONFINITE ends the step: in step 3, stage 1 lies after `a` and its
    # vector field is NaN, and stage 2, which lies before `a`, is not solved
    Δt = 0.1
    c = TableauCrouzeix().c
    @test c[1] > c[2]
    a = 0.2 + Δt * (c[1] + c[2]) / 2
    times = Float64[]
    nan_after(v, t, q, params) = (push!(times, t); v .= t > a ? NaN : -q)
    nanode = ODEProblem(nan_after, (0.0, 0.5), Δt, [1.0])
    r = record(Float64, 5)
    sol = quiet() do
        integrate(nanode, DIRK(TableauCrouzeix()); record = r)
    end
    @test r[3].code == GS.NONFINITE
    @test sol.retcode == ReturnCode.Unstable
    @test sol.stats.naccept == 2
    @test any(t -> t ≈ 0.2 + c[1] * Δt, times)
    @test !any(t -> t ≈ 0.2 + c[2] * Δt, times)

    # a stage that returns NONFINITE after a converged stage: in step 3, stage 1 converges in
    # one iteration, and stage 2, which lies before `a`, has a NaN vector field; the step's
    # status holds the iteration of stage 1, and stage 2 stops at its NaN residual before an
    # iteration
    nan_before(v, t, q, params) = (v .= 0.2 < t < a ? NaN : -q)
    nanode = ODEProblem(nan_before, (0.0, 0.5), Δt, [1.0])
    r = record(Float64, 5)
    sol = quiet() do
        integrate(nanode, DIRK(TableauCrouzeix()); record = r)
    end
    @test r[3].code == GS.NONFINITE
    @test r[3].iterations == 1
    @test sol.retcode == ReturnCode.Unstable
    @test sol.stats.nnonliniter == 2 + 2 + 1
end

@testset "$(rpad("DEL",80))" begin
    dele = HO.deleproblem_midpoint()
    int = GeometricIntegrator(dele, DiscreteEulerLagrange())
    @test solver(int) isa GS.NonlinearSolver
    r = record(Float64)
    sol = integrate(int; record = r)
    @test sol.retcode == ReturnCode.Success
    @test all(s -> s.code == GS.SUCCESS, r)
    @test sol.stats.nnonliniter == sum(s -> Int(s.iterations), r)
end

@testset "$(rpad("Projections",80))" begin
    # The constraint of the DAE is the energy, quadratic in q. The step of the standard
    # projection solves twice: Gauss(1)'s linear system in 1 iteration, and the projection in 1,
    # because Gauss(1) keeps the energy of the oscillator and RK4 nearly so. The step of the
    # midpoint and the symmetric projection solves once, for the parent's stages and the
    # projection together, and the quadratic constraint takes a second iteration.
    dae = HO.daeproblem()
    for (method, iterations) in ((PostProjection(Gauss(1)), 2), (PostProjection(RK4()), 1),
        (MidpointProjection(Gauss(1)), 2), (SymmetricProjection(Gauss(1)), 2))
        int = GeometricIntegrator(dae, method)
        @test solver(int) isa GS.NonlinearSolver
        @test solver(withoutsolver(int)) === nothing
        @test solver(subint(withoutsolver(int))) === nothing
        r = record(Float64)
        sol = integrate(int; record = r)
        @test sol.retcode == ReturnCode.Success
        @test all(s -> s.code == GS.SUCCESS && s.iterations == iterations, r)
    end

    # a parent step that returns NONFINITE ends the step of the standard projection before the
    # projection's solve, which would evaluate the constraint
    calls = Ref(0)
    ϕ₀ = HO._dae_energy_constraint(0.0)
    counted_ϕ(ϕ, t, q, params) = (calls[] += 1; ϕ₀(ϕ, t, q, params))
    nandae = DAEProblem(HO.oscillator_ode_v, HO.oscillator_dae_u, counted_ϕ,
        HO.DEFAULT_TIMESPAN, HO.DEFAULT_TIMESTEP, [NaN, 0.0], [0.0];
        v̄ = HO.oscillator_ode_v, parameters = HO.default_parameters())
    int = GeometricIntegrator(nandae, PostProjection(Gauss(1)))
    r = record(Float64)
    calls[] = 0
    sol = quiet() do
        integrate(int; record = r)
    end
    @test r[1].code == GS.NONFINITE
    @test sol.retcode == ReturnCode.Unstable
    @test sol.stats.naccept == 0
    @test calls[] == 0

    # with `best = true`, a solve that ends without `SUCCESS` returns its best iterate, which
    # need not be the last one it evaluated; the step of the standard projection computes the
    # projection at the returned iterate. The constraint `H + 1 = 0` has no root, because the
    # energy `H` is nonnegative, so the solve stops at `MAXITERS`.
    rootless = DAEProblem(HO.oscillator_ode_v, HO.oscillator_dae_u,
        HO._dae_energy_constraint(-1.0), (0.0, HO.DEFAULT_TIMESTEP), HO.DEFAULT_TIMESTEP,
        HO.x₀, [0.0]; v̄ = HO.oscillator_ode_v, parameters = HO.default_parameters())
    int = GeometricIntegrator(rootless, PostProjection(Gauss(1));
        solver = GS.Newton(; best = true), max_iterations = 2)
    r = record(Float64, 1)
    quiet() do
        integrate(int; record = r)
    end
    @test r[1].code == GS.MAXITERS
    C = cache(int)
    q̃, λ̃ = C.x̃[1:ndims(C)], C.x̃[(ndims(C) + 1):end]
    @test C.q == q̃
    @test C.λ == λ̃
    u = zero(C.u)
    HO.oscillator_dae_u(u, 0.0, q̃, λ̃, HO.default_parameters())
    @test isapprox(C.U[2], u; rtol = 8eps())
end

@testset "$(rpad("Composition",80))" begin
    # the status of a step merges those of its sub-steps, each of which solves a linear system in
    # one iteration
    sode = HO.sodeproblem()
    int = GeometricIntegrator(sode, Composition((Gauss(1), Gauss(1)), Strang()))
    r = record(Float64)
    sol = integrate(int; record = r)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nnonlinconvfail == 0
    @test sol.stats.nnonliniter == 10 * length(subints(int))
    @test all(s -> s.code == GS.SUCCESS && s.iterations == length(subints(int)), r)
    @test sum(s -> Int(s.iterations), r) == sol.stats.nnonliniter

    sol = integrate(sode, Composition(Strang()))
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nnonliniter == 0
    @test sol.stats.naccept == 10

    # an explicit sub-step solves nothing, whatever its step returns
    sol = integrate(sode, Composition((RK4(), RK4()), Strang()))
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nnonliniter == 0
    @test sol.stats.naccept == 10

    # a sub-step that returns NONFINITE ends the step before the next sub-step, which would
    # evaluate the vector field of the second component
    calls = Ref(0)
    counted_v₂(v, t, q, params) = (calls[] += 1; HO.oscillator_sode_v_2(v, t, q, params))
    nansode = SODEProblem((HO.oscillator_sode_v_1, counted_v₂),
        (HO.oscillator_sode_q_1, HO.oscillator_sode_q_2),
        HO.DEFAULT_TIMESPAN, HO.DEFAULT_TIMESTEP, [NaN, 0.0];
        v̄ = HO.oscillator_ode_v, parameters = HO.default_parameters())
    sol = quiet() do
        integrate(nansode, Composition((Gauss(1), Gauss(1)), Strang()))
    end
    @test sol.retcode == ReturnCode.Unstable
    @test sol.stats.nnonfinite == 1
    @test sol.stats.naccept == 0
    @test calls[] == 0

    # a sub-step that returns NONFINITE after a converged sub-step: the first sub-step of
    # step 1 converges in one iteration, and the second, whose vector field is NaN, stops before
    # an iteration; the step's status holds the iteration of the first
    nan_v₂(v, t, q, params) = (v .= NaN)
    nansode = SODEProblem((HO.oscillator_sode_v_1, nan_v₂),
        (HO.oscillator_sode_q_1, HO.oscillator_sode_q_2),
        HO.DEFAULT_TIMESPAN, HO.DEFAULT_TIMESTEP, HO.x₀;
        v̄ = HO.oscillator_ode_v, parameters = HO.default_parameters())
    sol = quiet() do
        integrate(nansode, Composition((Gauss(1), Gauss(1)), Strang()))
    end
    @test sol.retcode == ReturnCode.Unstable
    @test sol.stats.nnonfinite == 1
    @test sol.stats.naccept == 0
    @test sol.stats.nnonliniter == 1
end
