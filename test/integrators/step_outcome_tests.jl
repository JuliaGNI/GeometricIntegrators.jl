using GeometricIntegrators
using GeometricIntegrators.SPARK
using CompactBasisFunctions: Lagrange
using Logging
using QuadratureRules: GaussLegendreQuadrature, nodes
using Test

import GeometricProblems: HarmonicOscillator, LotkaVolterra2d, Pendulum
import GeometricSolutions: ReturnCode
import GeometricSolvers

const GS = GeometricSolvers

# The run of `f`, the message of each of its warnings, and the time step that each message
# names, `nothing` for a message that names none. Only the integration loop warns in these
# runs, so a warning of a step site of its own shows as an extra entry.
function warnings(f)
    logger = Test.TestLogger(min_level = Logging.Warn)
    result = with_logger(f, logger)
    msgs = [string(r.message) for r in logger.logs if r.level == Logging.Warn]
    found = [match(r"timestep n=(\d+)", msg) for msg in msgs]
    return result, msgs, [m === nothing ? nothing : parse(Int, m[1]) for m in found]
end

# one Newton iteration and no tolerance: every step of a nonlinear problem stops at MAXITERS
const nonconv = (max_iterations = 1, f_abstol = 0.0, f_reltol = 0.0)

const kw = (timestep = 0.1, timespan = (0.0, 1.0))

pendulum_ode = Pendulum.odeproblem(; kw...)
pendulum_pode = Pendulum.podeproblem(; kw...)
pendulum_iode = Pendulum.iodeproblem(; kw...)
pendulum_idae = Pendulum.idaeproblem(; kw...)
oscillator_lode = HarmonicOscillator.lodeproblem(; kw...)
lotka_volterra_lode = LotkaVolterra2d.lodeproblem(; kw...)

QGau2 = GaussLegendreQuadrature(2)
BGau2 = Lagrange(nodes(QGau2))

ϕ(v, q̄, q, a, Δt) = v .= (q .- q̄) ./ Δt
function D₁ϕ(d, q̄, q, a, Δt)
    d .= 0
    for i in eachindex(q)
        d[i, i] = -1 / Δt
    end
end
function D₂ϕ(d, q̄, q, a, Δt)
    d .= 0
    for i in eachindex(q)
        d[i, i] = +1 / Δt
    end
end
Dₐϕ(d, q̄, q, a, Δt) = d .= 0

@testset "$(rpad("The status of a step reaches the integration loop",80))" begin
    # the ten steps of each run fail at max_iterations = 1, and the loop warns at the failures
    # 1, 2, 4 and 8
    for (name, prob, method) in (
        ("Gauss(2), ODE", pendulum_ode, Gauss(2)),
        ("Gauss(2), IODE", pendulum_iode, Gauss(2)),
        ("PartitionedGauss(2), PODE", pendulum_pode, PartitionedGauss(2)),
        ("PartitionedGauss(2), IODE", pendulum_iode, PartitionedGauss(2)),
        ("VPRKGauss(2)", pendulum_iode, VPRKGauss(2)),
        ("CGVI", pendulum_iode, CGVI(BGau2, QGau2)),
        ("DGVI", pendulum_iode, DGVI(BGau2, QGau2)),
        ("FLRK(Gauss(2))", lotka_volterra_lode, FLRK(Gauss(2))),
        ("PMVImidpoint", oscillator_lode, PMVImidpoint()),
        ("VPRKpTableau(4)", pendulum_iode, VPRKpTableau(4)),
        ("SPARKGLRK(2)", pendulum_idae, SPARKGLRK(2)))
        @testset "$name" begin
            sol, _, steps = warnings(() -> integrate(prob, method; nonconv...))
            @test sol.retcode === ReturnCode.MaxIters
            @test steps == [1, 2, 4, 8]
        end
    end

    # a step of these methods converges in one iteration from some starts, so the loop counts
    # fewer failures than steps; the first step fails and is warned, and every warning is the
    # loop's
    for (name, prob, method) in (
        ("DVIA", lotka_volterra_lode, DVIA()),
        ("HPImidpoint", oscillator_lode, HPImidpoint(ϕ, D₁ϕ, D₂ϕ, Dₐϕ, Float64[])))
        @testset "$name" begin
            sol, _, steps = warnings(() -> integrate(prob, method; nonconv...))
            @test sol.retcode !== ReturnCode.Success
            @test first(steps) == 1
            @test all(!isnothing, steps)
        end
    end
end

@testset "$(rpad("A converging run ends with Success and no warning",80))" begin
    for (name, prob, method) in (
        ("Gauss(2), ODE", pendulum_ode, Gauss(2)),
        ("Gauss(2), IODE", pendulum_iode, Gauss(2)),
        ("PartitionedGauss(2), PODE", pendulum_pode, PartitionedGauss(2)),
        ("PartitionedGauss(2), IODE", pendulum_iode, PartitionedGauss(2)),
        ("VPRKGauss(2)", pendulum_iode, VPRKGauss(2)),
        ("CGVI", pendulum_iode, CGVI(BGau2, QGau2)),
        ("DGVI", pendulum_iode, DGVI(BGau2, QGau2)),
        ("FLRK(Gauss(2))", lotka_volterra_lode, FLRK(Gauss(2))),
        ("MidpointProjection(FLRK(Gauss(2)))", lotka_volterra_lode,
        MidpointProjection(FLRK(Gauss(2)))),
        ("SymmetricProjection(FLRK(Gauss(2)))", lotka_volterra_lode,
        SymmetricProjection(FLRK(Gauss(2)))),
        ("PMVImidpoint", oscillator_lode, PMVImidpoint()),
        ("DVIA", lotka_volterra_lode, DVIA()),
        ("HPImidpoint", oscillator_lode, HPImidpoint(ϕ, D₁ϕ, D₂ϕ, Dₐϕ, Float64[])),
        ("SPARKGLRK(2)", pendulum_idae, SPARKGLRK(2)))
        @testset "$name" begin
            sol, msgs, _ = warnings(() -> integrate(prob, method))
            @test sol.retcode === ReturnCode.Success
            @test isempty(msgs)
            @test sol.q[end] != sol.q[0]
        end
    end

    # VPRKpTableau(4) converges on its Lotka–Volterra problem at Δt = 0.01, and its error against
    # Gauss(8) is 8.9E-16 under GeometricSolvers 0.1.6. KNOWN_ISSUES K47 records the runs of
    # VPRKpTableau that fail.
    @testset "VPRKpTableau(4), Lotka–Volterra" begin
        lv = (timespan = (0.0, 0.1), timestep = 0.01,
            parameters = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0))
        iode = LotkaVolterra2d.iodeproblem([1.0, 1.0]; lv...)
        ode = LotkaVolterra2d.odeproblem([1.0, 1.0]; lv...)
        sol, msgs, _ = warnings(() -> integrate(iode, VPRKpTableau(4)))
        @test sol.retcode === ReturnCode.Success
        @test isempty(msgs)
        @test relative_maximum_error(sol.q, integrate(ode, Gauss(8)).q) < 1E-15
    end
end

@testset "$(rpad("A NaN in the vector field ends the run with Unstable",80))" begin
    fnan = ODEProblem((v, t, q, params) -> (v .= t > 0.22 ? NaN : -q[1]), (0.0, 0.5), 0.1, [1.0])
    sol, msgs, steps = warnings(() -> integrate(fnan, Gauss(1)))
    @test sol.retcode === ReturnCode.Unstable
    @test steps == [3]
    @test startswith(first(msgs),
        "Nonlinear solver failed at timestep n=3: GeometricSolvers returned NONFINITE")
end

@testset "$(rpad("A failed FLRK solve ends the step before the adjoint solve",80))" begin
    # v̄ is NaN after t = 0.22, so the position solve of step 3 ends with NONFINITE. ϑ is evaluated
    # by the adjoint solve, at the position stages, and records whether a stage was not finite.
    seen = Ref(false)
    function ϑ(θ, t, q, v, params)
        seen[] |= !all(isfinite, q)
        θ .= 2 .* q
    end
    f(f, t, q, v, params) = f .= -3 .* q
    ω(ω, t, q, v, params) = ω .= 0
    l(t, q, v, params) = zero(eltype(q))
    v̄(v, t, q, p, params) = v .= t > 0.22 ? NaN : -0.5 .* q
    fnan = LODEProblem(ϑ, f, ω, l, (0.0, 0.5), 0.1, [1.0], [2.0]; v̄ = v̄)
    sol, msgs, steps = warnings(() -> integrate(fnan, FLRK(Gauss(1))))
    @test sol.retcode === ReturnCode.Unstable
    @test steps == [3]
    @test startswith(first(msgs),
        "Nonlinear solver failed at timestep n=3: GeometricSolvers returned NONFINITE")
    @test !seen[]
end

@testset "$(rpad("A singular adjoint matrix of FLRK ends the run with InternalLinearSolveFailed",80))" begin
    # Gauss(1) has a = 1/2. With v̄ = λq and h = 1/8, the adjoint matrix 1 + h a λ is 0 exactly
    # at λ = -16, and the position matrix 1 - h a λ is 2; at λ = -15 both are regular.
    ϑ(θ, t, q, v, params) = θ .= 2 .* q
    f(f, t, q, v, params) = f .= -3 .* q
    ω(ω, t, q, v, params) = ω .= 0
    l(t, q, v, params) = zero(eltype(q))
    linear(λ) = LODEProblem(ϑ, f, ω, l, (0.0, 0.5), 0.125, [1.0], [2.0];
        v̄ = (v, t, q, p, params) -> v .= λ .* q)

    sol, msgs, steps = warnings(() -> integrate(linear(-16.0), FLRK(Gauss(1))))
    @test sol.retcode === ReturnCode.InternalLinearSolveFailed
    @test steps == [1]
    @test startswith(first(msgs),
        "Nonlinear solver failed at timestep n=1: GeometricSolvers returned SINGULAR")

    # a projection updates its FLRK parent with no status to return, so the singular matrix throws
    for P in (MidpointProjection, SymmetricProjection)
        @test_throws r"^SingularException: " integrate(linear(-16.0), P(FLRK(Gauss(1))))
    end

    sol, msgs, _ = warnings(() -> integrate(linear(-15.0), FLRK(Gauss(1))))
    @test sol.retcode === ReturnCode.Success
    @test isempty(msgs)
    # the midpoint rule on q̇ = λq multiplies q by (1 + hλ/2) / (1 - hλ/2) in each step
    @test isapprox(sol.q[end][1], ((1 - 15 / 16) / (1 + 15 / 16))^4; rtol = 8eps())
end

@testset "$(rpad("A Float32 run keeps its precision",80))" begin
    f32 = ODEProblem((v, t, q, params) -> (v .= -q), (0.0f0, 1.0f0), 0.1f0, [1.0f0])
    record = Vector{GS.SolverStatus{Float32}}(undef, 10)
    sol = integrate(f32, Gauss(2); record = record)
    @test eltype(sol.q[end]) === Float32
    @test sol.retcode === ReturnCode.Success
    @test all(s -> s.code == GS.SUCCESS, record)
    # the exact solution is exp(-t); Gauss(2) has the order 4, and 1e-5 is far above its error
    # at Δt = 0.1 and far below the error of a step that is not taken
    @test isapprox(sol.q[end][1], exp(-1.0f0); rtol = 1.0f-5)
end
