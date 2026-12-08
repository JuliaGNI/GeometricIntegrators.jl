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

# The run of `f`, and the time steps that the warnings of the integration loop name. Other
# warnings, such as those of the Hermite extrapolation, name no time step and are skipped.
function warned_steps(f)
    logger = Test.TestLogger(min_level = Logging.Warn)
    result = with_logger(f, logger)
    found = [match(r"timestep n=(\d+)", string(r.message))
             for r in logger.logs if r.level == Logging.Warn]
    return result, [parse(Int, m[1]) for m in found if m !== nothing]
end

# the first warning of the run, or the empty string
function first_warning(f)
    logger = Test.TestLogger(min_level = Logging.Warn)
    result = with_logger(f, logger)
    msgs = [string(r.message) for r in logger.logs if r.level == Logging.Warn]
    return result, isempty(msgs) ? "" : first(msgs)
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
            sol, steps = warned_steps(() -> integrate(prob, method; nonconv...))
            @test sol.retcode === ReturnCode.MaxIters
            @test steps == [1, 2, 4, 8]
        end
    end

    # a step of these methods converges in one iteration from some starts, so the loop counts
    # fewer failures than steps; the first step fails and is warned
    for (name, prob, method) in (
        ("DVIA", lotka_volterra_lode, DVIA()),
        ("HPImidpoint", oscillator_lode, HPImidpoint(ϕ, D₁ϕ, D₂ϕ, Dₐϕ, Float64[])))
        @testset "$name" begin
            sol, steps = warned_steps(() -> integrate(prob, method; nonconv...))
            @test sol.retcode !== ReturnCode.Success
            @test first(steps) == 1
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
        ("PMVImidpoint", oscillator_lode, PMVImidpoint()),
        ("DVIA", lotka_volterra_lode, DVIA()),
        ("HPImidpoint", oscillator_lode, HPImidpoint(ϕ, D₁ϕ, D₂ϕ, Dₐϕ, Float64[])),
        ("SPARKGLRK(2)", pendulum_idae, SPARKGLRK(2)))
        @testset "$name" begin
            sol, steps = warned_steps(() -> integrate(prob, method))
            @test sol.retcode === ReturnCode.Success
            @test isempty(steps)
            @test sol.q[end] != sol.q[0]
        end
    end
end

@testset "$(rpad("A NaN in the vector field ends the run with Unstable",80))" begin
    fnan = ODEProblem((v, t, q, params) -> (v .= t > 0.22 ? NaN : -q[1]), (0.0, 0.5), 0.1, [1.0])
    sol, steps = warned_steps(() -> integrate(fnan, Gauss(1)))
    @test sol.retcode === ReturnCode.Unstable
    @test steps == [3]
    _, msg = first_warning(() -> integrate(fnan, Gauss(1)))
    @test startswith(msg, "Nonlinear solver failed at timestep n=3: GeometricSolvers returned NONFINITE")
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
