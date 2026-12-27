using GeometricIntegrators
using GeometricProblems.HarmonicOscillator
using GeometricProblems: LotkaVolterra2d
using Test

import GeometricEquations
import GeometricIntegratorsBase
import GeometricSolutions

const GE = GeometricEquations
const GIB = GeometricIntegratorsBase

odes = odeensemble()
podes = podeensemble()

refs = exact_solution(odes)
prefs = exact_solution(podes)

@testset "$(rpad("ODE Ensembles",80))" begin
    sols = integrate(odes, Gauss(2))
    @test relative_maximum_error(sols, refs).q < 4E-8
end

@testset "$(rpad("PODE Ensembles",80))" begin
    psols = integrate(podes, Gauss(2))
    @test relative_maximum_error(psols, prefs).q < 8E-6
    @test relative_maximum_error(psols, prefs).p < 8E-6
end

# The ensemble of `prob`'s equation with the initial states `ics` and two members' parameters:
# those of `prob`, and those of `prob` with the spring constant `k₂`. On the DAE, `k = 2` with
# `q₀ = 0.25` has the energy of `k = 0.5` with `q₀ = 0.5`, which the DAE's constraint fixes.
function ensemble_of(prob, ics, k₂)
    p = GE.parameters(prob)
    GE.EnsembleProblem(GE.equation(prob), GE.timespan(prob), GE.timestep(prob), ics,
        [p, merge(p, (k = oftype(p.k, k₂),))])
end

dae_ensemble = ensemble_of(HarmonicOscillator.daeproblem(),
    [(q = [0.5, 0.0], λ = [0.0]), (q = [0.25, 0.0], λ = [0.0])], 2.0)
iode_ensemble = ensemble_of(HarmonicOscillator.iodeproblem(),
    [(q = [0.5], p = [0.0]), (q = [0.3], p = [0.1])], 2.0)

@testset "$(rpad("Projection Ensembles",80))" for (ens, m) in (
    (dae_ensemble, SymmetricProjection(Gauss(2))),
    (dae_ensemble, MidpointProjection(Gauss(2))),
    (dae_ensemble, PostProjection(Gauss(2))),
    (iode_ensemble, SymmetricProjection(VPRKGauss(2))),
    (iode_ensemble, PostProjection(VPRKGauss(2))),
    (iode_ensemble, SymplecticProjection(VPRKGauss(2))))
    sols = integrate(ens, m)
    for i in 1:2
        own = integrate(GE.problem(ens, i), m)
        @test sols[i].retcode === GeometricSolutions.ReturnCode.Success
        @test all(n -> isapprox(sols[i].q[n], own.q[n]; rtol = 8 * eps()), 0:ntime(own))
    end
    @test sols[1].q[end] != sols[2].q[end]

    # the member view carries the second member's problem at both levels and shares the rest
    int = GeometricIntegrator(GE.problem(ens, 1), m)
    p₂ = GE.problem(ens, 2)
    v = GIB.memberintegrator(int, p₂)
    @test GIB.problem(v) === p₂
    @test GIB.problem(GeometricIntegrators.Integrators.subint(v)) === p₂
    @test GIB.method(v) === GIB.method(int)
    @test GIB.caches(v) === GIB.caches(int)
    @test GIB.solver(v) === GIB.solver(int)
    @test GIB.iguess(v) === GIB.iguess(int)

    # the projection's own initial guess, which differs from the sub-integrator's Hermite one
    intₘ = GeometricIntegrator(GE.problem(ens, 1), m;
        initialguess = GIB.MidpointExtrapolation())
    @test GIB.iguess(GIB.memberintegrator(intₘ, p₂)) === GIB.iguess(intₘ)
end

# The Lotka–Volterra 2d IODE of `test/projections/projections_vprk_tests.jl`, with two members
# that differ in the initial condition and in `b₂`. On the harmonic oscillator, whose `∇ϑ` is
# singular, the projection on `p` fails, and the projection on `q` ends wrong with `Success`
# (issue #368).
lv_iode = LotkaVolterra2d.iodeproblem([1.0, 1.0]; timespan = (0.0, 0.1), timestep = 0.01,
    parameters = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0))
lv_params = GE.parameters(lv_iode)
lv_ensemble = GE.EnsembleProblem(GE.equation(lv_iode), GE.timespan(lv_iode),
    GE.timestep(lv_iode),
    [(q = q, p = LotkaVolterra2d.ϑ(0.0, q)) for q in ([1.0, 1.0], [1.2, 0.8])],
    [lv_params, merge(lv_params, (b₂ = -1.0,))])

# Each step of a variational projection reads the projection of the step before from the caches
# that the members share, and each member's run starts from the state of a new integrator, so
# each member equals its own run.
@testset "$(rpad("Variational Projection Ensembles",80))" for m in (
    VariationalProjectionOnP(VPRKGauss(2)), VariationalProjectionOnQ(VPRKGauss(2)))
    sols = integrate(lv_ensemble, m)
    for i in 1:2
        own = integrate(GE.problem(lv_ensemble, i), m)
        @test sols[i].retcode === GeometricSolutions.ReturnCode.Success
        @test all(n -> isapprox(sols[i].q[n], own.q[n]; rtol = 8 * eps()), 0:ntime(own))
        @test all(n -> isapprox(sols[i].p[n], own.p[n]; rtol = 8 * eps()), 0:ntime(own))
    end
    @test sols[1].q[end] != sols[2].q[end]
end

@testset "$(rpad("Projection Ensembles in Float32",80))" begin
    dae = HarmonicOscillator.daeproblem(Float32[0.5, 0.0], Float32[0];
        timespan = (0.0f0, 1.0f0), timestep = 0.1f0)
    ics = [
        (q = Float32[0.5, 0.0], λ = Float32[0]), (q = Float32[0.25, 0.0], λ = Float32[0])]
    ens = ensemble_of(dae, ics, 2)
    sols = integrate(ens, SymmetricProjection(Gauss(2)))
    for i in 1:2
        own = integrate(GE.problem(ens, i), SymmetricProjection(Gauss(2)))
        @test sols[i].retcode === GeometricSolutions.ReturnCode.Success
        @test eltype(sols[i].q[end]) == Float32
        @test all(n -> isapprox(sols[i].q[n], own.q[n]; rtol = 8 * eps(Float32)),
            0:ntime(own))
    end
end

@testset "$(rpad("caches is GeometricIntegratorsBase's",80))" begin
    @test GeometricIntegrators.Integrators.caches === GIB.caches
end
