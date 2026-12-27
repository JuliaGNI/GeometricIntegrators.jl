using GeometricIntegrators
using GeometricIntegrators.SPARK
using CompactBasisFunctions: Lagrange
using QuadratureRules: GaussLegendreQuadrature, nodes
using Test

import GeometricIntegratorsBase
import GeometricIntegratorsBase: solver
import GeometricProblems.HarmonicOscillator
import GeometricProblems.LotkaVolterra2d
import GeometricSolvers

const GI = GeometricIntegrators
const GS = GeometricSolvers

# a solver of no package that an integrator takes
struct ForeignSolver end

ode = HarmonicOscillator.odeproblem()
pode = HarmonicOscillator.podeproblem()
hode = HarmonicOscillator.hodeproblem()
iode = HarmonicOscillator.iodeproblem()
lode = HarmonicOscillator.lodeproblem()
lvlode = LotkaVolterra2d.lodeproblem()
idae = LotkaVolterra2d.idaeproblem()
hdae = LotkaVolterra2d.hdaeproblem()

QGau2 = GaussLegendreQuadrature(2)
BGau2 = Lagrange(nodes(QGau2))

function isnewtonlu(s)
    s isa GS.NonlinearSolver && s.method isa GS.Newton &&
        s.method.linsolve isa GS.LUFactorization
end

@testset "$(rpad("Default solver of each method family",80))" begin
    # GeometricSolvers' `Newton()` defaults to `LUFactorization()`
    @test isnewtonlu(solver(GeometricIntegrator(ode, Gauss(2))))
    @test isnewtonlu(solver(GeometricIntegrator(iode, Gauss(2))))
    @test isnewtonlu(solver(GeometricIntegrator(pode, PartitionedGauss(2))))
    @test isnewtonlu(solver(GeometricIntegrator(iode, PartitionedGauss(2))))
    @test isnewtonlu(solver(GeometricIntegrator(lode, FLRK(Gauss(2)))))
    @test isnewtonlu(solver(GeometricIntegrator(iode, VPRKGauss(2))))
    @test isnewtonlu(solver(GeometricIntegrator(lode, PMVImidpoint())))
    @test isnewtonlu(solver(GeometricIntegrator(iode, CGVI(BGau2, QGau2))))
    @test isnewtonlu(solver(GeometricIntegrator(iode, DGVI(BGau2, QGau2))))
    @test isnewtonlu(solver(GeometricIntegrator(lvlode, DVIA())))
    @test isnewtonlu(solver(GeometricIntegrator(ode, AverageVectorField())))
    @test isnewtonlu(solver(GeometricIntegrator(pode, AverageVectorField())))
    @test isnewtonlu(solver(GeometricIntegrator(ode, AVF4())))
    @test isnewtonlu(solver(GeometricIntegrator(pode, AVF4())))
    @test isnewtonlu(solver(GeometricIntegrator(hode, DiscreteGradientMethod())))
    @test isnewtonlu(solver(GeometricIntegrator(idae, SPARKGLRK(2))))
    @test isnewtonlu(solver(GeometricIntegrator(hdae, TableauHSPARKLobattoIIIAB(2))))

    # VSPARK's stage Jacobian can be rank-deficient (KNOWN_ISSUES K45), so its Newton solves
    # the linear systems by SVD
    for method in (VSPARK(SPARKLobattoIIIAIIIB(3)), VSPARK(SPARKGLRK(2)))
        s = solver(GeometricIntegrator(idae, method))
        @test s isa GS.NonlinearSolver && s.method isa GS.Newton &&
              s.method.linsolve isa GS.SVDFactorization
    end

    # an explicit method has no solver
    @test solver(GeometricIntegrator(ode, RK4())) === nothing
end

@testset "$(rpad("Every default solver of this package is GeometricSolvers' Newton",80))" begin
    own = [m
           for m in methods(GeometricIntegratorsBase.default_solver)
           if Base.moduleroot(m.module) === GI]
    @test length(own) == 18
    for m in own
        T = Base.rewrap_unionall(Base.unwrap_unionall(m.sig).parameters[2], m.sig)
        rts = Base.return_types(GeometricIntegratorsBase.default_solver, Tuple{T})
        @test !isempty(rts) && all(rt -> rt <: GS.Newton, rts)
    end
end

@testset "$(rpad("Removed SimpleSolvers options and solvers are refused",80))" begin
    for (key, value, replacement) in (
        (:verbosity, 0, "it has no counterpart in GeometricSolvers"),
        (:warn_iterations, 0, "it has no counterpart in GeometricSolvers"),
        (:linear_solver_method, :lu,
        "use solver = Newton(; linsolve = LUFactorization())"))
        for (prob, method) in ((ode, Gauss(2)), (hdae, TableauHSPARKLobattoIIIAB(2)))
            err = try
                GeometricIntegrator(prob, method; (key => value,)...)
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test startswith(err.msg,
                "$(key) is a SimpleSolvers option, removed in GeometricIntegratorsBase 0.8; ")
            @test occursin(replacement, err.msg)
        end
    end

    err = try
        GeometricIntegrator(ode, Gauss(2); solver = ForeignSolver())
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin(
        "is refused: an integrator takes nothing or a GeometricSolvers.NonlinearMethod", err.msg)
end
