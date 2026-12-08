using GeometricIntegrators.Integrators: ProjectionIntegrator
using GeometricIntegratorsBase: CacheDict
using Test

# The parameter `CT` of `ProjectionIntegrator` is bounded by `CacheDict`, not by the dependent
# `CacheDict{PT, MT}`. With the dependent bound, inference on Julia 1.14 spends more than a
# minute in type intersection when it looks up the constructor with abstract argument types and
# a second constructor method with a parametric problem type matches the call; with `CacheDict`
# it takes about a second.
@testset "Bound of the cache parameter" begin
    params = Base.unwrap_unionall(ProjectionIntegrator).parameters
    CT = only(filter(p -> p.name === :CT, collect(params)))
    @test CT.ub === CacheDict
end

# The query of that case runs in a child process, so that a stall fails this test instead of
# hanging the suite.
const QUERY = raw"""
using GeometricBase: AbstractProblem
using GeometricEquations: AbstractProblemPODE
using GeometricIntegrators
import GeometricIntegrators.Integrators: ProjectionIntegrator

# A second constructor method that the call of the default constructor matches.
ProjectionIntegrator(::AbstractProblemPODE{DT, TT}, ::ProjectedMethod, a, b, c, d) where {DT, TT} = nothing

method = SymmetricProjection(ImplicitMidpointRK())
Base.infer_return_type(integrate, Tuple{AbstractProblem, typeof(method)})
"""

const TIME_LIMIT = 120

@testset "Inference of integrate with an abstract problem type" begin
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $QUERY`
    proc = run(cmd; wait = false)
    finished = timedwait(() -> !process_running(proc), TIME_LIMIT) === :ok
    finished || kill(proc)
    wait(proc)

    @test finished
    @test success(proc)
end
