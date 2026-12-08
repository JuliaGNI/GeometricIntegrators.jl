using GeometricIntegrators.Integrators: ProjectionIntegrator
using GeometricIntegratorsBase: CacheDict
using Test

# The parameter `CT` of `ProjectionIntegrator` is bounded by `CacheDict`, not by the dependent
# `CacheDict{PT, MT}`. With the dependent bound, inference of
# `integrate(::AbstractProblem, method)` for a projected method on Julia 1.14 spends more than a
# minute in type intersection when a second constructor method of `ProjectionIntegrator` with a
# parametric problem type matches the call; with `CacheDict` it takes about a second.
@testset "Bound of the cache parameter" begin
    params = Base.unwrap_unionall(ProjectionIntegrator).parameters
    CT = only(filter(p -> p.name === :CT, collect(params)))
    @test CT.ub === CacheDict
end
