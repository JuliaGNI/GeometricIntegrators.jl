"""
Implements the [`GeometricIntegrator`](@extref GeometricIntegratorsBase.GeometricIntegrator) interface for the exact solution of a substep in [`SODE`](@extref GeometricEquations.SODE).
"""
struct ExactSolution <: GeometricMethod end

function Cache{ST}(problem::SubstepProblem, method::ExactSolution; kwargs...) where {ST}
    SplittingCache{ST, typeof(timestep(problem))}(initial_conditions(problem).q; kwargs...)
end

@inline CacheType(ST, problem::SubstepProblem, ::ExactSolution) = SplittingCache{
    ST, typeof(timestep(problem))}

function integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:ExactSolution, <:SubstepProblem})
    # copy previous solution
    cache(int).q .= sol.q

    # compute new solution
    solutions(problem(int)).q(
        sol.q, history[1].t + timestep(int), cache(int).q, history[1].t, params)
end
