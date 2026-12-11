"""
A `ProjectedMethod` consists of a [`ProjectionMethod`](@ref) and a [`GeometricMethod`](@ref).
"""
struct ProjectedMethod{PT <: ProjectionMethod, MT <: GeometricMethod} <: ProjectionMethod
    projection::PT
    method::MT

    function ProjectedMethod(proj::ProjectionMethod, method::GeometricMethod)
        _method = initmethod(method)
        new{typeof(proj), typeof(_method)}(proj, _method)
    end
end

projection(proj::ProjectedMethod) = proj.projection
Base.parent(proj::ProjectedMethod) = proj.method

initmethod(projection::ProjectedMethod) = projection
function initmethod(projection::ProjectionMethod, method::GeometricMethod)
    ProjectedMethod(projection, method)
end

# The parent method as it integrates `problem`, as `GeometricIntegrator` initialises a method: a
# named method, such as `VPRKGauss(2)`, builds its tableau here, once, and not in every
# `solversize` of a step.
function initmethod(method::ProjectedMethod, problem::GeometricProblem)
    ProjectedMethod(projection(method), initmethod(parent(method), problem))
end

# The projected method that integrates `problem`. A projection whose parameter was not given
# depends on the problem: the symmetric and the midpoint projection replace R(∞) by 1 on a
# `DAEProblem` (see `symmetric_projection.jl`); every other method stays as it is.
resolve_projection(::AbstractProblem, method::ProjectionMethod) = method

@doc raw"""
The `ProjectionIntegrator` is the counterpart to the `GeometricIntegrator` for [`ProjectionMethod`](@ref)s.
"""
struct ProjectionIntegrator{
    MT <: ProjectionMethod,
    PT <: AbstractProblem,
    # `CacheDict`, not `CacheDict{PT, MT}`: with the dependent bound, inference on Julia 1.14
    # spends more than a minute in type intersection when it looks up this constructor with
    # abstract argument types, as for `integrate(::AbstractProblem, method)`, and a second
    # constructor method with a parametric problem type, which another package can add,
    # matches the call.
    CT <: CacheDict,
    ST <: Union{NonlinearSolver, SolverMethod},
    IT <: Union{InitialGuess, Extrapolation},
    SIT <: AbstractIntegrator,
    SST <: AbstractSolverState
} <: AbstractIntegrator
    problem::PT
    method::MT
    caches::CT
    solver::ST
    iguess::IT
    subint::SIT
    # built once with the solver and reset by every solve, so a step builds no solver state
    solverstate::SST
end

function ProjectionIntegrator(
        problem::AbstractProblem,
        projectionmethod::ProjectionMethod,
        solvermethod::SolverMethod,
        iguess::Union{InitialGuess, Extrapolation},
        subint::AbstractIntegrator;
        method = initmethod(projectionmethod, problem),
        caches = nothing,
        options...
)
    method = resolve_projection(problem, method)
    caches = something(caches, CacheDict(problem, method))
    solver = initsolver(solvermethod, method, caches;
        (isempty(options) ? default_options(projectionmethod, problem) : options)...)
    ProjectionIntegrator(
        problem, method, caches, solver, iguess, subint, SolverState(solver))
end

function ProjectionIntegrator(
        problem::AbstractProblem,
        projectionmethod::ProjectionMethod,
        solvermethod::SolverMethod,
        iguess::Union{InitialGuess, Extrapolation},
        parent_solvermethod::SolverMethod,
        parent_iguess::Union{InitialGuess, Extrapolation};
        kwargs...
)
    subint = GeometricIntegrator(problem, parent(projectionmethod), parent_solvermethod,
        parent_iguess; default_options(parent(projectionmethod), problem)...)
    ProjectionIntegrator(problem, projectionmethod, solvermethod, iguess, subint; kwargs...)
end

function GeometricIntegrator(
        problem::AbstractProblem,
        method::ProjectionMethod;
        solver = default_solver(method),
        initialguess = default_iguess(method),
        parent_solver = default_solver(parent(method)),
        parent_initialguess = default_iguess(parent(method)),
        kwargs...
)
    ProjectionIntegrator(problem, method, solver, initialguess,
        parent_solver, parent_initialguess; kwargs...)
end

problem(int::ProjectionIntegrator) = int.problem
method(int::ProjectionIntegrator) = int.method
caches(int::ProjectionIntegrator) = int.caches
solver(int::ProjectionIntegrator) = int.solver
iguess(int::ProjectionIntegrator) = int.iguess
initialguess(int::ProjectionIntegrator) = int.iguess
subint(int::ProjectionIntegrator) = int.subint
solverstate(int::ProjectionIntegrator) = int.solverstate
# solstep(int::ProjectionIntegrator) = int.solstep

cache(int::ProjectionIntegrator, DT) = caches(int)[DT]
cache(int::ProjectionIntegrator) = cache(int, datatype(problem(int)))
nconstraints(int::ProjectionIntegrator) = nconstraints(problem(int))
nlsolution(int::ProjectionIntegrator) = nlsolution(cache(int))

Base.ndims(int::ProjectionIntegrator) = ndims(cache(int))

equations(int::ProjectionIntegrator) = functions(problem(int))
timestep(int::ProjectionIntegrator) = timestep(problem(int))

initialize!(int::ProjectionIntegrator) = initialize!(subint(int))

# const DAEProjectionIntegrator{MT} = ProjectionIntegrator{MT, <:DAEProblem} where {{MT <: ProjectionMethod}}
# const IODEProjectionIntegrator{MT} = ProjectionIntegrator{MT, <:IODEProblem} where {{MT <: ProjectionMethod}}
# const LODEProjectionIntegrator{MT} = ProjectionIntegrator{MT, <:LODEProblem} where {{MT <: ProjectionMethod}}

function project!(sol, U::AbstractVector, G::AbstractVector,
        int::ProjectionIntegrator{<:ProjectionMethod, <:DAEProblem})
    sol.q .+= timestep(int) .* U
end

function project!(sol,
        U::AbstractVector,
        G::AbstractVector,
        int::ProjectionIntegrator{<:ProjectionMethod,
            <:Union{IODEProblem, LODEProblem, PDAEProblem, HDAEProblem}})
    sol.q .+= timestep(int) .* U
    sol.p .+= timestep(int) .* G
end

# function project!(sol, problem::EquationProblem, method::ProjectionMethod, cache::ProjectionCache)
#     project(solstep, problem, method, cache.U, cache.G, cache.λ)
# end
