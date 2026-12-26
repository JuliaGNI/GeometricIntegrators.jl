"""
A `ProjectedMethod` consists of a [`ProjectionMethod`](@extref GeometricIntegratorsBase.ProjectionMethod) and a [`GeometricMethod`](@extref GeometricIntegratorsBase.GeometricMethod).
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
The `ProjectionIntegrator` is the counterpart to the `GeometricIntegrator` for [`ProjectionMethod`](@extref GeometricIntegratorsBase.ProjectionMethod)s.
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
    ST <: Union{Nothing, GeometricSolvers.NonlinearSolver},
    IT <: Union{InitialGuess, Extrapolation},
    SIT <: AbstractIntegrator
} <: AbstractGeometricIntegrator
    problem::PT
    method::MT
    caches::CT
    solver::ST
    iguess::IT
    subint::SIT
end

# The solver is typed by the parameters of a step, `(sol, params, withoutsolver(int))`, as the
# solver of a `GeometricIntegrator` is.
function ProjectionIntegrator(
        problem::AbstractProblem,
        projectionmethod::ProjectionMethod,
        solvermethod,
        iguess::Union{InitialGuess, Extrapolation},
        subint::AbstractIntegrator;
        method = initmethod(projectionmethod, problem),
        caches = nothing,
        options...
)
    method = resolve_projection(problem, method)
    caches = something(caches, CacheDict(problem, method))
    view = ProjectionIntegrator(problem, method, caches, nothing, iguess,
        GeometricIntegratorsBase.withoutsolver(subint))
    solstep = GeometricIntegratorsBase.step_solution(problem)
    p = (GeometricIntegratorsBase.current(solstep),
        GeometricIntegratorsBase.parameters(solstep),
        view)
    # as in `GeometricIntegrator`, the options of the caller are merged into the defaults, which are
    # built only for a nonlinear solver, the only one that reads them
    solveroptions = solvermethod isa GeometricSolvers.NonlinearMethod ?
                    merge(default_options(method, problem), options) : options
    solver = initsolver(solvermethod, method, caches, p; solveroptions...)
    ProjectionIntegrator(problem, method, caches, solver, iguess, subint)
end

function ProjectionIntegrator(
        problem::AbstractProblem,
        projectionmethod::ProjectionMethod,
        solvermethod,
        iguess::Union{InitialGuess, Extrapolation},
        parent_solvermethod,
        parent_iguess::Union{InitialGuess, Extrapolation};
        kwargs...
)
    subint = GeometricIntegrator(problem, parent(projectionmethod), parent_solvermethod,
        parent_iguess)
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
# solstep(int::ProjectionIntegrator) = int.solstep

cache(int::ProjectionIntegrator, DT) = caches(int)[DT]
cache(int::ProjectionIntegrator) = cache(int, datatype(problem(int)))
nconstraints(int::ProjectionIntegrator) = nconstraints(problem(int))
nlsolution(int::ProjectionIntegrator) = nlsolution(cache(int))

Base.ndims(int::ProjectionIntegrator) = ndims(cache(int))

equations(int::ProjectionIntegrator) = functions(problem(int))
timestep(int::ProjectionIntegrator) = timestep(problem(int))

# The projection integrator `int` without its solvers: a `ProjectionIntegrator` with the problem,
# the method, the caches and the initial guess of `int`, the solver `nothing`, and the
# sub-integrator `withoutsolver(subint(int))`. It is the last of the parameters
# `(sol, params, withoutsolver(int))` that the residual of the projection receives.
function GeometricIntegratorsBase.withoutsolver(int::ProjectionIntegrator)
    ProjectionIntegrator(problem(int), method(int), caches(int), nothing, iguess(int),
        GeometricIntegratorsBase.withoutsolver(subint(int)))
end

# Resets the caches of the projection and the sub-integrator to the state of a new integrator.
# GeometricIntegratorsBase calls it once at the start of a run from the first step, so that the
# projection that a step of a standard projection carries into the next step starts at zero in
# every such run, and in the run of each member of an ensemble, whose members share the caches.
function reset!(int::ProjectionIntegrator)
    reset!(caches(int))
    reset!(subint(int))
    return nothing
end

# The integrator of the member `member` of an ensemble that `int` integrates: a
# `ProjectionIntegrator` with the problem `member`, the method, the caches, the solver and the
# initial guess of `int`, and the sub-integrator `memberintegrator(subint(int), member)`, so that
# the problem of both levels is the member's.
function GeometricIntegratorsBase.memberintegrator(int::ProjectionIntegrator,
        member::AbstractProblem)
    ProjectionIntegrator(member, method(int), caches(int), solver(int), iguess(int),
        GeometricIntegratorsBase.memberintegrator(subint(int), member))
end

# Solve the nonlinear system of the projection of one step in `nlsolution(int)`, with
# `solver(int)` and the parameters `(sol, params, withoutsolver(int))`, and return its
# `GeometricSolvers.SolverStatus`.
function solve_step!(int::ProjectionIntegrator, sol, params)
    last(GeometricSolvers.solve!(solver(int), nlsolution(int),
        (sol, params, GeometricIntegratorsBase.withoutsolver(int))))
end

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
