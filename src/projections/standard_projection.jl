struct StandardProjection{DT} <: ProjectionMethod
    RU::Vector{DT}
    RG::Vector{DT}

    function StandardProjection(RU, RG, R∞ = 1)
        DT, RU, RG = _projection_weights(RU, RG, R∞)
        new{DT}(RU, RG)
    end
end

function PostProjection(method::GeometricMethod)
    ProjectedMethod(StandardProjection([0, 1], [0, 1]), method)
end
function SymplecticProjection(method::Union{PRKMethod, VPRKMethod};
        R∞ = projection_parameter(tableau(method)))
    _check_symplectic_projection_parameter(R∞, tableau(method))
    ProjectedMethod(StandardProjection([0, 1], [0, 1], R∞), method)
end

# The symplectic projection has the weights RU = RG = [0, R∞], so a parameter of zero removes the
# Lagrange multiplier from the equations of the projection and leaves it undetermined.
function _check_symplectic_projection_parameter(R∞, ::PartitionedTableau{T}) where {T}
    abs(R∞) ≤ _projection_tolerance(T) && throw(ArgumentError(
        "SymplecticProjection cannot be solved for a projection parameter of zero, " *
        "got R∞ = $(R∞); pass a nonzero projection parameter as the keyword R∞"))
    return R∞
end
# Each step of a standard projection starts with the projection of the previous step, weighted by
# `RU[1]` and `RG[1]`, and no run resets it, so with a nonzero weight the first member of an
# ensemble would hand its last step to the second (K60). Such a projection refuses the ensemble.
function _check_member_projection(proj::StandardProjection)
    (iszero(proj.RU[1]) && iszero(proj.RG[1])) || throw(ArgumentError(
        "an EnsembleProblem cannot be integrated through a standard projection with " *
        "RU[1] = $(proj.RU[1]) and RG[1] = $(proj.RG[1]), such as VariationalProjectionOnP " *
        "or VariationalProjectionOnQ: each member would start from the last projection step " *
        "of the member before it; integrate the members one by one, each with its own " *
        "integrator, or use SymmetricProjection, MidpointProjection, PostProjection or " *
        "SymplecticProjection"))
    return nothing
end

function VariationalProjectionOnP(method::GeometricMethod)
    ProjectedMethod(StandardProjection([0, 1], [1, 0]), method)
end
function VariationalProjectionOnQ(method::GeometricMethod)
    ProjectedMethod(StandardProjection([1, 0], [0, 1]), method)
end

# description(::PostProjection) = "Post projection"
# description(::SymplecticProjection) = "Symplectic Projection"
# description(::VariationalProjectionOnP) = @doc raw"Variational projection on $(p_{n}, q_{n+1})$"
# description(::VariationalProjectionOnQ) = @doc raw"Variational projection on $(q_{n}, p_{n+1})$"

const StandardProjectionIntegrator{PT} = ProjectionIntegrator{
    <:ProjectedMethod{<:StandardProjection, <:GeometricMethod},
    PT} where {PT <: AbstractProblem}

function Cache{ST}(problem::EquationProblem,
        method::ProjectedMethod{<:StandardProjection}; kwargs...) where {ST}
    ProjectionCache{ST}(problem, method; kwargs...)
end

@inline CacheType(ST, problem::EquationProblem,
    method::ProjectedMethod{<:StandardProjection}) = ProjectionCache{
    ST, timetype(problem), typeof(problem),
    nconstraints(problem), solversize(parent(method), problem)}

default_solver(::ProjectedMethod{<:StandardProjection}) = GeometricSolvers.Newton()

function split_nlsolution(x::AbstractVector, int::StandardProjectionIntegrator)
    D = ndims(cache(int))
    M = nconstraints(int)
    N = solversize(parent(method(int)), problem(int))

    x̄ = @view x[1:N]
    x̃ = @view x[(N + 1):(N + D + M)]

    return (x̄, x̃)
end

# The projection solves for `x̃`, a view into the solution vector of the cache. A GeometricSolvers
# solver built on a view holds a `Vector` iterate of the view's length, `solver.x`, in which
# `solve_step!` solves.
function initsolver(solvermethod::GeometricSolvers.NonlinearMethod,
        ::ProjectedMethod{<:StandardProjection}, caches::CacheDict, p; options...)
    _, x̃ = split_nlsolution(cache(caches))
    GeometricSolvers.init(GeometricSolvers.NonlinearProblem(residual!), x̃, solvermethod, p;
        options = GeometricIntegratorsBase.solver_options(real(eltype(x̃)); options...))
end

function solve_step!(int::StandardProjectionIntegrator, sol, params)
    x̃ = cache(int).x̃
    x = solver(int).x
    copyto!(x, x̃)
    status = last(GeometricSolvers.solve!(solver(int), x,
        (sol, params, GeometricIntegratorsBase.withoutsolver(int))))
    copyto!(x̃, x)
    return status
end

# function Base.show(io::IO, int::ProjectedMethod{<:StandardProjection})
#     print(io, "\nProjection method with:\n")
#     print(io, "   Timestep: $(timestep(int))\n")
#     print(io, "   Tableau:  $(description(tableau(int)))\n")
#     print(io, "   $(string(tableau(int)))")
#     # print(io, reference(int.params.tab))
# end

function initial_guess!(sol, history, params, int::StandardProjectionIntegrator)
    # compute initial guess for parent method
    initial_guess!(sol, history, params, subint(int))

    # set initial guess for Lagrange multiplier to zero
    cache(int).x̃[(ndims(cache(int)) + 1):end] .= 0
end

function components!(x::AbstractVector{ST}, sol, params,
        int::StandardProjectionIntegrator{<:DAEProblem}) where {ST}
    # get cache for internal stages
    local C = cache(int, ST)

    # copy x to q
    for k in eachindex(C.q)
        C.q[k] = x[k]
    end

    # copy x to λ
    for k in eachindex(C.λ)
        C.λ[k] = x[ndims(C) + k]
    end

    # compute u = u(q,λ)
    equations(int).u(C.u, sol.t, C.q, C.λ, params)
    C.U[1] .= projection(method(int)).RU[1] .* C.u
    C.U[2] .= projection(method(int)).RU[2] .* C.u

    # compute ϕ = ϕ(q)
    equations(int).ϕ(C.ϕ, sol.t, C.q, params)
end

function components!(x::AbstractVector{ST}, sol, params,
        int::StandardProjectionIntegrator{<:Union{IODEProblem, LODEProblem}}) where {ST}
    # get cache for internal stages
    local C = cache(int, ST)

    # copy x to q
    for k in eachindex(C.q)
        C.q[k] = x[k]
    end

    # copy x to λ
    for k in eachindex(C.λ)
        C.λ[k] = x[ndims(C) + k]
    end

    # compute u = λ
    C.U[1] .= projection(method(int)).RU[1] .* C.λ
    C.U[2] .= projection(method(int)).RU[2] .* C.λ

    # compute g = ∇ϑ(q)⋅λ
    equations(int).g(C.g, sol.t, C.q, C.v, C.λ, params)
    # TODO: This cache(int, ST).v does not necessary have a proper value
    # (important for the non-degenerate case)
    C.G[1] .= projection(method(int)).RG[1] .* C.g
    C.G[2] .= projection(method(int)).RG[2] .* C.g

    # project p
    C.p .= sol.p .+ timestep(int) .* C.G[2]

    # compute ϕ = ϑ(q) - p
    equations(int).ϑ(C.ϕ, sol.t, C.q, C.v, params)
    C.ϕ .-= C.p
end

function residual!(b::AbstractVector{ST}, sol, params, int::StandardProjectionIntegrator) where {ST}
    # get cache for internal stages
    local C = cache(int, ST)

    # compute b = q̄ - q - Δt * U
    for k in 1:ndims(C)
        b[k] = C.q[k] - sol.q[k] - timestep(int) * C.U[2][k]
    end

    # compute b = ϕ(q) or b = ϕ(q,p) or b = ϕ(...)
    for k in 1:nconstraints(int)
        b[ndims(C) + k] = C.ϕ[k]
    end
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol,
        params, int::StandardProjectionIntegrator) where {ST}
    # check that x and b are compatible
    @assert axes(x) == axes(b)

    # compute stages
    components!(x, sol, params, int)

    # compute residual of projection method
    residual!(b, sol, params, int)
end

# function update!(sol, params, x::AbstractVector{ST}, int::StandardProjectionIntegrator) where {ST}
#     # add perturbation for next time step to solution
#     # (same vector field as previous time step)
#     project!(sol, cache(int).U[1], cache(int).G[1], int)

#     # compute update of parent integrator
#     update!(sol, params, x̄, subint(int))

#     # add projection to solution
#     project!(sol, cache(int).U[2], cache(int).G[2], int)
# end

function integrate_step!(sol, history, params, int::StandardProjectionIntegrator)
    # add perturbation for next time step to solution
    # (same vector field as previous time step)
    project!(sol, cache(int).U[1], cache(int).G[1], int)

    # integrate one step with parent method; the step of a parent without a solver gives no
    # status, and a parent status `NONFINITE` or `SINGULAR` ends the step before the projection
    result = integrate_step!(sol, history, params, subint(int))
    parentstatus = result isa GeometricSolvers.SolverStatus ? result : nothing
    GeometricIntegratorsBase.isfatal(parentstatus) && return parentstatus

    # copy initial guess for projected solution to common solution vector
    cache(int).x̃[1:ndims(cache(int))] .= sol.q

    # call nonlinear solver for projection
    status = merge_status(parentstatus, solve_step!(int, sol, params))

    # check_jacobian(solver(int))
    # print_jacobian(solver(int))

    # TODO: copy λ/U/G to internal variables

    # add projection to solution
    components!(cache(int).x̃, sol, params, int)
    project!(sol, cache(int).U[2], cache(int).G[2], int)

    # println()
    # println("λ    = $(cache(int).λ)")
    # println("U[1] = $(cache(int).U[1])")
    # println("U[2] = $(cache(int).U[2])")
    # println("G[1] = $(cache(int).G[1])")
    # println("G[2] = $(cache(int).G[2])")
    # println()

    # # update solution step
    # update!(sol, params, nlsolution(int), int)

    return status
end
