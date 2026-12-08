"""
    SymmetricProjection(R∞ = 1)
    SymmetricProjection(method; R∞)

The symmetric projection with the projection parameter `R∞`. For a Runge-Kutta, partitioned
Runge-Kutta or VPRK `method`, the parameter defaults to R(∞) of the method's tableau on an
`IODEProblem` or an `LODEProblem`, and to 1 on a `DAEProblem`. The integrator picks the value
when it is built, so before that the weights of the method show R(∞). A parameter given as `R∞`
is used on every problem.
"""
struct SymmetricProjection{DT} <: ProjectionMethod
    RU::Vector{DT}
    RG::Vector{DT}
    # true when the parameter is R(∞) of the tableau, not a value the caller gave
    defaulted::Bool

    function SymmetricProjection(R∞ = 1)
        DT, RU, RG = _projection_weights([1 // 2, 1 // 2], [1 // 2, 1 // 2], R∞)
        new{DT}(RU, RG, false)
    end

    function SymmetricProjection(R∞, ::TableauParameter)
        DT, RU, RG = _projection_weights([1 // 2, 1 // 2], [1 // 2, 1 // 2], R∞)
        new{DT}(RU, RG, true)
    end
end

function SymmetricProjection(method::GeometricMethod)
    ProjectedMethod(SymmetricProjection(), method)
end
function SymmetricProjection(method::Union{RKMethod, PRKMethod, VPRKMethod}; R∞ = nothing)
    isnothing(R∞) ?
    ProjectedMethod(
        SymmetricProjection(projection_parameter(tableau(method)), TableauParameter()), method) :
    ProjectedMethod(SymmetricProjection(R∞), method)
end

# The Runge–Kutta step of the parent method on a `DAEProblem` evaluates only the vector field,
# not the algebraic variable, so the projection is Hairer's for an ODE on a manifold, with the
# same multiplier at both ends (BIT 40, 2000, doi:10.1023/A:1022344502818, Eqs. (2.1)–(2.3)).
# The weight R(∞) of Chan, Chartier and Murua (Numer. Math. 97, 2004,
# doi:10.1007/s00211-003-0499-0, Eq. (28)) belongs to a step whose stages carry the algebraic
# variable. With R(∞) = -1 and a multiplier term u that does not depend on the state, the two
# corrections cancel, and a state that only the projection moves does not move.
function resolve_projection(
        ::DAEProblem, method::ProjectedMethod{<:SymmetricProjection{DT}}) where {DT}
    projection(method).defaulted ?
    ProjectedMethod(SymmetricProjection(one(DT)), parent(method)) : method
end

const SymmetricProjectionIntegrator{PT} = ProjectionIntegrator{
    <:ProjectedMethod{<:SymmetricProjection, <:GeometricMethod},
    PT} where {PT <: AbstractProblem}

function Cache{ST}(problem::EquationProblem,
        method::ProjectedMethod{<:SymmetricProjection}; kwargs...) where {ST}
    ProjectionCache{ST}(problem, method; kwargs...)
end

@inline CacheType(ST, problem::EquationProblem,
    method::ProjectedMethod{<:SymmetricProjection}) = ProjectionCache{
    ST, timetype(problem), typeof(problem),
    nconstraints(problem), solversize(parent(method), problem)}

default_solver(::ProjectedMethod{<:SymmetricProjection}) = GeometricSolvers.Newton()
default_iguess(::ProjectedMethod{<:SymmetricProjection}) = HermiteExtrapolation()

# function Base.show(io::IO, int::ProjectedMethod{<:SymmetricProjection})
#     print(io, "\nProjection method with:\n")
#     print(io, "   Timestep: $(timestep(int))\n")
#     print(io, "   Tableau:  $(description(tableau(int)))\n")
#     print(io, "   $(string(tableau(int)))")
#     # print(io, reference(int.params.tab))
# end

function split_nlsolution(x::AbstractVector, int::SymmetricProjectionIntegrator)
    D = ndims(cache(int))
    M = nconstraints(int)
    N = solversize(parent(method(int)), problem(int))

    x̄ = @view x[1:N]
    x̃ = @view x[(N + 1):(N + D + M)]

    return (x̄, x̃)
end

function initial_guess!(sol, history, params, int::SymmetricProjectionIntegrator)
    # compute initial guess for parent method
    initial_guess!(sol, history, params, subint(int))

    # copy initial guess for parent method to common solution vector
    _copy_parent_nlsolution!(cache(int).x̄, nlsolution(subint(int)))

    # compute initial guess for projected solution
    soltmp = (
        t = (sol.t + history[1].t) / 2,
        q = cache(int).q̃,
        p = cache(int).p̃,
        q̇ = cache(int).ṽ,
        ṗ = cache(int).f̃
    )
    solutionstep!(soltmp, history, problem(int), iguess(int))
    # TODO: Fix this!

    # copy initial guess for projected solution to common solution vector
    cache(int).x̃[1:ndims(cache(int))] .= cache(int).q̃

    # set initial guess for Lagrange multiplier to zero
    cache(int).x̃[(ndims(cache(int)) + 1):end] .= 0
end

function components!(x::AbstractVector{ST}, sol, params,
        int::SymmetricProjectionIntegrator{<:DAEProblem}) where {ST}
    # get cache for internal stages
    local C = cache(int, ST)

    # copy x to q
    for k in eachindex(C.q̃)
        C.q̄[k] = x[k]
    end

    # copy x to λ
    for k in eachindex(C.λ)
        C.λ[k] = x[ndims(C) + k]
    end

    # compute u=λ and g=∇ϑ(q)⋅λ
    equations(int).u(C.U[1], sol.t - timestep(int), sol.q, C.λ, params)
    equations(int).u(C.U[2], sol.t, C.q̄, C.λ, params)

    C.U[1] .*= projection(method(int)).RU[1]
    C.U[2] .*= projection(method(int)).RU[2]
end

function components!(x::AbstractVector{ST}, sol, params,
        int::SymmetricProjectionIntegrator{<:Union{IODEProblem, LODEProblem}}) where {ST}
    # get cache for internal stages
    local C = cache(int, ST)

    # copy x to q
    for k in eachindex(C.q̃)
        C.q̄[k] = x[k]
        C.ṽ[k] = (C.q̄[k] - sol.q[k]) / timestep(int)
    end

    # copy x to λ
    for k in eachindex(C.λ)
        C.λ[k] = x[ndims(C) + k]
    end

    # compute u = λ
    C.U[1] .= projection(method(int)).RU[1] .* C.λ
    C.U[2] .= projection(method(int)).RU[2] .* C.λ

    # compute g = ∇ϑ(q)⋅λ
    equations(int).g(C.G[1], sol.t - timestep(int), sol.q, C.ṽ, C.λ, params)
    equations(int).g(C.G[2], sol.t, C.q̄, C.ṽ, C.λ, params)

    C.G[1] .*= projection(method(int)).RG[1]
    C.G[2] .*= projection(method(int)).RG[2]
end

function residual!(b::AbstractVector{ST}, sol, params,
        int::SymmetricProjectionIntegrator{<:DAEProblem}) where {ST}
    # get cache for internal stages
    local C = cache(int, ST)

    # compute b = q̄ - q
    for k in 1:ndims(C)
        b[k] = C.q̄[k] - sol.q[k]
    end

    # compute ϕ = ϕ(q)
    equations(int).ϕ(C.ϕ, sol.t, sol.q, params)

    # compute b = ϕ(q) or b = ϕ(q,p) or b = ϕ(...)
    for k in 1:nconstraints(int)
        b[ndims(C) + k] = C.ϕ[k]
    end
end

function residual!(b::AbstractVector{ST}, sol, params,
        int::SymmetricProjectionIntegrator{<:Union{IODEProblem, LODEProblem}}) where {ST}
    # get cache for internal stages
    local C = cache(int, ST)

    # compute b = q̄ - q
    for k in 1:ndims(C)
        b[k] = C.q̄[k] - sol.q[k]
    end

    # compute ϑ(q)
    equations(int).ϑ(C.ϑ, sol.t, sol.q, sol.v, params)

    # compute b = ϕ(q) or b = ϕ(q,p) or b = ϕ(...)
    for k in 1:nconstraints(int)
        b[ndims(C) + k] = C.ϑ[k] - sol.p[k]
    end
end

# Compute stages of variational partitioned Runge-Kutta methods.
function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol,
        params, int::SymmetricProjectionIntegrator) where {ST}
    # check that x and b are compatible
    @assert axes(x) == axes(b)

    # copy previous solution from sol to cache
    # and assign cache to local variable for convenience
    local C = reset!(cache(int, ST), sol)
    local soltemp = current(C)

    # split x and b
    x̄, x̃ = split_nlsolution(x, int)
    b̄, b̃ = split_nlsolution(b, int)

    # compute projection variables
    components!(x̃, soltemp, params, int)

    # compute initial projection (perturbation)
    project!(soltemp, C.U[1], C.G[1], int)

    # call components method of parent integrator
    components!(x̄, soltemp, params, subint(int))

    # compute residual of parent method
    residual!(b̄, soltemp, params, subint(int))

    # update solution with vectorfield of parent integrator
    update!(soltemp, params, subint(int), ST)

    # compute final projection (perturbation)
    project!(soltemp, C.U[2], C.G[2], int)

    # compute residual of projection method
    residual!(b̃, soltemp, params, int)
end

function update!(sol, params, x::AbstractVector{ST}, int::SymmetricProjectionIntegrator) where {ST}
    # split x and b
    x̄, x̃ = split_nlsolution(x, int)

    # assign cache to local variable for convenience
    local C = cache(int, ST)

    # compute projection variables
    components!(x̃, sol, params, int)

    # compute initial projection (perturbation)
    project!(sol, C.U[1], C.G[1], int)

    # compute update of parent integrator
    update!(sol, params, x̄, subint(int))

    # compute final projection (perturbation)
    project!(sol, C.U[2], C.G[2], int)
end

function integrate_step!(sol, history, params, int::SymmetricProjectionIntegrator)
    # call nonlinear solver for projection and act on the outcome it reports. A
    # `ProjectionIntegrator` carries no persistent solver state, so this is the state-building
    # form of `solve_with_status!` rather than the state-taking one used by the integrators.
    solverstatus = solve_with_status!(nlsolution(int), solver(int), (sol, params, int))
    check_solver_status(solverstatus, int)

    # check_jacobian(solver(int))
    # print_jacobian(solver(int))

    # copy solver status
    # get_solver_status!(solver(int), solstep(int).internal[:solver])

    # update solution step
    update!(sol, params, nlsolution(int), int)
end
