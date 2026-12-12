@doc raw"""
Discrete Euler-Lagrange Method.

We consider discrete Euler-Lagrange equations of the form
```math
D_1 L_d (q_{n}, q_{n+1}) + D_2 L_d (q_{n-1}, q_{n}) = 0,
```
where $q_{n}$ approximates the solution $q(t_{n})$ and $L_d$ is any discrete Lagrangian.
"""
struct DiscreteEulerLagrange <: DELEMethod end

isexplicit(method::DiscreteEulerLagrange) = false
isimplicit(method::DiscreteEulerLagrange) = true
issymmetric(method::DiscreteEulerLagrange) = false
issymplectic(method::DiscreteEulerLagrange) = true

@doc raw"""
Discrete Euler-Lagrange integrator cache.
"""
struct DiscreteEulerLagrangeCache{DT} <: DELEIntegratorCache{DT}
    x::Vector{DT}
    q::Vector{DT}
    D1Ld::Vector{DT}
    D2Ld::Vector{DT}

    q̃::Vector{DT}
    ṽ::Vector{DT}
    θ̃::Vector{DT}
    f̃::Vector{DT}

    function DiscreteEulerLagrangeCache{DT}(ics) where {DT}
        D = length(vec(ics.q))
        x = zeros(DT, D)
        q = zeros(DT, D)
        D1Ld = zeros(DT, D)
        D2Ld = zeros(DT, D)
        new(x, q, D1Ld, D2Ld,
            zeros(DT, D), zeros(DT, D), zeros(DT, D), zeros(DT, D))
    end
end

reset!(::DELEIntegratorCache, t₀, q₀, t₁, q₁) = nothing

nlsolution(cache::DiscreteEulerLagrangeCache) = cache.x

function Cache{ST}(problem::AbstractProblem, method::DiscreteEulerLagrange; kwargs...) where {ST}
    DiscreteEulerLagrangeCache{ST}(initial_conditions(problem); kwargs...)
end

@inline CacheType(ST, ::AbstractProblem, method::DiscreteEulerLagrange) = DiscreteEulerLagrangeCache{ST}

function solversize(::DiscreteEulerLagrange, problem::AbstractProblemDELE)
    length(vec(initial_conditions(problem).q))
end

default_solver(::DiscreteEulerLagrange) = GeometricSolvers.Newton()
default_iguess(::DiscreteEulerLagrange) = HermiteExtrapolation()

function initial_guess!(sol, history, params, int::GeometricIntegrator{<:DiscreteEulerLagrange})
    # compute initial guess for solution q(n+1)
    # soltmp = (
    #     t=sol.t,
    #     q=cache(int).q̃,
    #     p=cache(int).θ̃,
    #     v=cache(int).ṽ,
    #     f=cache(int).f̃,
    # )
    # solutionstep!(soltmp, history, problem(int), iguess(int))

    # copy initial guess to solution vector
    # nlsolution(int) .= cache(int).q̃
    nlsolution(int) .= sol.q
end

function components!(x::AbstractVector{ST}, sol, history, params,
        int::GeometricIntegrator{<:DiscreteEulerLagrange}) where {ST}
    local q = cache(int, ST).q
    local D1Ld = cache(int, ST).D1Ld
    local D2Ld = cache(int, ST).D2Ld

    # copy x to q
    q .= x

    # compute D1Ld(t_n, t_n+1, q_n, q_n+1)
    equations(int).D1Ld(D1Ld, history[1].t, sol.t, history[1].q, q, params)

    # compute D2Ld(t_n-1, t_n, q_n-1, q_n)
    equations(int).D2Ld(
        D2Ld, history[2].t, history[1].t, history[2].q, history[1].q, params)
end

function residual!(b::AbstractVector{ST}, int::GeometricIntegrator{<:DiscreteEulerLagrange}) where {ST}
    # compute b = D1Ld(t_n, t_n+1, q_n, q_n+1) + D2Ld(t_n-1, t_n, q_n-1, q_n)
    b .= cache(int, ST).D1Ld .+ cache(int, ST).D2Ld
end

# Compute stages of discrete Euler-Lagrange methods.
function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol, history, params,
        int::GeometricIntegrator{<:DiscreteEulerLagrange}) where {ST}
    @assert axes(x) == axes(b)

    # copy previous solution from solstep to cache
    reset!(cache(int, ST), sol..., history[1].t, history[1].q)

    # compute stages from nonlinear solver solution x
    components!(x, sol, history, params, int)

    # compute residual vector
    residual!(b, int)
end

function update!(sol, history, params, x::AbstractVector{DT},
        int::GeometricIntegrator{<:DiscreteEulerLagrange}) where {DT}
    # copy previous solution from solstep to cache
    reset!(cache(int, DT), sol..., history[1].t, history[1].q)

    # compute vector field at internal stages
    components!(x, sol, history, params, int)

    # compute final update
    sol.q .= cache(int, DT).q
end

# The solver solves with the history of the step, `(sol, history, params, withoutsolver(int))`,
# the order in which `residual!` takes them.
function GeometricIntegratorsBase.step_parameters(::GeometricSolvers.NonlinearMethod,
        view::GeometricIntegrator{<:DiscreteEulerLagrange})
    solstep = GeometricIntegratorsBase.step_solution(problem(view))
    return (GeometricIntegratorsBase.current(solstep),
        GeometricIntegratorsBase.history(solstep),
        GeometricIntegratorsBase.parameters(solstep), view)
end

function integrate_step!(sol, history, params,
        int::GeometricIntegrator{<:DiscreteEulerLagrange, <:AbstractProblemDELE})
    # call nonlinear solver
    status = last(GeometricSolvers.solve!(solver(int), nlsolution(int),
        (sol, history, params, GeometricIntegratorsBase.withoutsolver(int))))

    # compute final update
    update!(sol, history, params, nlsolution(int), int)

    return status
end
