@doc raw"""
    DiscreteGradientPoissonCache{DT, DGC <: DiscreteGradientCache{DT}} <: ODEIntegratorCache{DT}

Integrator cache for [`DiscreteGradientMethod`](@ref) on non-canonical Poisson ordinary
differential equations (`PoissonODEProblem`).

### Fields

* `x`: nonlinear solver solution vector, holding the average-velocity increment ``X``
* `z₀`, `z₁`, `z̄`: start state ``z_0``, end state ``z_1 = z_0 + h X``, and midpoint
  ``\bar{z} = (z_0 + z_1) / 2``
* `∇̄`: discrete gradient ``\bar{\nabla} H(\tilde{t}_n; z_0, z_1)``
* `p∇̄`: bracket action ``P(\tilde{t}_n, \bar{z}) \bar{\nabla} H``
* `dg_cache`: [`DiscreteGradientCache`](@ref) scratch workspace for `discrete_gradient!`
* `H0`, `has_H0`: per-step cached ``H(\tilde{t}_n, z_0)`` and validity flag
"""
mutable struct DiscreteGradientPoissonCache{DT, DGC <: DiscreteGradientCache{DT}} <:
               ODEIntegratorCache{DT}
    const x::Vector{DT}
    const z₀::Vector{DT}
    const z₁::Vector{DT}
    const z̄::Vector{DT}
    const ∇̄::Vector{DT}
    const p∇̄::Vector{DT}
    const dg_cache::DGC
    H0::DT
    has_H0::Bool

    function DiscreteGradientPoissonCache{DT}(ics, dg::AbstractDiscreteGradient) where {DT}
        n = _validate_dg_state_vector(ics.q, "q")
        dg_cache = DiscreteGradientCache(dg, DT, n)
        x = zeros(DT, n)
        z₀ = zeros(DT, n)
        z₁ = zeros(DT, n)
        z̄ = zeros(DT, n)
        ∇̄ = zeros(DT, n)
        p∇̄ = zeros(DT, n)
        return new{DT, typeof(dg_cache)}(
            x, z₀, z₁, z̄, ∇̄, p∇̄, dg_cache, zero(DT), false)
    end
end

function reset!(cache::DiscreteGradientPoissonCache{DT}) where {DT}
    cache.H0 = zero(DT)
    cache.has_H0 = false
    return nothing
end

function _unalias_dg_cache(x::AbstractVector, C::DiscreteGradientPoissonCache)
    if Base.mightalias(x, C.z₀) || Base.mightalias(x, C.z₁) || Base.mightalias(x, C.z̄) ||
       Base.mightalias(x, C.∇̄) || Base.mightalias(x, C.p∇̄) ||
       Base.mightalias(x, C.dg_cache.buf1) ||
       Base.mightalias(x, C.dg_cache.buf2) ||
       Base.mightalias(x, C.dg_cache.buf3)
        return copy(x)
    end
    return x
end

nlsolution(cache::DiscreteGradientPoissonCache) = cache.x

function Cache{ST}(problem::PoissonODEProblem, method::DiscreteGradientMethod) where {ST}
    DiscreteGradientPoissonCache{ST}(initial_conditions(problem), discrete_gradient(method))
end

@inline function CacheType(ST, ::PoissonODEProblem, ::DiscreteGradientMethod)
    DiscreteGradientPoissonCache{ST, DiscreteGradientCache{ST}}
end

function solversize(::DGMethod, problem::PoissonODEProblem)
    length(vec(initial_conditions(problem).q))
end

function initial_guess!(sol, history, params,
        int::GeometricIntegrator{<:DGMethod, <:PoissonODEProblem})
    C = cache(int)
    isempty(C.x) && return nothing
    RT = typeof(sol.t)
    t̃ = sol.t - convert(RT, timestep(int)) / 2
    ig = (t = t̃, q = C.z̄, q̇ = C.p∇̄)
    solutionstep!(ig, history, problem(int), iguess(int))
    nlsolution(int) .= ig.q̇
    return nothing
end

function components!(x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:DiscreteGradientMethod, <:PoissonODEProblem}) where {ST}
    C = cache(int, ST)
    z₀ = C.z₀
    z₁ = C.z₁
    z̄ = C.z̄
    ∇̄ = C.∇̄
    p∇̄ = C.p∇̄
    n = length(C.x)
    Base.require_one_based_indexing(x, sol.q)
    length(x) == n || throw(DimensionMismatch(
        "components!: x has length $(length(x)), expected $(n)"))
    length(sol.q) == n || throw(DimensionMismatch(
        "components!: sol.q has length $(length(sol.q)), expected $(n)"))
    n == 0 && return nothing

    RT = typeof(sol.t)
    h_t = convert(RT, timestep(int))
    t̃ = sol.t - h_t / 2
    h = convert(ST, timestep(int))

    @inbounds for k in 1:n
        z₀[k] = sol.q[k]
        z₁[k] = sol.q[k] + h * x[k]
        z̄[k] = _dg_midpoint(z₀[k], z₁[k])
    end

    eqs = equations(int)
    H_cb = _DGScalar(eqs.h, t̃, params)
    dg = discrete_gradient(method(int))
    C_primal = cache(int)
    H0_val = C_primal.has_H0 ? convert(ST, C_primal.H0) : nothing

    if eqs.∇H !== nothing
        ∇H_cb! = _DGGrad!(eqs.∇H, t̃, params)
        discrete_gradient!(∇̄, z₀, z₁, H_cb, ∇H_cb!, dg; H0 = H0_val, cache = C.dg_cache)
    else
        discrete_gradient!(∇̄, z₀, z₁, H_cb, dg; H0 = H0_val, cache = C.dg_cache)
    end

    eqs.poisson(p∇̄, t̃, z̄, ∇̄, params)
    return nothing
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST},
        int::GeometricIntegrator{<:DiscreteGradientMethod, <:PoissonODEProblem}) where {ST}
    C = cache(int, ST)
    _check_dg_residual_vectors(b, x, length(C.x))
    p∇̄_u = Base.unalias(b, C.p∇̄)
    x_u = Base.unalias(b, x)
    @inbounds for k in eachindex(b)
        b[k] = p∇̄_u[k] - x_u[k]
    end
    return b
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:DiscreteGradientMethod, <:PoissonODEProblem}) where {ST}
    C = cache(int, ST)
    _check_dg_residual_vectors(b, x, length(C.x))
    x_in = _unalias_dg_cache(x, C)
    components!(x_in, sol, params, int)
    return residual!(b, x_in, int)
end

function update!(sol, params::OptionalParameters, x::AbstractVector{DT},
        int::GeometricIntegrator{<:DGMethod, <:PoissonODEProblem}) where {DT}
    Base.require_one_based_indexing(sol.q, x)
    n = length(cache(int).x)
    length(sol.q) == n || throw(DimensionMismatch(
        "update!: sol.q has length $(length(sol.q)), expected $(n)"))
    length(x) == n || throw(DimensionMismatch(
        "update!: x has length $(length(x)), expected $(n)"))
    h = convert(DT, timestep(int))
    @inbounds for k in 1:n
        sol.q[k] += h * x[k]
    end
    return nothing
end

function integrate_step!(sol, history, params,
        int::GeometricIntegrator{<:DiscreteGradientMethod, <:PoissonODEProblem})
    C = cache(int)
    n = length(C.x)
    if n > 0
        RT = typeof(sol.t)
        t̃ = sol.t - convert(RT, timestep(int)) / 2
        H0 = equations(int).h(t̃, sol.q, params)
        C.H0 = convert(eltype(C.x), H0)
        C.has_H0 = true
    end
    status = try
        solve_step!(int, sol, params)
    finally
        C.has_H0 = false
    end
    update!(sol, params, nlsolution(int), int)
    return status
end

# Analytic step Jacobian for `DiscreteGradientMethod` on `PoissonODEProblem`.

struct _DGHess!{HF, RT, PT}
    hess::HF
    t̃::RT
    params::PT
end

function (fh::_DGHess!)(H::AbstractMatrix, z::AbstractVector)
    fh.hess(H, fh.t̃, z, fh.params)
    return H
end

function _has_analytic_dg_poisson_jacobian(
        method::DiscreteGradientMethod, problem::PoissonODEProblem)
    dg = discrete_gradient(method)
    (dg isa GonzalezGradient || dg isa MeanValueGradient) || return false
    eqs = functions(problem)
    eqs.∇H !== nothing || return false
    eqs.hessian !== nothing || return false
    (isconstantbracket(problem) || eqs.poisson_directional !== nothing) || return false
    return true
end

struct _DGPoissonJacobian!{DT}
    ws::_DGJacobianWorkspace{DT}
end

function (jac!::_DGPoissonJacobian!{DT})(J::AbstractMatrix, x::AbstractVector, p) where {DT}
    sol, params, int = p
    ws = jac!.ws
    n = length(ws.z₀)
    Base.require_one_based_indexing(J, x, sol.q)
    length(x) == n || throw(DimensionMismatch(
        "jacobian!: x has length $(length(x)), expected $(n)"))
    size(J) == (n, n) || throw(DimensionMismatch(
        "jacobian!: J has size $(size(J)), expected ($(n), $(n))"))
    n == 0 && return J

    RT = typeof(sol.t)
    h_t = convert(RT, timestep(int))
    t̃ = sol.t - h_t / 2
    h = convert(DT, timestep(int))
    half_h = h / 2

    z₀ = ws.z₀
    z₁ = ws.z₁
    z̄ = ws.z̄
    @inbounds for k in 1:n
        z₀[k] = convert(DT, sol.q[k])
        z₁[k] = z₀[k] + h * convert(DT, x[k])
        z̄[k] = _dg_midpoint(z₀[k], z₁[k])
    end

    eqs = equations(int)
    H_cb = _DGScalar(eqs.h, t̃, params)
    ∇H_cb! = _DGGrad!(eqs.∇H, t̃, params)
    hessH_cb! = _DGHess!(eqs.hessian, t̃, params)
    dg = discrete_gradient(method(int))
    C_primal = cache(int)
    H0_val = C_primal.has_H0 ? convert(DT, C_primal.H0) : nothing

    _dg_value_and_jacobian!(ws.∇̄, ws.D_mat, z₀, z₁, H_cb, ∇H_cb!, hessH_cb!, dg, H0_val, ws)

    const_P = isconstantbracket(problem(int))
    col_in = ws.col_in
    col_out = ws.col_out
    ej = ws.ej
    dir_out = ws.dir_out
    D_mat = ws.D_mat
    ∇̄ = ws.∇̄

    fill!(ej, zero(DT))
    for j in 1:n
        @inbounds for i in 1:n
            col_in[i] = D_mat[i, j]
        end
        eqs.poisson(col_out, t̃, z̄, col_in, params)
        @inbounds for i in 1:n
            J[i, j] = h * col_out[i]
        end
        if !const_P
            @inbounds ej[j] = one(DT)
            eqs.poisson_directional(dir_out, t̃, z̄, ∇̄, ej, params)
            @inbounds ej[j] = zero(DT)
            @inbounds for i in 1:n
                J[i, j] += half_h * dir_out[i]
            end
        end
        @inbounds J[j, j] -= one(DT)
    end
    return J
end

function initsolver(
        solvermethod::GeometricSolvers.NonlinearMethod,
        method::DiscreteGradientMethod,
        caches::CacheDict{<:PoissonODEProblem}, p; options...)
    x = nlsolution(caches)
    ismissing(x) && throw(ArgumentError(string(
        nameof(typeof(method)), " does not support problems of type ",
        nameof(typeof(equation(caches.problem))), ".")))
    prob = caches.problem
    if _has_analytic_dg_poisson_jacobian(method, prob)
        ws = _DGJacobianWorkspace(eltype(x), length(x), discrete_gradient(method))
        nlprob = GeometricSolvers.NonlinearProblem(residual!, _DGPoissonJacobian!(ws))
    else
        nlprob = GeometricSolvers.NonlinearProblem(residual!)
    end
    return GeometricSolvers.init(nlprob, x, solvermethod, p;
        options = GeometricIntegratorsBase.solver_options(real(eltype(x)); options...))
end
