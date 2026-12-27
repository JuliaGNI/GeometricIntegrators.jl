function _validate_dg_state_vector(v, name::AbstractString)
    v isa AbstractVector || throw(ArgumentError(
        "DiscreteGradientMethod requires a 1D vector for $(name), got $(typeof(v))"))
    Base.require_one_based_indexing(v)
    return length(v)
end

@doc raw"""
    DiscreteGradientPODECache{DT, DGC <: DiscreteGradientCache{DT}} <: PODEIntegratorCache{DT}

Integrator cache for [`DiscreteGradientMethod`](@ref) on canonical Hamiltonian ordinary
differential equations (`HODEProblem`).

### Fields

* `x`: nonlinear solver solution vector, holding the average-velocity increments ``(X_q, X_p)``
* `z₀`, `z₁`: start and end phase-space vectors ``[q_n; p_n]`` and ``z_0 + h x``
* `∇̄`: discrete-gradient vector ``(\bar{\nabla}_q H, \bar{\nabla}_p H)``
* `q`, `p`, `v`, `f`: scratch vectors passed to `HODE` callbacks
* `dg_cache`: [`DiscreteGradientCache`](@ref) scratch workspace for `discrete_gradient!`
* `H0`, `has_H0`: per-step cached ``H(\tilde{t}_n, q_n, p_n)`` and validity flag
"""
mutable struct DiscreteGradientPODECache{DT, DGC <: DiscreteGradientCache{DT}} <:
               PODEIntegratorCache{DT}
    const x::Vector{DT}
    const z₀::Vector{DT}
    const z₁::Vector{DT}
    const ∇̄::Vector{DT}
    const q::Vector{DT}
    const p::Vector{DT}
    const v::Vector{DT}
    const f::Vector{DT}
    const dg_cache::DGC
    H0::DT
    has_H0::Bool

    function DiscreteGradientPODECache{DT}(ics, dg::AbstractDiscreteGradient) where {DT}
        nq = _validate_dg_state_vector(ics.q, "q")
        np = _validate_dg_state_vector(ics.p, "p")
        nq == np || throw(DimensionMismatch(
            "DiscreteGradientPODECache requires equal lengths for q ($(nq)) and p ($(np))"))
        n = nq + np
        dg_cache = DiscreteGradientCache(dg, DT, n)
        x = zeros(DT, n)
        z₀ = zeros(DT, n)
        z₁ = zeros(DT, n)
        ∇̄ = zeros(DT, n)
        q = zeros(DT, nq)
        p = zeros(DT, np)
        v = zeros(DT, nq)
        f = zeros(DT, np)
        return new{DT, typeof(dg_cache)}(
            x, z₀, z₁, ∇̄, q, p, v, f, dg_cache, zero(DT), false)
    end
end

function reset!(cache::DiscreteGradientPODECache{DT}) where {DT}
    cache.H0 = zero(DT)
    cache.has_H0 = false
    return nothing
end

function _unalias_dg_cache(x::AbstractVector, C::DiscreteGradientPODECache)
    if Base.mightalias(x, C.z₀) || Base.mightalias(x, C.z₁) || Base.mightalias(x, C.∇̄) ||
       Base.mightalias(x, C.q) || Base.mightalias(x, C.p) ||
       Base.mightalias(x, C.v) || Base.mightalias(x, C.f) ||
       Base.mightalias(x, C.dg_cache.buf1) ||
       Base.mightalias(x, C.dg_cache.buf2) ||
       Base.mightalias(x, C.dg_cache.buf3)
        return copy(x)
    end
    return x
end

nlsolution(cache::DiscreteGradientPODECache) = cache.x

function Cache{ST}(problem::HODEProblem, method::DiscreteGradientMethod) where {ST}
    DiscreteGradientPODECache{ST}(initial_conditions(problem), discrete_gradient(method))
end

@inline function CacheType(ST, ::HODEProblem, ::DiscreteGradientMethod)
    DiscreteGradientPODECache{ST, DiscreteGradientCache{ST}}
end

function solversize(::DGMethod, problem::HODEProblem)
    length(vec(initial_conditions(problem).q)) + length(vec(initial_conditions(problem).p))
end

function default_options(method::DiscreteGradientMethod, problem::HODEProblem)
    T = datatype(problem)
    n = solversize(method, problem)
    base_tol = max(8, n) * eps(T)
    if discrete_gradient(method) isa MeanValueGradient
        return (min_iterations = 1, f_abstol = base_tol, f_reltol = zero(T))
    end
    # Divided-difference discrete gradients divide ΔH by O(h), scaling the residual
    # round-off floor by ~1 / |h| while keeping state and energy errors O(eps(T)).
    h_abs = abs(convert(T, timestep(problem)))
    f_tol = h_abs >= base_tol ? base_tol / min(one(T), h_abs) : base_tol
    return (min_iterations = 1, f_abstol = f_tol, f_reltol = zero(T))
end

function initial_guess!(sol, history, params,
        int::GeometricIntegrator{<:DGMethod, <:HODEProblem})
    C = cache(int)
    D = length(C.q)
    D == 0 && return nothing
    x = nlsolution(int)
    RT = typeof(sol.t)
    t̃ = sol.t - convert(RT, timestep(int)) / 2
    ig = (t = t̃, q = C.q, p = C.p, q̇ = C.v, ṗ = C.f)
    solutionstep!(ig, history, problem(int), iguess(int))
    @inbounds for k in 1:D
        x[k] = ig.q̇[k]
        x[D + k] = ig.ṗ[k]
    end
    return nothing
end

struct _DGHamiltonian{HF, RT, VT, PT}
    h::HF
    t̃::RT
    q::VT
    p::VT
    params::PT
    D::Int
end

function (f::_DGHamiltonian)(z::AbstractVector)
    D = f.D
    q = f.q
    p = f.p
    @inbounds for k in 1:D
        q[k] = z[k]
        p[k] = z[D + k]
    end
    return f.h(f.t̃, q, p, f.params)
end

struct _DGGradient!{VF, FF, RT, VT, PT}
    v::VF
    f::FF
    t̃::RT
    q::VT
    p::VT
    vbuf::VT
    fbuf::VT
    params::PT
    D::Int
end

function (fg::_DGGradient!)(g::AbstractVector, z::AbstractVector)
    D = fg.D
    q = fg.q
    p = fg.p
    vbuf = fg.vbuf
    fbuf = fg.fbuf
    @inbounds for k in 1:D
        q[k] = z[k]
        p[k] = z[D + k]
    end
    fg.v(vbuf, fg.t̃, q, p, fg.params)
    fg.f(fbuf, fg.t̃, q, p, fg.params)
    @inbounds for k in 1:D
        g[k] = -fbuf[k]
        g[D + k] = vbuf[k]
    end
    return g
end

@inline function _check_dg_residual_vectors(
        b::AbstractVector, x::AbstractVector, n::Int)
    Base.require_one_based_indexing(b, x)
    length(x) == n || throw(DimensionMismatch(
        "residual!: x has length $(length(x)), expected $(n)"))
    length(b) == n || throw(DimensionMismatch(
        "residual!: b has length $(length(b)), expected $(n)"))
    return nothing
end

function components!(x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:DiscreteGradientMethod, <:HODEProblem}) where {ST}
    C = cache(int, ST)
    z₀ = C.z₀
    z₁ = C.z₁
    ∇̄ = C.∇̄
    q = C.q
    p = C.p
    v = C.v
    f = C.f
    D = length(q)
    Base.require_one_based_indexing(x, sol.q, sol.p)
    length(x) == 2 * D || throw(DimensionMismatch(
        "components!: x has length $(length(x)), expected $(2 * D)"))
    length(sol.q) == D || throw(DimensionMismatch(
        "components!: sol.q has length $(length(sol.q)), expected $(D)"))
    length(sol.p) == D || throw(DimensionMismatch(
        "components!: sol.p has length $(length(sol.p)), expected $(D)"))
    D == 0 && return nothing

    RT = typeof(sol.t)
    h_t = convert(RT, timestep(int))
    t̃ = sol.t - h_t / 2
    h = convert(ST, timestep(int))

    @inbounds for k in 1:D
        z₀[k] = sol.q[k]
        z₀[D + k] = sol.p[k]
        z₁[k] = sol.q[k] + h * x[k]
        z₁[D + k] = sol.p[k] + h * x[D + k]
    end

    eqs = equations(int)
    H_cb = _DGHamiltonian(eqs.h, t̃, q, p, params, D)
    ∇H_cb! = _DGGradient!(eqs.v, eqs.f, t̃, q, p, v, f, params, D)
    dg = discrete_gradient(method(int))
    C_primal = cache(int)

    if C_primal.has_H0
        discrete_gradient!(∇̄, z₀, z₁, H_cb, ∇H_cb!, dg;
            H0 = convert(ST, C_primal.H0), cache = C.dg_cache)
    else
        discrete_gradient!(∇̄, z₀, z₁, H_cb, ∇H_cb!, dg;
            H0 = nothing, cache = C.dg_cache)
    end
    return nothing
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST},
        int::GeometricIntegrator{<:DiscreteGradientMethod, <:HODEProblem}) where {ST}
    C = cache(int, ST)
    _check_dg_residual_vectors(b, x, length(C.x))
    ∇̄_u = Base.unalias(b, C.∇̄)
    x_u = Base.unalias(b, x)
    D = length(C.q)
    @inbounds for k in 1:D
        b[k] = ∇̄_u[D + k] - x_u[k]
        b[D + k] = -∇̄_u[k] - x_u[D + k]
    end
    return b
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:DiscreteGradientMethod, <:HODEProblem}) where {ST}
    C = cache(int, ST)
    _check_dg_residual_vectors(b, x, length(C.x))
    x_in = _unalias_dg_cache(x, C)
    components!(x_in, sol, params, int)
    return residual!(b, x_in, int)
end

function update!(sol, params::OptionalParameters, x::AbstractVector{DT},
        int::GeometricIntegrator{<:DGMethod, <:HODEProblem}) where {DT}
    Base.require_one_based_indexing(sol.q, sol.p, x)
    D = length(cache(int).q)
    length(sol.q) == D || throw(DimensionMismatch(
        "update!: sol.q has length $(length(sol.q)), expected $(D)"))
    length(sol.p) == D || throw(DimensionMismatch(
        "update!: sol.p has length $(length(sol.p)), expected $(D)"))
    length(x) == 2 * D || throw(DimensionMismatch(
        "update!: x has length $(length(x)), expected $(2 * D)"))
    h = convert(DT, timestep(int))
    @inbounds for k in 1:D
        sol.q[k] += h * x[k]
        sol.p[k] += h * x[D + k]
    end
    return nothing
end

function integrate_step!(sol, history, params,
        int::GeometricIntegrator{<:DiscreteGradientMethod, <:HODEProblem})
    C = cache(int)
    D = length(C.q)
    if D > 0
        RT = typeof(sol.t)
        t̃ = sol.t - convert(RT, timestep(int)) / 2
        H0 = equations(int).h(t̃, sol.q, sol.p, params)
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
