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

const DGVectorProblem = Union{PoissonODEProblem, MetriplecticODEProblem}
const DGProblem = Union{HODEProblem, DGVectorProblem}

function solversize(::DGMethod, problem::DGVectorProblem)
    length(vec(initial_conditions(problem).q))
end

function initial_guess!(sol, history, params,
        int::GeometricIntegrator{<:DGMethod, <:DGVectorProblem})
    C = cache(int)
    isempty(C.x) && return nothing
    RT = typeof(sol.t)
    t̃ = sol.t - convert(RT, timestep(int)) / 2
    ig = (t = t̃, q = C.z̄, q̇ = C.∇̄)
    solutionstep!(ig, history, problem(int), iguess(int))
    nlsolution(int) .= ig.q̇
    return nothing
end

function update!(sol, params::OptionalParameters, x::AbstractVector{DT},
        int::GeometricIntegrator{<:DGMethod, <:DGVectorProblem}) where {DT}
    Base.require_one_based_indexing(sol.q, x)
    n = length(cache(int).x)
    length(sol.q) == n || throw(DimensionMismatch(
        "update!: sol.q has length $(length(sol.q)), expected $(n)"))
    length(x) == n || throw(DimensionMismatch(
        "update!: x has length $(length(x)), expected $(n)"))
    h = convert(DT, timestep(int))
    x_u = Base.unalias(sol.q, x)
    @inbounds for k in 1:n
        sol.q[k] += h * x_u[k]
    end
    return nothing
end

function default_options(method::DiscreteGradientMethod, problem::DGProblem)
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

# Shared scalar, gradient, and analytic discrete-gradient Jacobian helpers for
# `PoissonODEProblem` and `MetriplecticODEProblem`.

struct _DGScalar{HF, RT, PT}
    h::HF
    t̃::RT
    params::PT
end

(f::_DGScalar)(z::AbstractVector) = f.h(f.t̃, z, f.params)

struct _DGGrad!{GF, RT, PT}
    ∇H::GF
    t̃::RT
    params::PT
end

function (fg::_DGGrad!)(g::AbstractVector, z::AbstractVector)
    fg.∇H(g, fg.t̃, z, fg.params)
    return g
end

function _eval_discrete_gradient!(
        ∇̄, z₀, z₁, Φ, ∇Φ, t̃, params, dg, Φ0_val, dg_cache)
    Φ_cb = _DGScalar(Φ, t̃, params)
    if ∇Φ !== nothing
        ∇Φ_cb! = _DGGrad!(∇Φ, t̃, params)
        discrete_gradient!(∇̄, z₀, z₁, Φ_cb, ∇Φ_cb!, dg; H0 = Φ0_val, cache = dg_cache)
    else
        discrete_gradient!(∇̄, z₀, z₁, Φ_cb, dg; H0 = Φ0_val, cache = dg_cache)
    end
    return nothing
end

struct _DGJacobianWorkspace{DT}
    z₀::Vector{DT}
    z₁::Vector{DT}
    z̄::Vector{DT}
    ∇̄::Vector{DT}
    g1::Vector{DT}
    v_row::Vector{DT}
    mt_Δs::Vector{DT}
    col_in::Vector{DT}
    col_out::Vector{DT}
    ej::Vector{DT}
    dir_out::Vector{DT}
    D_mat::Matrix{DT}
    H_mat::Matrix{DT}
    dg_cache::DiscreteGradientCache{DT}

    function _DGJacobianWorkspace(
            ::Type{DT}, n::Int, dg::AbstractDiscreteGradient) where {DT}
        dg_cache = DiscreteGradientCache(dg, DT, n)
        return new{DT}(
            zeros(DT, n), zeros(DT, n), zeros(DT, n), zeros(DT, n),
            zeros(DT, n), zeros(DT, n), zeros(DT, n), zeros(DT, n),
            zeros(DT, n), zeros(DT, n), zeros(DT, n),
            zeros(DT, n, n), zeros(DT, n, n), dg_cache)
    end
end

function _accumulate_bracket_jacobian!(
        J::AbstractMatrix, bracket!, dir!, const_bracket::Bool,
        t̃, z̄::Vector{DT}, ∇̄::Vector{DT}, D_mat::Matrix{DT},
        h::DT, half_h::DT, params, ws::_DGJacobianWorkspace{DT}) where {DT}
    n = length(z̄)
    col_in = ws.col_in
    col_out = ws.col_out
    ej = ws.ej
    dir_out = ws.dir_out
    fill!(ej, zero(DT))
    for j in 1:n
        @inbounds for i in 1:n
            col_in[i] = D_mat[i, j]
        end
        bracket!(col_out, t̃, z̄, col_in, params)
        @inbounds for i in 1:n
            J[i, j] += h * col_out[i]
        end
        if !const_bracket
            @inbounds ej[j] = one(DT)
            dir!(dir_out, t̃, z̄, ∇̄, ej, params)
            @inbounds ej[j] = zero(DT)
            @inbounds for i in 1:n
                J[i, j] += half_h * dir_out[i]
            end
        end
    end
    return nothing
end

# Compute both the discrete gradient `∇̄ = ∇̄Φ(z₀, z₁)` and its exact derivative
# `D = ∂∇̄Φ(z₀, z₁) / ∂z₁` for `GonzalezGradient` (including the coincident `z₁ == z₀`
# limit `(1/2) ∇²Φ(z₀)` and general square metric `M`).
function _dg_value_and_jacobian!(
        ∇̄::Vector{DT}, D::Matrix{DT}, z₀::Vector{DT}, z₁::Vector{DT},
        Φ_cb, ∇Φ_cb!, hessΦ_cb!, dg::GonzalezGradient,
        Φ0::Union{Nothing, DT}, ws::_DGJacobianWorkspace{DT}) where {DT}
    n = length(z₀)
    n == 0 && return nothing
    if _dg_any_nonfinite(z₀, z₁, n)
        fill!(∇̄, _dg_nan(DT))
        fill!(D, _dg_nan(DT))
        return nothing
    end

    z̄ = ws.z̄
    @inbounds for i in 1:n
        z̄[i] = _dg_midpoint(z₀[i], z₁[i])
    end

    scale = zero(DT)
    @inbounds for i in 1:n
        a = abs(z₁[i] - z₀[i])
        if a > scale
            scale = a
        end
    end

    half = one(DT) / 2
    if iszero(scale)
        ∇Φ_cb!(∇̄, z̄)
        hessΦ_cb!(D, z̄)
        @inbounds for k in eachindex(D)
            D[k] *= half
        end
        return nothing
    end

    Δs = ws.dg_cache.buf2
    cs = ws.dg_cache.buf3
    scale_overflow = !isfinite(scale)
    if scale_overflow
        half_scale = zero(DT)
        @inbounds for i in 1:n
            a = abs(z₁[i] / 2 - z₀[i] / 2)
            if a > half_scale
                half_scale = a
            end
        end
        @inbounds for i in 1:n
            Δs[i] = (z₁[i] / 2 - z₀[i] / 2) / half_scale
        end
    else
        half_scale = zero(DT)
        @inbounds for i in 1:n
            Δs[i] = (z₁[i] - z₀[i]) / scale
        end
    end

    if dg.metric === nothing
        denom = dot(Δs, Δs)
        u_s = Δs
    else
        mul!(cs, dg.metric, Δs)
        denom = dot(Δs, cs)
        if isfinite(denom) && denom <= zero(DT)
            throw(ArgumentError(
                "GonzalezGradient: metric inner product Δ' * M * Δ must be positive for z₁ ≠ z₀, got $(denom)"))
        end
        u_s = cs
    end

    ∇Φ_cb!(∇̄, z̄)
    g_dot_Δs = dot(∇̄, Δs)

    Φ_z0 = Φ0 !== nothing ? Φ0 : convert(DT, Φ_cb(z₀))
    Φ_z1 = convert(DT, Φ_cb(z₁))
    ΔΦ_scaled = scale_overflow ? (_dg_safe_diff_div(Φ_z1, Φ_z0, half_scale) / 2) :
                _dg_safe_diff_div(Φ_z1, Φ_z0, scale)
    αs = (ΔΦ_scaled - g_dot_Δs) / denom

    ∇Φ_cb!(ws.g1, z₁)
    hessΦ_cb!(D, z̄)
    mul!(ws.v_row, transpose(D), Δs)

    if dg.metric === nothing
        @inbounds for i in 1:n
            ws.mt_Δs[i] = 2 * Δs[i]
        end
    else
        mul!(ws.mt_Δs, transpose(dg.metric), Δs)
        @inbounds for i in 1:n
            ws.mt_Δs[i] += u_s[i]
        end
    end

    @inbounds for i in 1:n
        diff_g = ws.g1[i] - ∇̄[i] - αs * ws.mt_Δs[i]
        scaled_diff = scale_overflow ? ((diff_g / half_scale) * half) : (diff_g / scale)
        ws.v_row[i] = scaled_diff - half * ws.v_row[i]
    end

    α_unscaled = scale_overflow ? ((αs / half_scale) * half) : (αs / scale)
    inv_denom = one(DT) / denom
    if dg.metric === nothing
        @inbounds for j in 1:n
            vrj = ws.v_row[j] * inv_denom
            for i in 1:n
                D[i, j] = half * D[i, j] + u_s[i] * vrj
            end
            D[j, j] += α_unscaled
        end
    else
        M = dg.metric
        @inbounds for j in 1:n
            vrj = ws.v_row[j] * inv_denom
            for i in 1:n
                D[i, j] = half * D[i, j] + α_unscaled * convert(DT, M[i, j]) + u_s[i] * vrj
            end
        end
    end

    @inbounds for i in 1:n
        ∇̄[i] += αs * u_s[i]
    end
    return nothing
end

# Compute both `∇̄ = ∑ bᵢ ∇Φ(zᵢ)` and `D = ∑ bᵢ cᵢ ∇²Φ(zᵢ)` for `MeanValueGradient`.
function _dg_value_and_jacobian!(
        ∇̄::Vector{DT}, D::Matrix{DT}, z₀::Vector{DT}, z₁::Vector{DT},
        Φ_cb, ∇Φ_cb!, hessΦ_cb!, dg::MeanValueGradient,
        Φ0::Union{Nothing, DT}, ws::_DGJacobianWorkspace{DT}) where {DT}
    n = length(z₀)
    n == 0 && return nothing
    if _dg_any_nonfinite(z₀, z₁, n)
        fill!(∇̄, _dg_nan(DT))
        fill!(D, _dg_nan(DT))
        return nothing
    end

    quad = dg.quadrature
    cs = QuadratureRules.nodes(quad)
    bs = QuadratureRules.weights(quad)

    all_zero = true
    @inbounds for k in 1:n
        if !iszero(z₁[k] - z₀[k])
            all_zero = false
            break
        end
    end
    if all_zero
        ∇Φ_cb!(∇̄, z₀)
        hessΦ_cb!(D, z₀)
        bc_sum = zero(DT)
        for i in eachindex(cs, bs)
            bc_sum += convert(DT, bs[i]) * convert(DT, cs[i])
        end
        @inbounds for k in eachindex(D)
            D[k] *= bc_sum
        end
        return nothing
    end

    z_q = ws.dg_cache.buf1
    g_tmp = ws.dg_cache.buf2
    H_tmp = ws.H_mat
    fill!(∇̄, zero(DT))
    fill!(D, zero(DT))
    half = one(DT) / 2
    for i in eachindex(cs, bs)
        cᵢ = convert(DT, cs[i])
        bᵢ = convert(DT, bs[i])
        omc = one(DT) - cᵢ
        if cᵢ <= half
            @inbounds for k in 1:n
                d = z₁[k] - z₀[k]
                z_q[k] = isfinite(d) ? (z₀[k] + cᵢ * d) : (omc * z₀[k] + cᵢ * z₁[k])
            end
        else
            @inbounds for k in 1:n
                d = z₀[k] - z₁[k]
                z_q[k] = isfinite(d) ? (z₁[k] + omc * d) : (omc * z₀[k] + cᵢ * z₁[k])
            end
        end
        ∇Φ_cb!(g_tmp, z_q)
        hessΦ_cb!(H_tmp, z_q)
        @inbounds for k in 1:n
            ∇̄[k] += bᵢ * g_tmp[k]
        end
        bc = bᵢ * cᵢ
        @inbounds for k in eachindex(D)
            D[k] += bc * H_tmp[k]
        end
    end
    return nothing
end
