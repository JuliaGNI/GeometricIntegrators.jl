# Private marker passed to `ForwardDiff.Tag(_AVF4Tag(), ST)` so `ForwardDiff` registers
# the inner tag before callbacks run and nests cleanly inside outer Jacobian AD.
struct _AVF4Tag end

# Unwrap any nested `ForwardDiff.Dual` layers to recover the underlying primal scalar type.
_avf_primal_type(::Type{T}) where {T} = T
function _avf_primal_type(::Type{ForwardDiff.Dual{Tag, V, N}}) where {Tag, V, N}
    _avf_primal_type(V)
end

@doc raw"""
    AVF4Cache{DT} <: ODEIntegratorCache{DT}

Integrator cache for [`AVF4`](@ref) on ordinary differential equations.

### Fields

* `x`: nonlinear solver solution vector, holding the increment ``X``
* `q`, `v`, `v̄`: quadrature point, stage vector field, and quadrature average ``\bar{v}``
* `q̂`: evaluation point for the Jacobian-product correction
* `w₁`, `w₂`: scaled directional derivatives ``w_1 = h(\partial_t v + J_q \bar{v})`` and
  ``w_2 = h J_q w_1``
"""
struct AVF4Cache{DT} <: ODEIntegratorCache{DT}
    x::Vector{DT}
    q::Vector{DT}
    v::Vector{DT}
    v̄::Vector{DT}
    q̂::Vector{DT}
    w₁::Vector{DT}
    w₂::Vector{DT}

    function AVF4Cache{DT}(ics) where {DT}
        n = _validate_avf_state_vector(ics.q, "q")
        x = zeros(DT, n)
        q = zeros(DT, n)
        v = zeros(DT, n)
        v̄ = zeros(DT, n)
        q̂ = zeros(DT, n)
        w₁ = zeros(DT, n)
        w₂ = zeros(DT, n)
        new{DT}(x, q, v, v̄, q̂, w₁, w₂)
    end
end

function _unalias_avf_cache(x::AbstractVector, C::AVF4Cache)
    if Base.mightalias(x, C.q) || Base.mightalias(x, C.v) || Base.mightalias(x, C.v̄) ||
       Base.mightalias(x, C.q̂) || Base.mightalias(x, C.w₁) || Base.mightalias(x, C.w₂)
        return copy(x)
    end
    return x
end

nlsolution(cache::AVF4Cache) = cache.x

function Cache{ST}(problem::AVFProblemODE, ::AVF4) where {ST}
    AVF4Cache{ST}(initial_conditions(problem))
end

function Cache{ST}(problem::PoissonODEProblem, method::AVF4) where {ST}
    _require_avf_vectorfield(method, problem)
    AVF4Cache{ST}(initial_conditions(problem))
end

@inline CacheType(ST, ::AVFProblemODE, ::AVF4) = AVF4Cache{ST}

@doc raw"""
    AVF4PODECache{DT} <: PODEIntegratorCache{DT}

Integrator cache for [`AVF4`](@ref) on partitioned and Hamiltonian ordinary
differential equations.

### Fields

* `x`: nonlinear solver solution vector, holding ``(X_q, X_p)``
* `q`, `p`, `v`, `f`, `v̄`, `f̄`: quadrature points, stage vector fields, and averages
* `q̂`, `p̂`: evaluation point for the Jacobian-product correction
* `w₁q`, `w₁p`, `w₂q`, `w₂p`: scaled directional derivative components
"""
struct AVF4PODECache{DT} <: PODEIntegratorCache{DT}
    x::Vector{DT}
    q::Vector{DT}
    p::Vector{DT}
    v::Vector{DT}
    f::Vector{DT}
    v̄::Vector{DT}
    f̄::Vector{DT}
    q̂::Vector{DT}
    p̂::Vector{DT}
    w₁q::Vector{DT}
    w₁p::Vector{DT}
    w₂q::Vector{DT}
    w₂p::Vector{DT}

    function AVF4PODECache{DT}(ics) where {DT}
        nq = _validate_avf_state_vector(ics.q, "q")
        np = _validate_avf_state_vector(ics.p, "p")
        nq == np || throw(DimensionMismatch(
            "AVF partitioned cache requires equal lengths for q ($(nq)) and p ($(np))"))
        x = zeros(DT, nq + np)
        q = zeros(DT, nq)
        p = zeros(DT, np)
        v = zeros(DT, nq)
        f = zeros(DT, np)
        v̄ = zeros(DT, nq)
        f̄ = zeros(DT, np)
        q̂ = zeros(DT, nq)
        p̂ = zeros(DT, np)
        w₁q = zeros(DT, nq)
        w₁p = zeros(DT, np)
        w₂q = zeros(DT, nq)
        w₂p = zeros(DT, np)
        new{DT}(x, q, p, v, f, v̄, f̄, q̂, p̂, w₁q, w₁p, w₂q, w₂p)
    end
end

function _unalias_avf_cache(x::AbstractVector, C::AVF4PODECache)
    if Base.mightalias(x, C.q) || Base.mightalias(x, C.p) ||
       Base.mightalias(x, C.v) || Base.mightalias(x, C.f) ||
       Base.mightalias(x, C.v̄) || Base.mightalias(x, C.f̄) ||
       Base.mightalias(x, C.q̂) || Base.mightalias(x, C.p̂) ||
       Base.mightalias(x, C.w₁q) || Base.mightalias(x, C.w₁p) ||
       Base.mightalias(x, C.w₂q) || Base.mightalias(x, C.w₂p)
        return copy(x)
    end
    return x
end

nlsolution(cache::AVF4PODECache) = cache.x

function Cache{ST}(problem::AVFProblemPODE, ::AVF4) where {ST}
    AVF4PODECache{ST}(initial_conditions(problem))
end

@inline CacheType(ST, ::AVFProblemPODE, ::AVF4) = AVF4PODECache{ST}

function components!(x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:AVF4, <:AVFProblemODE}) where {ST}
    C = cache(int, ST)
    n = length(C.x)
    Base.require_one_based_indexing(x, sol.q)
    length(x) == n || throw(DimensionMismatch(
        "components!: x has length $(length(x)), expected $(n)"))
    length(sol.q) == n || throw(DimensionMismatch(
        "components!: sol.q has length $(length(sol.q)), expected $(n)"))
    q = C.q
    v = C.v
    v̄ = C.v̄
    q̂ = C.q̂
    w₁ = C.w₁
    w₂ = C.w₂

    m = method(int)
    quad = quadrature(m)
    cs = QuadratureRules.nodes(quad)
    bs = QuadratureRules.weights(quad)
    RT = typeof(sol.t)
    h_t = convert(RT, timestep(int))
    h = convert(ST, timestep(int))

    fill!(v̄, zero(ST))
    for i in eachindex(cs, bs)
        ξ_t = convert(RT, cs[i])
        tᵢ = sol.t - (one(RT) - ξ_t) * h_t
        ξh = convert(ST, cs[i]) * h
        bᵢ = convert(ST, bs[i])
        for k in eachindex(q)
            q[k] = sol.q[k] + ξh * x[k]
        end
        equations(int).v(v, tᵢ, q, params)
        for k in eachindex(v̄)
            v̄[k] += bᵢ * v[k]
        end
    end

    if iszero(m.α)
        fill!(w₂, zero(ST))
        return nothing
    end

    if m.evalpoint === :midpoint
        t̂ = sol.t - h_t / 2
        half_h = h / 2
        for k in eachindex(q̂)
            q̂[k] = sol.q[k] + half_h * x[k]
        end
    else
        t̂ = sol.t - h_t
        for k in eachindex(q̂)
            q̂[k] = sol.q[k]
        end
    end

    # Inner directional-AD buffers live in the CacheDict entry for `DualT`, keeping the
    # primal cache free of `ForwardDiff.Dual` fields while reusing allocations across steps.
    TagT = typeof(ForwardDiff.Tag(_AVF4Tag(), ST))
    DualT = ForwardDiff.Dual{TagT, ST, 1}
    C_dual = cache(int, DualT)
    q_dual = C_dual.q
    v_dual = C_dual.v

    # First scaled directional derivative on the augmented system (t, q) ↦ (1, v(t, q)):
    # w₁ = h (∂_t v(t̂, q̂) + J_q(t̂, q̂) v̄). Promote time with the primal state type so
    # mixed-precision runs keep both high-precision `t̂` (e.g. `Float32` state, `Float64`
    # time) and high-precision time derivatives (e.g. `Float64` state, `Float32` time).
    TT = promote_type(RT, _avf_primal_type(ST))
    t̂_d = convert(TT, t̂)
    h_d = convert(TT, h_t)
    t_dual = ForwardDiff.Dual{TagT}(t̂_d, h_d)
    for k in eachindex(q_dual)
        q_dual[k] = ForwardDiff.Dual{TagT}(q̂[k], h * v̄[k])
    end
    equations(int).v(v_dual, t_dual, q_dual, params)
    for k in eachindex(w₁)
        w₁[k] = ForwardDiff.partials(TagT, v_dual[k], 1)
    end

    # Second scaled directional derivative: w₂ = h J_q(t̂, q̂) w₁.
    t_dual_0 = ForwardDiff.Dual{TagT}(t̂_d, zero(TT))
    for k in eachindex(q_dual)
        q_dual[k] = ForwardDiff.Dual{TagT}(q̂[k], h * w₁[k])
    end
    equations(int).v(v_dual, t_dual_0, q_dual, params)
    for k in eachindex(w₂)
        w₂[k] = ForwardDiff.partials(TagT, v_dual[k], 1)
    end
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST},
        int::GeometricIntegrator{<:AVF4, <:AVFProblemODE}) where {ST}
    C = cache(int, ST)
    n = length(C.x)
    Base.require_one_based_indexing(b, x)
    length(x) == n || throw(DimensionMismatch(
        "residual!: x has length $(length(x)), expected $(n)"))
    length(b) == n || throw(DimensionMismatch(
        "residual!: b has length $(length(b)), expected $(n)"))
    α = convert(ST, method(int).α)
    v̄_u = Base.unalias(b, C.v̄)
    x_u = Base.unalias(b, x)
    if iszero(α)
        @inbounds for k in 1:n
            b[k] = v̄_u[k] - x_u[k]
        end
    else
        w₂_u = Base.unalias(b, C.w₂)
        @inbounds for k in 1:n
            b[k] = (v̄_u[k] + α * w₂_u[k]) - x_u[k]
        end
    end
    return b
end

function components!(x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:AVF4, <:AVFProblemPODE}) where {ST}
    C = cache(int, ST)
    q = C.q
    p = C.p
    v = C.v
    f = C.f
    v̄ = C.v̄
    f̄ = C.f̄
    q̂ = C.q̂
    p̂ = C.p̂
    w₁q = C.w₁q
    w₁p = C.w₁p
    w₂q = C.w₂q
    w₂p = C.w₂p
    D = length(q)

    m = method(int)
    quad = quadrature(m)
    cs = QuadratureRules.nodes(quad)
    bs = QuadratureRules.weights(quad)
    RT = typeof(sol.t)
    h_t = convert(RT, timestep(int))
    h = convert(ST, timestep(int))

    fill!(v̄, zero(ST))
    fill!(f̄, zero(ST))
    for i in eachindex(cs, bs)
        ξ_t = convert(RT, cs[i])
        tᵢ = sol.t - (one(RT) - ξ_t) * h_t
        ξh = convert(ST, cs[i]) * h
        bᵢ = convert(ST, bs[i])
        for k in 1:D
            q[k] = sol.q[k] + ξh * x[k]
            p[k] = sol.p[k] + ξh * x[D + k]
        end
        equations(int).v(v, tᵢ, q, p, params)
        equations(int).f(f, tᵢ, q, p, params)
        for k in 1:D
            v̄[k] += bᵢ * v[k]
            f̄[k] += bᵢ * f[k]
        end
    end

    if iszero(m.α)
        fill!(w₂q, zero(ST))
        fill!(w₂p, zero(ST))
        return nothing
    end

    if m.evalpoint === :midpoint
        t̂ = sol.t - h_t / 2
        half_h = h / 2
        for k in 1:D
            q̂[k] = sol.q[k] + half_h * x[k]
            p̂[k] = sol.p[k] + half_h * x[D + k]
        end
    else
        t̂ = sol.t - h_t
        for k in 1:D
            q̂[k] = sol.q[k]
            p̂[k] = sol.p[k]
        end
    end

    TagT = typeof(ForwardDiff.Tag(_AVF4Tag(), ST))
    DualT = ForwardDiff.Dual{TagT, ST, 1}
    C_dual = cache(int, DualT)
    q_dual = C_dual.q
    p_dual = C_dual.p
    v_dual = C_dual.v
    f_dual = C_dual.f

    # First scaled directional derivative on the augmented partitioned system.
    TT = promote_type(RT, _avf_primal_type(ST))
    t̂_d = convert(TT, t̂)
    h_d = convert(TT, h_t)
    t_dual = ForwardDiff.Dual{TagT}(t̂_d, h_d)
    for k in 1:D
        q_dual[k] = ForwardDiff.Dual{TagT}(q̂[k], h * v̄[k])
        p_dual[k] = ForwardDiff.Dual{TagT}(p̂[k], h * f̄[k])
    end
    equations(int).v(v_dual, t_dual, q_dual, p_dual, params)
    equations(int).f(f_dual, t_dual, q_dual, p_dual, params)
    for k in 1:D
        w₁q[k] = ForwardDiff.partials(TagT, v_dual[k], 1)
        w₁p[k] = ForwardDiff.partials(TagT, f_dual[k], 1)
    end

    # Second scaled directional derivative: (w₂q, w₂p) = h J(t̂, q̂, p̂) (w₁q, w₁p).
    t_dual_0 = ForwardDiff.Dual{TagT}(t̂_d, zero(TT))
    for k in 1:D
        q_dual[k] = ForwardDiff.Dual{TagT}(q̂[k], h * w₁q[k])
        p_dual[k] = ForwardDiff.Dual{TagT}(p̂[k], h * w₁p[k])
    end
    equations(int).v(v_dual, t_dual_0, q_dual, p_dual, params)
    equations(int).f(f_dual, t_dual_0, q_dual, p_dual, params)
    for k in 1:D
        w₂q[k] = ForwardDiff.partials(TagT, v_dual[k], 1)
        w₂p[k] = ForwardDiff.partials(TagT, f_dual[k], 1)
    end
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST},
        int::GeometricIntegrator{<:AVF4, <:AVFProblemPODE}) where {ST}
    C = cache(int, ST)
    α = convert(ST, method(int).α)
    v̄ = C.v̄
    f̄ = C.f̄
    w₂q = C.w₂q
    w₂p = C.w₂p
    D = length(C.q)
    x_u = Base.unalias(b, x)
    if iszero(α)
        for k in 1:D
            b[k] = v̄[k] - x_u[k]
            b[D + k] = f̄[k] - x_u[D + k]
        end
    else
        for k in 1:D
            b[k] = (v̄[k] + α * w₂q[k]) - x_u[k]
            b[D + k] = (f̄[k] + α * w₂p[k]) - x_u[D + k]
        end
    end
end
