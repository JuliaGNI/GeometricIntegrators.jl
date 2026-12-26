function _validate_gonzalez_metric(M::AbstractMatrix)
    Base.require_one_based_indexing(M)
    (eltype(M) <: Real && isconcretetype(eltype(M))) || throw(ArgumentError(
        "GonzalezGradient metric matrix M must have a concrete real element type, got $(eltype(M))"))
    size(M, 1) == size(M, 2) || throw(ArgumentError(
        "GonzalezGradient metric matrix M must be square, got size $(size(M))"))
    all(isfinite, M) || throw(ArgumentError(
        "GonzalezGradient metric matrix M must contain only finite entries"))
    return copy(M)
end

@doc raw"""
    GonzalezGradient()
    GonzalezGradient(M::AbstractMatrix)

The midpoint discrete-gradient rule of Gonzalez (1996, doi `10.1007/BF02440162`):

```math
\bar{\nabla} H(z_0, z_1) = \nabla H(\bar{z})
  + \frac{H(z_1) - H(z_0) - \nabla H(\bar{z}) \cdot \Delta}{\Delta^\top M \Delta} \, M \Delta ,
\qquad
\bar{z} = \frac{z_0 + z_1}{2} , \quad \Delta = z_1 - z_0 ,
```

where ``M = I`` for the Euclidean default `GonzalezGradient()`, or a square finite metric
matrix `M` (copied on construction) for `GonzalezGradient(M)`.

The rule is symmetric (`issymmetric(dg) == true`), satisfies the discrete chain rule
``\bar{\nabla} H(z_0, z_1) \cdot (z_1 - z_0) = H(z_1) - H(z_0)`` to rounding for any
differentiable ``H``, and uses ``\Delta`` scaled by ``\max_i |\Delta_i|`` internally so
intermediate inner products stay well scaled in `Float32`, `Float64`, and `BigFloat`. At
coincident primal inputs ``z_1 = z_0``, `discrete_gradient!` evaluates ``\nabla H(\bar{z})``
at ``\bar{z} = (z_0 + z_1)/2`` so `ForwardDiff.Dual` perturbations yield the exact limit
Jacobian ``\frac{1}{2} \nabla^2 H(z_0)``. When `M` is supplied and ``z_1 \neq z_0``,
``\Delta_s^\top M \Delta_s \le 0`` throws an `ArgumentError` without mutating `∇̄`.
"""
struct GonzalezGradient{MT <: Union{Nothing, AbstractMatrix}} <: AbstractDiscreteGradient
    metric::MT

    GonzalezGradient() = new{Nothing}(nothing)

    function GonzalezGradient(M::AbstractMatrix)
        Mc = _validate_gonzalez_metric(M)
        new{typeof(Mc)}(Mc)
    end
end

issymmetric(::GonzalezGradient) = true

Base.:(==)(a::GonzalezGradient, b::GonzalezGradient) = a.metric == b.metric
Base.isequal(a::GonzalezGradient, b::GonzalezGradient) = isequal(a.metric, b.metric)
Base.hash(a::GonzalezGradient, h::UInt) = hash(a.metric, hash(:GonzalezGradient, h))

function _validate_dg_cache_rule(dg::GonzalezGradient, n::Int)
    if dg.metric !== nothing && size(dg.metric, 1) != n
        throw(DimensionMismatch(
            "DiscreteGradientCache length $(n) does not match GonzalezGradient metric size $(size(dg.metric))"))
    end
    return nothing
end

function _dg_matrix_maxabs(M::Diagonal, ::Type{PT}) where {PT}
    d = M.diag
    MT = eltype(d) <: Integer ? PT : _avf_primal_type(eltype(d))
    m_scale = zero(MT)
    @inbounds for i in eachindex(d)
        a = abs(_dg_primal_value(eltype(d) <: Integer ? PT(d[i]) : d[i]))
        if a > m_scale
            m_scale = a
        end
    end
    return m_scale
end

function _dg_matrix_maxabs(M::AbstractMatrix, ::Type{PT}) where {PT}
    MT = eltype(M) <: Integer ? PT : _avf_primal_type(eltype(M))
    m_scale = zero(MT)
    @inbounds for j in axes(M, 2)
        for i in axes(M, 1)
            a = abs(_dg_primal_value(eltype(M) <: Integer ? PT(M[i, j]) : M[i, j]))
            if a > m_scale
                m_scale = a
            end
        end
    end
    return m_scale
end

function _dg_scaled_mul!(
        cs::Vector{ST}, M::Diagonal, Δs::Vector{ST}, m_scale, ::Type{PT}) where {ST, PT}
    d = M.diag
    @inbounds for i in eachindex(cs, d, Δs)
        m_ii = eltype(d) <: Integer ? (PT(d[i]) / m_scale) : convert(PT, d[i] / m_scale)
        cs[i] = m_ii * Δs[i]
    end
    return cs
end

function _dg_scaled_mul!(
        cs::Vector{ST}, M::AbstractMatrix, Δs::Vector{ST}, m_scale, ::Type{PT}) where {
        ST, PT}
    n = length(cs)
    fill!(cs, zero(ST))
    @inbounds for j in 1:n
        Δs_j = Δs[j]
        for i in 1:n
            m_ij = eltype(M) <: Integer ? (PT(M[i, j]) / m_scale) :
                   convert(PT, M[i, j] / m_scale)
            cs[i] += m_ij * Δs_j
        end
    end
    return cs
end

function discrete_gradient!(∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector,
        H, ∇H!, dg::GonzalezGradient; H0 = nothing, cache = nothing)
    n, ST = _validate_dg_vectors(∇̄, z₀, z₁, cache)
    if dg.metric !== nothing && size(dg.metric, 1) != n
        throw(DimensionMismatch(
            "discrete_gradient!: metric matrix M has size $(size(dg.metric)), expected ($(n), $(n))"))
    end
    n == 0 && return ∇̄

    PT = _avf_primal_type(ST)
    z₀_u = Base.unalias(∇̄, z₀)
    z₁_u = Base.unalias(∇̄, z₁)
    z̄, Δs, cs = _dg_get_buffers(cache, ST, n, ∇̄, z₀_u, z₁_u)

    any_nonfinite = false
    @inbounds for i in 1:n
        if !isfinite(_dg_primal_value(z₀_u[i])) || !isfinite(_dg_primal_value(z₁_u[i]))
            any_nonfinite = true
            break
        end
    end
    if any_nonfinite
        fill!(∇̄, _dg_nan(eltype(∇̄)))
        return ∇̄
    end

    @inbounds for i in 1:n
        z̄[i] = _dg_midpoint(z₀_u[i], z₁_u[i])
    end

    scale = zero(PT)
    @inbounds for i in 1:n
        a = abs(_dg_primal_value(z₁_u[i] - z₀_u[i]))
        if a > scale
            scale = a
        end
    end

    if iszero(scale)
        ∇H!(∇̄, z̄)
        return ∇̄
    end

    scale_overflow = !isfinite(scale)
    if scale_overflow
        half_scale = zero(PT)
        @inbounds for i in 1:n
            a = abs(_dg_primal_value(z₁_u[i] / 2 - z₀_u[i] / 2))
            if a > half_scale
                half_scale = a
            end
        end
        @inbounds for i in 1:n
            Δs[i] = (z₁_u[i] / 2 - z₀_u[i] / 2) / half_scale
        end
    else
        half_scale = zero(PT)
        @inbounds for i in 1:n
            Δs[i] = (z₁_u[i] - z₀_u[i]) / scale
        end
    end

    if dg.metric === nothing
        denom = dot(Δs, Δs)
    else
        m_scale = _dg_matrix_maxabs(dg.metric, PT)
        if iszero(m_scale)
            throw(ArgumentError(
                "GonzalezGradient: metric inner product Δ' * M * Δ must be positive for z₁ ≠ z₀, got $(zero(PT))"))
        end
        _dg_scaled_mul!(cs, dg.metric, Δs, m_scale, PT)
        denom = dot(Δs, cs)
        denom_val = _dg_primal_value(denom)
        if isfinite(denom_val) && denom_val <= zero(PT)
            throw(ArgumentError(
                "GonzalezGradient: metric inner product Δ' * M * Δ must be positive for z₁ ≠ z₀, got $(denom_val)"))
        end
    end

    ∇H!(∇̄, z̄)

    g_dot_Δs = dot(∇̄, Δs)

    H_z0 = H0 === nothing ? H(z₀_u) : H0
    H_z1 = H(z₁_u)
    ΔH_scaled = scale_overflow ? (_dg_safe_diff_div(H_z1, H_z0, half_scale) / 2) :
                _dg_safe_diff_div(H_z1, H_z0, scale)
    α = (ΔH_scaled - g_dot_Δs) / denom

    dir = dg.metric === nothing ? Δs : cs
    @inbounds for i in 1:n
        ∇̄[i] += α * dir[i]
    end

    return ∇̄
end

function discrete_gradient!(∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector,
        H, dg::GonzalezGradient; H0 = nothing, cache = nothing)
    return _discrete_gradient_fd!(∇̄, z₀, z₁, H, dg; H0 = H0, cache = cache)
end
