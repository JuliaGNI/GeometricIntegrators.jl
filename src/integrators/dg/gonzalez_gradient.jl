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
matrix `M` (copied on construction) for `GonzalezGradient(M)`. When `M` is supplied, it is
expected to be a well-scaled symmetric positive definite metric whose entries keep
``M \Delta_s`` and ``\Delta_s^\top M \Delta_s`` finite and normal in the working precision
`T` (where ``\Delta_s = \Delta / \max_i |\Delta_i|``); extreme near-`floatmax`/`floatmin`
metric scaling is not supported.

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
        z̄[i] = _dg_midpoint(convert(ST, z₀_u[i]), convert(ST, z₁_u[i]))
    end

    scale = zero(PT)
    @inbounds for i in 1:n
        a = abs(_dg_primal_value(convert(ST, z₁_u[i]) - convert(ST, z₀_u[i])))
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
            a = abs(_dg_primal_value(convert(ST, z₁_u[i]) / 2 - convert(ST, z₀_u[i]) / 2))
            if a > half_scale
                half_scale = a
            end
        end
        @inbounds for i in 1:n
            Δs[i] = (convert(ST, z₁_u[i]) / 2 - convert(ST, z₀_u[i]) / 2) / half_scale
        end
    else
        half_scale = zero(PT)
        @inbounds for i in 1:n
            Δs[i] = (convert(ST, z₁_u[i]) - convert(ST, z₀_u[i])) / scale
        end
    end

    if dg.metric === nothing
        denom = dot(Δs, Δs)
    else
        mul!(cs, dg.metric, Δs)
        denom = dot(Δs, cs)
        denom_val = _dg_primal_value(denom)
        if isfinite(denom_val) && denom_val <= zero(PT)
            throw(ArgumentError(
                "GonzalezGradient: metric inner product Δ' * M * Δ must be positive for z₁ ≠ z₀, got $(denom_val)"))
        end
    end

    ∇H!(∇̄, z̄)

    g_dot_Δs = dot(∇̄, Δs)

    H_z0 = if H0 !== nothing
        H0
    elseif eltype(z₀_u) <: Integer
        copyto!(z̄, z₀_u)
        H(z̄)
    else
        H(z₀_u)
    end
    H_z1 = if eltype(z₁_u) <: Integer
        copyto!(z̄, z₁_u)
        H(z̄)
    else
        H(z₁_u)
    end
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
