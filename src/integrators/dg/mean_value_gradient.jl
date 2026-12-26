@doc raw"""
    MeanValueGradient(quad::QuadratureRule = GaussLegendreQuadrature(2))
    MeanValueGradient(s::Integer, T = Float64)

The mean-value (average vector field) discrete-gradient rule (McLachlan, Quispel & Robidoux
1999, doi `10.1098/rsta.1999.0363`), approximating the line integral of ``\nabla H`` along
the segment between ``z_0`` and ``z_1`` by a quadrature rule on ``[0, 1]``:

```math
\bar{\nabla} H(z_0, z_1) = \sum_{i=1}^{s} b_i \, \nabla H\!\big(z_0 + c_i (z_1 - z_0)\big) .
```

The quadrature rule `quad` is validated to have order at least 1, finite nodes in ``[0, 1]``,
and finite weights summing to 1, and its node and weight vectors are copied with `-0.0`
normalized to `0.0`. `AVFGradient` is an exported alias for `MeanValueGradient`.

`issymmetric(dg)` returns `true` when `quad` is symmetric about ``1/2``. `quadrature(dg)`
and `nnodes(dg)` return the stored `QuadratureRule` and its node count. In addition to the
uniform 6-argument `discrete_gradient!(∇̄, z₀, z₁, H, ∇H!, dg)` signature, `MeanValueGradient`
supports the 5-argument `∇H!`-only form `discrete_gradient!(∇̄, z₀, z₁, ∇H!, dg)` and the
5-argument `H`-only `ForwardDiff` fallback `discrete_gradient!(∇̄, z₀, z₁, H, dg)`.
"""
struct MeanValueGradient{QT <: QuadratureRule} <: AbstractDiscreteGradient
    quadrature::QT

    function MeanValueGradient(quad::QuadratureRule)
        q = _validate_avf_quadrature(quad)
        new{typeof(q)}(q)
    end
end

"""
    AVFGradient

Alias for [`MeanValueGradient`](@ref).
"""
const AVFGradient = MeanValueGradient

MeanValueGradient() = MeanValueGradient(GaussLegendreQuadrature(2))

function MeanValueGradient(s::Integer, ::Type{T} = Float64) where {T}
    s_int = _validate_avf_stages(s)
    _validate_avf_float_type(T)
    return MeanValueGradient(GaussLegendreQuadrature(T, s_int))
end

quadrature(dg::MeanValueGradient) = dg.quadrature
nnodes(dg::MeanValueGradient) = QuadratureRules.nnodes(dg.quadrature)
issymmetric(dg::MeanValueGradient) = _is_symmetric_quadrature(dg.quadrature)

Base.:(==)(a::MeanValueGradient, b::MeanValueGradient) = a.quadrature == b.quadrature
function Base.isequal(a::MeanValueGradient, b::MeanValueGradient)
    isequal(a.quadrature, b.quadrature)
end
Base.hash(a::MeanValueGradient, h::UInt) = hash(a.quadrature, hash(:MeanValueGradient, h))

function _mean_value_gradient!(∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector,
        ∇H!, dg::MeanValueGradient, cache)
    n = _validate_dg_vectors(∇̄, z₀, z₁, cache)
    n == 0 && return ∇̄

    ST = _dg_state_type(z₀, z₁)
    PT = _dg_primal_type(ST)
    z₀_u = Base.unalias(∇̄, z₀)
    z₁_u = Base.unalias(∇̄, z₁)
    z_q, g_tmp, _ = _dg_get_buffers(cache, ST, n, ∇̄, z₀_u, z₁_u)

    quad = dg.quadrature
    cs = QuadratureRules.nodes(quad)
    bs = QuadratureRules.weights(quad)

    fill!(∇̄, zero(eltype(∇̄)))
    for i in eachindex(cs, bs)
        cᵢ = convert(PT, cs[i])
        bᵢ = convert(PT, bs[i])
        @inbounds for k in 1:n
            z_q[k] = z₀_u[k] + cᵢ * (z₁_u[k] - z₀_u[k])
        end
        ∇H!(g_tmp, z_q)
        @inbounds for k in 1:n
            ∇̄[k] += bᵢ * g_tmp[k]
        end
    end
    return ∇̄
end

function discrete_gradient!(∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector,
        H, ∇H!, dg::MeanValueGradient; H0 = nothing, cache = nothing)
    return _mean_value_gradient!(∇̄, z₀, z₁, ∇H!, dg, cache)
end

function discrete_gradient!(∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector,
        f, dg::MeanValueGradient; H0 = nothing, cache = nothing)
    ST = _dg_state_type(z₀, z₁)
    if H0 === nothing && hasmethod(f, Tuple{Vector{ST}, Vector{ST}})
        return _mean_value_gradient!(∇̄, z₀, z₁, f, dg, cache)
    else
        ∇H_fd!(g, z) = _dg_fd_gradient!(g, f, z)
        return _mean_value_gradient!(∇̄, z₀, z₁, ∇H_fd!, dg, cache)
    end
end
