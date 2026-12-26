# Private marker passed to `ForwardDiff.Tag(_DGGradientTag(), ST)` so the 5-arg `H`-only
# fallback registers its inner tag and nests cleanly inside outer `ForwardDiff` Jacobians.
struct _DGGradientTag end

@inline _dg_primal_value(x) = x
@inline _dg_primal_value(x::ForwardDiff.Dual) = _dg_primal_value(ForwardDiff.value(x))

@inline _dg_primal_type(::Type{T}) where {T} = T
@inline function _dg_primal_type(::Type{ForwardDiff.Dual{Tag, V, N}}) where {Tag, V, N}
    return _dg_primal_type(V)
end

@inline function _dg_state_type(z₀::AbstractVector, z₁::AbstractVector)
    return float(promote_type(eltype(z₀), eltype(z₁)))
end

@doc raw"""
    DiscreteGradientCache(dg::AbstractDiscreteGradient, z₀::AbstractVector)
    DiscreteGradientCache(dg::AbstractDiscreteGradient, ::Type{ST}, n::Integer)

Pre-allocated scratch workspace for allocation-free `discrete_gradient!` calls on
state vectors of element type `ST` and length `n`.

Pass the cache through the `cache` keyword argument of `discrete_gradient!`. When a
call promotes to an element type different from `ST` (such as `ForwardDiff.Dual` during
automatic differentiation), fresh buffers of the promoted type are allocated automatically
while the cache length is still validated against the state length.
"""
struct DiscreteGradientCache{ST}
    buf1::Vector{ST}
    buf2::Vector{ST}
    buf3::Vector{ST}

    function DiscreteGradientCache(::Type{ST}, n::Integer) where {ST}
        isconcretetype(ST) || throw(ArgumentError(
            "DiscreteGradientCache element type ST must be concrete, got $(ST)"))
        !(n isa Bool) && n >= 0 || throw(ArgumentError(
            "DiscreteGradientCache length n must be an integer ≥ 0, got $(repr(n))"))
        n <= typemax(Int) || throw(ArgumentError(
            "DiscreteGradientCache length n must be ≤ $(typemax(Int)), got $(repr(n))"))
        n_int = Int(n)
        new{ST}(zeros(ST, n_int), zeros(ST, n_int), zeros(ST, n_int))
    end
end

_validate_dg_cache_rule(::AbstractDiscreteGradient, ::Int) = nothing

function DiscreteGradientCache(
        dg::AbstractDiscreteGradient, ::Type{ST}, n::Integer) where {ST}
    C = DiscreteGradientCache(ST, n)
    _validate_dg_cache_rule(dg, length(C.buf1))
    return C
end

function DiscreteGradientCache(dg::AbstractDiscreteGradient, z₀::AbstractVector)
    Base.require_one_based_indexing(z₀)
    return DiscreteGradientCache(dg, float(eltype(z₀)), length(z₀))
end

function _validate_dg_vectors(
        ∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector, cache)
    Base.require_one_based_indexing(∇̄, z₀, z₁)
    n = length(z₀)
    length(z₁) == n || throw(DimensionMismatch(
        "discrete_gradient!: z₁ has length $(length(z₁)), expected $(n) to match z₀"))
    length(∇̄) == n || throw(DimensionMismatch(
        "discrete_gradient!: output ∇̄ has length $(length(∇̄)), expected $(n) to match z₀"))
    if cache !== nothing
        cache isa DiscreteGradientCache || throw(ArgumentError(
            "discrete_gradient!: cache must be nothing or a DiscreteGradientCache, got $(typeof(cache))"))
        length(cache.buf1) == n || throw(DimensionMismatch(
            "discrete_gradient!: cache has length $(length(cache.buf1)), expected $(n)"))
    end
    return n
end

@inline function _dg_nonaliased_buf(buf::Vector{ST}, n::Int, ∇̄, z₀, z₁) where {ST}
    if Base.mightalias(buf, ∇̄) || Base.mightalias(buf, z₀) || Base.mightalias(buf, z₁)
        return zeros(ST, n)
    end
    return buf
end

function _dg_get_buffers(cache::DiscreteGradientCache{ST}, ::Type{ST}, n::Int,
        ∇̄, z₀, z₁) where {ST}
    return (
        _dg_nonaliased_buf(cache.buf1, n, ∇̄, z₀, z₁),
        _dg_nonaliased_buf(cache.buf2, n, ∇̄, z₀, z₁),
        _dg_nonaliased_buf(cache.buf3, n, ∇̄, z₀, z₁)
    )
end

function _dg_get_buffers(::Union{Nothing, DiscreteGradientCache}, ::Type{ST}, n::Int,
        ∇̄, z₀, z₁) where {ST}
    return (zeros(ST, n), zeros(ST, n), zeros(ST, n))
end

function _dg_fd_gradient!(g::AbstractVector, H::F, z::AbstractVector{ST}) where {F, ST}
    isempty(z) && return g
    tag = ForwardDiff.Tag(_DGGradientTag(), ST)
    chunk = ForwardDiff.Chunk(z)
    cfg = ForwardDiff.GradientConfig(H, z, chunk, tag)
    ForwardDiff.gradient!(g, H, z, cfg, Val(false))
    return g
end

function _discrete_gradient_fd!(∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector,
        H, dg::AbstractDiscreteGradient; H0 = nothing, cache = nothing)
    ∇H_fd!(g, z) = _dg_fd_gradient!(g, H, z)
    return discrete_gradient!(∇̄, z₀, z₁, H, ∇H_fd!, dg; H0 = H0, cache = cache)
end
