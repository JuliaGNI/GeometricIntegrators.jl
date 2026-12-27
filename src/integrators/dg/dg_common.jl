@inline _dg_primal_value(x) = x
@inline _dg_primal_value(x::ForwardDiff.Dual) = _dg_primal_value(ForwardDiff.value(x))

@inline _dg_all_finite(x) = isfinite(x)
@inline function _dg_all_finite(x::ForwardDiff.Dual)
    _dg_all_finite(ForwardDiff.value(x)) || return false
    ps = ForwardDiff.partials(x)
    for i in eachindex(ps)
        _dg_all_finite(ps[i]) || return false
    end
    return true
end

@inline function _dg_any_nonfinite(z₀::AbstractVector, z₁::AbstractVector, n::Int)
    @inbounds for i in 1:n
        if !isfinite(_dg_primal_value(z₀[i])) || !isfinite(_dg_primal_value(z₁[i]))
            return true
        end
    end
    return false
end

@inline _dg_nan(::Type{T}) where {T} = convert(T, NaN)
@inline function _dg_nan(::Type{ForwardDiff.Dual{Tag, V, N}}) where {Tag, V, N}
    nv = _dg_nan(V)
    return ForwardDiff.Dual{Tag}(nv, ntuple(_ -> nv, Val(N)))
end

@inline function _dg_midpoint(a, b)
    T = float(promote_type(typeof(a), typeof(b)))
    fa = convert(T, a)
    fb = convert(T, b)
    s = fa + fb
    return _dg_all_finite(s) ? s / 2 : fa / 2 + fb / 2
end

@inline function _dg_exact_diff(::Type{T}, a, b) where {T}
    pa, pb = promote(a, b)
    if pa isa Unsigned
        return pa >= pb ? convert(T, pa - pb) : -convert(T, pb - pa)
    elseif pa isa BigInt
        return convert(T, pa - pb)
    elseif pa isa Signed
        return (pa >= 0) == (pb >= 0) ? convert(T, pa - pb) :
               (convert(T, pa) - convert(T, pb))
    else
        return convert(T, Rational{BigInt}(pa) - Rational{BigInt}(pb))
    end
end

@inline function _dg_safe_diff_div(a, b, d)
    T = float(promote_type(typeof(a), typeof(b), typeof(d)))
    if a isa Union{Integer, Rational} && b isa Union{Integer, Rational}
        Δ = _dg_exact_diff(T, a, b)
        return _dg_all_finite(Δ) ? (Δ / d) : (convert(T, a) / d - convert(T, b) / d)
    end
    fa = convert(T, a)
    fb = convert(T, b)
    Δ = fa - fb
    return _dg_all_finite(Δ) ? (Δ / d) : (fa / d - fb / d)
end

@inline function _dg_state_type(z₀::AbstractVector, z₁::AbstractVector)
    T0 = eltype(z₀)
    T1 = eltype(z₁)
    (T0 <: Real && T1 <: Real && isconcretetype(T0) && isconcretetype(T1)) ||
        throw(ArgumentError(
            "discrete_gradient!: state vectors z₀ and z₁ must have concrete Real element types, got $(T0) and $(T1)"))
    return float(promote_type(T0, T1))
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

    function DiscreteGradientCache(
            dg::AbstractDiscreteGradient, ::Type{ST}, n::Integer) where {ST}
        isconcretetype(ST) || throw(ArgumentError(
            "DiscreteGradientCache element type ST must be concrete, got $(ST)"))
        ST <: Real || throw(ArgumentError(
            "DiscreteGradientCache element type ST must be a Real type, got $(ST)"))
        !(n isa Bool) && n >= 0 || throw(ArgumentError(
            "DiscreteGradientCache length n must be an integer ≥ 0, got $(repr(n))"))
        n <= typemax(Int) || throw(ArgumentError(
            "DiscreteGradientCache length n must be ≤ $(typemax(Int)), got $(repr(n))"))
        n_int = Int(n)
        _validate_dg_cache_rule(dg, n_int)
        return new{ST}(zeros(ST, n_int), zeros(ST, n_int), zeros(ST, n_int))
    end
end

_validate_dg_cache_rule(::AbstractDiscreteGradient, ::Int) = nothing

function DiscreteGradientCache(dg::AbstractDiscreteGradient, z₀::AbstractVector)
    Base.require_one_based_indexing(z₀)
    (eltype(z₀) <: Real && isconcretetype(eltype(z₀))) || throw(ArgumentError(
        "DiscreteGradientCache state vector z₀ must have a concrete Real element type, got $(eltype(z₀))"))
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
    ST = _dg_state_type(z₀, z₁)
    OT = eltype(∇̄)
    (OT <: Real && isconcretetype(OT)) || throw(ArgumentError(
        "discrete_gradient!: output buffer ∇̄ must have a concrete Real element type, got $(OT)"))
    promote_type(OT, ST) === OT || throw(ArgumentError(
        "discrete_gradient!: output buffer element type $(OT) cannot hold $(ST) without narrowing"))
    return n, ST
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

function _dg_fd_gradient!(g::AbstractVector, H::F, z::AbstractVector) where {F}
    isempty(z) && return g
    ForwardDiff.gradient!(g, H, z)
    return g
end

function _discrete_gradient_fd!(∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector,
        H, dg::AbstractDiscreteGradient; H0 = nothing, cache = nothing)
    ∇H_fd!(g, z) = _dg_fd_gradient!(g, H, z)
    return discrete_gradient!(∇̄, z₀, z₁, H, ∇H_fd!, dg; H0 = H0, cache = cache)
end
