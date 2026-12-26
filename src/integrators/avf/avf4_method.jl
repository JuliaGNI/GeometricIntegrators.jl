# Private sentinel for an omitted `α` keyword so explicit `α = nothing` is refused.
struct _DefaultAVF4Alpha end
const _DEFAULT_AVF4_ALPHA = _DefaultAVF4Alpha()

@doc raw"""
    AVF4(quad::QuadratureRule = GaussLegendreQuadrature(3);
         α = -one(eltype(quad)) / 12, evalpoint = :midpoint)
    AVF4(s::Integer, T = Float64; α = -one(T) / 12, evalpoint = :midpoint)

Higher-order Jacobian-product averaged vector field integrator of Quispel & McLaren (2008).

For an ordinary differential equation ``\dot{z} = f(t, z)`` on ``[t_n, t_n + h]``, the
method applies the fourth-order AVF correction to the augmented autonomous system
``(t, z) \mapsto (1, f(t, z))`` and solves for the increment ``X`` satisfying
```math
X = \bar{f} + \alpha \, w_2 ,
\qquad
z_{n+1} = z_n + h X ,
```
where ``\bar{f} = \sum_{i=1}^{s} b_i \, f(t_n + c_i h, z_n + c_i h X)`` is the
quadrature-averaged vector field and
```math
w_1 = h \big( \partial_t f(\hat{t}, \hat{z}) + J_z(\hat{t}, \hat{z}) \bar{f} \big) ,
\qquad
w_2 = h J_z(\hat{t}, \hat{z}) w_1
```
are evaluated by directional automatic differentiation at the midpoint
``(\hat{t}, \hat{z}) = (t_n + h/2, z_n + h X / 2)`` when `evalpoint === :midpoint`
(symmetric, order 4 for ``\alpha = -1/12``) or at the initial point
``(\hat{t}, \hat{z}) = (t_n, z_n)`` when `evalpoint === :initial`
(non-symmetric, order 3 for ``\alpha = -1/12``). Any other finite ``\alpha`` yields a
second-order energy-preserving method.

Achieving order 4 (`evalpoint === :midpoint`) or order 3 (`evalpoint === :initial`)
requires a quadrature rule of order at least 4 or 3 on ``[0, 1]``; `order(method)` is
capped by `QuadratureRules.order(quad)`, and `isenergypreserving` assumes a quadrature
rule that integrates the averaged vector field accurately. `issymmetric(method)` returns
`true` when `evalpoint === :midpoint` and `quad` is symmetric about ``1/2``, and `false`
otherwise (the type-level trait `issymmetric(AVF4)` returns `true`).

For a Hamiltonian system ``\dot{z} = S \nabla H(z)`` with a **constant** skew-symmetric
structure matrix ``S``, the operator ``S \nabla^2 H(\hat{z}) S \nabla^2 H(\hat{z}) S`` is
skew-symmetric, so ``H`` is conserved to quadrature and solver tolerance for any finite
``\alpha`` and either `evalpoint`. On systems with a state-dependent Poisson structure
``S(z)`` it does not conserve ``H`` in general.

### Reference

G. R. W. Quispel and D. I. McLaren.
A new class of energy-preserving numerical integration methods.
Journal of Physics A: Mathematical and Theoretical 41(4), 045206, 2008.
doi: [10.1088/1751-8113/41/4/045206](https://doi.org/10.1088/1751-8113/41/4/045206).
"""
struct AVF4{QT <: QuadratureRule, T <: AbstractFloat} <: AVFMethod
    quadrature::QT
    α::T
    evalpoint::Symbol

    function AVF4(quad::QuadratureRule;
            α = _DEFAULT_AVF4_ALPHA,
            evalpoint = :midpoint)
        q = _validate_avf_quadrature(quad)
        T = eltype(q)
        α_val = α === _DEFAULT_AVF4_ALPHA ? -one(T) / 12 : α
        α_val isa Real && !(α_val isa Bool) && isfinite(α_val) || throw(ArgumentError(
            "α must be a finite real number, got $(repr(α_val))"))
        α_T = convert(T, α_val)
        isfinite(α_T) || throw(ArgumentError(
            "α = $(repr(α_val)) is not finite in $(T)"))
        iszero(α_T) == iszero(α_val) || throw(ArgumentError(
            "α = $(repr(α_val)) underflows to zero in $(T)"))
        α_T = iszero(α_T) ? zero(T) : α_T
        evalpoint === :midpoint || evalpoint === :initial ||
            throw(ArgumentError(
                "evalpoint must be :midpoint or :initial, got $(repr(evalpoint))"))
        new{typeof(q), T}(q, α_T, evalpoint)
    end
end

function AVF4(; α = _DEFAULT_AVF4_ALPHA, evalpoint = :midpoint)
    AVF4(GaussLegendreQuadrature(3); α = α, evalpoint = evalpoint)
end

function AVF4(s::Integer, ::Type{T} = Float64;
        α = _DEFAULT_AVF4_ALPHA,
        evalpoint = :midpoint) where {T}
    s_int = _validate_avf_stages(s)
    _validate_avf_float_type(T)
    return AVF4(GaussLegendreQuadrature(T, s_int); α = α, evalpoint = evalpoint)
end

GeometricBase.order(::Type{<:AVF4}) = 4

function GeometricBase.order(method::AVF4{QT, T}) where {QT, T}
    base = if method.α == -one(T) / 12
        method.evalpoint === :midpoint ? 4 : 3
    else
        2
    end
    return min(base, QuadratureRules.order(method.quadrature))
end

issymmetric(::Type{<:AVF4}) = true
function issymmetric(method::AVF4)
    method.evalpoint === :midpoint && _is_symmetric_quadrature(method.quadrature)
end

function Base.:(==)(m1::AVF4, m2::AVF4)
    m1.quadrature == m2.quadrature && m1.α == m2.α && m1.evalpoint === m2.evalpoint
end

function Base.hash(m::AVF4, h::UInt)
    hash(m.evalpoint, hash(m.α, hash(m.quadrature, hash(:AVF4, h))))
end
