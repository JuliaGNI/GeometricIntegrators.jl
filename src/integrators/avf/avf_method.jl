@doc raw"""
    AVFMethod <: ODEMethod

Abstract supertype for averaged vector field (AVF) integration methods.

Subtypes solve ordinary differential equations (`ODEProblem`, `SubstepProblem` inside
`Composition`, and `PoissonODEProblem` with `hasvectorfield(prob) == true`) and
partitioned / Hamiltonian ordinary differential equations (`PODEProblem`, `HODEProblem`)
by approximating the averaged vector field over each step with a quadrature rule on
``[0, 1]``. Constrained problems (`DAEProblem`, `PDAEProblem`, `HDAEProblem`),
vector-field-free `PoissonODEProblem`s, and `MetriplecticODEProblem`s are refused.
"""
abstract type AVFMethod <: ODEMethod end

# Local unconstrained problem unions built from exported GeometricEquations types,
# leaving constrained DAE/PDAE/HDAE and MetriplecticODE problems to fall through to `NoCache`.
const AVFProblemODE{DT, TT} = Union{
    ODEProblem{DT, TT}, SubstepProblem{<:Any, DT, TT}, PoissonODEProblem{DT, TT}}
const AVFProblemPODE{DT, TT} = Union{PODEProblem{DT, TT}, HODEProblem{DT, TT}}

function _require_avf_vectorfield(method::AVFMethod, problem::PoissonODEProblem)
    hasvectorfield(problem) || throw(ArgumentError(
        "$(nameof(typeof(method))) requires a vector field (hasvectorfield(problem) == true) " *
        "on PoissonODE; supply `v` or `∇H`, or use DiscreteGradientMethod"))
    return nothing
end

function initmethod(method::AVFMethod, problem::PoissonODEProblem)
    _require_avf_vectorfield(method, problem)
    return method
end

function _validate_avf_float_type(::Type{T}) where {T}
    isconcretetype(T) && T <: AbstractFloat || throw(ArgumentError(
        "element type T must be a concrete AbstractFloat, got $(T)"))
    return T
end

function _validate_avf_stages(s::Integer)
    !(s isa Bool) && s >= 1 || throw(ArgumentError(
        "number of quadrature nodes s must be an integer ≥ 1, got $(repr(s))"))
    s <= typemax(Int) || throw(ArgumentError(
        "number of quadrature nodes s must be ≤ $(typemax(Int)), got $(repr(s))"))
    return Int(s)
end

function _validate_avf_quadrature(quad::QuadratureRule{T, N}) where {T, N}
    _validate_avf_float_type(T)
    cs = QuadratureRules.nodes(quad)
    bs = QuadratureRules.weights(quad)
    N >= 1 && length(cs) == N && length(bs) == N || throw(ArgumentError(
        "quadrature rule must have at least 1 node and matching node/weight counts, " *
        "got N=$(N), $(length(cs)) nodes, $(length(bs)) weights"))
    qorder = QuadratureRules.order(quad)
    qorder >= 1 || throw(ArgumentError(
        "quadrature order must be ≥ 1, got $(qorder)"))
    all(isfinite, cs) || throw(ArgumentError(
        "quadrature nodes must be finite"))
    all(c -> zero(T) <= c <= one(T), cs) || throw(ArgumentError(
        "quadrature nodes must lie in [0, 1], got extrema $(extrema(cs))"))
    all(isfinite, bs) || throw(ArgumentError(
        "quadrature weights must be finite"))
    wsum = sum(bs)
    abs(wsum - one(T)) <= sqrt(eps(T)) || throw(ArgumentError(
        "quadrature weights must sum to 1 (within $(sqrt(eps(T)))), got $(wsum)"))
    cs_norm = map(c -> iszero(c) ? zero(T) : c, cs)
    bs_norm = map(b -> iszero(b) ? zero(T) : b, bs)
    return QuadratureRule{T, N}(qorder, cs_norm, bs_norm)
end

function _is_symmetric_quadrature(quad::QuadratureRule{T}) where {T <: AbstractFloat}
    cs = QuadratureRules.nodes(quad)
    bs = QuadratureRules.weights(quad)
    tol = 8 * eps(T)
    for i in eachindex(cs, bs)
        c = cs[i]
        c_mirror = one(T) - c
        w_here = zero(T)
        w_mirror = zero(T)
        for j in eachindex(cs, bs)
            if abs(cs[j] - c) <= tol
                w_here += bs[j]
            end
            if abs(cs[j] - c_mirror) <= tol
                w_mirror += bs[j]
            end
        end
        if abs(w_here - w_mirror) > tol * max(one(T), abs(w_here), abs(w_mirror))
            return false
        end
    end
    return true
end

@doc raw"""
    AverageVectorField(quad::QuadratureRule = GaussLegendreQuadrature(2))
    AverageVectorField(s::Integer, T = Float64)

Second-order averaged vector field (AVF) integrator for ordinary and partitioned
differential equations.

For an ordinary differential equation ``\dot{z} = f(t, z)`` on ``[t_n, t_n + h]``, the
method solves for the average-field increment ``X`` satisfying
```math
X = \sum_{i=1}^{s} b_i \, f \big( t_n + c_i h ,\, z_n + c_i h X \big) ,
\qquad
z_{n+1} = z_n + h X ,
```
where ``(c_i, b_i)`` are the nodes and weights of `quad` on ``[0, 1]``.

For a Hamiltonian system ``\dot{z} = S \nabla H(z)`` with a **constant** skew-symmetric
structure matrix ``S`` (including `PoissonODEProblem` with `isconstantbracket(prob) == true`),
the method conserves ``H`` up to quadrature error (and to nonlinear-solver tolerance whenever
`quad` integrates ``\nabla H`` along the segment exactly). On `PoissonODEProblem` with a
state-dependent Poisson structure (`isconstantbracket(prob) == false`), it does not conserve
``H`` in general, and `isenergypreserving(method, prob)` returns `isconstantbracket(prob)`.
When `functions(prob).jacobian !== nothing` on a `PoissonODEProblem`, `initsolver` wires
the analytic step Jacobian ``\sum_i b_i c_i h J_v(t_i, q_i) - I`` automatically, falling
back to `ForwardDiff` otherwise. With the one-point `MidpointQuadrature()` it reduces to
`ImplicitMidpoint`.

`issymmetric(method)` checks whether `quad` is symmetric about ``1/2`` (the type-level
trait `issymmetric(AverageVectorField)` returns `true`), `isenergypreserving` assumes a
quadrature rule on ``[0, 1]`` of order at least 2, and `order(method)` is capped by
`QuadratureRules.order(quad)`.

### Reference

G. R. W. Quispel and D. I. McLaren.
A new class of energy-preserving numerical integration methods.
Journal of Physics A: Mathematical and Theoretical 41(4), 045206, 2008.
doi: [10.1088/1751-8113/41/4/045206](https://doi.org/10.1088/1751-8113/41/4/045206).
"""
struct AverageVectorField{QT <: QuadratureRule} <: AVFMethod
    quadrature::QT

    function AverageVectorField(quad::QuadratureRule)
        q = _validate_avf_quadrature(quad)
        new{typeof(q)}(q)
    end
end

AverageVectorField() = AverageVectorField(GaussLegendreQuadrature(2))

function AverageVectorField(s::Integer, ::Type{T} = Float64) where {T}
    s_int = _validate_avf_stages(s)
    _validate_avf_float_type(T)
    return AverageVectorField(GaussLegendreQuadrature(T, s_int))
end

quadrature(method::AVFMethod) = method.quadrature
nnodes(method::AVFMethod) = QuadratureRules.nnodes(method.quadrature)

GeometricBase.order(::Type{<:AverageVectorField}) = 2
function GeometricBase.order(method::AverageVectorField)
    min(2, QuadratureRules.order(method.quadrature))
end

isexplicit(::Union{AVFMethod, Type{<:AVFMethod}}) = false
isimplicit(::Union{AVFMethod, Type{<:AVFMethod}}) = true
issymmetric(::Type{<:AverageVectorField}) = true
issymmetric(method::AverageVectorField) = _is_symmetric_quadrature(method.quadrature)
issymplectic(::Union{AVFMethod, Type{<:AVFMethod}}) = false
isenergypreserving(::Union{AVFMethod, Type{<:AVFMethod}}) = true

ispodemethod(::Union{AVFMethod, Type{<:AVFMethod}}) = true
ishodemethod(::Union{AVFMethod, Type{<:AVFMethod}}) = true
ispoissonmethod(::Union{AVFMethod, Type{<:AVFMethod}}) = true
ismetriplecticmethod(::Union{AVFMethod, Type{<:AVFMethod}}) = false

function isenergypreserving(
        ::Union{AVFMethod, Type{<:AVFMethod}}, problem::PoissonODEProblem)
    return isconstantbracket(problem)
end

default_solver(::AVFMethod) = GeometricSolvers.Newton()
default_iguess(::AVFMethod) = HermiteExtrapolation()

function Base.:(==)(m1::AverageVectorField, m2::AverageVectorField)
    m1.quadrature == m2.quadrature
end

function Base.hash(m::AverageVectorField, h::UInt)
    hash(m.quadrature, hash(:AverageVectorField, h))
end
