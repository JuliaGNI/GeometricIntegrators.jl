@doc raw"""
    DGMethod <: HODEMethod

Abstract supertype for discrete-gradient integration methods on canonical Hamiltonian
ordinary differential equations (`HODEProblem`).
"""
abstract type DGMethod <: HODEMethod end

_dg_issymmetric(dg::GonzalezGradient) = issymmetric(dg)
_dg_issymmetric(dg::MeanValueGradient) = issymmetric(dg)
_dg_issymmetric(dg::ItohAbeGradient) = issymmetric(dg)

function _dg_issymmetric(dg::AbstractDiscreteGradient)
    return applicable(issymmetric, dg) ? (issymmetric(dg) === true) : false
end

@doc raw"""
    DiscreteGradientMethod(dg::AbstractDiscreteGradient = GonzalezGradient())

Energy-preserving discrete-gradient integrator for canonical Hamiltonian ordinary
differential equations (`HODEProblem`).

For a canonical Hamiltonian system
```math
\dot{q} = v(t, q, p) = \frac{\partial H}{\partial p}(t, q, p) ,
\qquad
\dot{p} = f(t, q, p) = -\frac{\partial H}{\partial q}(t, q, p) ,
```
with state ``z = (q, p)``, one step from ``t_n`` to ``t_{n+1} = t_n + h`` solves for the
average-velocity increment ``x = (X_q, X_p)`` with ``z_1 = z_0 + h x`` satisfying
```math
X_q = \bar{\nabla}_p H(\tilde{t}_n; z_0, z_1) ,
\qquad
X_p = -\bar{\nabla}_q H(\tilde{t}_n; z_0, z_1) ,
\qquad
\tilde{t}_n = t_n + \frac{h}{2} ,
```
where ``\bar{\nabla} H`` is evaluated by `dg` via `discrete_gradient!`. Whenever
``\bar{\nabla} H`` obeys the discrete chain rule
``\bar{\nabla} H(z_0, z_1) \cdot (z_1 - z_0) = H(z_1) - H(z_0)``, autonomous canonical
Hamiltonians are conserved to nonlinear-solver tolerance on every step (up to quadrature
error for [`MeanValueGradient`](@ref) on non-polynomial Hamiltonians), and non-autonomous
Hamiltonians satisfy ``H(\tilde{t}_n, z_1) = H(\tilde{t}_n, z_0)``.

Any `AbstractDiscreteGradient` rule is accepted, including
[`GonzalezGradient`](@ref), [`MeanValueGradient`](@ref) (aliased as [`AVFGradient`](@ref)),
and [`ItohAbeGradient`](@ref). The method is symmetric (`issymmetric(method) == true`)
whenever `dg` is symmetric, and achieves order 2 for symmetric rules (capped by the
quadrature order for `MeanValueGradient`) and order 1 otherwise.

Default solver options (`default_options`) keep strict residual-only stopping
(`f_reltol = 0`, `min_iterations = 1`) with base tolerance
`base_tol = max(8, 2D) * eps(T)` (where `2D` is the phase-space dimension and `T` is
the problem element type). For every non-`MeanValueGradient` rule (including
[`GonzalezGradient`](@ref), [`ItohAbeGradient`](@ref), and custom rules), `f_abstol`
is scaled to `base_tol / min(1, |h|)` whenever `|h| >= base_tol` (and kept at
`base_tol` otherwise) to match the ``O(\varepsilon / |h|)`` residual round-off floor
of ``(H(z_1) - H(z_0)) / h``. For [`ItohAbeGradient`](@ref), an individual coordinate
increment ``\Delta_i = z_{1,i} - z_{0,i}`` can become much smaller than ``h`` near a
coordinate turning point, raising the irreducible divided-difference residual floor to
``O(\varepsilon |H| / |\Delta_i|)``; isolated steps at turning points may therefore
terminate with `ReturnCode.MaxIters` while still conserving ``H`` to machine precision.
"""
struct DiscreteGradientMethod{DGT <: AbstractDiscreteGradient} <: DGMethod
    dg::DGT

    function DiscreteGradientMethod(dg::DGT) where {DGT <: AbstractDiscreteGradient}
        new{DGT}(dg)
    end
end

DiscreteGradientMethod() = DiscreteGradientMethod(GonzalezGradient())

discrete_gradient(method::DiscreteGradientMethod) = method.dg

GeometricBase.order(::Type{<:DiscreteGradientMethod}) = "1-2"

function GeometricBase.order(method::DiscreteGradientMethod)
    issymmetric(method) || return 1
    if method.dg isa MeanValueGradient
        return min(2, QuadratureRules.order(quadrature(method.dg)))
    end
    return 2
end

isexplicit(::Union{DGMethod, Type{<:DGMethod}}) = false
isimplicit(::Union{DGMethod, Type{<:DGMethod}}) = true
issymmetric(::Type{<:DiscreteGradientMethod}) = missing
issymmetric(method::DiscreteGradientMethod) = _dg_issymmetric(method.dg)
issymplectic(::Union{DGMethod, Type{<:DGMethod}}) = false
isenergypreserving(::Union{DGMethod, Type{<:DGMethod}}) = true

default_solver(::DGMethod) = GeometricSolvers.Newton()
default_iguess(::DGMethod) = HermiteExtrapolation()

Base.:(==)(m1::DiscreteGradientMethod, m2::DiscreteGradientMethod) = m1.dg == m2.dg
Base.isequal(m1::DiscreteGradientMethod, m2::DiscreteGradientMethod) = isequal(m1.dg, m2.dg)

function Base.hash(m::DiscreteGradientMethod, h::UInt)
    hash(m.dg, hash(:DiscreteGradientMethod, h))
end
