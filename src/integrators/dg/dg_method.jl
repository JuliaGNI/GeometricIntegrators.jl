@doc raw"""
    DGMethod <: HODEMethod

Abstract supertype for discrete-gradient integration methods on canonical Hamiltonian
(`HODEProblem`), non-canonical Poisson (`PoissonODEProblem`), and metriplectic
(`MetriplecticODEProblem`) ordinary differential equations.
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

Energy-preserving discrete-gradient integrator for canonical Hamiltonian (`HODEProblem`),
non-canonical Poisson (`PoissonODEProblem`), and metriplectic (`MetriplecticODEProblem`)
ordinary differential equations.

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
\tilde{t}_n = t_n + \frac{h}{2} .
```
where ``\bar{\nabla} H`` is evaluated by `dg` via `discrete_gradient!`. Whenever
``\bar{\nabla} H`` obeys the discrete chain rule
``\bar{\nabla} H(z_0, z_1) \cdot (z_1 - z_0) = H(z_1) - H(z_0)``, autonomous canonical
Hamiltonians are conserved to nonlinear-solver tolerance on every step, and non-autonomous
Hamiltonians satisfy ``H(\tilde{t}_n, z_1) = H(\tilde{t}_n, z_0)`` (both up to quadrature
error for [`MeanValueGradient`](@ref) unless the quadrature integrates the segment gradient
exactly).

For a Poisson system ``\dot{z} = P(t, z) \nabla H(t, z)`` (`PoissonODEProblem`), one step
solves
```math
x = P(\tilde{t}_n, \bar{z}) \, \bar{\nabla} H(\tilde{t}_n; z_0, z_1) ,
\qquad
\bar{z} = \frac{z_0 + z_1}{2} ,
```
conserving ``H`` to solver tolerance even when the skew-symmetric bracket ``P`` is
state-dependent. For a metriplectic system (`MetriplecticODEProblem`) in the Morrison sign
convention ``\dot{z} = P(t, z) \nabla H(t, z) + G(t, z) \nabla S(t, z)`` (or the purely
dissipative form ``\dot{z} = G(t, z) \nabla S(t, z)`` when `haspoisson(prob) == false`), one
step solves
```math
x = P(\tilde{t}_n, \bar{z}) \, \bar{\nabla} H(\tilde{t}_n; z_0, z_1)
  + G(\tilde{t}_n, \bar{z}) \, \bar{\nabla} S(\tilde{t}_n; z_0, z_1) ,
```
conserving ``H`` under degeneracy ``G \bar{\nabla} H = 0`` and ensuring discrete entropy
production ``S(z_1) - S(z_0) \ge 0`` (up to solver tolerance) for symmetric positive
semidefinite ``G`` when ``P \bar{\nabla} S = 0``. Because discrete degeneracy
``G(\tilde{t}_n, \bar{z}) \bar{\nabla} H = 0`` depends on both the problem and the
discrete-gradient rule, `isenergypreserving(method, prob)` returns `missing` on coupled
`MetriplecticODEProblem`s and `false` on purely dissipative ones (`!hashamiltonian(prob)`).

Both gradient-supplied (`∇H`, `∇S`) and gradient-free (`∇H === nothing`, `∇S === nothing`)
problems are supported, as well as problems without an initial-guess vector field
(`!hasinitialguess(prob)`). On `PoissonODEProblem` and `MetriplecticODEProblem`,
`initsolver` wires an analytic step Jacobian automatically for [`GonzalezGradient`](@ref)
and [`MeanValueGradient`](@ref) whenever all active gradient, Hessian, and directional
bracket hooks (or constant-bracket/constant-metric traits) are available, falling back to
`ForwardDiff` otherwise.

Any `AbstractDiscreteGradient` rule is accepted, including
[`GonzalezGradient`](@ref), [`MeanValueGradient`](@ref) (aliased as [`AVFGradient`](@ref)),
and [`ItohAbeGradient`](@ref). The method is symmetric (`issymmetric(method) == true`)
whenever `dg` is symmetric. For `MeanValueGradient`, `order(method)` is
`min(2, QuadratureRules.order(quadrature(dg)))`; for other rules, it is 2 when `dg`
is symmetric and 1 otherwise.

Default solver options (`default_options`) keep strict residual-only stopping
(`f_reltol = 0`, `min_iterations = 1`) with base tolerance
`base_tol = max(8, n) * eps(T)` (where `n` is the nonlinear solver dimension and `T` is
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
end

DiscreteGradientMethod() = DiscreteGradientMethod(GonzalezGradient())

discrete_gradient(method::DiscreteGradientMethod) = method.dg

GeometricBase.order(::Type{<:DiscreteGradientMethod}) = "1-2"

function GeometricBase.order(method::DiscreteGradientMethod)
    if method.dg isa MeanValueGradient
        return min(2, QuadratureRules.order(quadrature(method.dg)))
    end
    return issymmetric(method) ? 2 : 1
end

isexplicit(::Union{DGMethod, Type{<:DGMethod}}) = false
isimplicit(::Union{DGMethod, Type{<:DGMethod}}) = true
issymmetric(::Type{<:DiscreteGradientMethod}) = missing
issymmetric(method::DiscreteGradientMethod) = _dg_issymmetric(method.dg)
issymplectic(::Union{DGMethod, Type{<:DGMethod}}) = false
isenergypreserving(::Union{DGMethod, Type{<:DGMethod}}) = true
ispoissonmethod(::Union{DGMethod, Type{<:DGMethod}}) = true
ismetriplecticmethod(::Union{DGMethod, Type{<:DGMethod}}) = true

function isenergypreserving(
        ::Union{DGMethod, Type{<:DGMethod}}, ::Union{HODEProblem, PoissonODEProblem})
    return true
end
function isenergypreserving(
        ::Union{DGMethod, Type{<:DGMethod}}, problem::MetriplecticODEProblem)
    return hashamiltonian(problem) ? missing : false
end

default_solver(::DGMethod) = GeometricSolvers.Newton()
default_iguess(::DGMethod) = HermiteExtrapolation()

Base.:(==)(m1::DiscreteGradientMethod, m2::DiscreteGradientMethod) = m1.dg == m2.dg
Base.isequal(m1::DiscreteGradientMethod, m2::DiscreteGradientMethod) = isequal(m1.dg, m2.dg)

function Base.hash(m::DiscreteGradientMethod, h::UInt)
    hash(m.dg, hash(:DiscreteGradientMethod, h))
end
