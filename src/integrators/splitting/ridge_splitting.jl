@doc raw"""
Splitting of a Hamiltonian into ridge functions, composed from their exact flows.

The method applies to a Hamiltonian that is a finite sum of ridge functions,
```math
H (z) = \sum \limits_{i=1}^{N} \phi_{i} (w_{i}^{T} z) , \qquad z = (q, p) \in \mathbb{R}^{2d} ,
```
with directions ``w_{i} = (a_{i}, b_{i}) \in \mathbb{R}^{2d}`` and scalar profiles ``\phi_{i}``,
whether ``H`` is separable or not. As ``w_{i}^{T} J w_{i} = 0`` for the canonical symplectic
matrix ``J``, the quantity ``w_{i}^{T} z`` is constant along the flow of ``\phi_{i} (w_{i}^{T} z)``,
which is therefore the explicit shear
```math
\phi^{i}_{t} (z) = z + t \, \phi_{i}' (w_{i}^{T} z) \, J w_{i} ,
\qquad \text{that is} \qquad
q \mapsto q + t \, \phi_{i}' (w_{i}^{T} z) \, b_{i} , \quad
p \mapsto p - t \, \phi_{i}' (w_{i}^{T} z) \, a_{i} .
```
This shear is the explicit Euler step, which Feng and Wang show to be the exact flow of a
Hamiltonian that is nilpotent of degree two (Theorem 1), as ``\phi (C z)`` is for every ``\phi``
when ``C J C^{T} = 0`` (Theorems 2 and 3); a ridge is the case of one row ``C = w_{i}^{T}``.
The ``N`` exact flows are composed by a splitting method, by default [`Strang`](@ref) of
order two; [`TripleJump`](@ref) gives order four. Each flow is exact, so the method is explicit
and symplectic in ``\mathbb{R}^{2d}``, and its only error is the splitting error of the
composition. Every polynomial Hamiltonian is a finite sum of ridges: the homogeneous part of
degree ``k`` is a linear combination of the powers ``(w_{i}^{T} z)^{k}`` for
``N \geq \binom{2d+k-1}{k}`` generic directions, and for ``d = 1`` a polynomial of degree ``n``
is a sum of at most ``n + 1`` ridges (Feng and Wang, Theorem 5).

The extended phase-space methods [`Tao`](@ref) and [`Pihajoki`](@ref) treat a general
nonseparable Hamiltonian by doubling the phase space; `RidgeSplitting` needs the Hamiltonian as
a finite sum of ridges and stays in ``(q, p)``.

The decomposition is part of the method, and the method does not check it against the
Hamiltonian of the problem: of the [`HODEProblem`](@extref GeometricEquations.HODEProblem) it
uses only the initial condition, the time step and the time span.

Constructor:
```julia
RidgeSplitting(W, dϕ, splitting = Strang())
```
where `W` is the ``2d \times N`` matrix whose columns are the directions ``w_{i}``, `dϕ(i, u)`
returns the derivative ``\phi_{i}' (u)`` of the ``i``-th profile, and `splitting` is a splitting
method for any number of pieces, such as [`LieA`](@ref), [`Strang`](@ref), [`McLachlan4`](@ref) or
[`TripleJump`](@ref); `StrangA` and `StrangB` apply to two pieces only, that is, to exactly two
directions.

Reference:

    Kang Feng and Daoliu Wang.
    Variations on a Theme by Euler.
    Journal of Computational Mathematics, Volume 16, Number 2, Pages 97-106, 1998.
    doi: 10.4208/jcm.v16.n2.p97.

"""
struct RidgeSplitting{WT <: AbstractMatrix, FT, ST <: AbstractSplittingMethod, CT} <:
       HODEMethod
    W::WT
    dϕ::FT
    splitting::ST
    f::Vector{Int}
    c::Vector{CT}

    function RidgeSplitting(W::WT, dϕ::FT,
            splitting::ST = Strang()) where {
            WT <: AbstractMatrix, FT, ST <: AbstractSplittingMethod}
        iseven(size(W, 1)) ||
            throw(ArgumentError("the directions are the columns of W and have an even length 2d, got $(size(W, 1))"))
        size(W, 2) ≥ 1 || throw(ArgumentError("W needs at least one direction"))
        f, c = coefficients(size(W, 2), coefficients(splitting))
        new{WT, FT, ST, eltype(c)}(W, dϕ, splitting, f, c)
    end
end

GeometricBase.order(method::RidgeSplitting) = order(method.splitting)

isexplicit(::Union{RidgeSplitting, Type{<:RidgeSplitting}}) = true
isimplicit(::Union{RidgeSplitting, Type{<:RidgeSplitting}}) = false
issymplectic(::Union{RidgeSplitting, Type{<:RidgeSplitting}}) = true

function initmethod(method::RidgeSplitting, problem::HODEProblem)
    d = length(initial_conditions(problem).q)
    size(method.W, 1) == 2d ||
        throw(DimensionMismatch("the directions have length $(size(method.W, 1)), the phase space has dimension $(2d)"))
    method
end

function integrate_step!(sol, history, params,
        int::GeometricIntegrator{<:RidgeSplitting, <:HODEProblem})
    W = method(int).W
    dϕ = method(int).dϕ
    h = timestep(int)
    d = length(sol.q)

    for (i, c) in zip(method(int).f, method(int).c)
        # the argument w_i ⋅ z of the i-th ridge, constant along its flow
        u = zero(eltype(sol.q))
        for j in 1:d
            u += W[j, i] * sol.q[j] + W[d + j, i] * sol.p[j]
        end

        # the shear z ↦ z + c h ϕ_i'(u) J w_i
        s = c * h * dϕ(i, u)
        for j in 1:d
            sol.q[j] += s * W[d + j, i]
            sol.p[j] -= s * W[j, i]
        end
    end

    nothing
end
