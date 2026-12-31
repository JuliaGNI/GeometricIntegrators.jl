@doc raw"""
Tao's explicit method for nonseparable Hamiltonians in an extended phase space.

The method integrates a copy ``(\tilde{q}, \tilde{p})`` of the state ``(q, p)`` alongside it, from
``(\tilde{q}, \tilde{p}) = (q, p)`` at the initial time, with the extended Hamiltonian
```math
\bar{H} (q, p, \tilde{q}, \tilde{p}) = H_A + H_B + \omega H_C , \qquad
H_A = H(q, \tilde{p}) , \quad
H_B = H(\tilde{q}, p) , \quad
H_C = \tfrac{1}{2} \vert q - \tilde{q} \vert^2 + \tfrac{1}{2} \vert p - \tilde{p} \vert^2 .
```
Each of the three pieces has an explicit exact flow. The flow of ``H_A`` keeps ``q`` and ``\tilde{p}``
fixed and moves ``p`` and ``\tilde{q}`` by ``t \, f(q, \tilde{p})`` and ``t \, v(q, \tilde{p})``, the flow
of ``H_B`` keeps ``\tilde{q}`` and ``p`` fixed and moves ``q`` and ``\tilde{p}`` by ``t \, v(\tilde{q}, p)``
and ``t \, f(\tilde{q}, p)``, and the flow of ``\omega H_C`` rotates ``(q - \tilde{q}, p - \tilde{p})`` by
the angle ``2 \omega t`` and keeps ``q + \tilde{q}`` and ``p + \tilde{p}`` fixed. The binding term
``\omega H_C`` keeps the two copies close.

The three flows are composed by a splitting method, by default [`Strang`](@ref), which gives
Tao's second order method
```math
\phi_{\tau} = \phi^{A}_{\tau/2} \circ \phi^{B}_{\tau/2} \circ \phi^{\omega C}_{\tau} \circ \phi^{B}_{\tau/2} \circ \phi^{A}_{\tau/2} ,
```
while [`TripleJump`](@ref) gives Tao's fourth order method.
The extended state is cloned once, at the first step of a run, and carried from step to step;
the solution holds the first copy ``(q, p)``.

The composition is symplectic in the extended phase space, but not as a map of ``(q, p)``.
The coupling ``\omega`` must be large enough to bind the copies, but not so large that it
dominates the error, which Tao bounds for integrable systems by
``\mathcal{O} (T \tau^{l} \omega)`` up to the time ``T`` for a method of order ``l``.
For a Hamiltonian that is a finite sum of ridge functions, `RidgeSplitting` of NonlinearIntegrators.jl is explicit
and symplectic in ``(q, p)`` without an extended phase space.

The method uses the vector fields `v` and `f` of a [`HODEProblem`](@extref GeometricEquations.HODEProblem)
and assumes that the Hamiltonian does not depend on time: the vector fields are evaluated at
the time at the beginning of each step.

Constructor:
```julia
Tao(ω, splitting = Strang())
```
where `ω` is the coupling constant and `splitting` a splitting method for any number of pieces,
such as [`LieA`](@ref), [`Strang`](@ref), [`McLachlan4`](@ref) or [`TripleJump`](@ref); `StrangA`
and `StrangB` apply to two pieces only and cannot be used here.

Reference:

    Molei Tao.
    Explicit symplectic approximation of nonseparable Hamiltonians: Algorithm and long time performance.
    Physical Review E, Volume 94, Number 4, 043303, 2016.
    doi: 10.1103/PhysRevE.94.043303.

"""
struct Tao{T, ST <: AbstractSplittingMethod, CT} <: HODEMethod
    ω::T
    splitting::ST
    f::Vector{Int}
    c::Vector{CT}

    function Tao(ω::T, splitting::ST = Strang()) where {
            T <: Real, ST <: AbstractSplittingMethod}
        f, c = coefficients(3, coefficients(splitting))
        new{T, ST, eltype(c)}(ω, splitting, f, c)
    end
end

GeometricBase.order(method::Tao) = order(method.splitting)

isexplicit(::Union{Tao, Type{<:Tao}}) = true
isimplicit(::Union{Tao, Type{<:Tao}}) = false
issymplectic(::Union{Tao, Type{<:Tao}}) = false

@doc raw"""
Pihajoki's explicit method for nonseparable Hamiltonians in an extended phase space.

The method integrates a copy ``(\tilde{q}, \tilde{p})`` of the state ``(q, p)`` alongside it, from
``(\tilde{q}, \tilde{p}) = (q, p)`` at the initial time, with the extended Hamiltonian ``H_A + H_B``,
where ``H_A = H(q, \tilde{p})`` and ``H_B = H(\tilde{q}, p)``. The flow of ``H_A`` keeps ``q`` and
``\tilde{p}`` fixed and moves ``p`` and ``\tilde{q}`` by ``t \, f(q, \tilde{p})`` and ``t \, v(q, \tilde{p})``,
and the flow of ``H_B`` keeps ``\tilde{q}`` and ``p`` fixed and moves ``q`` and ``\tilde{p}`` by
``t \, v(\tilde{q}, p)`` and ``t \, f(\tilde{q}, p)``.
To keep the copies together, a mixing map ``M`` that exchanges the momenta,
``p \leftrightarrow \tilde{p}``, is applied after each leapfrog step,
```math
\phi_{\tau} = M \circ \phi^{B}_{\tau/2} \circ \phi^{A}_{\tau} \circ \phi^{B}_{\tau/2} .
```
This is Pihajoki's mixed leapfrog (Section 3.1, Equation (29)) with the identity as the first
mixing map and the exchange of momenta as the second.
The extended state is cloned once, at the first step of a run, and carried from step to step;
the solution holds its projection ``(q, \tilde{p})``.
The method is explicit and of order two, which the convergence tests measure. For these mixing
maps the second order coefficients of Pihajoki's expansion of the energy error (Section 3.2)
vanish. The exchange of momenta as both mixing maps, which Pihajoki prefers in his experiments
(Section 5.1), leaves them nonzero for the projection ``(q, \tilde{p})`` and gives a method of
order one.
The exchange of momenta pulls the symplectic form ``dq \wedge dp + d\tilde{q} \wedge d\tilde{p}`` back to
``dq \wedge d\tilde{p} + d\tilde{q} \wedge dp``, so the method is not symplectic in the extended phase
space. As a map of ``(q, p)`` its symplecticity defect is small, of order ``\tau^{3}``, but not zero.
The exchange follows the symmetric leapfrog on one side only, so the step is not symmetric, and
its triple jump has order three, not four.
For a Hamiltonian that is a finite sum of ridge functions, `RidgeSplitting` of NonlinearIntegrators.jl is explicit
and symplectic in ``(q, p)`` without an extended phase space.

The method uses the vector fields `v` and `f` of a [`HODEProblem`](@extref GeometricEquations.HODEProblem)
and assumes that the Hamiltonian does not depend on time: the vector fields are evaluated at
the time at the beginning of each step.

Constructor:
```julia
Pihajoki()
```

Reference:

    Pauli Pihajoki.
    Explicit methods in extended phase space for inseparable Hamiltonian problems.
    Celestial Mechanics and Dynamical Astronomy, Volume 121, Pages 211-231, 2015.
    doi: 10.1007/s10569-014-9597-9.

"""
struct Pihajoki <: HODEMethod end

GeometricBase.order(::Union{Pihajoki, Type{Pihajoki}}) = 2

isexplicit(::Union{Pihajoki, Type{Pihajoki}}) = true
isimplicit(::Union{Pihajoki, Type{Pihajoki}}) = false
issymmetric(::Union{Pihajoki, Type{Pihajoki}}) = false
issymplectic(::Union{Pihajoki, Type{Pihajoki}}) = false

const ExtendedPhaseSpaceMethod = Union{Tao, Pihajoki}

@doc raw"""
Cache of the extended phase-space methods [`Tao`](@ref) and [`Pihajoki`](@ref).

It holds the extended state ``(q, p, \tilde{q}, \tilde{p})``, which is carried from step to step,
and the vector fields ``v`` and ``f``. `cloned` is `false` until the first step of a run copies
the solution into the extended state; `reset!` sets it to `false`.
"""
mutable struct ExtendedPhaseSpaceCache{DT, AT <: AbstractArray{DT}} <:
               PODEIntegratorCache{DT}
    q::AT
    p::AT
    q̃::AT
    p̃::AT
    v::AT
    f::AT
    cloned::Bool

    function ExtendedPhaseSpaceCache{DT}(ics) where {DT}
        q = zeros(DT, axes(ics.q))
        new{DT, typeof(q)}(q, zero(q), zero(q), zero(q), zero(q), zero(q), false)
    end
end

function Cache{ST}(problem::HODEProblem, method::ExtendedPhaseSpaceMethod) where {ST}
    ExtendedPhaseSpaceCache{ST}(initial_conditions(problem))
end

@inline function CacheType(ST, problem::HODEProblem, ::ExtendedPhaseSpaceMethod)
    ExtendedPhaseSpaceCache{ST, Array{ST, ndims(initial_conditions(problem).q)}}
end

function reset!(cache::ExtendedPhaseSpaceCache)
    cache.cloned = false
    nothing
end

# copy the state into both halves of the extended state at the first step of a run
function clone!(cache::ExtendedPhaseSpaceCache, sol)
    if !cache.cloned
        cache.q .= sol.q
        cache.p .= sol.p
        cache.q̃ .= sol.q
        cache.p̃ .= sol.p
        cache.cloned = true
    end
    nothing
end

# exact flow of H_A = H(q, p̃) over the time δ
function flow_A!(cache::ExtendedPhaseSpaceCache, equs, t, δ, params)
    equs.v(cache.v, t, cache.q, cache.p̃, params)
    equs.f(cache.f, t, cache.q, cache.p̃, params)
    cache.p .+= δ .* cache.f
    cache.q̃ .+= δ .* cache.v
    nothing
end

# exact flow of H_B = H(q̃, p) over the time δ
function flow_B!(cache::ExtendedPhaseSpaceCache, equs, t, δ, params)
    equs.v(cache.v, t, cache.q̃, cache.p, params)
    equs.f(cache.f, t, cache.q̃, cache.p, params)
    cache.q .+= δ .* cache.v
    cache.p̃ .+= δ .* cache.f
    nothing
end

# exact flow of ω H_C over the time δ: rotation of (q - q̃, p - p̃) by the angle 2ωδ
function flow_C!(cache::ExtendedPhaseSpaceCache, ω, δ)
    s, c = sincos(2ω * δ)
    for i in eachindex(cache.q, cache.p, cache.q̃, cache.p̃)
        q̄ = (cache.q[i] + cache.q̃[i]) / 2
        p̄ = (cache.p[i] + cache.p̃[i]) / 2
        u = (cache.q[i] - cache.q̃[i]) / 2
        w = (cache.p[i] - cache.p̃[i]) / 2
        u, w = c * u + s * w, c * w - s * u
        cache.q[i] = q̄ + u
        cache.q̃[i] = q̄ - u
        cache.p[i] = p̄ + w
        cache.p̃[i] = p̄ - w
    end
    nothing
end

function integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:Tao, <:HODEProblem})
    C = cache(int)
    clone!(C, sol)

    # on entry, sol.t holds tₙ₊₁
    h = timestep(int)
    t = sol.t - h
    ω = method(int).ω

    for (f, c) in zip(method(int).f, method(int).c)
        δ = c * h
        if f == 1
            flow_A!(C, equations(int), t, δ, params)
        elseif f == 2
            flow_B!(C, equations(int), t, δ, params)
        else
            flow_C!(C, ω, δ)
        end
    end

    sol.q .= C.q
    sol.p .= C.p
    nothing
end

function swap_momenta!(cache::ExtendedPhaseSpaceCache)
    for i in eachindex(cache.p, cache.p̃)
        cache.p[i], cache.p̃[i] = cache.p̃[i], cache.p[i]
    end
    nothing
end

function integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:Pihajoki, <:HODEProblem})
    C = cache(int)
    clone!(C, sol)

    # on entry, sol.t holds tₙ₊₁
    h = timestep(int)
    t = sol.t - h

    flow_B!(C, equations(int), t, h / 2, params)
    flow_A!(C, equations(int), t, h, params)
    flow_B!(C, equations(int), t, h / 2, params)
    swap_momenta!(C)

    sol.q .= C.q
    sol.p .= C.p̃
    nothing
end
