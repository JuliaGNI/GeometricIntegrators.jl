@doc raw"""
Variational Partitioned Runge-Kutta method with Legendre projection, for degenerate
Lagrangian systems of the form
```math
L (q, \dot{q}) = \vartheta (q) \cdot \dot{q} - H (q) .
```

The internal stages of a [`VPRK`](@ref) method,
```math
\begin{aligned}
Q_{n,i} &= q_{n} + h \, Y_{n,i} , &
Y_{n,i} &= \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} , \\
P_{n,i} &= p_{n} + h \, Z_{n,i} , &
Z_{n,i} &= \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} , &
F_{n,i} &= \dfrac{\partial L}{\partial q} (Q_{n,i}, V_{n,i}) ,
\end{aligned}
```
satisfy the constraint ``P_{n,i} = \vartheta (Q_{n,i})`` not stage by stage, but in its first
``s-1`` moments,
```math
\sum \limits_{j=1}^{s} \bar{b}_{j} \, \bar{c}_{j}^{i-1} \, \big( \vartheta (Q_{n,j}) - P_{n,j} \big) = 0 ,
\qquad i = 1, \, ..., \, s-1 ,
```
and the constraint holds at the end of the step in place of the last moment,
```math
\begin{aligned}
p_{n+1} &= \vartheta (q_{n+1}) , &
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} , &
p_{n+1} &= p_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} .
\end{aligned}
```
The unknowns ``Y_{n,i}``, ``Z_{n,i}``, ``V_{n,i}``, ``q_{n+1}`` and ``p_{n+1}`` are the solution
of one nonlinear system of size ``(3s+2) d``.

The constraint at the end of the step has no stage velocity: ``\vartheta`` is evaluated there
with the velocity that the initial guess extrapolates to ``t_{n+1}``. The method is therefore
meant for a ``\vartheta`` that does not depend on the velocity.

A null vector of the tableau, such as that of [`VPRKLobattoIIIAIIIB`](@ref), is ignored.

The method is that of release `v0.11.4` of GeometricIntegrators.

### Constructors

```
VPRKpLegendre(method::VPRKMethod)
VPRKpLegendre(args...; kwargs...) = VPRKpLegendre(VPRK(args...; kwargs...))
```
The second form takes the arguments of [`VPRK`](@ref), of which there is at least one. The time
type of the problem follows the rule of [`VPRK`](@ref): a named method, such as `VPRKGauss(2)`,
builds its tableau in that type, and a `VPRK` that holds a tableau of another element type is an
`ArgumentError`.
"""
struct VPRKpLegendre{MT <: VPRKMethod} <: VIMethod
    method::MT
end

# One positional argument is required, so that the type has no constructor without arguments.
VPRKpLegendre(arg, args...; kwargs...) = VPRKpLegendre(VPRK(arg, args...; kwargs...))

function initmethod(method::VPRKpLegendre, problem::GeometricProblem)
    VPRKpLegendre(initmethod(method.method, problem))
end

GeometricBase.tableau(method::VPRKpLegendre) = tableau(method.method)
GeometricBase.order(method::VPRKpLegendre) = order(method.method)

@inline nstages(method::VPRKpLegendre) = nstages(method.method)
@inline eachstage(method::VPRKpLegendre) = eachstage(method.method)

isexplicit(::Union{VPRKpLegendre, Type{<:VPRKpLegendre}}) = false
isimplicit(::Union{VPRKpLegendre, Type{<:VPRKpLegendre}}) = true

# Y, Z and V at each stage, then q and p
function solversize(method::VPRKpLegendre, problem::AbstractProblemIODE)
    length(vec(initial_conditions(problem).q)) * (3 * nstages(method) + 2)
end

function Base.show(io::IO, int::GeometricIntegrator{<:VPRKpLegendre})
    print(io, "\nVariational Partitioned Runge-Kutta Integrator with Legendre Projection with:\n")
    print(io, "   Timestep: $(timestep(int))\n")
    print(io, "   Tableau:  $(description(tableau(int)))\n")
    print(io, string(tableau(int).q))
    print(io, string(tableau(int).p))
end

@doc raw"""
Cache of [`VPRKpLegendre`](@ref).

### Fields

* `x`: nonlinear solver solution vector, holding `(Y₁, Z₁, V₁, …, Y_S, Z_S, V_S, q, p)`
* `q`, `p`: solution at the end of the step
* `ϕ`: one-form at the end of the step
* `q̃`, `p̃`, `ṽ`, `f̃`: solution and vector field extrapolated to the end of the step
* `Q`, `P`, `V`, `F`, `Y`, `Z`: internal stages
* `Φ`: one-form at the internal stages
"""
struct VPRKpLegendreCache{ST, S} <: IODEIntegratorCache{ST}
    x::Vector{ST}

    q::Vector{ST}
    p::Vector{ST}
    ϕ::Vector{ST}

    q̃::Vector{ST}
    p̃::Vector{ST}
    ṽ::Vector{ST}
    f̃::Vector{ST}

    Q::Vector{Vector{ST}}
    P::Vector{Vector{ST}}
    V::Vector{Vector{ST}}
    F::Vector{Vector{ST}}
    Y::Vector{Vector{ST}}
    Z::Vector{Vector{ST}}
    Φ::Vector{Vector{ST}}

    function VPRKpLegendreCache{ST, S}(D::Int) where {ST, S}
        vector() = zeros(ST, D)
        stages() = create_internal_stage_vector(ST, D, S)
        new(zeros(ST, D * (3S + 2)), vector(), vector(), vector(),
            vector(), vector(), vector(), vector(),
            stages(), stages(), stages(), stages(), stages(), stages(), stages())
    end
end

nlsolution(cache::VPRKpLegendreCache) = cache.x

function Cache{ST}(problem::AbstractProblemIODE, method::VPRKpLegendre; kwargs...) where {ST}
    D = length(vec(initial_conditions(problem).q))
    VPRKpLegendreCache{ST, nstages(method)}(D; kwargs...)
end

@inline CacheType(ST, ::AbstractProblemIODE, method::VPRKpLegendre) = VPRKpLegendreCache{
    ST, nstages(method)}

function initial_guess!(sol, history, params, int::GeometricIntegrator{<:VPRKpLegendre})
    local C = cache(int)
    local x = nlsolution(int)
    local D = length(C.q)
    local S = nstages(int)

    # internal stages
    for i in eachstage(int)
        soltmp = (
            t = sol.t + timestep(int) * (tableau(int).q.c[i] - 1),
            q = C.Q[i],
            p = C.P[i],
            q̇ = C.V[i],
            ṗ = C.F[i]
        )
        solutionstep!(soltmp, history, problem(int), iguess(int))

        offset = 3D * (i - 1)
        for k in 1:D
            x[offset + k] = (C.Q[i][k] - sol.q[k]) / timestep(int)
            x[offset + D + k] = (C.P[i][k] - sol.p[k]) / timestep(int)
            x[offset + 2D + k] = C.V[i][k]
        end
    end

    # solution at the end of the step
    soltmp = (t = sol.t, q = C.q̃, p = C.p̃, q̇ = C.ṽ, ṗ = C.f̃)
    solutionstep!(soltmp, history, problem(int), iguess(int))

    for k in 1:D
        x[3D * S + k] = C.q̃[k]
        x[3D * S + D + k] = C.p̃[k]
    end
end

function components!(x::AbstractVector{ST}, sol, params, int::GeometricIntegrator{<:VPRKpLegendre}) where {ST}
    local C = cache(int, ST)
    local D = length(C.q)
    local S = nstages(int)

    for i in eachindex(C.Q)
        # copy x to Y, Z and V, and compute Q = q + Δt Y and P = p + Δt Z
        offset = 3D * (i - 1)
        for k in 1:D
            C.Y[i][k] = x[offset + k]
            C.Z[i][k] = x[offset + D + k]
            C.V[i][k] = x[offset + 2D + k]
            C.Q[i][k] = sol.q[k] + timestep(int) * C.Y[i][k]
            C.P[i][k] = sol.p[k] + timestep(int) * C.Z[i][k]
        end

        # compute Φ = ϑ(Q,V) and F = f(Q,V)
        tᵢ = sol.t + timestep(int) * (tableau(int).q.c[i] - 1)
        equations(int).ϑ(C.Φ[i], tᵢ, C.Q[i], C.V[i], params)
        equations(int).f(C.F[i], tᵢ, C.Q[i], C.V[i], params)
    end

    # copy x to q and p
    for k in 1:D
        C.q[k] = x[3D * S + k]
        C.p[k] = x[3D * S + D + k]
    end

    # Compute ϕ = ϑ(q) at the end of the step. The velocity is no unknown of the system:
    # `initial_guess!` extrapolates it and writes it to the cache of the working type only, so
    # the cache of any other type, such as the dual numbers of the Jacobian, takes it from there.
    C.ṽ .= cache(int).ṽ
    equations(int).ϑ(C.ϕ, sol.t, C.q, C.ṽ, params)
end

function residual!(b::AbstractVector{ST}, sol, params, int::GeometricIntegrator{<:VPRKpLegendre}) where {ST}
    local C = cache(int, ST)
    local D = length(C.q)
    local S = nstages(int)
    local tab = tableau(int)

    # stage equations: Y - A V = 0 and Z - Ā F = 0
    for i in 1:S
        for k in 1:D
            y1 = y2 = z1 = z2 = zero(ST)
            for j in 1:S
                y1 += tab.q.a[i, j] * C.V[j][k]
                y2 += tab.q.â[i, j] * C.V[j][k]
                z1 += tab.p.a[i, j] * C.F[j][k]
                z2 += tab.p.â[i, j] * C.F[j][k]
            end
            b[D * (i - 1) + k] = C.Y[i][k] - (y1 + y2)
            b[D * (S + i - 1) + k] = C.Z[i][k] - (z1 + z2)
        end
    end

    # the first S-1 moments of the constraint at the stages: ∑ b̄ c̄ⁱ⁻¹ (Φ - P) = 0
    for i in 1:(S - 1)
        for k in 1:D
            z = zero(ST)
            for j in 1:S
                z += tab.p.b[j] * tab.p.c[j]^(i - 1) * (C.Φ[j][k] - C.P[j][k])
            end
            b[D * (2S + i - 1) + k] = z
        end
    end

    # the constraint at the end of the step, and the update of q and p
    for k in 1:D
        y1 = y2 = z1 = z2 = zero(ST)
        for j in 1:S
            y1 += tab.q.b[j] * C.V[j][k]
            y2 += tab.q.b̂[j] * C.V[j][k]
            z1 += tab.p.b[j] * C.F[j][k]
            z2 += tab.p.b̂[j] * C.F[j][k]
        end
        b[D * (3S - 1) + k] = C.ϕ[k] - C.p[k]
        b[D * (3S) + k] = (sol.q[k] - C.q[k]) + timestep(int) * (y1 + y2)
        b[D * (3S + 1) + k] = (sol.p[k] - C.p[k]) + timestep(int) * (z1 + z2)
    end
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:VPRKpLegendre}) where {ST}
    @assert axes(x) == axes(b)
    components!(x, sol, params, int)
    residual!(b, sol, params, int)
end

function update!(sol, params, int::GeometricIntegrator{<:VPRKpLegendre}, DT)
    update!(sol.q, cache(int, DT).V, tableau(int).q, timestep(int))
    update!(sol.p, cache(int, DT).F, tableau(int).p, timestep(int))
end

function update!(sol, params, x::AbstractVector{DT}, int::GeometricIntegrator{<:VPRKpLegendre}) where {DT}
    components!(x, sol, params, int)
    update!(sol, params, int, DT)
end

function integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:VPRKpLegendre, <:AbstractProblemIODE})
    status = solve_step!(int, sol, params)
    update!(sol, params, nlsolution(int), int)
    return status
end
