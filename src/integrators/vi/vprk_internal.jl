@doc raw"""
Variational Partitioned Runge-Kutta method with projection on the internal stages, for
degenerate Lagrangian systems of the form
```math
L (q, \dot{q}) = \vartheta (q) \cdot \dot{q} - H (q) .
```

One multiplier ``\lambda_{n}`` per step perturbs the internal stages of a [`VPRK`](@ref) method,
```math
\begin{aligned}
Q_{n,i} &= q_{n} + h \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} + h \, \lambda_{n} , &
P_{n,i} &= \vartheta (Q_{n,i}) , \\
P_{n,i} &= p_{n} + h \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} + h \, G_{n} , &
F_{n,i} &= \dfrac{\partial L}{\partial q} (Q_{n,i}, V_{n,i}) ,
\end{aligned}
```
and the solution at the end of the step,
```math
\begin{aligned}
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} + h \, \big( 1 + R (\infty) \big) \, \lambda_{n} , \\
p_{n+1} &= p_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} + h \, \big( 1 + R (\infty) \big) \, G_{n} ,
\end{aligned}
\qquad
G_{n} = \sum \limits_{i=1}^{s} b_{i} \, \nabla \vartheta (Q_{n,i})^{T} \lambda_{n} ,
```
such that the constraint ``p_{n+1} = \vartheta (q_{n+1})`` holds. The unknowns ``V_{n,i}`` and
``\lambda_{n}`` are the solution of one nonlinear system of size ``(s+1) d``. At stage ``i``,
``\vartheta``, ``\partial L / \partial q`` and ``\nabla \vartheta`` are evaluated at the time
``t_{n} + c_{i} h``, where the ``c_{i}`` are the nodes of the tableau of ``q``, not those of the
tableau of ``p``.

The projection parameter ``R (\infty)`` is the limit of the stability function of the tableau,
or the value of the keyword `R∞`. A tableau with ``R (\infty) = 0``, such as that of
[`VPRKRadauIIA`](@ref), gives a singular step unless `R∞` is given. A tableau whose
``R (\infty)`` is not finite, or whose two parts have different values, is an `ArgumentError`
unless `R∞` is given.

For a method with a null vector ``d``, such as [`VPRKLobattoIIIAIIIB`](@ref), the equations of
the stages hold up to the multiplier of the condition ``\sum_{i=1}^{s} d_{i} V_{n,i} = 0``, as
for [`VPRK`](@ref).

The constraint at the end of the step has no stage velocity: ``\vartheta`` is evaluated there
with the velocity that the initial guess extrapolates to ``t_{n+1}``. The method is therefore
meant for a ``\vartheta`` that does not depend on the velocity. Where ``\vartheta`` depends on
it, a run can report `ReturnCode.Success` with a wrong solution.

### Constructors

```
VPRKpInternal(method::VPRKMethod; R∞)
VPRKpInternal(args...; kwargs...) = VPRKpInternal(VPRK(args...); kwargs...)
```
The second form takes the positional arguments of [`VPRK`](@ref), of which there is at least one.
The time type of the problem follows the rule of [`VPRK`](@ref): a named method, such as
`VPRKGauss(2)`, builds its tableau in that type, and a `VPRK` that holds a tableau of another
element type is an `ArgumentError`. The projection parameter takes that type, too.
"""
struct VPRKpInternal{MT <: VPRKMethod, RT <: Union{Real, Nothing}} <: VIMethod
    method::MT
    # `nothing` until `initmethod` computes the parameter from the tableau in the time type
    R∞::RT

    function VPRKpInternal(method::VPRKMethod; R∞ = nothing)
        # a tableau that gives no parameter is refused here, not when the integrator is built
        isnothing(R∞) && projection_parameter(tableau(method))
        new{typeof(method), typeof(R∞)}(method, R∞)
    end
end

# One positional argument is required, so that the type has no constructor without arguments.
VPRKpInternal(arg, args...; kwargs...) = VPRKpInternal(VPRK(arg, args...); kwargs...)

function initmethod(method::VPRKpInternal, problem::GeometricProblem{
        ST, DT, TT}) where {ST, DT, TT}
    vprk = initmethod(method.method, problem)
    R∞ = isnothing(method.R∞) ? projection_parameter(tableau(vprk)) : method.R∞
    VPRKpInternal(vprk; R∞ = convert(TT, R∞))
end

GeometricBase.tableau(method::VPRKpInternal) = tableau(method.method)
GeometricBase.order(method::VPRKpInternal) = order(method.method)

nullvector(method::VPRKpInternal) = nullvector(method.method)
hasnullvector(method::VPRKpInternal) = !isnothing(nullvector(method))

@inline nstages(method::VPRKpInternal) = nstages(method.method)
@inline eachstage(method::VPRKpInternal) = eachstage(method.method)

isexplicit(::Union{VPRKpInternal, Type{<:VPRKpInternal}}) = false
isimplicit(::Union{VPRKpInternal, Type{<:VPRKpInternal}}) = true

# V at each stage, then λ
function solversize(method::VPRKpInternal, problem::AbstractProblemIODE)
    length(vec(initial_conditions(problem).q)) * (nstages(method) + 1)
end

function Base.show(io::IO, int::GeometricIntegrator{<:VPRKpInternal})
    print(io, "\nVariational Partitioned Runge-Kutta Integrator with Projection on Internal Stages with:\n")
    print(io, "   Timestep: $(timestep(int))\n")
    print(io, "   Tableau:  $(description(tableau(int)))\n")
    print(io, string(tableau(int).q))
    print(io, string(tableau(int).p))
end

@doc raw"""
Cache of [`VPRKpInternal`](@ref).

### Fields

* `x`: nonlinear solver solution vector, holding `(V₁, …, V_S, λ)`
* `λ`: multiplier of the projection
* `q`: solution at the end of the step
* `ϕ`: one-form at the end of the step
* `g`: `∇ϑ(Qᵢ)ᵀλ` at one stage
* `G`: sum of `bᵢ ∇ϑ(Qᵢ)ᵀλ` over the stages
* `q̃`, `p̃`, `ṽ`, `f̃`: solution and vector field extrapolated to the end of the step
* `Q`, `P`, `V`, `F`: internal stages
"""
struct VPRKpInternalCache{ST, S} <: IODEIntegratorCache{ST}
    x::Vector{ST}

    λ::Vector{ST}
    q::Vector{ST}
    ϕ::Vector{ST}
    g::Vector{ST}
    G::Vector{ST}

    q̃::Vector{ST}
    p̃::Vector{ST}
    ṽ::Vector{ST}
    f̃::Vector{ST}

    Q::Vector{Vector{ST}}
    P::Vector{Vector{ST}}
    V::Vector{Vector{ST}}
    F::Vector{Vector{ST}}

    function VPRKpInternalCache{ST, S}(D::Int) where {ST, S}
        vector() = zeros(ST, D)
        stages() = create_internal_stage_vector(ST, D, S)
        new(zeros(ST, D * (S + 1)), vector(), vector(), vector(), vector(), vector(),
            vector(), vector(), vector(), vector(), stages(), stages(), stages(), stages())
    end
end

nlsolution(cache::VPRKpInternalCache) = cache.x

function Cache{ST}(problem::AbstractProblemIODE, method::VPRKpInternal) where {ST}
    VPRKpInternalCache{ST, nstages(method)}(length(vec(initial_conditions(problem).q)))
end

@inline CacheType(ST, ::AbstractProblemIODE, method::VPRKpInternal) = VPRKpInternalCache{
    ST, nstages(method)}

function initial_guess!(sol, history, params, int::GeometricIntegrator{<:VPRKpInternal})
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

        for k in 1:D
            x[D * (i - 1) + k] = C.V[i][k]
        end
    end

    # multiplier
    for k in 1:D
        x[D * S + k] = 0
    end

    # velocity at the end of the step
    soltmp = (t = sol.t, q = C.q̃, p = C.p̃, q̇ = C.ṽ, ṗ = C.f̃)
    solutionstep!(soltmp, history, problem(int), iguess(int))
end

function components!(x::AbstractVector{ST}, sol, params, int::GeometricIntegrator{<:VPRKpInternal}) where {ST}
    local C = cache(int, ST)
    local D = length(C.q)
    local S = nstages(int)
    local tab = tableau(int)
    local h = timestep(int)

    # copy x to V and λ
    for k in 1:D
        for i in 1:S
            C.V[i][k] = x[D * (i - 1) + k]
        end
        C.λ[k] = x[D * S + k]
    end

    C.G .= 0
    for i in 1:S
        # compute Q = q + Δt A V + Δt λ
        for k in 1:D
            y1 = y2 = zero(ST)
            for j in 1:S
                y1 += tab.q.a[i, j] * C.V[j][k]
                y2 += tab.q.â[i, j] * C.V[j][k]
            end
            C.Q[i][k] = sol.q[k] + h * (y1 + y2) + h * C.λ[k]
        end

        # compute P = ϑ(Q,V), F = f(Q,V) and G = ∑ b ∇ϑ(Q)ᵀλ
        tᵢ = sol.t + h * (tab.q.c[i] - 1)
        equations(int).ϑ(C.P[i], tᵢ, C.Q[i], C.V[i], params)
        equations(int).f(C.F[i], tᵢ, C.Q[i], C.V[i], params)
        equations(int).g(C.g, tᵢ, C.Q[i], C.V[i], C.λ, params)
        C.G .+= tab.q.b[i] .* C.g
    end

    # compute q = q + Δt b V + Δt (1 + R∞) λ
    for k in 1:D
        y1 = y2 = zero(ST)
        for j in 1:S
            y1 += tab.q.b[j] * C.V[j][k]
            y2 += tab.q.b̂[j] * C.V[j][k]
        end
        C.q[k] = sol.q[k] + h * (y1 + y2) + h * (1 + method(int).R∞) * C.λ[k]
    end

    # Compute ϕ = ϑ(q) at the end of the step. The velocity is no unknown of the system:
    # `initial_guess!` extrapolates it and writes it to the cache of the working type only, so
    # the cache of any other type, such as the dual numbers of the Jacobian, takes it from there.
    C.ṽ .= cache(int).ṽ
    equations(int).ϑ(C.ϕ, sol.t, C.q, C.ṽ, params)
end

# Replace the equation of one stage by the condition ∑ dᵢ Vᵢ = 0 of the null vector d, and
# eliminate its multiplier μ from the equations of the other stages, as for `VPRK`.
function residual_correction!(b::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:VPRKpInternal}) where {ST}
    hasnullvector(int) || return b

    local V = cache(int, ST).V
    local D = length(V[1])
    local d = nullvector(int)
    local b̄ = tableau(int).p.b
    local l = div(nstages(int) + 1, 2)

    for k in 1:D
        μ = b̄[l] / d[l] * b[D * (l - 1) + k]
        z = zero(ST)
        for i in eachindex(d)
            z += d[i] * V[i][k]
            b[D * (i - 1) + k] -= d[i] / b̄[i] * μ
        end
        b[D * (l - 1) + k] = z
    end

    return b
end

function residual!(b::AbstractVector{ST}, sol, params, int::GeometricIntegrator{<:VPRKpInternal}) where {ST}
    local C = cache(int, ST)
    local D = length(C.q)
    local S = nstages(int)
    local tab = tableau(int)
    local h = timestep(int)

    for k in 1:D
        # stage equations: - (P - p - Δt Ā F - Δt G) = 0
        for i in 1:S
            z1 = z2 = zero(ST)
            for j in 1:S
                z1 += tab.p.a[i, j] * C.F[j][k]
                z2 += tab.p.â[i, j] * C.F[j][k]
            end
            b[D * (i - 1) + k] = -(C.P[i][k] - sol.p[k]) + h * (z1 + z2) + h * C.G[k]
        end

        # constraint at the end of the step: - (ϕ - p - Δt b̄ F - Δt (1 + R∞) G) = 0
        z1 = z2 = zero(ST)
        for j in 1:S
            z1 += tab.p.b[j] * C.F[j][k]
            z2 += tab.p.b̂[j] * C.F[j][k]
        end
        b[D * S + k] = -(C.ϕ[k] - sol.p[k]) + h * (z1 + z2) +
                       h * (1 + method(int).R∞) * C.G[k]
    end

    residual_correction!(b, sol, params, int)
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:VPRKpInternal}) where {ST}
    @assert axes(x) == axes(b)
    components!(x, sol, params, int)
    residual!(b, sol, params, int)
end

function update!(sol, params, int::GeometricIntegrator{<:VPRKpInternal}, ::Type{DT}) where {DT}
    local C = cache(int, DT)
    local w = timestep(int) * (1 + method(int).R∞)

    update!(sol.q, C.V, tableau(int).q, timestep(int))
    update!(sol.p, C.F, tableau(int).p, timestep(int))
    sol.q .+= w .* C.λ
    sol.p .+= w .* C.G
end

function update!(sol, params::OptionalParameters, x::AbstractVector{DT},
        int::GeometricIntegrator{<:VPRKpInternal}) where {DT}
    components!(x, sol, params, int)
    update!(sol, params, int, DT)
end

function integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:VPRKpInternal, <:AbstractProblemIODE})
    status = solve_step!(int, sol, params)
    update!(sol, params, nlsolution(int), int)
    return status
end
