@doc raw"""
    AVFCache{DT} <: ODEIntegratorCache{DT}

Integrator cache for [`AverageVectorField`](@ref) on ordinary differential equations.

### Fields

* `x`: nonlinear solver solution vector, holding the average-field increment ``X``
* `q`: quadrature point ``q_n + c_i h X``
* `v`: vector field evaluated at ``(t_i, q)``
* `v̄`: quadrature-averaged vector field ``\bar{v} = \sum_i b_i v(t_i, q_i)``
"""
struct AVFCache{DT} <: ODEIntegratorCache{DT}
    x::Vector{DT}
    q::Vector{DT}
    v::Vector{DT}
    v̄::Vector{DT}

    function AVFCache{DT}(ics) where {DT}
        x = zeros(DT, length(vec(ics.q)))
        q = zeros(DT, axes(ics.q))
        v = zeros(DT, axes(ics.q))
        v̄ = zeros(DT, axes(ics.q))
        new{DT}(x, q, v, v̄)
    end
end

nlsolution(cache::AVFCache) = cache.x

function Cache{ST}(problem::AVFProblemODE, ::AverageVectorField; kwargs...) where {ST}
    AVFCache{ST}(initial_conditions(problem); kwargs...)
end

@inline CacheType(ST, ::AVFProblemODE, ::AverageVectorField) = AVFCache{ST}

@doc raw"""
    AVFPODECache{DT} <: PODEIntegratorCache{DT}

Integrator cache for [`AverageVectorField`](@ref) on partitioned and Hamiltonian
ordinary differential equations.

### Fields

* `x`: nonlinear solver solution vector, holding the average-field increments ``(X_q, X_p)``
* `q`, `p`: quadrature point ``(q_n + c_i h X_q, p_n + c_i h X_p)``
* `v`, `f`: vector fields evaluated at ``(t_i, q, p)``
* `v̄`, `f̄`: quadrature-averaged vector fields
"""
struct AVFPODECache{DT} <: PODEIntegratorCache{DT}
    x::Vector{DT}
    q::Vector{DT}
    p::Vector{DT}
    v::Vector{DT}
    f::Vector{DT}
    v̄::Vector{DT}
    f̄::Vector{DT}

    function AVFPODECache{DT}(ics) where {DT}
        x = zeros(DT, length(vec(ics.q)) + length(vec(ics.p)))
        q = zeros(DT, axes(ics.q))
        p = zeros(DT, axes(ics.p))
        v = zeros(DT, axes(ics.q))
        f = zeros(DT, axes(ics.p))
        v̄ = zeros(DT, axes(ics.q))
        f̄ = zeros(DT, axes(ics.p))
        new{DT}(x, q, p, v, f, v̄, f̄)
    end
end

nlsolution(cache::AVFPODECache) = cache.x

function Cache{ST}(problem::AVFProblemPODE, ::AverageVectorField; kwargs...) where {ST}
    AVFPODECache{ST}(initial_conditions(problem); kwargs...)
end

@inline CacheType(ST, ::AVFProblemPODE, ::AverageVectorField) = AVFPODECache{ST}

function solversize(::AVFMethod, problem::AVFProblemODE)
    length(vec(initial_conditions(problem).q))
end

function solversize(::AVFMethod, problem::AVFProblemPODE)
    length(vec(initial_conditions(problem).q)) + length(vec(initial_conditions(problem).p))
end

function initial_guess!(sol, history, params,
        int::GeometricIntegrator{<:AVFMethod, <:AVFProblemODE})
    ig = (t = sol.t - timestep(int) / 2, q = cache(int).q, q̇ = cache(int).v)
    solutionstep!(ig, history, problem(int), iguess(int))
    nlsolution(int) .= ig.q̇
end

function initial_guess!(sol, history, params,
        int::GeometricIntegrator{<:AVFMethod, <:AVFProblemPODE})
    D = length(cache(int).q)
    x = nlsolution(int)
    ig = (t = sol.t - timestep(int) / 2, q = cache(int).q,
        p = cache(int).p, q̇ = cache(int).v, ṗ = cache(int).f)
    solutionstep!(ig, history, problem(int), iguess(int))
    for k in 1:D
        x[k] = ig.q̇[k]
        x[D + k] = ig.ṗ[k]
    end
end

function components!(x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:AverageVectorField, <:AVFProblemODE}) where {ST}
    C = cache(int, ST)
    q = C.q
    v = C.v
    v̄ = C.v̄

    quad = quadrature(method(int))
    cs = QuadratureRules.nodes(quad)
    bs = QuadratureRules.weights(quad)
    RT = typeof(sol.t)
    h_t = convert(RT, timestep(int))
    h = convert(ST, timestep(int))

    fill!(v̄, zero(ST))
    for i in eachindex(cs, bs)
        ξ_t = convert(RT, cs[i])
        tᵢ = sol.t - (one(RT) - ξ_t) * h_t
        ξh = convert(ST, cs[i]) * h
        bᵢ = convert(ST, bs[i])
        for k in eachindex(q)
            q[k] = sol.q[k] + ξh * x[k]
        end
        equations(int).v(v, tᵢ, q, params)
        for k in eachindex(v̄)
            v̄[k] += bᵢ * v[k]
        end
    end
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST},
        int::GeometricIntegrator{<:AverageVectorField, <:AVFProblemODE}) where {ST}
    v̄ = cache(int, ST).v̄
    b .= v̄ .- x
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:AverageVectorField, <:AVFProblemODE}) where {ST}
    axes(x) == axes(b) || throw(ArgumentError("x and b must have the same axes"))
    components!(x, sol, params, int)
    residual!(b, x, int)
end

function components!(x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:AverageVectorField, <:AVFProblemPODE}) where {ST}
    C = cache(int, ST)
    q = C.q
    p = C.p
    v = C.v
    f = C.f
    v̄ = C.v̄
    f̄ = C.f̄
    D = length(q)

    quad = quadrature(method(int))
    cs = QuadratureRules.nodes(quad)
    bs = QuadratureRules.weights(quad)
    RT = typeof(sol.t)
    h_t = convert(RT, timestep(int))
    h = convert(ST, timestep(int))

    fill!(v̄, zero(ST))
    fill!(f̄, zero(ST))
    for i in eachindex(cs, bs)
        ξ_t = convert(RT, cs[i])
        tᵢ = sol.t - (one(RT) - ξ_t) * h_t
        ξh = convert(ST, cs[i]) * h
        bᵢ = convert(ST, bs[i])
        for k in 1:D
            q[k] = sol.q[k] + ξh * x[k]
            p[k] = sol.p[k] + ξh * x[D + k]
        end
        equations(int).v(v, tᵢ, q, p, params)
        equations(int).f(f, tᵢ, q, p, params)
        for k in 1:D
            v̄[k] += bᵢ * v[k]
            f̄[k] += bᵢ * f[k]
        end
    end
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST},
        int::GeometricIntegrator{<:AverageVectorField, <:AVFProblemPODE}) where {ST}
    C = cache(int, ST)
    v̄ = C.v̄
    f̄ = C.f̄
    D = length(C.q)
    for k in 1:D
        b[k] = v̄[k] - x[k]
        b[D + k] = f̄[k] - x[D + k]
    end
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol, params,
        int::GeometricIntegrator{<:AverageVectorField, <:AVFProblemPODE}) where {ST}
    axes(x) == axes(b) || throw(ArgumentError("x and b must have the same axes"))
    components!(x, sol, params, int)
    residual!(b, x, int)
end

function update!(sol, params, x::AbstractVector{DT},
        int::GeometricIntegrator{<:AVFMethod, <:AVFProblemODE}) where {DT}
    h = convert(DT, timestep(int))
    sol.q .+= h .* x
end

function update!(sol, params, x::AbstractVector{DT},
        int::GeometricIntegrator{<:AVFMethod, <:AVFProblemPODE}) where {DT}
    D = length(sol.q)
    h = convert(DT, timestep(int))
    for k in 1:D
        sol.q[k] += h * x[k]
        sol.p[k] += h * x[D + k]
    end
end
