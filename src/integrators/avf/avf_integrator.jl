function _validate_avf_state_vector(v, name::AbstractString)
    v isa AbstractVector || throw(ArgumentError(
        "AVF integrators require a 1D vector for $(name), got $(typeof(v))"))
    Base.require_one_based_indexing(v)
    return length(v)
end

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
        n = _validate_avf_state_vector(ics.q, "q")
        x = zeros(DT, n)
        q = zeros(DT, n)
        v = zeros(DT, n)
        v̄ = zeros(DT, n)
        new{DT}(x, q, v, v̄)
    end
end

function _unalias_avf_cache(x::AbstractVector, C::AVFCache)
    if Base.mightalias(x, C.q) || Base.mightalias(x, C.v) || Base.mightalias(x, C.v̄)
        return copy(x)
    end
    return x
end

nlsolution(cache::AVFCache) = cache.x

function Cache{ST}(problem::AVFProblemODE, ::AverageVectorField) where {ST}
    AVFCache{ST}(initial_conditions(problem))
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
        nq = _validate_avf_state_vector(ics.q, "q")
        np = _validate_avf_state_vector(ics.p, "p")
        nq == np || throw(DimensionMismatch(
            "AVF partitioned cache requires equal lengths for q ($(nq)) and p ($(np))"))
        x = zeros(DT, nq + np)
        q = zeros(DT, nq)
        p = zeros(DT, np)
        v = zeros(DT, nq)
        f = zeros(DT, np)
        v̄ = zeros(DT, nq)
        f̄ = zeros(DT, np)
        new{DT}(x, q, p, v, f, v̄, f̄)
    end
end

function _unalias_avf_cache(x::AbstractVector, C::AVFPODECache)
    if Base.mightalias(x, C.q) || Base.mightalias(x, C.p) ||
       Base.mightalias(x, C.v) || Base.mightalias(x, C.f) ||
       Base.mightalias(x, C.v̄) || Base.mightalias(x, C.f̄)
        return copy(x)
    end
    return x
end

nlsolution(cache::AVFPODECache) = cache.x

function Cache{ST}(problem::AVFProblemPODE, ::AverageVectorField) where {ST}
    AVFPODECache{ST}(initial_conditions(problem))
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
        int::GeometricIntegrator{<:AVFMethod, <:Union{AVFProblemODE, AVFProblemPODE}}) where {ST}
    Base.require_one_based_indexing(b, x)
    C = cache(int, ST)
    n = length(C.x)
    length(x) == n || throw(DimensionMismatch(
        "residual!: x has length $(length(x)), expected $(n)"))
    length(b) == n || throw(DimensionMismatch(
        "residual!: b has length $(length(b)), expected $(n)"))
    x_in = _unalias_avf_cache(x, C)
    components!(x_in, sol, params, int)
    residual!(b, x_in, int)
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
    x_u = Base.unalias(b, x)
    for k in 1:D
        b[k] = v̄[k] - x_u[k]
        b[D + k] = f̄[k] - x_u[D + k]
    end
end

function update!(sol, params::OptionalParameters, x::AbstractVector{DT},
        int::GeometricIntegrator{<:AVFMethod, <:AVFProblemODE}) where {DT}
    h = convert(DT, timestep(int))
    sol.q .+= h .* x
end

function update!(sol, params::OptionalParameters, x::AbstractVector{DT},
        int::GeometricIntegrator{<:AVFMethod, <:AVFProblemPODE}) where {DT}
    D = length(sol.q)
    h = convert(DT, timestep(int))
    for k in 1:D
        sol.q[k] += h * x[k]
        sol.p[k] += h * x[D + k]
    end
end
