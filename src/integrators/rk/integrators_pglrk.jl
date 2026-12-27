@doc raw"""
Projected Gauss-Legendre Runge-Kutta method: an energy-preserving Gauss collocation
method for [`ODE`](@extref GeometricEquations.ODE)s carrying an invariant `h`.

The method uses the one-parameter family of tableaus of [`CoefficientsPGLRK`](@ref),
```math
a(\lambda) = a + \lambda A ,
\qquad
A = P W Q ,
```
where ``a`` is the ``s``-stage Gauss tableau in W-transformed form and ``W`` is skew.
The stages
```math
\begin{aligned}
Y_{n,i} &= \sum \limits_{j=1}^{s} a_{ij} (\lambda) \, V_{n,j} , &
Q_{n,i} &= q_{n} + h \, Y_{n,i} , &
V_{n,i} &= v (t_{n,i}, Q_{n,i}) , &
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} ,
\end{aligned}
```
are solved for each trial ``\lambda``, and ``\lambda`` is then determined as the root of
the scalar energy-conservation condition
```math
H (q_{n+1} (\lambda)) = H (q_{0}) .
```

Because ``B A`` is skew for ``B = \mathrm{diag}(b)``, the perturbed *tableau* satisfies
the symplecticity condition ``b_{i} a_{ij} + b_{j} a_{ji} = b_{i} b_{j}`` for every
*fixed* ``\lambda``, and because ``b^{T} A = 0`` and ``A \mathbb{1} = 0`` it also retains
the quadrature and row-sum conditions, hence the order ``2s``. Both identities are
asserted in `test/integrators/rk/pglrk_coefficients_tests.jl`.

That does **not** make the method symplectic. ``\lambda`` is determined from ``q_{n}`` at
every step, so the step map is a member of the ``\lambda``-family composed with a
state-dependent choice of parameter, and its Jacobian carries an additional rank-one term
``(\partial \Psi / \partial \lambda) (\partial \lambda / \partial q)^{T}``. Exact energy
conservation and symplecticity are in any case mutually exclusive for a general
Hamiltonian system unless the method reproduces the exact flow (Ge & Marsden, 1988).
Measured on a nonlinear pendulum at ``\Delta t = 0.8``, the defect
``\vert J^{T} \Omega J - \Omega \vert`` tends to ``3.1 \times 10^{-7}`` as the
finite-difference step is refined, against ``7.3 \times 10^{-12}`` for `Gauss(3)` — the
latter being finite-difference noise rather than a defect. Accordingly `issymplectic`
returns `missing`.

The reference energy is that of the **initial condition of the problem**, not of the
previous step, so the absolute energy error stays bounded instead of performing a random
walk.

Note that ``\lambda`` is sought in the bracket ``[-\lambda_{\max}, +\lambda_{\max}]``
with ``\lambda_{\max} = 2 \cdot 10^{-s}`` by default, by GeometricSolvers' bracketing
root finder `ITP`. A root that `ITP` returns is accepted, also at ``\pm \lambda_{\max}``.
If the energy residual does not change sign across the bracket there is no root, and the
method falls back to ``\lambda = 0``, i.e. to the plain Gauss method, rather than applying
a large perturbation; the number of steps on which that happens is counted in the cache's
`nfallback`. A residual that is `NaN` or `Inf` at a trial ``\lambda`` fails the step with
the status code `NONFINITE`, which ends the run.

The status of a step merges the status of every stage solve of the step: the solve at
``\lambda = 0``, the solve at each trial ``\lambda`` of `ITP`, and the final solve at the
accepted ``\lambda``. Its iterations, function calls, Jacobian–vector products and step-rule
failures are their sums; its code is that of the final solve, unless an earlier solve ended
with `NONFINITE` or `SINGULAR`.

### Reference

Luigi Brugnano, Felice Iavernaro and Donato Trigiante.
Energy- and quadratic invariants-preserving integrators based upon Gauss collocation
formulae.
SIAM Journal on Numerical Analysis 50(6), pp. 2897-2916, 2012.
doi: [10.1137/110856617](https://doi.org/10.1137/110856617).

### Constructors

```
PGLRK(coefficients::CoefficientsPGLRK; λmax = 2 / 10^s)
PGLRK(s::Int, T = Float64; λmax = 2 / 10^s)
```
The method integrates problems whose time type is the element type `T` of its coefficients;
another time type is an `ArgumentError`. A `λmax` that is not positive in `T`, or whose double is
not finite in `T`, is an `AssertionError`.
"""
struct PGLRK{CT <: CoefficientsPGLRK, T} <: ODEMethod
    coefficients::CT
    λmax::T

    # `T(10)^s` rather than `10^s`: the latter overflows `Int64` for s ≥ 19
    function PGLRK(coefficients::CoefficientsPGLRK{T};
            λmax = T(2) / T(10)^RungeKutta.nstages(coefficients)) where {T}
        @assert T(λmax) > 0 "λmax must be positive"
        # the bracket [-λmax, +λmax] of the root find must have a finite width
        @assert isfinite(2 * T(λmax)) "2λmax must be finite"
        new{typeof(coefficients), T}(coefficients, λmax)
    end
end

function PGLRK(s::Int, ::Type{T} = Float64; kwargs...) where {T}
    PGLRK(CoefficientsPGLRK(T, s); kwargs...)
end

GeometricBase.tableau(method::PGLRK) = method.coefficients
function GeometricBase.tableau(method::PGLRK, ::Type{T}) where {T}
    _check_tableau_type(T, method, method.coefficients)
end

function initmethod(method::PGLRK, ::GeometricProblem{ST, DT, TT}) where {ST, DT, TT}
    PGLRK(tableau(method, TT); λmax = method.λmax)
end
GeometricBase.order(method::PGLRK) = RungeKutta.order(tableau(method))
GeometricBase.order(::Type{<:PGLRK}) = "2s"

@inline nstages(method::PGLRK) = RungeKutta.nstages(tableau(method))
@inline eachstage(method::PGLRK) = RungeKutta.eachstage(tableau(method))

isexplicit(::Union{PGLRK, Type{<:PGLRK}}) = false
isimplicit(::Union{PGLRK, Type{<:PGLRK}}) = true
issymmetric(::Union{PGLRK, Type{<:PGLRK}}) = true

# The *tableau* a(λ) is symplectic for every fixed λ (`B A` is skew), but λ is solved per
# step from the energy condition, so the step map is that tableau composed with a
# state-dependent parameter choice and its Jacobian carries an extra rank-one term.
# Ge & Marsden (1988) also rule out a method that conserves H exactly *and* is symplectic
# unless it reproduces the exact flow. Measured on a nonlinear pendulum at Δt = 0.8:
# |JᵀΩJ − Ω| → 3.1E-7 as the finite-difference step is refined, against 7.3E-12 for
# Gauss(3) — i.e. Gauss's residual is FD noise and PGLRK's is a genuine defect.
issymplectic(::Union{PGLRK, Type{<:PGLRK}}) = missing
isenergypreserving(::Union{PGLRK, Type{<:PGLRK}}) = true

default_solver(::PGLRK) = GeometricSolvers.Newton()
default_iguess(::PGLRK) = HermiteExtrapolation()

function solversize(method::PGLRK, problem::AbstractProblemODE)
    length(vec(initial_conditions(problem).q)) * nstages(method)
end

function Base.show(io::IO, int::GeometricIntegrator{<:PGLRK})
    print(io, "\nProjected Gauss-Legendre Runge-Kutta Integrator with:\n")
    print(io, "   Timestep: $(timestep(int))\n")
    print(io, "   Tableau:  $(description(tableau(int)))\n")
    print(io, "   $(string(tableau(int)))")
end

@doc raw"""
Projected Gauss-Legendre Runge-Kutta integrator cache.

Mutable, because the projection parameter `λ`, the reference energy `h₀` and the
working tableau `ā = a + λ A` are updated in the course of a step.

### Fields

* `x`: nonlinear solver solution vector, holding `Y`
* `x₀`: λ-independent starting point for the stage solves
* `q`: candidate solution ``q_{n+1}`` for the current `λ`
* `q̃`, `ṽ`: temporaries for the initial guess
* `Q`, `V`, `Y`: internal stages
* `ā`: working tableau ``a + \lambda A``
* `λ`: current value of the projection parameter
* `h`, `h₀`: current and reference value of the invariant
* `nfallback`: number of steps on which no root was found in ``[-\lambda_{\max}, +\lambda_{\max}]``
  and the method fell back to ``\lambda = 0``, i.e. to the plain Gauss method
"""
mutable struct PGLRKCache{ST, D, S} <: ODEIntegratorCache{ST}
    x::Vector{ST}
    x₀::Vector{ST}

    q::Vector{ST}
    q̃::Vector{ST}
    ṽ::Vector{ST}

    Q::Vector{Vector{ST}}
    V::Vector{Vector{ST}}
    Y::Vector{Vector{ST}}

    ā::Matrix{ST}

    λ::ST
    h::ST
    h₀::ST
    nfallback::Int

    function PGLRKCache{ST, D, S}(coefficients) where {ST, D, S}
        x = zeros(ST, D * S)
        x₀ = zeros(ST, D * S)

        q = zeros(ST, D)
        q̃ = zeros(ST, D)
        ṽ = zeros(ST, D)

        Q = create_internal_stage_vector(ST, D, S)
        V = create_internal_stage_vector(ST, D, S)
        Y = create_internal_stage_vector(ST, D, S)

        # Start from the unperturbed Gauss tableau. This MUST be a fresh array:
        # `convert(Matrix{ST}, x)` returns `x` itself when it is already a `Matrix{ST}`,
        # which would alias `ā` to the method's own tableau, so that every
        # `update_tableau!` would accumulate into — and permanently corrupt — it.
        ā = Matrix{ST}(coefficients.a)

        new(x, x₀, q, q̃, ṽ, Q, V, Y, ā, zero(ST), zero(ST), zero(ST), 0)
    end
end

nlsolution(cache::PGLRKCache) = cache.x

function Cache{ST}(problem::AbstractProblemODE, method::PGLRK; kwargs...) where {ST}
    @assert hasinvariants(problem) "PGLRK requires a problem with an invariant `h`"
    @assert :h ∈ keys(invariants(problem)) "PGLRK requires an invariant named `h`"
    D = length(vec(initial_conditions(problem).q))
    PGLRKCache{ST, D, nstages(method)}(tableau(method); kwargs...)
end

@inline function CacheType(ST, problem::AbstractProblemODE, method::PGLRK)
    D = length(vec(initial_conditions(problem).q))
    PGLRKCache{ST, D, nstages(method)}
end

function internal_variables(method::PGLRK, problem::AbstractProblemODE{
        DT, TT}) where {DT, TT}
    S = nstages(method)
    D = length(vec(initial_conditions(problem).q))

    Q = create_internal_stage_vector(DT, D, S)
    V = create_internal_stage_vector(DT, D, S)
    Y = create_internal_stage_vector(DT, D, S)

    (Q = Q, V = V, Y = Y)
end

function copy_internal_variables!(solstep::SolutionStep, cache::PGLRKCache)
    haskey(internal(solstep), :Q) && copyto!(internal(solstep).Q, cache.Q)
    haskey(internal(solstep), :V) && copyto!(internal(solstep).V, cache.V)
    haskey(internal(solstep), :Y) && copyto!(internal(solstep).Y, cache.Y)
end

"""
Set the projection parameter `λ` and recompute the working tableau `ā = a + λ A`.
Both live in the `DT` cache, since `λ` is real-valued and constant with respect to
the nonlinear solver unknowns.
"""
function update_tableau!(int::GeometricIntegrator{<:PGLRK}, λ)
    cache(int).λ = λ
    getTableauPGLRK(tableau(int), λ, cache(int).ā)
    return cache(int).ā
end

function initial_guess!(sol, history, params, int::GeometricIntegrator{<:PGLRK})
    local x = nlsolution(int)
    local D = length(cache(int).q̃)

    # compute initial guess for the internal stages
    for i in eachstage(int)
        soltmp = (
            t = history[1].t + timestep(int) * tableau(int).c[i],
            q = cache(int).Q[i],
            q̇ = cache(int).V[i]
        )
        solutionstep!(soltmp, history, problem(int), iguess(int))
    end

    # assemble the solution vector, which holds Y = a V (no Δt factor)
    for i in eachstage(int)
        offset = D * (i - 1)
        for k in 1:D
            x[offset + k] = 0
            for j in eachstage(int)
                x[offset + k] += tableau(int).a[i, j] * cache(int).V[j][k]
            end
        end
    end

    # remember it: every trial λ must start the stage solve from the same point, or
    # `energy_residual!` becomes path-dependent and the root find wanders
    copyto!(cache(int).x₀, x)
end

function components!(x::AbstractVector{ST}, sol, params, int::GeometricIntegrator{<:PGLRK}) where {ST}
    local C = cache(int, ST)
    local D = length(C.q̃)

    # copy x to Y
    for i in eachindex(C.Y)
        for k in eachindex(C.Y[i])
            C.Y[i][k] = x[D * (i - 1) + k]
        end
    end

    # compute Q = q + Δt Y
    for i in eachindex(C.Q)
        for k in eachindex(C.Q[i])
            C.Q[i][k] = sol.q[k] + timestep(int) * C.Y[i][k]
        end
    end

    # compute V = v(Q)
    for i in eachindex(C.Q, C.V)
        tᵢ = sol.t + timestep(int) * (tableau(int).c[i] - 1)
        equations(int).v(C.V[i], tᵢ, C.Q[i], params)
    end

    # compute the candidate solution q = q + Δt b V
    for k in eachindex(C.q)
        y = zero(ST)
        for j in eachindex(C.V)
            y += tableau(int).b[j] * C.V[j][k]
        end
        C.q[k] = sol.q[k] + timestep(int) * y
    end
end

function residual!(b::AbstractVector{ST}, sol, params, int::GeometricIntegrator{<:PGLRK}) where {ST}
    local C = cache(int, ST)
    local D = length(C.q̃)

    # the λ-dependent tableau is real-valued and is read from the DT cache
    local ā = cache(int).ā

    # compute b = Y - a(λ) V. Note that `Y` here carries *no* Δt factor (unlike `FLRK`,
    # where the unknown is Y = Δt a V); the factor sits in `components!` instead.
    for i in eachindex(C.Y)
        for k in eachindex(C.Y[i])
            y = zero(ST)
            for j in eachindex(C.V)
                y += ā[i, j] * C.V[j][k]
            end
            b[D * (i - 1) + k] = C.Y[i][k] - y
        end
    end
end

function residual!(b::AbstractVector{ST}, x::AbstractVector{ST}, sol,
        params, int::GeometricIntegrator{<:PGLRK}) where {ST}
    @assert axes(x) == axes(b)
    components!(x, sol, params, int)
    residual!(b, sol, params, int)
end

"""
Solve the stage equations for a trial `λ` and return the energy residual
`h₀ - h(q_{n+1}(λ))`.

The stage solve is restarted from the λ-independent initial guess `x₀` on every call.
Warm-starting from the previous trial `λ` instead makes the returned residual depend
on the sequence of trials rather than on `λ` alone, so that the root find no longer
solves one scalar equation.

`statuses` holds the merged status of the stage solves so far, `nothing` before the first;
each call merges the status of its stage solve into it, so that `solve_λ!` reads the
status of every stage solve that `ITP` causes.
"""
function energy_residual!(λ, (sol, params, int, statuses))
    update_tableau!(int, λ)
    copyto!(nlsolution(int), cache(int).x₀)
    statuses[] = merge_status(statuses[], solve_step!(int, sol, params))
    components!(nlsolution(int), sol, params, int)
    cache(int).h = invariants(problem(int)).h(sol.t, cache(int).q, params)
    return cache(int).h₀ - cache(int).h
end

# `status` with the code `code`, and the four counts of `counts`: the iterations, the
# function calls, the step-rule failures and the Jacobian–vector products. `counts` is a
# merged status, whose counts `merge_status` sums and saturates.
function with_code_and_counts(code, counts::GeometricSolvers.SolverStatus{R},
        status::GeometricSolvers.SolverStatus{R}) where {R}
    GeometricSolvers.SolverStatus{R}(
        code, counts.f_calls, counts.iterations, status.fnorm, status.stepnorm,
        counts.step_failures, status.promoted, status.stationary, counts.jvp_calls,
        status.rank, status.nullnorm, status.gradratio, status.rate, status.contracted,
        status.reused)
end

# The status of a PGLRK step from the merged status `probes` of the stage solves before the
# final one and the status `final` of the final stage solve: the counts of both (iterations,
# function calls, step-rule failures and Jacobian–vector products), and the code and the
# other fields of `final`, unless `probes` ends the step (`NONFINITE` or `SINGULAR`), in
# which case it is `merge_status(probes, final)`, which keeps the code of `probes`.
function pglrk_step_status(probes::GeometricSolvers.SolverStatus{R},
        final::GeometricSolvers.SolverStatus{R}) where {R}
    merged = merge_status(probes, final)
    GeometricIntegratorsBase.isfatal(probes) && return merged
    return with_code_and_counts(final.code, merged, final)
end

# The options of `ITP` in `solve_λ!`: `ftol` is the only bound of its residual test
# (`f_reltol = 0`), and its width tolerance is `8eps(DT)` relative to `λmax`.
function pglrk_itp_options(ftol::DT) where {DT}
    GeometricSolvers.Options(DT; f_abstol = ftol, f_reltol = zero(DT),
        x_abstol = zero(DT), x_reltol = 8eps(DT))
end

"""
Determine the projection parameter `λ` as the root of the energy residual, solve the stage
equations at the accepted `λ`, and return the status of the step.

Returns at once with the status of the stage solve at `λ = 0` when the residual there is
within tolerance, and with that status and the code `NONFINITE` when the residual there is
`NaN` or `Inf`, as from a non-finite reference energy `h₀`. Otherwise GeometricSolvers'
`ITP` seeks the root in `[-λmax, +λmax]`:
on `SUCCESS` its root is accepted, also at `±λmax`; on `NONFINITE`, a residual that is `NaN`
or `Inf` at a trial `λ`, the step fails at once with the merged status of its stage solves
and the code `NONFINITE`; on every other code, among them `NOBRACKET` where the residual does
not change sign across the bracket, the step falls back to `λ = 0` (the plain Gauss method)
and is counted in `cache(int).nfallback`. The stage equations are then solved at the
accepted `λ` once more. The status of the step has the summed counts of the earlier solves
and this one, and the code of this one unless an earlier solve ended with `NONFINITE` or
`SINGULAR`. The status of `ITP` itself is not returned, so the residual norm of every
returned status, also of one with the code `NONFINITE`, is that of a stage solve, not that of
the energy residual.
"""
function solve_λ!(sol, params, int::GeometricIntegrator{<:PGLRK, <:AbstractProblemODE}, DT)
    local C = cache(int)
    local λmax = DT(method(int).λmax)
    local ftol = max(abs(C.h₀), one(DT)) * 8eps(DT)
    local probes = Ref{Union{Nothing, GeometricSolvers.SolverStatus{DT}}}(nothing)
    local args = (sol, params, int, probes)

    # a residual that is NaN or Inf at λ = 0, from a non-finite `h₀` or `h`, fails the step as
    # one inside the bracket does; `h₀` is then finite below, and so is `ftol`
    local r₀ = energy_residual!(zero(DT), args)
    if !isfinite(r₀)
        local solves = probes[]::GeometricSolvers.SolverStatus{DT}
        return with_code_and_counts(GeometricSolvers.NONFINITE, solves, solves)
    end

    # the unperturbed method may already conserve the energy to tolerance — in which case this
    # first probe *is* the solve the step keeps
    if abs(r₀) ≤ ftol
        return probes[]::GeometricSolvers.SolverStatus{DT}
    end

    # ITP evaluates both ends itself and returns NOBRACKET where they have one sign
    local options = pglrk_itp_options(ftol)
    λ, interval = GeometricSolvers.solve(
        GeometricSolvers.IntervalNonlinearProblem(energy_residual!),
        (-λmax, +λmax), GeometricSolvers.ITP(), args; options = options)

    if interval.code == GeometricSolvers.NONFINITE
        local solves = probes[]::GeometricSolvers.SolverStatus{DT}
        return with_code_and_counts(GeometricSolvers.NONFINITE, solves, solves)
    elseif interval.code != GeometricSolvers.SUCCESS
        @debug "PGLRK: no energy-conserving λ in [±$(λmax)]; falling back to plain Gauss."
        C.nfallback += 1
        λ = zero(DT)
    end

    # leave the cache consistent with the accepted λ, and keep the status of that solve
    local final = Ref{Union{Nothing, GeometricSolvers.SolverStatus{DT}}}(nothing)
    energy_residual!(λ, (sol, params, int, final))

    return pglrk_step_status(probes[]::GeometricSolvers.SolverStatus{DT},
        final[]::GeometricSolvers.SolverStatus{DT})
end

function update!(sol, params, int::GeometricIntegrator{<:PGLRK}, DT)
    # the accepted candidate is exactly the q whose energy was matched
    sol.q .= cache(int, DT).q
end

function integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:PGLRK, <:AbstractProblemODE})
    local DT = eltype(cache(int).q)

    # Reference energy, read from the problem's initial condition rather than latched on
    # the first step. Recomputing it costs one scalar evaluation against the ~10 nonlinear
    # stage solves below, and it removes a piece of mutable state whose invariant ("h₀
    # belongs to the initial condition this integrator was built for") would otherwise
    # hold only by construction. Evaluated with the step's own `params` so that a caller
    # varying parameters between runs stays correct. Note `ic.t` is a zero-dimensional
    # array and has to be indexed.
    local ic = initial_conditions(problem(int))
    cache(int).h₀ = invariants(problem(int)).h(ic.t[], ic.q, params)

    # determine λ from the energy-conservation condition; this performs the stage
    # solves and leaves the cache consistent with the accepted λ
    status = solve_λ!(sol, params, int, DT)

    # compute the final update
    update!(sol, params, int, DT)

    return status
end
