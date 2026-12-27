
# The projection parameter of a tableau is R(∞), the limit of its stability function, computed
# from the coefficients by `RungeKutta.stability_at_infinity` in the element type of the tableau;
# the field `R∞` of the tableau is not read. For a partitioned tableau it is the value of `tab.q`
# where the values of `tab.q` and `tab.p` agree within `_projection_tolerance(T)`. An infinite or
# `NaN` value, or a pair whose values differ, gives no parameter: the projected method then needs
# the parameter as the keyword `R∞`.
_projection_tolerance(::Type{T}) where {T <: AbstractFloat} = 32 * eps(T)
_projection_tolerance(::Type{T}) where {T} = zero(T)

function _check_projection_parameter(R, name)
    isfinite(R) || throw(ArgumentError(
        "the projection parameter R(∞) of tableau $(name) is $(R), which is not finite; " *
        "pass the projection parameter as the keyword R∞ of SymmetricProjection, " *
        "MidpointProjection, SymplecticProjection, VPRKpSymmetric, VPRKpMidpoint, " *
        "VPRKpSymplectic or VPRKpInternal"))
    return R
end

function projection_parameter(tab::Tableau)
    _check_projection_parameter(RungeKutta.stability_at_infinity(tab), tab.name)
end

function projection_parameter(tab::PartitionedTableau{T}) where {T}
    Rq = _check_projection_parameter(RungeKutta.stability_at_infinity(tab.q), tab.name)
    Rp = RungeKutta.stability_at_infinity(tab.p)
    abs(Rq - Rp) ≤ _projection_tolerance(T) || throw(ArgumentError(
        "the projection parameters R(∞) of the tableaus q and p of $(tab.name) are $(Rq) " *
        "and $(Rp), which differ; pass the projection parameter as the keyword R∞ of " *
        "SymmetricProjection, MidpointProjection, SymplecticProjection, VPRKpSymmetric, " *
        "VPRKpMidpoint, VPRKpSymplectic or VPRKpInternal"))
    return Rq
end

function _projection_weights(RU, RG, R∞ = 1)
    DT = promote_type(eltype(RU), eltype(RG), typeof(R∞))
    RU = Vector{DT}([RU[1], R∞ * RU[2]])
    RG = Vector{DT}([RG[1], R∞ * RG[2]])
    return (DT, RU, RG)
end

# Marks a projection parameter that the method constructor took from the tableau, not from the
# caller; `resolve_projection` may replace such a parameter once the problem is known.
struct TableauParameter end

# Copy the initial guess of the parent method into the parent part `x̄` of the solution vector of
# the projection. An explicit parent method solves no nonlinear system: its `nlsolution` is
# `missing` and its `solversize` is zero, so `x̄` is empty and there is nothing to copy.
_copy_parent_nlsolution!(x̄, x::AbstractVector) = x̄ .= x
function _copy_parent_nlsolution!(x̄, ::Missing)
    @assert isempty(x̄)
    return x̄
end

function project!(
        solstep::SolutionStep{ODE}, problem::EquationProblem, ::ProjectionMethod, U, G, λ)
    update!(solstep, U, timestep(problem))
end

function project!(
        solstep::SolutionStep{DAE}, problem::EquationProblem, ::ProjectionMethod, U, G, λ)
    update!(solstep, U, λ, timestep(problem))
end

function project!(
        solstep::SolutionStep{PODE}, problem::EquationProblem, ::ProjectionMethod, U, G, λ)
    update!(solstep, U, G, timestep(problem))
end

function project!(
        solstep::SolutionStep{PDAE}, problem::EquationProblem, ::ProjectionMethod, U, G, λ)
    update!(solstep, U, G, λ, timestep(problem))
end
