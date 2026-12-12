# `merge_status(a, b)` is the status of a step that solves more than once: `a` is the status of
# the solves so far, `b` that of the next solve, each a `GeometricSolvers.SolverStatus` or
# `nothing`, the status of a step without a solver. The merged status counts the iterations, the
# residual evaluations, the Jacobian–vector products and the step-rule failures of both, each
# count but the iterations saturated at the largest value of its field, as in GeometricSolvers,
# and holds the larger residual norm, `NaN` where either is `NaN`. Its code and its other
# fields are those of `b` where `b` ends the step (`NONFINITE` or `SINGULAR`), else those of `a`
# where `a` failed, else those of `b`. Folded over the solves of a step in their order, it so keeps
# the code of the first failure, unless a later solve ends the step: that code replaces it, as in
# the run loop of GeometricIntegratorsBase.
merge_status(::Nothing, b::Union{Nothing, GeometricSolvers.SolverStatus}) = b
merge_status(a::GeometricSolvers.SolverStatus, ::Nothing) = a

function merge_status(
        a::GeometricSolvers.SolverStatus{R}, b::GeometricSolvers.SolverStatus{R}) where {R}
    kept = GeometricIntegratorsBase.isfatal(b) ? b :
           a.code == GeometricSolvers.SUCCESS ? b : a
    return GeometricSolvers.SolverStatus{R}(
        kept.code, satadd(a.f_calls, b.f_calls), a.iterations + b.iterations,
        max(a.fnorm, b.fnorm), kept.stepnorm, satadd(a.step_failures, b.step_failures),
        kept.promoted, kept.stationary, satadd(a.jvp_calls, b.jvp_calls),
        kept.rank, kept.nullnorm, kept.gradratio, kept.rate, kept.contracted, kept.reused)
end

# the sum of two counts, saturated at the largest value of their type
satadd(x::T, y::T) where {T <: Integer} = T(min(widen(x) + widen(y), typemax(T)))
