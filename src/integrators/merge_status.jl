# `merge_status(a, b)` is the status of a step that solves more than once: `a` is the status of
# the solves so far, `b` that of the next solve, each a `GeometricSolvers.SolverStatus` or
# `nothing`, the status of a step without a solver. The merged status counts the iterations and
# the residual evaluations of both, saturated at `typemax(Int16)` as the field of GeometricSolvers
# is, and holds the larger residual norm, `NaN` where either is `NaN`. Its code and its other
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
    f_calls = Int16(min(Int(a.f_calls) + Int(b.f_calls), Int(typemax(Int16))))
    return GeometricSolvers.SolverStatus{R}(
        kept.code, f_calls, a.iterations + b.iterations, max(a.fnorm, b.fnorm),
        kept.stepnorm, kept.step_failures, kept.promoted, kept.stationary, kept.jvp_calls,
        kept.rank, kept.nullnorm, kept.gradratio, kept.rate, kept.contracted, kept.reused)
end
