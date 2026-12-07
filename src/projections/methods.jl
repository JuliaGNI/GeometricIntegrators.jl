struct InternalStageProjection <: ProjectionMethod end
struct LegendreProjection <: ProjectionMethod end
struct SecondaryProjection <: ProjectionMethod end

function InternalStageProjection(method::GeometricMethod)
    ProjectedMethod(InternalStageProjection(), method)
end
LegendreProjection(method::GeometricMethod) = ProjectedMethod(LegendreProjection(), method)
function SecondaryProjection(method::GeometricMethod)
    ProjectedMethod(SecondaryProjection(), method)
end
"""
    VariationalProjection(method::GeometricMethod)

Variational projection of `method`. It is the projection on P, so it builds the same projected
method as `VariationalProjectionOnP(method)`.
"""
VariationalProjection(method::GeometricMethod) = VariationalProjectionOnP(method)
