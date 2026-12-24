"""
    VariationalProjection(method::GeometricMethod)

Variational projection of `method`. It is the projection on P, so it builds the same projected
method as `VariationalProjectionOnP(method)`.
"""
VariationalProjection(method::GeometricMethod) = VariationalProjectionOnP(method)
