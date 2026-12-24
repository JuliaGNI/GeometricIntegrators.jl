
"""
[`VPRK`](@ref) integrator with projection on internal stages. It is not available: its
projection has no implementation for the current integrator interface, so every call throws an
`ArgumentError` before it reads its arguments (known issue K5). Release `v0.11.4` is the last
release that runs it.
"""
function VPRKpInternal(args...; kwargs...)
    throw(ArgumentError("VPRKpInternal is not available: its projection is not ported to the current integrator interface (known issue K5 of GeometricIntegrators); release v0.11.4 is the last release that runs it"))
end

"[`VPRK`](@ref) integrator with Midpoint projection"
VPRKpMidpoint(method::VPRKMethod; kwargs...) = MidpointProjection(method; kwargs...)

"""
[`VPRK`](@ref) integrator with projection on secondary constraint. It is deprecated and has no
implementation, so every call throws an `ArgumentError` before it reads its arguments. The
replacement is
[`GeometricIntegrators.SPARK.VSPARKsecondary`](@ref Main.GeometricIntegrators.SPARK.VSPARKsecondary),
built by a tableau such as `GeometricIntegrators.SPARK.TableauVSPARKLobattoIIIAB(2)`, with 2 the
number of stages, and applied to an `LDAEProblem`. The replacement rejects an `LODEProblem`, and
it expects the function `f` of the problem to be ``- \\nabla H``.
"""
function VPRKpSecondary(args...; kwargs...)
    throw(ArgumentError("VPRKpSecondary is deprecated and has no implementation; use GeometricIntegrators.SPARK.VSPARKsecondary instead, built by a tableau such as GeometricIntegrators.SPARK.TableauVSPARKLobattoIIIAB(2), with 2 the number of stages, and applied to an LDAEProblem"))
end

"[`VPRK`](@ref) integrator with standard projection"
VPRKpStandard(method::VPRKMethod) = PostProjection(method)

"[`VPRK`](@ref) integrator with symmetric projection"
VPRKpSymmetric(method::VPRKMethod; kwargs...) = SymmetricProjection(method; kwargs...)

"[`VPRK`](@ref) integrator with symplectic projection"
VPRKpSymplectic(method::VPRKMethod; kwargs...) = SymplecticProjection(method; kwargs...)

"[`VPRK`](@ref) integrator with variational projection, the same method as [`VPRKpVariationalP`](@ref)"
VPRKpVariational(method::VPRKMethod) = VariationalProjectionOnP(method)

"[`VPRK`](@ref) integrator with variational projection on P"
VPRKpVariationalP(method::VPRKMethod) = VariationalProjectionOnP(method)

"[`VPRK`](@ref) integrator with variational projection on Q"
VPRKpVariationalQ(method::VPRKMethod) = VariationalProjectionOnQ(method)

VPRKpMidpoint(args...; kwargs...) = MidpointProjection(VPRK(args...); kwargs...)
VPRKpStandard(args...; kwargs...) = PostProjection(VPRK(args...; kwargs...))
VPRKpSymmetric(args...; kwargs...) = SymmetricProjection(VPRK(args...); kwargs...)
VPRKpSymplectic(args...; kwargs...) = SymplecticProjection(VPRK(args...); kwargs...)
VPRKpVariational(args...; kwargs...) = VariationalProjectionOnP(VPRK(args...; kwargs...))
VPRKpVariationalP(args...; kwargs...) = VariationalProjectionOnP(VPRK(args...; kwargs...))
VPRKpVariationalQ(args...; kwargs...) = VariationalProjectionOnQ(VPRK(args...; kwargs...))
