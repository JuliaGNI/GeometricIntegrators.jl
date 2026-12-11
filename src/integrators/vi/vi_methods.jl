
abstract type VIMethod <: LODEMethod end

isiodemethod(::Union{VIMethod, Type{<:VIMethod}}) = true

default_solver(::VIMethod) = GeometricSolvers.Newton()
default_iguess(::VIMethod) = HermiteExtrapolation()
