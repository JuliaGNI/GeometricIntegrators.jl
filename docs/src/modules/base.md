# Base

The core integrator interface and basic integrators are implemented and documented in [GeometricIntegratorsBase.jl](https://JuliaGNI.github.io/GeometricIntegratorsBase.jl/stable/):

* [`GeometricMethod`](@extref GeometricIntegratorsBase.GeometricMethod) and [`ProjectionMethod`](@extref GeometricIntegratorsBase.ProjectionMethod)
* [`AbstractGeometricIntegrator`](@extref GeometricIntegratorsBase.AbstractGeometricIntegrator), [`GeometricIntegrator`](@extref GeometricIntegratorsBase.GeometricIntegrator), and [`IntegratorRun`](@extref GeometricIntegratorsBase.IntegratorRun)
* [`CacheDict`](@extref GeometricIntegratorsBase.CacheDict) and [`SolutionStep`](@extref GeometricIntegratorsBase.SolutionStep)
* [`ExplicitEuler`](@extref GeometricIntegratorsBase.ExplicitEuler) and [`ImplicitEuler`](@extref GeometricIntegratorsBase.ImplicitEuler)

The state variables and states below are implemented and documented in [GeometricBase.jl](https://JuliaGNI.github.io/GeometricBase.jl/stable/).

## State Variables

* [`AbstractVariable`](@extref GeometricBase.AbstractVariable)
* [`AbstractScalarVariable`](@extref GeometricBase.AbstractScalarVariable)
* [`AbstractStateVariable`](@extref GeometricBase.AbstractStateVariable)
* [`StateVariable`](@extref GeometricBase.StateVariable)
* [`StateVector`](@extref GeometricBase.StateVector)

## State

* [`State`](@extref GeometricBase.State)
* [`HistoryState`](@extref GeometricBase.HistoryState)
