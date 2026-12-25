# Problem Types

The problem data structures are implemented and documented in [GeometricEquations.jl](https://JuliaGNI.github.io/GeometricEquations.jl/stable/).
Each problem type is derived from [`GeometricProblem`](@extref GeometricEquations.GeometricProblem).

## Geometric Equation Problems

* [`GeometricProblem`](@extref GeometricEquations.GeometricProblem)
* [`EquationProblem`](@extref GeometricEquations.EquationProblem)
* [`EnsembleProblem`](@extref GeometricEquations.EnsembleProblem)

## Ordinary Differential Equations

* [`ODEProblem`](@extref GeometricEquations.ODEProblem)
* [`PODEProblem`](@extref GeometricEquations.PODEProblem)
* [`HODEProblem`](@extref GeometricEquations.HODEProblem)
* [`IODEProblem`](@extref GeometricEquations.IODEProblem)
* [`LODEProblem`](@extref GeometricEquations.LODEProblem)
* [`SODEProblem`](@extref GeometricEquations.SODEProblem)

## Differential Algebraic Equations

* [`DAEProblem`](@extref GeometricEquations.DAEProblem)
* [`PDAEProblem`](@extref GeometricEquations.PDAEProblem)
* [`HDAEProblem`](@extref GeometricEquations.HDAEProblem)
* [`IDAEProblem`](@extref GeometricEquations.IDAEProblem)
* [`LDAEProblem`](@extref GeometricEquations.LDAEProblem)

## Stochastic Differential Equations

* [`SDEProblem`](@extref GeometricEquations.SDEProblem)
* [`PSDEProblem`](@extref GeometricEquations.PSDEProblem)
* [`SPSDEProblem`](@extref GeometricEquations.SPSDEProblem)

## Stochastic Processes

The driving process of a stochastic problem, passed as its `noise` argument.

* [`WienerProcess`](@extref GeometricEquations.WienerProcess)
* [`GridProcess`](@extref GeometricEquations.GridProcess)

## Discrete Equations

* [`DELEProblem`](@extref GeometricEquations.DELEProblem)
