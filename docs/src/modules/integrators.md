# Integrators


## Geometric Integrator

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = [
            "integrators/integrator.jl",
            "integrators/solver_defaults.jl",
        ]
```

## Initial Guesses

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = [
            "initial_guess/initial_guess.jl",
          ]
```

## Runge-Kutta Integrators

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = ["integrators/rk/abstract.jl",
           "integrators/rk/common.jl",
           "integrators/rk/tableaus.jl",
           "integrators/rk/updates.jl",
           "integrators/rk/integrators_erk.jl",
           "integrators/rk/integrators_irk.jl",
           "integrators/rk/integrators_irk_implicit.jl",
           "integrators/rk/integrators_dirk.jl",
           "integrators/rk/integrators_eprk.jl",
           "integrators/rk/integrators_iprk.jl",
           "integrators/rk/integrators_iprk_implicit.jl",
           "integrators/rk/methods.jl",
           "integrators/rk/coefficients_pglrk.jl",
           "integrators/rk/integrators_flrk.jl",
           "integrators/rk/integrators_pglrk.jl",
          ]
```

## Variational Integrators

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = [
            "integrators/vi/deleqs.jl",
            "integrators/vi/deleqs_methods.jl",
            "integrators/vi/vi_methods.jl",
            "integrators/vi/position_momentum_midpoint.jl",
            "integrators/vi/position_momentum_trapezoidal.jl",
            "integrators/vi/vprk_integrator.jl",
            "integrators/vi/vprk_methods.jl",
            "integrators/vi/vprk_ptableau.jl",
        ]
```

## Degenerate Variational Integrators

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = [
            "integrators/dvi/dvi_euler.jl",
            "integrators/dvi/dvi_midpoint.jl",
            "integrators/dvi/dvi_trapezoidal.jl",
            "integrators/dvi/dvrk.jl",
        ]
```

## Galerkin Variational Integrators

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = ["integrators/cgvi/integrators_cgvi_common.jl",
           "integrators/cgvi/integrators_cgvi.jl",
           "integrators/cgvi/integrators_cgvi_nodal.jl",
           "integrators/dgvi/integrators_dgvi_common.jl",
           "integrators/dgvi/integrators_dgvi.jl",
           "integrators/dgvi/integrators_dgvi_path_integral.jl",
           "integrators/dgvi/integrators_dgvi_projection_initial.jl",
           "integrators/dgvi/integrators_dgvi_projection_final.jl",
           "integrators/dgvi/integrators_dgvi_experimental.jl"]
```

## Hamilton-Pontryagin Integrators

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = [
            "integrators/hpi/hpi_midpoint.jl",
            "integrators/hpi/hpi_trapezoidal.jl",
        ]
```

## Averaged Vector Field Integrators

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = [
            "integrators/avf/avf_method.jl",
            "integrators/avf/avf_integrator.jl",
            "integrators/avf/avf4_method.jl",
            "integrators/avf/avf4_integrator.jl",
        ]
```

## Discrete-Gradient Rules

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = [
            "integrators/dg/dg_common.jl",
            "integrators/dg/gonzalez_gradient.jl",
            "integrators/dg/mean_value_gradient.jl",
            "integrators/dg/itoh_abe_gradient.jl",
        ]
```

## Discrete-Gradient Integrators

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = [
            "integrators/dg/dg_method.jl",
            "integrators/dg/dg_integrator.jl",
            "integrators/dg/dg_poisson_integrator.jl",
            "integrators/dg/dg_metriplectic_integrator.jl",
        ]
```

## Splitting and Composition Methods

```@autodocs
Modules = [GeometricIntegrators.Integrators]
Pages   = [
            "integrators/splitting/exact_solution.jl",
            "integrators/splitting/splitting_coefficients.jl",
            "integrators/splitting/splitting_methods.jl",
            "integrators/splitting/splitting_integrator.jl",
            "integrators/splitting/composition_integrator.jl",
            "integrators/splitting/composition_methods.jl",
            "integrators/splitting/extended_phase_space.jl",
            "integrators/splitting/ridge_splitting.jl",
        ]
```
