using GeometricIntegrators
using ExplicitImports
using Test

const NON_PUBLIC_IMPORTS = (
    # GeometricIntegratorsBase
    :CacheType,
    :DAEMethod,
    :DELEIntegratorCache,
    :DELEMethod,
    :HDAEMethod,
    :HODEMethod,
    :IDAEIntegratorCache,
    :IDAEMethod,
    :IODEIntegratorCache,
    :IODEMethod,
    :LDAEMethod,
    :LODEMethod,
    :ODEIntegratorCache,
    :ODEMethod,
    :PDAEMethod,
    :PODEIntegratorCache,
    :PODEMethod,
    :ProjectionMethod,
    :SODEMethod,
    :caches,
    :components!,
    :copy_internal_variables!,
    :default_options,
    :hasnullvector,
    :iguess,
    :implicit_update,
    :initial_guess!,
    :internal,
    :method,
    :residual!,
    :solver,
    :solversize,
    # RungeKutta
    :AbstractTableau,
    :eachstage,
    :nstages,
    # RungeKutta.Tableaus
    :lobatto_nullvector
)

const NON_PUBLIC_QUALIFIED = (
    # Base
    :TwicePrecision,
    :mightalias,
    :unalias,
    # ForwardDiff
    :Chunk,
    :Dual,
    :JacobianConfig,
    :Tag,
    :gradient!,
    :jacobian!,
    :partials,
    :pickchunksize,
    :value,
    # GeometricIntegratorsBase
    :check_coefficient_arguments,
    :isfatal,
    :solver_options,
    :step_solution,
    :symplecticity_conditions,
    # RungeKutta
    :eachstage,
    :nstages
)

@testset "ExplicitImports" begin
    test_explicit_imports(GeometricIntegrators;
        # the package brings its dependencies in with `using`, and re-exports them
        no_implicit_imports = false,
        all_explicit_imports_are_public = (; ignore = NON_PUBLIC_IMPORTS),
        all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED))
end
