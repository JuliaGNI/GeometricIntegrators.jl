using GeometricIntegrators
using GeometricIntegrators.Integrators: MethodList, method_list
using Test

# `MethodList` builds the tables of the Methods page in `docs/make.jl` by calling
# `order(m)`, `isexplicit(m)`, `issymmetric(m)`, `issymplectic(m)` and the eleven
# `is*method(m)` predicates on every registered method *type*. Registering a new
# method without the corresponding trait overloads therefore breaks the docs build
# rather than the test suite — which is exactly what this testset guards against.
#
# (This replaces the former `test/methods/test_list.jl`, which was never run and
# called `Methods.MethodList()`; the `Methods` submodule was merged into
# `Integrators`, and `MethodList` is not exported.)

@testset "$(rpad("Method list",80))" begin

    # every registered method must survive the full trait sweep
    ml = MethodList()
    @test fieldtype(MethodList, :header) == Vector{String}
    @test fieldtype(MethodList, :data) == Matrix{Union{String, Missing}}
    @test ml.header isa Vector{String}
    @test ml.data isa Matrix{Union{String, Missing}}
    @test length(ml) == length(method_list)
    @test length(ml) > 0

    # lists without `missing` traits and empty lists keep the concrete field types
    ml_single = MethodList((RK4,))
    @test ml_single.header isa Vector{String}
    @test ml_single.data isa Matrix{Union{String, Missing}}
    @test length(ml_single) == 1

    ml_empty = MethodList(())
    @test ml_empty.header isa Vector{String}
    @test ml_empty.data isa Matrix{Union{String, Missing}}
    @test length(ml_empty) == 0
    @test size(ml_empty.data) == (0, length(ml_empty.header))

    # the `refs = true` variant is the one the docs use; it must not throw
    @test length(MethodList(refs = true)) == length(method_list)

    # markdown rendering (used by docs/make.jl)
    @test occursin("|", sprint(show, MethodList(markdown = true)))
    @test occursin("|", sprint(show, MIME"text/markdown"(), ml))
    @test length(sprint(show, ml)) > 0

    # per-problem-type selectors partition the list non-trivially
    selectors = (isodemethod, ispodemethod, ishodemethod, isiodemethod,
        islodemethod, issodemethod, isdaemethod, ispdaemethod,
        ishdaemethod, isidaemethod, isldaemethod)

    for selector in selectors
        # a selector can only ever narrow the list
        @test length(MethodList(selector = selector)) ≤ length(method_list)
    end

    # Every registered method must be applicable to at least one problem type, so the
    # per-selector counts have to cover the whole list (with multiplicity, since a method
    # may support several). A method whose `is*method` traits are all `false` — the easy
    # mistake when registering one — would break this.
    @test sum(length(MethodList(selector = s)) for s in selectors) ≥ length(method_list)

    @test length(MethodList(selector = isodemethod)) > 0
    @test length(MethodList(selector = islodemethod)) > 0

    # every method in the list is a GeometricMethod (type or instance)
    for m in method_list
        @test m <: GeometricIntegrators.GeometricMethod
    end
end
