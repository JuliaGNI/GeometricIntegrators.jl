using GeometricIntegrators
using GeometricIntegrators.Integrators: coefficients, tableau
using Test

import GeometricBase
import GeometricIntegratorsBase

const PRECISIONS = (Float32, Float64, BigFloat)

const GENERAL = (StrangA(), StrangB())
const NONSYMMETRIC = (McLachlan2(), McLachlan4())
const SYMMETRIC = (TripleJump(), SuzukiFractal(), Yoshida6(), Yoshida8())
const CATALOG = (GENERAL..., NONSYMMETRIC..., SYMMETRIC...)

# the numbers of pieces for which a method has coefficients
pieces(::Union{StrangA, StrangB}) = (2,)
pieces(::AbstractSplittingMethod) = (1, 2, 3)

# the message of the exception that `f` throws, which must be an `ArgumentError`
function argument_error(f)
    try
        f()
    catch e
        e isa ArgumentError || rethrow()
        return e.msg
    end
    return nothing
end

@testset "$(rpad("Splitting infrastructure",80))" begin
    exported = names(GeometricIntegrators)
    for name in (:AbstractSplittingMethod, :AbstractCompositionMethod, :Splitting,
        :SplittingCache, :Composition, :CompositionIntegrator, :ExactSolution,
        :LieA, :LieB, :Strang, :Marchuk)
        # the name resolves in this module, which only has `using GeometricIntegrators`
        @test getglobal(@__MODULE__, name) === getglobal(GeometricIntegratorsBase, name)
        @test parentmodule(getglobal(GeometricIntegrators, name)) ===
              GeometricIntegratorsBase
        @test name in exported
    end

    @test GeometricIntegrators.Integrators.merge_status ===
          GeometricIntegratorsBase.merge_status
    @test GeometricIntegrators.Integrators.coefficients === GeometricBase.coefficients
end

@testset "$(rpad("Orders of the splitting methods",80))" begin
    for (M, p) in (
        (LieA, 1),
        (LieB, 1),
        (Strang, 2),
        (Marchuk, 2),
        (StrangA, 2),
        (StrangB, 2),
        (McLachlan2, 2),
        (McLachlan4, 4),
        (TripleJump, 4),
        (SuzukiFractal, 4),
        (Yoshida6, 6),
        (Yoshida8, 8)
    )
        @test order(M()) == p
        @test order(M) == p
    end
end

@testset "$(rpad("Tableaus of the splitting methods",80))" begin
    for (methods, Tab) in ((GENERAL, SplittingCoefficientsGeneral),
        (NONSYMMETRIC, SplittingCoefficientsNonSymmetric),
        (SYMMETRIC, SplittingCoefficientsSS))
        for m in methods
            @test tableau(m) isa Tab{Float64}
            for T in PRECISIONS
                @test tableau(m, T) isa Tab{T}
            end
        end
    end
end

@testset "$(rpad("Coefficients of the splitting methods",80))" begin
    for m in CATALOG, r in pieces(m), T in PRECISIONS
        f, c = coefficients(m, r, T)
        @test f isa Vector{Int}
        @test c isa Vector{T}
        @test length(f) == length(c)
        @test !any(iszero, c)
        @test sort(unique(f)) == 1:r
        for i in 1:r
            @test abs(sum(c[f .== i]) - 1) ≤ 8 * eps(T)
        end

        # a symmetric method
        @test f == reverse(f)
        @test c == reverse(c)

        T == Float64 && @test coefficients(m, r) == (f, c)
    end

    @test coefficients(StrangA(), 2) == ([1, 2, 1], [0.5, 1.0, 0.5])
    @test coefficients(StrangB(), 2) == ([2, 1, 2], [0.5, 1.0, 0.5])
    @test coefficients(McLachlan2(), 3)[1] == [1:3; 3:-1:1; 1:3; 3:-1:1]
    @test coefficients(TripleJump(), 3)[1] == repeat([1:3; 3:-1:1], 3)
end

@testset "$(rpad("Halves of the symmetric compositions",80))" begin
    for (m, s) in zip(SYMMETRIC, (3, 5, 7, 15)), T in PRECISIONS

        a = tableau(m, T).a
        γ = [a; a[(end - 1):-1:1]]

        # one piece takes each weight in one stage
        f, c = coefficients(m, 1, T)
        @test length(c) == s
        @test f == ones(Int, s)
        @test c == γ

        # several pieces take each weight in two sweeps of half its length
        f, c = coefficients(m, 2, T)
        @test length(c) == 4s
        @test f == repeat([1, 2, 2, 1], s)
        @test c == repeat(γ ./ 2; inner = 4)
    end

    for T in PRECISIONS
        γ = T(1 / (2 - 2^(one(BigFloat) / 3)))
        @test coefficients(TripleJump(), 1, T)[2] ≈ [γ, 1 - 2γ, γ] rtol=8 * eps(T)
        γ = T(1 / (4 - 4^(one(BigFloat) / 3)))
        @test coefficients(SuzukiFractal(), 1, T)[2] ≈ [γ, γ, 1 - 4γ, γ, γ] rtol=8 * eps(T)
    end
end

@testset "$(rpad("Stages of zero weight",80))" begin
    for T in PRECISIONS
        o, z, h = one(T), zero(T), one(T) / 2
        for (r, t, f, c) in (
            (2, SplittingCoefficientsGeneral(:t, 1, [o, z], [z, o]), [1, 2], [o, o]),
            (2, SplittingCoefficientsNonSymmetric(:t, 1, [o], [z]), [1, 2], [o, o]),
            (2, SplittingCoefficientsGS(:t, 1, [h], [z]), [1, 2, 2, 1], [h, h, h, h]),
            (2, SplittingCoefficientsSS(:t, 1, [h, z]),
            repeat([1, 2, 2, 1], 2), fill(h / 2, 8)),
            (1, SplittingCoefficientsSS(:t, 1, [h, z]), [1, 1], [h, h]))
            @test coefficients(r, t) == (f, c)
            @test coefficients(r, t)[2] isa Vector{T}
        end
    end
end

@testset "$(rpad("Order conditions in BigFloat",80))" begin
    setprecision(BigFloat, 256) do
        # the sum of the cubes of the weights of a symmetric composition vanishes for order 4
        for (m, tolerance) in ((TripleJump(), 1e-70), (SuzukiFractal(), 1e-70),
            (McLachlan4(), 1e-70), (Yoshida6(), 1e-24), (Yoshida8(), 1e-16))
            c = coefficients(m, 1, BigFloat)[2]
            @test abs(sum(c .^ 3)) < tolerance
        end
        @test abs(sum(coefficients(McLachlan2(), 1, BigFloat)[2]) - 1) < 1e-70
        @test isapprox(tableau(McLachlan2(), BigFloat).a[1], parse(BigFloat, "0.1932");
            rtol = 8 * eps(BigFloat))
    end
end

@testset "$(rpad("Refused arguments of the coefficients",80))" begin
    for m in CATALOG
        for T in (Float32, Float64)
            for r in (0, -1, true)
                @test_throws r"^ArgumentError: the number of pieces must be" coefficients(m, r, T)
            end
            @test_throws r"^ArgumentError: \w+ defines no coefficients for 2 pieces of the type Int32$" coefficients(
                m, Int32(2), T)
        end
        for T in (Any, Real, AbstractFloat, Int, Bool)
            @test_throws r"^ArgumentError: the type of the weights must be" coefficients(m, 2, T)
        end
    end

    for (m, name) in ((StrangA(), "StrangSplittingA"), (StrangB(), "StrangSplittingB"))
        for r in (1, 3)
            msg = argument_error(() -> coefficients(m, r))
            @test occursin(name, msg)
            @test occursin(Regex("\\b$(r)\\b"), msg)
        end
    end

    # a problem with three pieces, each with a constant vector field
    v = (v, t, q, params) -> v .= 1
    flow = (q, t, q̄, t̄, params) -> q .= q̄ .+ (t - t̄)
    sode = SODEProblem((v, v, v), (flow, flow, flow), (0.0, 1.0), 0.5, [0.0])
    @test integrate(sode, TripleJump()).q[end] ≈ [3.0]
    @test argument_error(() -> integrate(sode, StrangA())) ==
          argument_error(() -> coefficients(StrangA(), 3))
end

@testset "$(rpad("Traits of the splitting methods",80))" begin
    for m in CATALOG
        @test issymmetric(m) === true
        @test issymmetric(typeof(m)) === true
        @test isexplicit(typeof(m)) === true
        @test isimplicit(typeof(m)) === false
    end
    for m in (LieA(), LieB())
        @test issymmetric(m) === false
    end
end
