using GeometricIntegrators
using GeometricIntegrators.Integrators: coefficients
using Test

@testset "$(rpad("Splitting Methods",80))" begin

    # instantiate all splitting methods

    @test typeof(coefficients(StrangA())) <: SplittingCoefficientsGeneral{Float64}
    @test typeof(coefficients(StrangB())) <: SplittingCoefficientsGeneral{Float64}

    @test typeof(coefficients(LieA())) <: SplittingCoefficientsNonSymmetric{Float64}
    @test typeof(coefficients(LieB())) <: SplittingCoefficientsNonSymmetric{Float64}
    @test typeof(coefficients(Strang())) <: SplittingCoefficientsNonSymmetric{Float64}
    @test typeof(coefficients(McLachlan2())) <: SplittingCoefficientsNonSymmetric{Float64}
    @test typeof(coefficients(McLachlan4())) <: SplittingCoefficientsNonSymmetric{Float64}

    @test typeof(coefficients(TripleJump())) <: SplittingCoefficientsSS{Float64}
    @test typeof(coefficients(SuzukiFractal())) <: SplittingCoefficientsSS{Float64}
    @test typeof(coefficients(Yoshida6())) <: SplittingCoefficientsSS{Float64}
    @test typeof(coefficients(Yoshida8())) <: SplittingCoefficientsSS{Float64}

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
