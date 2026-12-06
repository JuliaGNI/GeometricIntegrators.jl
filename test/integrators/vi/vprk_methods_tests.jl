using GeometricIntegrators
using GeometricIntegrators.Integrators
using GeometricProblems.HarmonicOscillator
using Test

using GeometricIntegrators.Integrators: VPRK, VPRKMethod

iode = iodeproblem()
lode = lodeproblem()

@testset "$(rpad("Variational Partitioned Runge-Kutta Methods",80))" begin

    # With RungeKutta 0.7, `VPRKGauss(1)` and `VPSRK3()` report the order of
    # `Gauss(1)` and `SRK3()`, 2 and 4, but the two equalities below still fail.
    # `VPRK(<plain method>)` sets `R∞ = -1` on its `PartitionedTableau` and on its
    # `p` tableau, and the alias, built by `SymplecticPartitionedTableau`, leaves
    # both `missing`; the tableau `==` compares `R∞`. For `SRK3`, the coefficients
    # of the `p` tableau also differ: one entry of `a` differs by 2 ULP, and the
    # alias has zero compensated-summation parts `â`, `b̂`, `ĉ` where the plain
    # method has nonzero ones up to 4E-17.
    # @test VPRK(SRK3()) == VPRK(VPSRK3())
    # @test VPRK(Gauss(1)) == VPRK(VPRKGauss(1))
    @test VPRK(RadauIIA(2)) == VPRK(VPRKRadauIIA(2))
    @test VPRK(RadauIIB(2)) == VPRK(VPRKRadauIIB(2))

    @test VPRK(VPRKLobattoIII(2)) == VPRK(VPRKLobattoIII(2))
    @test VPRK(VPRKLobattoIIIA(2)) == VPRK(VPRKLobattoIIIA(2))
    @test VPRK(VPRKLobattoIIIB(2)) == VPRK(VPRKLobattoIIIB(2))
    @test VPRK(VPRKLobattoIIIC(2)) == VPRK(VPRKLobattoIIIC(2))
    @test VPRK(VPRKLobattoIIID(2)) == VPRK(VPRKLobattoIIID(2))
    @test VPRK(VPRKLobattoIIIE(2)) == VPRK(VPRKLobattoIIIE(2))
    @test VPRK(VPRKLobattoIIIF(2)) == VPRK(VPRKLobattoIIIF(2))
    @test VPRK(VPRKLobattoIIIG(2)) == VPRK(VPRKLobattoIIIG(2))

    # @test VPRK(LobattoIIIAIIIB(2)) == VPRK(VPRKLobattoIIIAIIIB(2))
    # @test VPRK(LobattoIIIBIIIA(2)) == VPRK(VPRKLobattoIIIBIIIA(2))
    # @test VPRK(LobattoIIIAIIIĀ(2)) == VPRK(VPRKLobattoIIIAIIIĀ(2))
    # @test VPRK(LobattoIIIBIIIB̄(2)) == VPRK(VPRKLobattoIIIBIIIB̄(2))
    @test VPRK(LobattoIIICIIIC̄(2)) == VPRK(VPRKLobattoIIICIIIC̄(2))
    @test VPRK(LobattoIIIDIIID̄(2)) == VPRK(VPRKLobattoIIIDIIID̄(2))
    @test VPRK(LobattoIIIEIIIĒ(2)) == VPRK(VPRKLobattoIIIEIIIĒ(2))
    @test VPRK(LobattoIIIFIIIF̄(2)) == VPRK(VPRKLobattoIIIFIIIF̄(2))
    @test VPRK(LobattoIIIGIIIḠ(2)) == VPRK(VPRKLobattoIIIGIIIḠ(2))

    @test typeof(VPSRK3()) <: VPRKMethod

    @test typeof(VPRKGauss(1)) <: VPRKMethod
    @test typeof(VPRKGauss(2)) <: VPRKMethod
    @test typeof(VPRKGauss(3)) <: VPRKMethod
    @test typeof(VPRKGauss(4)) <: VPRKMethod

    @test typeof(VPRKRadauIIA(2)) <: VPRKMethod
    @test typeof(VPRKRadauIIA(3)) <: VPRKMethod
    @test typeof(VPRKRadauIIA(4)) <: VPRKMethod
    @test typeof(VPRKRadauIIA(5)) <: VPRKMethod

    @test typeof(VPRKRadauIIB(2)) <: VPRKMethod
    @test typeof(VPRKRadauIIB(3)) <: VPRKMethod
    @test typeof(VPRKRadauIIB(4)) <: VPRKMethod
    @test typeof(VPRKRadauIIB(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIII(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIII(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIII(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIII(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIA(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIA(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIA(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIA(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIB(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIB(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIB(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIB(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIC(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIC(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIC(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIC(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIID(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIID(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIID(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIID(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIE(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIE(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIE(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIE(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIF(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIF(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIF(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIF(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIG(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIG(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIG(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIG(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIAIIIB(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIAIIIB(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIAIIIB(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIAIIIB(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIBIIIA(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIBIIIA(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIBIIIA(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIBIIIA(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIAIIIĀ(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIAIIIĀ(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIAIIIĀ(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIAIIIĀ(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIBIIIB̄(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIBIIIB̄(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIBIIIB̄(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIBIIIB̄(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIICIIIC̄(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIICIIIC̄(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIICIIIC̄(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIICIIIC̄(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIC̄IIIC(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIC̄IIIC(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIC̄IIIC(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIC̄IIIC(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIDIIID̄(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIDIIID̄(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIDIIID̄(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIDIIID̄(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIEIIIĒ(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIEIIIĒ(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIEIIIĒ(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIEIIIĒ(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIFIIIF̄(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIFIIIF̄(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIFIIIF̄(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIFIIIF̄(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIF̄IIIF(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIF̄IIIF(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIF̄IIIF(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIF̄IIIF(5)) <: VPRKMethod

    @test typeof(VPRKLobattoIIIGIIIḠ(2)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIGIIIḠ(3)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIGIIIḠ(4)) <: VPRKMethod
    @test typeof(VPRKLobattoIIIGIIIḠ(5)) <: VPRKMethod

    @test typeof(GeometricIntegrator(iode, VPSRK3())) <: GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKGauss(2))) <: GeometricIntegrator{<:VPRK}

    @test typeof(GeometricIntegrator(iode, VPRKLobattoIII(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIA(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIB(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIC(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIID(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIE(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIF(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIG(2))) <:
          GeometricIntegrator{<:VPRK}

    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIAIIIB(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIBIIIA(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIAIIIĀ(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIBIIIB̄(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIICIIIC̄(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIC̄IIIC(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIDIIID̄(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIEIIIĒ(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIFIIIF̄(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIF̄IIIF(2))) <:
          GeometricIntegrator{<:VPRK}
    @test typeof(GeometricIntegrator(iode, VPRKLobattoIIIGIIIḠ(2))) <:
          GeometricIntegrator{<:VPRK}
end

@testset "$(rpad("Degenerate Variational Integrator Methods",80))" begin
    @test typeof(DVIA()) <: DVIMethod
    @test typeof(DVIB()) <: DVIMethod
    @test typeof(CMDVI()) <: DVIMethod
    @test typeof(CTDVI()) <: DVIMethod
end

@testset "$(rpad("Degenerate Variational Runge-Kutta Methods",80))" begin
    @test typeof(DVRK(Gauss(1))) <: DVIMethod
    @test typeof(DVRK(Gauss(2))) <: DVIMethod
end

@testset "$(rpad("VPRK methods in the time type of the problem",80))" begin
    # A named method is built in the problem's time type. Each coefficient lies within
    # `2eps(Float32)` of the `Float64` one, relative: RungeKutta computes the symplectic
    # conjugate of the Gauss tableau in `Float32`, from rounded coefficients (measured 1.4
    # ulp); the other coefficients and the null vector are rounded once (at most 0.5 ulp).
    # The Lobatto IIIA-IIIĀ pair has q and p tableaus that differ and a null vector, and in
    # both methods the nodes differ from the weights.
    T = Float32
    iode32 = iodeproblem([T(0.5)], [T(0.0)]; timespan = (T(0), T(1)), timestep = T(0.1),
        parameters = HarmonicOscillator.default_parameters(T))
    near(x32, x) = all(abs.(x32 .- x) .<= 2eps(T) .* abs.(x))

    for method in (VPRKLobattoIIIAIIIĀ(3), VPRKGauss(2))
        vprk = VPRK(method)
        vprk32 = initmethod(method, iode32)
        @test vprk32 == VPRK(method, T)
        @test initmethod(method, iode) == vprk
        @test isnothing(nullvector(vprk)) ? isnothing(nullvector(vprk32)) :
              eltype(nullvector(vprk32)) == T && near(nullvector(vprk32), nullvector(vprk))

        for part in (:q, :p), coefficients in (:a, :b, :c)

            x32 = getfield(getfield(tableau(vprk32), part), coefficients)
            x = getfield(getfield(tableau(vprk), part), coefficients)
            @test eltype(x32) == T
            @test near(x32, x)
        end
    end

    # a method that holds a tableau keeps its element type
    @test initmethod(VPRK(Gauss(2), T), iode32) == VPRK(Gauss(2), T)
    @test_throws r"^ArgumentError: the tableau of VPRK has the element type Float64 and the problem has the time type Float32; build the method from a tableau of element type Float32, or from a named method and the type Float32$" initmethod(
        VPRK(VPRKGauss(2)), iode32)

    # and so does a held null vector, also beside a tableau of the problem's time type
    lobatto32 = VPRK(VPRKLobattoIIIAIIIĀ(3), T)
    @test initmethod(lobatto32, iode32) == lobatto32
    @test_throws r"^ArgumentError: the null vector of VPRK has the element type Float64 and the problem has the time type Float32; build the method from a null vector of element type Float32, or from a named method and the type Float32$" initmethod(
        VPRK(tableau(lobatto32), nullvector(VPRKLobattoIIIAIIIĀ(3))), iode32)
end
