using GeometricIntegrators
using GeometricEquations
using GeometricSolutions
using GeometricProblems.HarmonicOscillator
using RungeKutta.Tableaus
using Test

using GeometricIntegrators.Integrators: tableau

ode = odeproblem()
pode = podeproblem()
hode = hodeproblem()
iode = iodeproblem()
lode = lodeproblem()

@testset "$(rpad("Runge-Kutta methods",80))" begin
    @test typeof(GeometricIntegrator(ode, ForwardEuler())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, ExplicitEulerRK())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, ExplicitMidpoint())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, Heun2())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, Heun3())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, Kutta3())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, Ralston2())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, Ralston3())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK4())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK21())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK22())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK31())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK32())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK41())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK42())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK416())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK438())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, RK5())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, Runge2())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, SSPRK2())) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, SSPRK3())) <: GeometricIntegrator{<:ERK}

    @test typeof(GeometricIntegrator(ode, CrankNicolsonRK())) <: GeometricIntegrator{<:DIRK}
    @test typeof(GeometricIntegrator(ode, Crouzeix())) <: GeometricIntegrator{<:DIRK}
    @test typeof(GeometricIntegrator(ode, KraaijevangerSpijker())) <:
          GeometricIntegrator{<:DIRK}
    @test typeof(GeometricIntegrator(ode, QinZhang())) <: GeometricIntegrator{<:DIRK}

    @test typeof(GeometricIntegrator(ode, BackwardEuler())) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, ImplicitEulerRK())) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, ImplicitMidpointRK())) <:
          GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, IRK3())) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, SRK3())) <: GeometricIntegrator{<:IRK}

    @test typeof(GeometricIntegrator(ode, Gauss(2))) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, LobattoIII(2))) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, LobattoIIIA(2))) <: GeometricIntegrator{<:DIRK}
    @test typeof(GeometricIntegrator(ode, LobattoIIIB(2))) <: GeometricIntegrator{<:ERK}
    @test typeof(GeometricIntegrator(ode, LobattoIIIC(2))) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, LobattoIIID(2))) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, LobattoIIIE(2))) <: GeometricIntegrator{<:DIRK}
    @test typeof(GeometricIntegrator(ode, LobattoIIIF(2))) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, LobattoIIIF̄(2))) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, LobattoIIIG(2))) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, RadauIA(2))) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, RadauIB(2))) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, RadauIIA(2))) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(ode, RadauIIB(2))) <: GeometricIntegrator{<:IRK}

    @test tableau(RK4()) == tableau(RK(TableauRK4()))
    @test tableau(IRK3()) == tableau(RK(TableauIRK3()))
end

@testset "$(rpad("Partitioned Runge-Kutta methods",80))" begin
    @test typeof(GeometricIntegrator(pode, IRK3())) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, SRK3())) <: GeometricIntegrator{<:IPRK}

    @test typeof(GeometricIntegrator(pode, Gauss(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, RadauIA(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, RadauIB(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, RadauIIA(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, RadauIIB(2))) <: GeometricIntegrator{<:IPRK}

    @test typeof(GeometricIntegrator(pode, LobattoIII(2))) <: GeometricIntegrator{<:EPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIA(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIB(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIC(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIID(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIE(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIF(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIF̄(2))) <: GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIG(2))) <: GeometricIntegrator{<:IPRK}

    @test typeof(GeometricIntegrator(pode, LobattoIIIAIIIB(2))) <:
          GeometricIntegrator{<:EPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIBIIIA(2))) <:
          GeometricIntegrator{<:EPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIAIIIĀ(2))) <:
          GeometricIntegrator{<:EPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIBIIIB̄(2))) <:
          GeometricIntegrator{<:EPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIICIIIC̄(2))) <:
          GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIC̄IIIC(2))) <:
          GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIDIIID̄(2))) <:
          GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIEIIIĒ(2))) <:
          GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIFIIIF̄(2))) <:
          GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIF̄IIIF(2))) <:
          GeometricIntegrator{<:IPRK}
    @test typeof(GeometricIntegrator(pode, LobattoIIIGIIIḠ(2))) <:
          GeometricIntegrator{<:IPRK}
end

@testset "$(rpad("Runge-Kutta methods for Implicit Equations",80))" begin
    @test typeof(GeometricIntegrator(iode, ImplicitMidpointRK())) <:
          GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(iode, IRK3())) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(iode, SRK3())) <: GeometricIntegrator{<:IRK}
    @test typeof(GeometricIntegrator(iode, Gauss(2))) <: GeometricIntegrator{<:IRK}
end

@testset "$(rpad("Formal Lagrangian Runge-Kutta methods",80))" begin
    @test typeof(GeometricIntegrator(lode, FLRK(Gauss(1)))) <: GeometricIntegrator{<:FLRK}
    @test typeof(GeometricIntegrator(iode, FLRK(Gauss(2)))) <: GeometricIntegrator{<:FLRK}

    # FLRK wraps a plain tableau and must not be silently rewritten into an IRK by
    # `initmethod` — which is why it is an `LODEMethod` and not an `RKMethod`.
    @test FLRK(Gauss(2)) == FLRK(TableauGauss(2))
    @test tableau(FLRK(Gauss(2))) == TableauGauss(2)

    @test isimplicit(FLRK(Gauss(2)))
    @test !isexplicit(FLRK(Gauss(2)))
    @test islodemethod(FLRK(Gauss(2)))
    @test isiodemethod(FLRK(Gauss(2)))
    @test order(FLRK(Gauss(2))) == 4

    # Symplecticity is asserted nowhere in the reference: the manuscript states the
    # method is *not* symplectic w.r.t. the noncanonical form, and conjugate
    # symplecticity is an open conjecture. The trait must stay `missing`.
    @test ismissing(issymplectic(FLRK(Gauss(2))))
    @test !isenergypreserving(FLRK(Gauss(2)))
end

# The FLRK cache holds the Jacobian ∂v̄/∂q at the internal stages, from ForwardDiff with a config
# built once with the cache. On the LODE with v̄ = p − K q, the Jacobian is −K exactly, and it is
# taken in q, not in p (whose Jacobian is the identity).
const FLRK_K = [2.0 0.5; 0.5 3.0]

@testset "$(rpad("Formal Lagrangian Runge-Kutta cache",80))" begin
    flrk_lode = LODEProblem((p, t, q, v, params) -> (p .= v; nothing),
        (f, t, q, v, params) -> (f .= -q; nothing),
        (g, t, q, v, λ, params) -> (g .= λ; nothing),
        (ω, t, q, params) -> (ω .= 0; nothing),
        (t, q, v, params) -> (v' * v - q' * q) / 2,
        (0.0, 1.0), 0.1, [1.0, 0.5], [0.0, 0.2];
        v̄ = (v, t, q, p, params) -> (v .= p .- FLRK_K * q; nothing))
    int = GeometricIntegrator(flrk_lode, FLRK(Gauss(2)))
    c = GeometricIntegratorsBase.cache(int)
    CT = GeometricIntegratorsBase.CacheType(Float64, GeometricIntegratorsBase.problem(int),
        GeometricIntegratorsBase.method(int))

    @test typeof(c) === CT
    @test all(isconcretetype, fieldtypes(CT))

    sol = GeometricSolution(flrk_lode)
    integrate!(sol, int)
    @test sol.retcode === GeometricSolutions.ReturnCode.Success
    @test all(J == -FLRK_K for J in c.J)
end

@testset "$(rpad("Runge-Kutta methods in the time type of the problem",80))" begin
    # A named method builds its tableau in the problem's time type. A method that holds a
    # tableau keeps its element type: it integrates a problem of that time type, and a problem
    # of another time type is an error, not a conversion.
    T = Float32
    setup = (timespan = (T(0), T(1)), timestep = T(0.1),
        parameters = HarmonicOscillator.default_parameters(T))
    ode32 = odeproblem(T[0.5, 0.0]; setup...)
    pode32 = podeproblem([T(0.5)], [T(0.0)]; setup...)

    function mismatch(name)
        Regex("^ArgumentError: the tableau of $name has the element type Float64 and the " *
              "problem has the time type Float32; build the method from a tableau of " *
              "element type Float32, or from a named method and the type Float32\$")
    end

    for (prob32, method, method32, name) in (
        (ode32, ERK(TableauRK4()), ERK(TableauRK4(T)), "ERK"),
        (ode32, IRK(TableauGauss(2)), IRK(TableauGauss(T, 2)), "IRK"),
        (ode32, IRK(Gauss(2)), IRK(Gauss(2), T), "IRK"),
        (ode32, DIRK(TableauCrankNicolson()), DIRK(TableauCrankNicolson(T)), "DIRK"),
        (pode32, PRK(RK4()), PRK(RK4(), T), "EPRK"),
        (pode32, PRK(Gauss(2)), PRK(Gauss(2), T), "IPRK"))
        @test_throws mismatch(name) integrate(prob32, method)
        sol32 = integrate(prob32, method32)
        @test eltype(sol32.q[end]) == T
        @test sol32.q[end] != sol32.q[begin]
    end

    for method in (Gauss(2), RK4())
        sol32 = integrate(ode32, method)
        @test eltype(sol32.q[end]) == T
        @test sol32.q[end] != sol32.q[begin]
    end

    # A tableau fixes the element type, so no constructor takes a tableau and a type. Julia
    # versions print the type argument of a MethodError differently, so the tests compare the
    # function and the arguments of the error, not its message.
    @test PRK(TableauGauss(T, 2)) == PRK(Gauss(2), T)
    thrown(f) =
        try
            f()
            nothing
        catch e
            e
        end
    e = thrown(() -> PRK(TableauGauss(2), T))
    @test e isa MethodError && e.f === PRK &&
          e.args == (tableau(PRK(TableauGauss(2))), T)
    e = thrown(() -> ERK(TableauRK4(), T))
    @test e isa MethodError && e.f === ERK && e.args == (TableauRK4(), T)
end
