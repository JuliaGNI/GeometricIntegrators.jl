using GeometricIntegrators
using GeometricProblems.LotkaVolterra2d
# a D = 4 degenerate Lagrangian, to exercise `VPRKpTableau`'s stage-count bound s ≥ D+1
import GeometricProblems.LotkaVolterra4dLagrangian as LotkaVolterra4dLagrangian
using Test

const Δt = 0.01
const nt = 10
const q₀ = [1.0, 1.0]
const tspan = (0.0, Δt * nt)
const params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)

ode = odeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
iode = iodeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
lode = lodeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
ldae = ldaeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
ref = integrate(ode, Gauss(8))

@testset "$(rpad("VPRK integrators without projection",80))" begin
    sol = integrate(iode, VPRKGauss(1))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(iode, VPRKGauss(2))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(iode, VPRKGauss(3))
    @test relative_maximum_error(sol.q, ref.q) < 4E-11

    sol = integrate(iode, VPRKLobattoIIIAIIIĀ(2))
    @test relative_maximum_error(sol.q, ref.q) < 8E-5

    sol = integrate(iode, VPRKLobattoIIIAIIIĀ(3))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(iode, VPRKLobattoIIIAIIIĀ(4))
    @test relative_maximum_error(sol.q, ref.q) < 2E-10

    sol = integrate(iode, VPRKLobattoIIIBIIIB̄(2))
    @test relative_maximum_error(sol.q, ref.q) < 2E-6

    sol = integrate(iode, VPRKLobattoIIIBIIIB̄(3))
    @test relative_maximum_error(sol.q, ref.q) < 8E-7

    sol = integrate(iode, VPRKLobattoIIIBIIIB̄(4))
    @test relative_maximum_error(sol.q, ref.q) < 1E-10
end

@testset "$(rpad("VPRK integrators with standard projection",80))" begin
    sol = integrate(iode, PostProjection(VPRKGauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(iode, PostProjection(VPRKGauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(iode, PostProjection(VPRKGauss(3)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-15
end

@testset "$(rpad("VPRK integrators with symplectic projection",80))" begin
    sol = integrate(iode, SymplecticProjection(VPRKGauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(iode, SymplecticProjection(VPRKGauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(iode, SymplecticProjection(VPRKGauss(3)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-15
end

@testset "$(rpad("VPRK integrators with midpoint projection",80))" begin
    sol = integrate(iode, MidpointProjection(VPRKGauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(iode, MidpointProjection(VPRKGauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(iode, MidpointProjection(VPRKGauss(3)))
    @test relative_maximum_error(sol.q, ref.q) < 8E-16
end

@testset "$(rpad("VPRK integrators with symmetric projection",80))" begin
    sol = integrate(iode, SymmetricProjection(VPRKGauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(iode, SymmetricProjection(VPRKGauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(iode, SymmetricProjection(VPRKGauss(3)))
    @test relative_maximum_error(sol.q, ref.q) < 8E-16
end

# disabled: VPRKpInternal throws an ArgumentError (known issue K5); InternalStageProjection has no initial_guess! method for its state layout (projection not adapted to current API)
# @testset "$(rpad("VPRK integrators with internal projection",80))" begin

#     sol = integrate(iode, VPRKpInternal(VPRKGauss(1)))
#     @test relative_maximum_error(sol.q, ref.q) < 2E-6

#     sol = integrate(iode, VPRKpInternal(VPRKGauss(2)))
#     @test relative_maximum_error(sol.q, ref.q) < 1E-11

#     sol = integrate(iode, VPRKpInternal(VPRKGauss(3)))
#     @test relative_maximum_error(sol.q, ref.q) < 4E-12

#     sol = integrate(iode, VPRKpInternal(VPRKGauss(4)))
#     @test relative_maximum_error(sol.q, ref.q) < 4E-15

# end

# disabled: VPRKpSecondary (SecondaryProjection) errors — no method matching initial_guess! for its state layout (projection not adapted to current API)
# @testset "$(rpad("VPRK integrators with projection on secondary constraint",80))" begin

#     # TODO: reactivate

#     # sol = integrate(ldae, VPRKpSecondary(VPRKGauss(1)))
#     # @test relative_maximum_error(sol.q, ref.q) < 2E-6

#     # sol = integrate(ldae, VPRKpSecondary(VPRKGauss(2)))
#     # @test relative_maximum_error(sol.q, ref.q) < 8E-7

#     # sol = integrate(ldae, VPRKpSecondary(VPRKGauss(3)))
#     # @test relative_maximum_error(sol.q, ref.q) < 4E-12

# end

@testset "$(rpad("VPRK integrators with variational projection",80))" begin

    # `VPRKpVariational` is the variational projection on P, so it carries the bounds of
    # `VPRKpVariationalP` below.
    solV1 = integrate(iode, VPRKpVariational(VPRKGauss(1)))
    @test relative_maximum_error(solV1.q, ref.q) < 8E-7

    solV2 = integrate(iode, VPRKpVariational(VPRKGauss(2)))
    @test relative_maximum_error(solV2.q, ref.q) < 1E-7

    solV3 = integrate(iode, VPRKpVariational(VPRKGauss(3)))
    @test relative_maximum_error(solV3.q, ref.q) < 2E-11

    # the form that builds the VPRK method from a Runge-Kutta method
    solVG2 = integrate(iode, VPRKpVariational(Gauss(2)))
    @test relative_maximum_error(solVG2.q, ref.q) < 1E-7

    solQ1 = integrate(iode, VPRKpVariationalQ(VPRKGauss(1)))
    @test relative_maximum_error(solQ1.q, ref.q) < 4E-5

    solQ2 = integrate(iode, VPRKpVariationalQ(VPRKGauss(2)))
    @test relative_maximum_error(solQ2.q, ref.q) < 2E-4

    solQ3 = integrate(iode, VPRKpVariationalQ(VPRKGauss(3)))
    @test relative_maximum_error(solQ3.q, ref.q) < 1E-8

    solP1 = integrate(iode, VPRKpVariationalP(VPRKGauss(1)))
    @test relative_maximum_error(solP1.q, ref.q) < 8E-7

    solP2 = integrate(iode, VPRKpVariationalP(VPRKGauss(2)))
    @test relative_maximum_error(solP2.q, ref.q) < 1E-7

    solP3 = integrate(iode, VPRKpVariationalP(VPRKGauss(3)))
    @test relative_maximum_error(solP3.q, ref.q) < 2E-11

    # The two names build the same method, so the trajectories agree at every step up to
    # round-off.
    solPG2 = integrate(iode, VPRKpVariationalP(Gauss(2)))
    rtol = 8eps(Float64)
    for (solV, solP) in ((solV1, solP1), (solV2, solP2), (solV3, solP3), (solVG2, solPG2))
        @test all(isapprox(solV.q[n], solP.q[n]; rtol) for n in eachindex(solV.q))
        @test all(isapprox(solV.p[n], solP.p[n]; rtol) for n in eachindex(solV.p))
    end

    # the exported name `VariationalProjection` builds the projection of `VPRKpVariationalP`
    projection = GeometricIntegrators.Integrators.projection
    pV = projection(VariationalProjection(VPRKGauss(1)))
    pP = projection(VPRKpVariationalP(VPRKGauss(1)))
    @test typeof(pV) == typeof(pP)
    @test pV.RU == pP.RU
    @test pV.RG == pP.RG
    @test !hasmethod(VariationalProjection, Tuple{})
end

@testset "$(rpad("VPRK integrators with projection on Runge-Kutta tableau",80))" begin

    # `VPRKpTableau` couples the Dirac-constraint multipliers into the tableau, so the
    # nonlinear system is harder than a plain VPRK one and the line search occasionally
    # hits its iteration cap. The warnings are benign — the measured errors below are at
    # machine precision — so these calls are silenced with `verbosity = 0`, which affects
    # only logging.

    # D = 2 multipliers need s ≥ D+1 = 3 stages to fit into the skew generator, and
    # s ≥ D+2 = 4 for full order: at s = 3 the multiplier occupies the (2,1) slot, which
    # is the one pair that destroys the order conditions.
    #
    # Note that s = 2 is rejected earlier than that, by `CoefficientsPGLRK`'s own s ≥ 3,
    # so it does *not* exercise the stage-count bound. The D = 4 problem below does: it
    # needs s ≥ 5, so s = 4 reaches the assertion in `Cache{ST}`.
    @test_throws AssertionError integrate(iode, VPRKpTableau(2))
    @test_throws AssertionError integrate(LotkaVolterra4dLagrangian.lodeproblem(), VPRKpTableau(4))

    # Measured (Δt = 0.01, nt = 10, reference Gauss(8) on the ODE form):
    #   s = 3: 2.1E-10  (order-degraded, worse than VPRK(Gauss(3)) at 2.3E-11)
    #   s = 4: 8.9E-16, s = 5: 6.7E-16, s = 6: 4.4E-16
    sol = integrate(iode, VPRKpTableau(4); verbosity = 0, warn_iterations = 0)
    @test relative_maximum_error(sol.q, ref.q) < 1E-15

    sol = integrate(iode, VPRKpTableau(5); verbosity = 0, warn_iterations = 0)
    @test relative_maximum_error(sol.q, ref.q) < 8E-16

    sol = integrate(iode, VPRKpTableau(6); verbosity = 0, warn_iterations = 0)
    @test relative_maximum_error(sol.q, ref.q) < 8E-16

    # The defining property: the Dirac constraint ϑ(qₙ) − pₙ = 0 must hold at every
    # step. Measured 4.4E-16 … 4.2E-15.
    for s in 3:6
        sol = integrate(iode, VPRKpTableau(s); verbosity = 0, warn_iterations = 0)
        dirac = maximum(maximum(abs, sol.p[i] .- LotkaVolterra2d.ϑ(sol.t[i], sol.q[i]))
        for i in eachindex(sol.q))
        @test dirac < 8E-15
    end

    # At s = D+1 the projection costs accuracy rather than gaining it, which is the
    # observable consequence of the (2,1)-slot obstruction.
    let s3 = integrate(iode, VPRKpTableau(3); verbosity = 0, warn_iterations = 0),
        v3 = integrate(iode, VPRK(Gauss(3)); verbosity = 0, warn_iterations = 0)

        @test relative_maximum_error(s3.q, ref.q) > relative_maximum_error(v3.q, ref.q)
    end
end

# disabled: VPRKpLegendre throws an ArgumentError (known issue K5); LegendreProjection has no initial_guess! method for its state layout (projection not adapted to current API)
# @testset "$(rpad("VPRK integrators with Legendre projection",80))" begin

#     sol = integrate(iode, VPRKpLegendre(VPRKGauss(1)))
#     @test relative_maximum_error(sol.q, ref.q) < 1E-6

#     sol = integrate(iode, VPRKpLegendre(VPRKGauss(2)))
#     @test relative_maximum_error(sol.q, ref.q) < 1E-11

#     sol = integrate(iode, VPRKpLegendre(VPRKGauss(3)))
#     @test relative_maximum_error(sol.q, ref.q) < 4E-15

# end

@testset "$(rpad("VPRK integrators that are not ported",80))" begin
    # Each wrapper throws before it reads its arguments, so every call gives the same error,
    # and its message names the wrapper, known issue K5 and the last release that runs it.
    for wrapper in (VPRKpInternal, VPRKpLegendre)
        name = string(nameof(wrapper))
        for args in ((VPRKGauss(1),), (Gauss(1),), ())
            e = try
                wrapper(args...)
                nothing
            catch err
                err
            end
            @test e isa ArgumentError
            @test e isa ArgumentError && occursin(name, e.msg)
            @test e isa ArgumentError && occursin("K5", e.msg)
            @test e isa ArgumentError && occursin("v0.11.4", e.msg)
        end
    end
end

@testset "$(rpad("VPRK integrators in single precision",80))" begin
    # A named method builds its tableau in the time type of the problem, and a method built
    # from a Runge-Kutta method takes that type as its second argument. The result differs from
    # the `Float64` result of the same method by round-off: a few `eps(Float32)` per step, so
    # at most `4nt * eps(Float32)` over `nt` steps. Measured 1.8 to 8.3 `eps(Float32)`.
    T = Float32
    params32 = map(T, params)
    iode32 = iodeproblem(T.(q₀); timespan = T.(tspan), timestep = T(Δt), parameters = params32)
    lode32 = lodeproblem(T.(q₀); timespan = T.(tspan), timestep = T(Δt), parameters = params32)

    function difference(sol32, sol)
        maximum(maximum(abs.(sol32.q[i] .- sol.q[i])) for i in eachindex(sol.q))
    end

    # The variational projections are unstable: a mode grows by a factor of about 2 per step,
    # also in `Float64`, so the round-off of one step grows to `2^nt` times its size.
    # Measured 49 and 760 `eps(Float32)`. Each method is built for the element type `S`.
    for (prob, prob32, method, bound) in (
        (iode, iode32, S -> VPRKGauss(2), 4nt * eps(T)),
        (lode, lode32, S -> VPRKGauss(2), 4nt * eps(T)),
        (iode, iode32, S -> VPRK(Gauss(2), S), 4nt * eps(T)),
        (iode, iode32, S -> VPRKLobattoIIIAIIIĀ(3), 4nt * eps(T)),
        (iode, iode32, S -> PostProjection(VPRKGauss(2)), 4nt * eps(T)),
        (iode, iode32, S -> VPRKpStandard(Gauss(2), S), 4nt * eps(T)),
        (iode, iode32, S -> SymplecticProjection(VPRKGauss(2)), 4nt * eps(T)),
        (iode, iode32, S -> MidpointProjection(VPRKGauss(2)), 4nt * eps(T)),
        (iode, iode32, S -> SymmetricProjection(VPRKGauss(2)), 4nt * eps(T)),
        (iode, iode32, S -> VPRKpVariationalQ(VPRKGauss(2)), 8 * 2^nt * eps(T)),
        (iode, iode32, S -> VPRKpVariationalP(VPRKGauss(2)), 8 * 2^nt * eps(T)))
        sol32 = integrate(prob32, method(T))
        @test sol32.t[end] isa T
        @test eltype(sol32.q[end]) == T
        @test sol32.q[end] != sol32.q[begin]
        @test difference(sol32, integrate(prob, method(Float64))) < bound
    end

    # A method that holds a tableau keeps its element type, also inside a projection.
    mismatch = r"^ArgumentError: the tableau of VPRK has the element type Float64 and the problem has the time type Float32; build the method from a tableau of element type Float32, or from a named method and the type Float32$"
    for method in (VPRK(Gauss(2)), VPRK(VPRKGauss(2)), PostProjection(VPRK(VPRKGauss(2))),
        VPRKpStandard(Gauss(2)))
        @test_throws mismatch integrate(iode32, method)
    end

    # `VPRKpTableau` holds its coefficients, so it is built for the type `T`, and coefficients
    # of another element type than the time type of the problem are an error, either way round.
    tableau32 = VPRKpTableau(4, T)
    @test initmethod(tableau32, iode32) === tableau32
    @test_throws r"^ArgumentError: the tableau of VPRKpTableau has the element type Float64 and the problem has the time type Float32; build the method from a tableau of element type Float32, or from a named method and the type Float32$" integrate(
        iode32, VPRKpTableau(4))
    @test_throws r"^ArgumentError: the tableau of VPRKpTableau has the element type Float32 and the problem has the time type Float64; build the method from a tableau of element type Float64, or from a named method and the type Float64$" integrate(
        iode, tableau32)

    # Its multiplier enters the stage system through the high Legendre modes only, so the
    # condition number of the stage Jacobian grows like `Δt^-3` (K41). At s = 3 and 4 the
    # `Float32` result and its Dirac constraint stay within `8nt * eps(Float32)` of the
    # `Float64` result and of zero: measured 5.3 and 31 `eps(Float32)` for `q`, 2 and 32 for
    # the constraint. This bound is an empirical ceiling over these measurements; the condition
    # number alone allows a far larger error. At s = 5 and 6 the condition number exceeds
    # `1 / eps(Float32)`, and the result is wrong.
    for s in 3:6
        sol32 = integrate(iode32, VPRKpTableau(s, T); verbosity = 0, warn_iterations = 0)
        sol = integrate(iode, VPRKpTableau(s); verbosity = 0, warn_iterations = 0)
        dirac = maximum(maximum(abs, sol32.p[i] .-
                                     LotkaVolterra2d.ϑ(sol32.t[i], sol32.q[i]))
        for i in eachindex(sol32.q))
        @test sol32.t[end] isa T
        @test eltype(sol32.q[end]) == T
        @test sol32.q[end] != sol32.q[begin]
        if s ≤ 4
            @test difference(sol32, sol) < 8nt * eps(T)
            @test dirac < 8nt * eps(T)
        else
            @test_broken difference(sol32, sol) < 8nt * eps(T)  # issue #299, K41
            @test_broken dirac < 8nt * eps(T)  # issue #299, K41
        end
    end
end
