using GeometricIntegrators
using GeometricProblems.LotkaVolterra2d
using GeometricProblems.HarmonicOscillator: degenerate_lodeproblem
import GeometricProblems.LotkaVolterra2dSingular as LVSingular
using Test
using Logging
using LinearAlgebra: I
using RungeKutta: TableauGauss, TableauLobattoIIIA

const t₀ = 0.0
const q₀ = [1.0, 1.0]
const params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)

const Δt = 0.01
const nt = 10
const tspan = (t₀, Δt * nt)

ode = odeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
iode = iodeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
lode = lodeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)

ref = integrate(ode, Gauss(8))

@testset "$(rpad("1st Order DVIs",80))" begin
    sol = integrate(lode, DVIA())
    @test relative_maximum_error(sol.q, ref.q) < 8E-2

    sol = integrate(lode, DVIB())
    @test relative_maximum_error(sol.q, ref.q) < 8E-2
end

@testset "$(rpad("Letters of the symplectic Euler DVIs",80))" begin
    # L = y ẋ - (x² + y²) / 2 is separable, so one step has a closed form. The letters of Leimkuhler
    # and Reich (2004), Eqs. (4.6)-(4.9), hold on the staggered state: DVIA is Euler-A on
    # (xₙ₋₁, yₙ) and DVIB is Euler-B on (xₙ, yₙ₋₁). On (xₙ, yₙ) each one step is the adjoint letter.
    x₀, y₀, h = 0.7, 1.1, 0.1
    function onestep(method)
        prob = degenerate_lodeproblem([x₀, y₀]; timespan = (0.0, h), timestep = h,
            parameters = (m = 1.0, k = 1.0, ω = 1.0))
        collect(integrate(prob, method).q[end])
    end

    xA = x₀ + h * y₀
    yB = y₀ - h * x₀
    @test onestep(DVIA()) ≈ [x₀ + h * yB, yB]
    @test onestep(DVIB()) ≈ [xA, y₀ - h * xA]
end

@testset "$(rpad("Staggered states of the symplectic Euler DVIs",80))" begin
    # The docstrings of DVIA and DVIB state their letters on a staggered state for any Hamiltonian,
    # so this one is non-separable: H = y² (1 + x²) / 2 + cos x. The expected steps solve the two
    # formulas directly. The other letter is the control and must not match.
    H(x, y) = y^2 * (1 + x^2) / 2 + cos(x)
    Hx(x, y) = x * y^2 - sin(x)
    Hy(x, y) = y * (1 + x^2)

    x₀, y₀, h, nsteps = 0.7, 1.1, 0.1, 10

    function fixedpoint(g, u)
        for _ in 1:200
            unew = g(u)
            abs(unew - u) < 1E-15 && return unew
            u = unew
        end
        error("the fixed-point iteration did not converge")
    end

    function euler_a((x, y))
        x̃ = fixedpoint(u -> x + h * Hy(u, y), x)
        (x̃, y - h * Hx(x̃, y))
    end

    function euler_b((x, y))
        ỹ = fixedpoint(u -> y - h * Hx(x, u), y)
        (x + h * Hy(x, ỹ), ỹ)
    end

    function states(method)
        ϑ!(θ, t, q, v, params) = (θ[1] = q[2]; θ[2] = 0; nothing)
        f!(f, t, q, v, params) = (
            f[1] = -Hx(q[1], q[2]); f[2] = v[1] - Hy(q[1], q[2]); nothing)
        g!(g, t, q, v, λ, params) = (g[1] = 0; g[2] = λ[1]; nothing)
        ω!(ω, t, q, v, params) = (fill!(ω, 0); ω[1, 2] = -1; ω[2, 1] = 1; nothing)
        l(t, q, v, params) = q[2] * v[1] - H(q[1], q[2])
        v̄!(v, t, q, p, params) = (v[1] = Hy(q[1], q[2]); v[2] = -Hx(q[1], q[2]); nothing)
        prob = LODEProblem(
            ϑ!, f!, g!, ω!, l, (0.0, nsteps * h), h, [x₀, y₀], [y₀, 0.0]; v̄ = v̄!)
        sol = integrate(prob, method)
        [(sol.q[n][1], sol.q[n][2]) for n in 0:nsteps]
    end

    # the largest distance of the staggered states from `step` started at the first of them
    function distance(step, staggered)
        z, d = staggered[1], 0.0
        for zₙ in staggered[2:end]
            z = step(z)
            d = max(d, hypot(z[1] - zₙ[1], z[2] - zₙ[2]))
        end
        d
    end

    zA = states(DVIA())
    zB = states(DVIB())

    # DVIA on (xₙ₋₁, yₙ) and DVIB on (xₙ, yₙ₋₁)
    stateA = [(zA[n][1], zA[n + 1][2]) for n in 1:nsteps]
    stateB = [(zB[n + 1][1], zB[n][2]) for n in 1:nsteps]

    @test distance(euler_a, stateA) < 1E-12
    @test distance(euler_b, stateB) < 1E-12
    @test distance(euler_b, stateA) > 1E-3
    @test distance(euler_a, stateB) > 1E-3
end

@testset "$(rpad("2nd Order Centred DVIs",80))" begin
    sol = integrate(lode, CMDVI())
    @test relative_maximum_error(sol.q, ref.q) < 4E-3

    sol = integrate(lode, CTDVI())
    @test relative_maximum_error(sol.q, ref.q) < 4E-3
end

@testset "$(rpad("Degenerate Variational Runge-Kutta integrators",80))" begin

    # NOTE: `LotkaVolterra2d` uses the gauge ϑ = (q₂ + log q₂/q₁, q₁), in which
    # neither component of ϑ vanishes. This is *outside* the class DVRK is built
    # for; the method is convergent but only of order s. See the in-class testset
    # below and `docs/src/integrators/dvi.md`.
    sol = integrate(lode, DVRK(Gauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-5

    sol = integrate(lode, DVRK(Gauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 8E-7

    sol = integrate(lode, DVRK(Gauss(3)))
    @test relative_maximum_error(sol.q, ref.q) < 2E-10

    sol = integrate(lode, DVRK(Gauss(4)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-13
end

@testset "$(rpad("DVRK on an in-class degenerate Lagrangian",80))" begin

    # `LotkaVolterra2dSingular` uses the gauge ϑ = (log q₂/q₁, 0), which satisfies
    # ϑ_μ = 0 for μ > d/2. This is the class for which DVRK is symplectic and of
    # full order 2s. Same dynamics as `LotkaVolterra2d` above, hence same reference.
    slode = LVSingular.lodeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)

    sol = integrate(slode, DVRK(Gauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-6

    sol = integrate(slode, DVRK(Gauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-11

    sol = integrate(slode, DVRK(Gauss(3)))
    @test relative_maximum_error(sol.q, ref.q) < 8E-16
end

@testset "$(rpad("DVRK integrators in single precision",80))" begin
    # `DVRK(Gauss(s), Float32)` holds the Gauss tableau in `Float32`. The result differs from
    # the `Float64` result of the same method by round-off: a few `eps(Float32)` per step, so
    # at most `4nt * eps(Float32)` over `nt` steps. Measured 1.2 to 2.9 `eps(Float32)`.
    T = Float32
    params32 = map(T, params)
    lode32 = lodeproblem(T.(q₀); timespan = T.(tspan), timestep = T(Δt), parameters = params32)
    slode = LVSingular.lodeproblem(q₀; timespan = tspan, timestep = Δt, parameters = params)
    slode32 = LVSingular.lodeproblem(T.(q₀); timespan = T.(tspan), timestep = T(Δt),
        parameters = params32)

    for (prob, prob32) in ((lode, lode32), (slode, slode32)), s in 1:2

        sol32 = integrate(prob32, DVRK(Gauss(s), T))
        sol = integrate(prob, DVRK(Gauss(s)))
        @test sol32.t[end] isa T
        @test eltype(sol32.q[end]) == T
        @test sol32.q[end] != sol32.q[begin]
        @test maximum(maximum(abs.(sol32.q[i] .- sol.q[i])) for i in eachindex(sol.q)) <
              4nt * eps(T)
    end

    # Each coefficient of the tableau in `Float32` is the `Float64` one, rounded once: within
    # half an `eps(Float32)` of it, relative (measured at most 0.4 ulp).
    tab32 = tableau(DVRK(Gauss(2), T))
    tab = tableau(DVRK(Gauss(2)))
    for (x32, x) in ((tab32.a, tab.a), (tab32.b, tab.b), (tab32.c, tab.c))
        @test eltype(x32) == T
        @test all(abs.(x32 .- x) .<= eps(T) / 2 .* abs.(x))
    end

    # the method keeps the element type of its tableau
    @test initmethod(DVRK(Gauss(2)), lode) == DVRK(Gauss(2))
    @test initmethod(DVRK(Gauss(2), T), lode32) == DVRK(Gauss(2), T)
    @test_throws r"^ArgumentError: the tableau of DVRK has the element type Float64 and the problem has the time type Float32; build the method from a tableau of element type Float32, or from a named method and the type Float32$" integrate(
        lode32, DVRK(Gauss(2)))
end

@testset "$(rpad("DVRK preserves the noncanonical symplectic form",80))" begin

    # The defining property of DVRK: the one-step map q_n ↦ q_{n+1} preserves
    # ω = dϑ, i.e. Jᵀ Ω(q₁) J = Ω(q₀) with J the Jacobian of the map and
    # Ω_μν = ∂ϑ_ν/∂q^μ - ∂ϑ_μ/∂q^ν. This holds only under the hypotheses of the
    # theorem, two of which are exercised below: ϑ in a gauge with ϑ_μ = 0 for
    # μ > d/2, and a tableau satisfying b_i a_ij + b_j a_ji = b_i b_j.
    Ω(m, q) = (o = m.dϑ₂dx₁(0.0, q) - m.dϑ₁dx₂(0.0, q); [0.0 -o; o 0.0])

    function onestep(m, method, q, h)
        prob = m.lodeproblem(collect(q); timespan = (0.0, h), timestep = h, parameters = params)
        collect(integrate(prob, method).q[end])
    end

    function symplecticity_defect(m, method, q₀, h; δ = 1e-6)
        f(q) = onestep(m, method, q, h)
        J = reduce(hcat, [(f(q₀ .+ δ .* e) .- f(q₀ .- δ .* e)) ./ 2δ
                          for e in eachcol(Matrix(1.0I, 2, 2))])
        maximum(abs, J' * Ω(m, f(q₀)) * J .- Ω(m, q₀))
    end

    qref = [2.0, 1.5]

    # In class with a symplectic tableau: exact to the finite-difference floor,
    # and — crucially — independent of the step size.
    for h in (0.1, 0.5), s in 1:3

        @test symplecticity_defect(LVSingular, DVRK(Gauss(s)), qref, h) < 2E-10
    end

    # Out of class (ϑ₂ = q₁ ≠ 0): the same dynamics in a different gauge, no
    # longer symplectic, and the defect grows with the step size. Note that the
    # invertibility hypothesis is *not* what fails here — ∂ϑ₁/∂q² = 1 + 1/q₁q₂ ≠ 0
    # for this gauge too; what fails is ϑ_μ = 0 for μ > d/2.
    @test symplecticity_defect(LotkaVolterra2d, DVRK(Gauss(2)), qref, 0.1) > 1e-6
    @test symplecticity_defect(LotkaVolterra2d, DVRK(Gauss(2)), qref, 0.5) >
          symplecticity_defect(LotkaVolterra2d, DVRK(Gauss(2)), qref, 0.1)

    # In class, but with a tableau violating b_i a_ij + b_j a_ji = b_i b_j.
    @test symplecticity_defect(LVSingular, DVRK(RadauIIA(2); check_conditions = false), qref, 0.5) >
          1e-6
end

@testset "$(rpad("DVRK method traits and tableau validation",80))" begin

    # Regression: these used to call an undefined `tableaus(method)` and threw
    # `UndefVarError` on any DVRK instance.
    @test order(DVRK(Gauss(1))) == 2
    @test order(DVRK(Gauss(2))) == 4
    @test order(DVRK(Gauss(3))) == 6
    @test issymmetric(DVRK(Gauss(2)))
    @test issymplectic(DVRK(Gauss(2)))
    @test isimplicit(DVRK(Gauss(2)))
    @test !isexplicit(DVRK(Gauss(2)))

    # Symplecticity of DVRK depends on the tableau, so unlike the other DVI
    # methods it cannot be answered for the bare type.
    @test ismissing(issymplectic(DVRK))
    @test issymplectic(CMDVI)

    # Tableaus violating the theorem's hypotheses are accepted but warn.
    @test !issymplectic(DVRK(RadauIIA(3); check_conditions = false))
    @test_logs (:warn, r"symplecticity condition") DVRK(RadauIIA(3))
    @test_logs (:warn, r"symplecticity condition") (:warn, r"singular") DVRK(LobattoIIIA(3))
    @test_nowarn DVRK(Gauss(2))

    # Regression: the invertibility check must not be `det`-based. det(a) of the
    # Gauss tableaus falls below eps^(3/4) from s = 10 on, although cond(a) ≈ 1e2.
    @test_nowarn DVRK(Gauss(10))
    @test_nowarn DVRK(Gauss(12))

    # Regression: the invertibility check must not require a generic SVD, so that
    # extended-precision tableaus work without GenericLinearAlgebra loaded (there
    # is no stdlib `svdvals!(::Matrix{BigFloat})`). Gauss is silent only because
    # RungeKutta 0.6 takes its nodes from QuadratureRules: up to 0.5.23 the BigFloat
    # Gauss tableau missed `issymplectic` and warned, so a warning here again would
    # mean the node accuracy has regressed.
    @test_nowarn DVRK(TableauGauss(BigFloat, 4))
    @test_logs (:warn, r"symplecticity condition") (:warn, r"singular") DVRK(TableauLobattoIIIA(BigFloat, 3))

    # Inconsistent initial momentum p₀ ≠ ϑ(q₀) warns; the default p₀ does not.
    @test_logs min_level=Logging.Warn LVSingular.lodeproblem([2.0, 3.0]; timespan = tspan, timestep = Δt) |>
                                      prob -> integrate(prob, DVRK(Gauss(1)))
    @test_logs (:warn, r"not consistent with the primary constraint") match_mode=:any begin
        integrate(
            LVSingular.lodeproblem([2.0, 3.0], [0.0, 0.0]; timespan = tspan, timestep = Δt),
            DVRK(Gauss(1)))
    end
end
