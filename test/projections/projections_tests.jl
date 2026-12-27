using GeometricIntegrators
using GeometricIntegrators.Integrators: projection_parameter, method as integrator_method
using GeometricProblems.HarmonicOscillator
using GeometricProblems: LotkaVolterra2d
import GeometricSolutions: ReturnCode
import GeometricSolvers
using LinearAlgebra: norm
using RungeKutta
using Test

dae = daeproblem()
ref = exact_solution(odeproblem())

@testset "$(rpad("Projection parameter of a tableau",80))" begin
    tol(T) = 32 * eps(T)

    for s in 1:4
        R = projection_parameter(TableauGauss(s))
        @test R isa Float64
        @test R≈(-1)^s atol=tol(Float64)

        R = projection_parameter(TableauGauss(BigFloat, s))
        @test R isa BigFloat
        @test R≈(-1)^s atol=tol(BigFloat)
    end

    for s in 2:3, pair in (TableauLobattoIIIAIIIB, TableauLobattoIIIBIIIA)

        R = projection_parameter(pair(s))
        @test R isa Float64
        @test R≈(-1)^(s + 1) atol=tol(Float64)

        R = projection_parameter(pair(BigFloat, s))
        @test R isa BigFloat
        @test R≈(-1)^(s + 1) atol=tol(BigFloat)
    end

    R = projection_parameter(TableauLobattoIIIC(2))
    @test R isa Float64
    @test R≈0 atol=tol(Float64)

    R = projection_parameter(TableauRadauIB(2))
    @test R isa Float64
    @test R≈1 atol=tol(Float64)

    R = projection_parameter(SymplecticPartitionedTableau(TableauGauss(2)))
    @test R isa Float64
    @test R≈1 atol=tol(Float64)

    # exact element type: R(∞) of the implicit midpoint rule is -1
    R = projection_parameter(TableauImplicitMidpoint(Rational{BigInt}))
    @test R isa Rational{BigInt}
    @test R == -1
    R = projection_parameter(PartitionedTableau(TableauImplicitMidpoint(Rational{BigInt})))
    @test R isa Rational{BigInt}
    @test R == -1

    for tab in (TableauLobattoIII(2), TableauLobattoIIIC̄(2), TableauLobattoIIICIIIC̄(2),
        tableau(RK4()), TableauRK4(Rational{BigInt}), TableauLobattoIII(BigFloat, 2))
        guard = Regex("^ArgumentError: the projection parameters? R\\(∞\\) of " *
                      "(the tableaus q and p of |tableau )$(tab.name) .*; " *
                      "pass the projection parameter as the keyword R∞ of " *
                      "SymmetricProjection, MidpointProjection, SymplecticProjection, " *
                      "VPRKpSymmetric, VPRKpMidpoint, VPRKpSymplectic or VPRKpInternal\$")
        @test_throws guard projection_parameter(tab)
    end

    # a pair whose two tableaus give finite values that differ, 1 and 0
    mixed = PartitionedTableau(:GaussLobattoIIIC, TableauGauss(2), TableauLobattoIIIC(2))
    @test_throws r"^ArgumentError: the projection parameters R\(∞\) of the tableaus q and p of GaussLobattoIIIC are .* which differ; pass the projection parameter as the keyword R∞ of SymmetricProjection, MidpointProjection, SymplecticProjection, VPRKpSymmetric, VPRKpMidpoint, VPRKpSymplectic or VPRKpInternal$" projection_parameter(mixed)

    # the bound 32 * eps(T) on the difference of a pair: a midpoint rule with the coefficient
    # 1/2 + δ has R(∞) = -1 + 4δ + O(δ²), so δ = 6 eps(T) gives a difference of 24 eps(T), inside
    # the bound, and δ = 10 eps(T) gives 40 eps(T), outside it
    perturbed(T, δ) = Tableau(:PerturbedMidpoint, 2, fill(one(T) / 2 + δ, 1, 1), [one(T)],
        [one(T) / 2])
    apart = r"^ArgumentError: the projection parameters R\(∞\) of the tableaus q and p of Apart are"
    for T in (Float64, BigFloat)
        for δ in (eps(T), 6eps(T))
            R = projection_parameter(PartitionedTableau(
                :Close, TableauImplicitMidpoint(T), perturbed(T, δ)))
            @test R isa T
            @test R≈-1 atol=tol(T)
        end
        for δ in (10eps(T), T(1e-12))
            @test_throws apart projection_parameter(PartitionedTableau(
                :Apart, TableauImplicitMidpoint(T), perturbed(T, δ)))
        end
    end

    # an exact element type compares the two values of a pair exactly: -1 and 0
    @test_throws r"^ArgumentError: the projection parameters R\(∞\) of the tableaus q and p of MidpointEuler are -1//1 and 0//1, which differ" projection_parameter(PartitionedTableau(
        :MidpointEuler, TableauImplicitMidpoint(Rational{BigInt}),
        TableauImplicitEuler(Rational{BigInt})))
end

@testset "$(rpad("Projection parameter of Gauss tableaus in low precision",80))" begin
    # R(∞) of the s-stage Gauss method is (-1)^s. The leading coefficients of its stability
    # function are small: 1/120 for s = 3 lies below 16 eps(Float16), and 1/665280 for s = 6
    # below 16 eps(Float32). A computation of R(∞) that counts them as zero gets the sign wrong.
    for (T, stages) in ((Float16, 1:4), (Float32, 1:6)), s in stages

        R = projection_parameter(TableauGauss(T, s))
        @test R isa T
        @test sign(R) == (-1)^s
        @test R≈(-1)^s atol=sqrt(eps(T))
    end
end

@testset "$(rpad("Projection parameter as a keyword",80))" begin
    onestep = daeproblem(; timespan = (0.0, 0.1), timestep = 0.1)

    infinite = r"^ArgumentError: the projection parameter R\(∞\) of tableau LobattoIII is Inf, which is not finite; pass the projection parameter as the keyword R∞ of SymmetricProjection, MidpointProjection, SymplecticProjection, VPRKpSymmetric, VPRKpMidpoint, VPRKpSymplectic or VPRKpInternal$"
    @test_throws infinite SymmetricProjection(IRK(TableauLobattoIII(2)))
    @test_throws infinite SymmetricProjection(LobattoIII(2))
    @test_throws infinite MidpointProjection(LobattoIII(2))

    differ = r"^ArgumentError: the projection parameters R\(∞\) of the tableaus q and p of LobattoIIICIIIC̄2 are 0.0 and Inf, which differ"
    @test_throws differ SymmetricProjection(PRK(TableauLobattoIIICIIIC̄(2)))
    @test_throws differ MidpointProjection(PRK(TableauLobattoIIICIIIC̄(2)))
    @test_throws differ SymplecticProjection(PRK(TableauLobattoIIICIIIC̄(2)))

    # the explicit trapezoidal rule, as an implicit method: the explicit RK integrator gives the
    # symmetric projection no vector field for its initial guess
    method = SymmetricProjection(IRK(TableauLobattoIII(2)); R∞ = 1)
    @test projection(method).RU == [1 // 2, 1 // 2]
    @test projection(method).RG == [1 // 2, 1 // 2]
    sol = integrate(onestep, method)
    @test length(sol.q) == 2
    @test all(isfinite, sol.q[end])
    @test sol.q[end] != sol.q[begin]
    @test abs(hamiltonian(sol[end].t, sol[end].q, onestep.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, onestep.parameters)) < 2eps()

    # the keyword is the factor of the second weight
    @test projection(SymmetricProjection(Gauss(1); R∞ = 3)).RU == [1 // 2, 3 // 2]
    @test projection(MidpointProjection(Gauss(1); R∞ = 3)).RG == [1 // 2, 3 // 2]
    @test projection(SymplecticProjection(PRK(TableauGauss(1)); R∞ = 3)).RU == [0, 3]

    # the computed value is the default
    @test projection(SymmetricProjection(Gauss(1))).RU≈[1 // 2, -1 // 2] atol=32eps()
    @test projection(MidpointProjection(Gauss(2))).RG≈[1 // 2, 1 // 2] atol=32eps()
    @test projection(SymplecticProjection(PRK(TableauLobattoIIIAIIIB(2)))).RG≈[0, -1] atol=32eps()
    @test projection(SymmetricProjection(VPRKGauss(1))).RU≈[1 // 2, -1 // 2] atol=32eps()
    @test projection(SymplecticProjection(VPSRK3())).RU≈[0, -1] atol=32eps()

    # the parameter reaches the integration: R(∞) of Lobatto IIIC(2) is 0, and the midpoint
    # projection with it is accurate to 1E-3 on the harmonic oscillator, with R∞ = -1 it is not;
    # the run with R∞ = -1 solves with a line search, without which it diverges (issue #367)
    sol = integrate(dae, MidpointProjection(IRK(TableauLobattoIIIC(2))))
    @test relative_maximum_error(sol.q, ref.q) < 1E-3
    sol = integrate(dae, MidpointProjection(IRK(TableauLobattoIIIC(2)); R∞ = -1);
        solver = GeometricSolvers.Newton(; globalization = GeometricSolvers.Backtracking()))
    @test sol.retcode == ReturnCode.Success
    @test relative_maximum_error(sol.q, ref.q) ≥ 1E-3

    # the VPRK wrappers pass the keyword to the projection, for a VPRK method and for a tableau;
    # the computed parameter of Gauss(2) is 1
    for method in (VPRKGauss(2), TableauGauss(2))
        @test projection(VPRKpSymmetric(method; R∞ = 3)).RU == [1 // 2, 3 // 2]
        @test projection(VPRKpSymmetric(method; R∞ = 3)).RG == [1 // 2, 3 // 2]
        @test projection(VPRKpMidpoint(method; R∞ = 3)).RU == [1 // 2, 3 // 2]
        @test projection(VPRKpMidpoint(method; R∞ = 3)).RG == [1 // 2, 3 // 2]
        @test projection(VPRKpSymplectic(method; R∞ = 3)).RU == [0, 3]
        @test projection(VPRKpSymplectic(method; R∞ = 3)).RG == [0, 3]
    end
    @test projection(VPRKpSymmetric(VPRKLobattoIII(2); R∞ = 1)).RU == [1 // 2, 1 // 2]
end

@testset "$(rpad("Symplectic projection with a projection parameter of zero",80))" begin
    zero_parameter = r"^ArgumentError: SymplecticProjection cannot be solved for a projection parameter of zero, got R∞ = "
    @test_throws zero_parameter SymplecticProjection(PRK(TableauLobattoIIIC(2)))
    @test_throws zero_parameter SymplecticProjection(PRK(TableauGauss(2)); R∞ = 0)
    @test_throws zero_parameter SymplecticProjection(PRK(TableauGauss(2)); R∞ = 1e-17)
    @test_throws zero_parameter SymplecticProjection(PRK(TableauGauss(2)); R∞ = -32eps())
    @test projection(SymplecticProjection(PRK(TableauGauss(2)); R∞ = 33eps())).RU ==
          [0, 33eps()]
    @test_throws zero_parameter SymplecticProjection(PRK(TableauGauss(BigFloat, 2)); R∞ = 1e-80)
    @test projection(SymplecticProjection(PRK(TableauGauss(2)); R∞ = 1e-3)).RU == [0, 1e-3]
    @test projection(SymplecticProjection(PRK(TableauGauss(BigFloat, 2)); R∞ = 1e-17)).RU ==
          [0, 1e-17]

    # the symmetric and midpoint projections accept a parameter of zero
    @test projection(SymmetricProjection(LobattoIIIC(2))).RU ≈ [1 // 2, 0] atol=32eps()
    @test projection(MidpointProjection(LobattoIIIC(2))).RU ≈ [1 // 2, 0] atol=32eps()
end

@testset "$(rpad("Post-projection with Runge-Kutta integrators",80))" begin
    sol = integrate(dae, PostProjection(RK4()))
    @test relative_maximum_error(sol.q, ref.q) < 2E-7
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < eps()

    sol = integrate(dae, PostProjection(Gauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-4
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < eps()

    sol = integrate(dae, PostProjection(Gauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-8
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < eps()

    sol = integrate(dae, PostProjection(Gauss(3)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-12
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < eps()

    sol = integrate(dae, PostProjection(Gauss(4)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-16
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < eps()
end

@testset "$(rpad("Midpoint projection with Runge-Kutta integrators",80))" begin

    # R(∞) of the explicit RK4 is unbounded: the parameter 1 gives the equal weights of the
    # midpoint projection
    sol = integrate(dae, MidpointProjection(RK4(); R∞ = 1))
    @test relative_maximum_error(sol.q, ref.q) < 2E-7
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()

    sol = integrate(dae, MidpointProjection(Gauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-4
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()

    sol = integrate(dae, MidpointProjection(Gauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-8
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()

    sol = integrate(dae, MidpointProjection(Gauss(3)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-12
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()

    sol = integrate(dae, MidpointProjection(Gauss(4)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()
end

@testset "$(rpad("Symmetric projection with Runge-Kutta integrators",80))" begin

    # R(∞) of the explicit RK4 is unbounded: the parameter 1 gives the equal weights of the
    # symmetric projection
    sol = integrate(dae, SymmetricProjection(RK4(); R∞ = 1))
    @test relative_maximum_error(sol.q, ref.q) < 2E-7
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()

    sol = integrate(dae, SymmetricProjection(Gauss(1)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-4
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()

    sol = integrate(dae, SymmetricProjection(Gauss(2)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-8
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()

    sol = integrate(dae, SymmetricProjection(Gauss(3)))
    @test relative_maximum_error(sol.q, ref.q) < 1E-12
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()

    sol = integrate(dae, SymmetricProjection(Gauss(4)))
    @test relative_maximum_error(sol.q, ref.q) < 4E-15
    @test abs(hamiltonian(sol[end].t, sol[end].q, dae.parameters) -
              hamiltonian(sol[begin].t, sol[begin].q, dae.parameters)) < 2eps()
end

@testset "$(rpad("Projection parameter on a DAEProblem",80))" begin
    # The Lotka–Volterra DAE has the state (q, v), the vector field (v, 0) and u(λ) = (0, λ), so
    # the projection alone moves v. The Runge–Kutta step on a DAEProblem evaluates only the
    # vector field, so with R∞ = -1 the two corrections cancel on v and the state stays at q₀.
    lvdae(Δt) = LotkaVolterra2d.daeproblem(
        [2.0, 1.0, 2.0, 1.0], zeros(2); timestep = Δt, timespan = (0.0, 1.0))
    lvref(Δt) = integrate(
        LotkaVolterra2d.odeproblem(; timestep = Δt, timespan = (0.0, 1.0)),
        Gauss(8))
    function lverror(method, Δt)
        sol, ref = integrate(lvdae(Δt), method), lvref(Δt)
        maximum(norm(sol.q[n][1:2] - ref.q[n]) / norm(ref.q[n]) for n in eachindex(ref.q))
    end

    weights(problem, m) = projection(integrator_method(GeometricIntegrator(problem, m))).RU

    for P in (SymmetricProjection, MidpointProjection), s in (1, 3)
        # a defaulted parameter is 1 on a DAEProblem and R(∞) on an IODEProblem
        @test weights(lvdae(0.1), P(Gauss(s))) == [1 // 2, 1 // 2]
        @test weights(iodeproblem(), P(VPRKGauss(s)))≈[1 // 2, (-1)^s / 2] atol=32eps()
        # an explicit parameter is kept
        @test weights(lvdae(0.1), P(Gauss(s); R∞ = -1)) == [1 // 2, -1 // 2]
        # a method passed as the keyword `method` is resolved too
        @test projection(integrator_method(GeometricIntegrator(
            lvdae(0.1), P(Gauss(s)); method = P(Gauss(s))))).RU == [1 // 2, 1 // 2]

        # the default converges with order 2 (measured 1.987, errors 5.7e-3 and 1.4e-3); the
        # stationary run has the error of q₀, 0.69, at every step size
        e₁, e₂ = lverror(P(Gauss(s)), 0.1), lverror(P(Gauss(s)), 0.05)
        @test e₁ < 1e-2
        @test log2(e₁ / e₂)≈2 atol=0.1
    end
end

@testset "$(rpad("Solver options of a projection keep the other defaults",80))" begin
    # at this step size, a run that loses the default `f_reltol = 0` differs by 1e-10 or more
    iode = LotkaVolterra2d.iodeproblem([1.0, 1.0]; timespan = (0.0, 5.0), timestep = 0.5,
        parameters = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0))
    options(m; kw...) = GeometricIntegrators.Integrators.solver(
        GeometricIntegrator(iode, m; kw...)).options
    fields = fieldnames(GeometricSolvers.Options)

    for m in (PostProjection(VPRKGauss(2)), MidpointProjection(VPRKGauss(2)),
        SymmetricProjection(VPRKGauss(2)), SymplecticProjection(VPRKGauss(2)))
        default = options(m)
        @test default.f_reltol == 0
        @test default.min_iterations == 1

        # an option that is given changes, and each other one keeps its default
        for (key, value) in pairs((f_abstol = 1e-12, f_reltol = 1e-10,
            min_iterations = 2, max_iterations = 50))
            given = options(m; (key => value,)...)
            @test getfield(given, key) == value
            @test getfield(default, key) != value
            for other in filter(!=(key), fields)
                @test getfield(given, other) == getfield(default, other)
            end
        end

        # an option at its default value changes no step of the solution
        sol = integrate(iode, m)
        given = integrate(iode, m; max_iterations = default.max_iterations)
        @test sol.retcode === ReturnCode.Success
        @test given.retcode === ReturnCode.Success
        @test maximum(norm(sol.q[n] - given.q[n]) / norm(sol.q[n])
        for n in eachindex(sol.q)) <= 8 * eps()
        @test maximum(norm(sol.p[n] - given.p[n]) / norm(sol.p[n])
        for n in eachindex(sol.p)) <= 8 * eps()
    end

    # a non-NonlinearMethod solver skips default_options (no eps call on Rational{BigInt})
    v!(v, t, q, params) = (v .= q)
    u!(u, t, q, λ, params) = (u .= λ)
    ϕ!(ϕ, t, q, params) = (ϕ .= q)
    dae_rat = DAEProblem(v!, u!, ϕ!, (0 // 1, 1 // 1), 1 // 10,
        Rational{BigInt}[1 // 1], Rational{BigInt}[0 // 1])
    @test_throws r"^ArgumentError: ProjectedMethod solves a nonlinear system; solver = nothing is refused" GeometricIntegrator(
        dae_rat, PostProjection(RK4()); solver = nothing)
    @test_throws r"^ArgumentError: solver = :invalid is refused:" GeometricIntegrator(
        dae_rat, PostProjection(RK4()); solver = :invalid)

    # subint receives the initialised parent method's own default_options (solversize = 10 > 8)
    dae5 = DAEProblem(v!, u!, ϕ!, (0.0, 1.0), 0.1, ones(5), zeros(5))
    int_proj = GeometricIntegrator(
        dae5, PostProjection(RadauIIA(2)); parent_solver = GeometricSolvers.Newton())
    int_parent = GeometricIntegrator(dae5, RadauIIA(2))
    @test GeometricIntegrators.Integrators.solver(
        GeometricIntegrators.Integrators.subint(int_proj)).options.f_abstol ==
          GeometricIntegrators.Integrators.solver(int_parent).options.f_abstol
    @test GeometricIntegrators.Integrators.solver(
        GeometricIntegrators.Integrators.subint(int_proj)).options.f_abstol == 10 * eps()
end

@testset "$(rpad("A second run of the variational projections on one integrator",80))" begin
    # Each step of a variational projection starts with the projection of the step before, which
    # the cache holds, so a run from the first step starts from the state of a new integrator,
    # and a second run on one integrator gives the solution of the first. Each integrator is
    # built here, so that its first run is the first on it. The largest relative difference of
    # two solutions in `q` and `p` over all steps, in the norm of `isapprox`, so that a failed
    # assertion prints one number.
    function largest_difference(sol₁, sol₂)
        maximum(0:ntime(sol₁)) do n
            max(norm(sol₁.q[n] - sol₂.q[n]) / max(norm(sol₁.q[n]), norm(sol₂.q[n])),
                norm(sol₁.p[n] - sol₂.p[n]) / max(norm(sol₁.p[n]), norm(sol₂.p[n])))
        end
    end

    # The Lotka–Volterra 2d IODE of `projections_vprk_tests.jl`, on which both variational
    # projections end with `Success`. On the harmonic oscillator, whose `∇ϑ` is singular, the
    # projection on `p` fails, and the projection on `q` ends wrong with `Success` (issue #368).
    Δt = 0.01
    nt = 10
    q₀ = [1.0, 1.0]
    params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)
    iode = LotkaVolterra2d.iodeproblem(q₀; timespan = (0.0, Δt * nt), timestep = Δt,
        parameters = params)

    for m in (VariationalProjectionOnP(VPRKGauss(2)), VariationalProjectionOnQ(VPRKGauss(2)))
        int = GeometricIntegrator(iode, m)
        sol₁ = integrate(int)
        sol₂ = integrate(int)
        @test sol₁.retcode === ReturnCode.Success
        @test sol₂.retcode === ReturnCode.Success
        @test sol₁.q[end] != sol₁.q[begin]
        @test largest_difference(sol₁, sol₂) <= 8 * eps()
    end

    # in single precision
    T = Float32
    iode32 = LotkaVolterra2d.iodeproblem(T.(q₀); timespan = (T(0), T(Δt * nt)),
        timestep = T(Δt), parameters = map(T, params))
    int32 = GeometricIntegrator(iode32, VariationalProjectionOnQ(VPRKGauss(2)))
    sol₁ = integrate(int32)
    sol₂ = integrate(int32)
    @test eltype(sol₁.q[end]) == T
    @test eltype(sol₂.q[end]) == T
    @test sol₁.retcode === ReturnCode.Success
    @test sol₂.retcode === ReturnCode.Success
    @test largest_difference(sol₁, sol₂) <= 8 * eps(T)

    # A run that continues a solution from a step after the first keeps the projection state of
    # the step before it, so two runs over the steps 1:5 and 6:ntime give one run over all steps.
    # The restart at step 6 adds a few eps, and the variational projection doubles the round-off
    # of each step, as the bound `8 * 2^nt * eps` of `projections_vprk_tests.jl` states, so the
    # bound here is 8 * 2^(ntime - 5) * eps, 256 eps for 10 steps. A run that loses the
    # projection state at the restart differs by about 1.5e-4.
    int = GeometricIntegrator(iode, VariationalProjectionOnQ(VPRKGauss(2)))
    sol = GeometricSolution(iode)
    integrate!(sol, int, 1, 5)
    integrate!(sol, int, 6, ntime(sol))
    sol₂ = GeometricSolution(iode)
    integrate!(sol₂, int, 1, ntime(sol₂))
    @test largest_difference(sol, sol₂) <= 8 * 2^(ntime(sol) - 5) * eps()
end
