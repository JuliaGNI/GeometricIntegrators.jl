using GeometricIntegrators
using GeometricIntegrators.Integrators: initmethod, tableau
# using GeometricIntegrators.Integrators: initial_guess!, jacobian!, update_params!
using Test

using GeometricProblems.HarmonicOscillator
using GeometricProblems.HarmonicOscillator: reference_solution, reference_solution_q,
                                            reference_solution_p

ode = odeproblem()
pode = podeproblem()
sode = sodeproblem()
iode = iodeproblem()
idae = idaeproblem()
hode = hodeproblem()
pdae = pdaeproblem()

ref = exact_solution(ode)
pref = exact_solution(pode)

# OBSOLETE (old-API): the `AbstractIntegrator(ode, Tableau...())` / `IntegratorERK`
# constructors were removed in the method-based rearchitecture. The equivalent
# integrator-type checks are now covered by test/integrators/rk/runge_kutta_methods_tests.jl
# (`GeometricIntegrator(ode, ExplicitMidpoint()) <: GeometricIntegrator{<:ERK}` etc.).
# @testset "$(rpad("Runge-Kutta integrators",80))" begin

#     @test typeof(AbstractIntegrator(ode, TableauExplicitMidpoint())) <: IntegratorERK
#     @test typeof(AbstractIntegrator(ode, TableauCrouzeix())) <: IntegratorDIRK
#     @test typeof(AbstractIntegrator(ode, TableauImplicitMidpoint())) <: IntegratorIRK
#     @test typeof(AbstractIntegrator(pode, PartitionedTableau(:eprk_midpoint, TableauExplicitMidpoint()))) <: IntegratorEPRK
#     @test typeof(AbstractIntegrator(pode, PartitionedTableau(:iprk_midpoint, TableauImplicitMidpoint()))) <: IntegratorIPRK
#     @test typeof(AbstractIntegrator(iode, PartitionedTableau(:iprk_midpoint, TableauImplicitMidpoint()))) <: IntegratorPRKimplicit

#     @test_logs (:warn, r"Initializing IntegratorDIRK with explicit tableau Heun2.*") IntegratorDIRK(ode, TableauHeun2())
#     @test_logs (:warn, r"Initializing IntegratorIRK with explicit tableau Heun2.*") IntegratorIRK(ode, TableauHeun2())
#     @test_logs (:warn, r"Initializing IntegratorIRK with diagonally implicit tableau Crouzeix.*") IntegratorIRK(ode, TableauCrouzeix())

#     int_erk  = AbstractIntegrator(ode, TableauExplicitMidpoint())
#     int_dirk = AbstractIntegrator(ode, TableauCrouzeix())
#     int_irk = AbstractIntegrator(ode, TableauImplicitMidpoint())
#     int_eprk = AbstractIntegrator(pode, PartitionedTableau(:eprk_midpoint, TableauExplicitMidpoint()))
#     int_iprk = AbstractIntegrator(pode, PartitionedTableau(:iprk_midpoint, TableauImplicitMidpoint()))

#     @test ndims(ode) == ndims(int_erk)
#     @test ndims(ode) == ndims(int_dirk)
#     @test ndims(ode) == ndims(int_irk)
#     @test ndims(pode) == ndims(int_eprk)
#     @test ndims(pode) == ndims(int_iprk)

# end

@testset "$(rpad("Explicit Runge-Kutta integrators",80))" begin
    sol = integrate(ode, ExplicitEulerRK())
    @test relative_maximum_error(sol, ref).q < 4E-2

    sol = integrate(ode, ExplicitMidpoint())
    @test relative_maximum_error(sol, ref).q < 8E-4

    sol = integrate(ode, RK4())
    @test relative_maximum_error(sol, ref).q < 2E-7
end

@testset "$(rpad("Implicit Runge-Kutta integrators",80))" begin
    sol = integrate(ode, ImplicitEulerRK())
    @test relative_maximum_error(sol, ref).q < 4E-2

    sol = integrate(ode, ImplicitMidpointRK())
    @test relative_maximum_error(sol, ref).q < 4E-4

    sol = integrate(ode, SRK3())
    @test relative_maximum_error(sol, ref).q < 8E-8

    sol = integrate(ode, Gauss(1))
    @test relative_maximum_error(sol, ref).q < 4E-4

    sol = integrate(ode, Gauss(2))
    @test relative_maximum_error(sol, ref).q < 4E-8

    sol = integrate(ode, Gauss(3))
    @test relative_maximum_error(sol, ref).q < 1E-12

    sol = integrate(ode, Gauss(4))
    @test relative_maximum_error(sol, ref).q < 4E-16

    sol = integrate(ode, Gauss(5))
    @test relative_maximum_error(sol, ref).q < 8E-16

    sol = integrate(ode, Gauss(6))
    @test relative_maximum_error(sol, ref).q < 8E-16

    sol = integrate(ode, Gauss(7))
    @test relative_maximum_error(sol, ref).q < 2E-16

    sol = integrate(ode, Gauss(8))
    @test relative_maximum_error(sol, ref).q < 2E-15

    sol = integrate(ode, RadauIA(2))
    @test relative_maximum_error(sol, ref).q < 4E-6

    sol = integrate(ode, RadauIB(2))
    @test relative_maximum_error(sol, ref).q < 4E-8

    sol = integrate(ode, RadauIIA(2))
    @test relative_maximum_error(sol, ref).q < 4E-6

    sol = integrate(ode, RadauIIB(2))
    @test relative_maximum_error(sol, ref).q < 4E-8

    sol = integrate(ode, LobattoIII(2))
    @test relative_maximum_error(sol, ref).q < 8E-4

    sol = integrate(ode, LobattoIIIA(2))
    @test relative_maximum_error(sol, ref).q < 4E-4

    sol = integrate(ode, LobattoIIIB(2))
    @test relative_maximum_error(sol, ref).q < 2E-2

    sol = integrate(ode, LobattoIIIC(2))
    @test relative_maximum_error(sol, ref).q < 8E-4

    sol = integrate(ode, LobattoIIID(2))
    @test relative_maximum_error(sol, ref).q < 8E-4

    sol = integrate(ode, LobattoIIIE(2))
    @test relative_maximum_error(sol, ref).q < 8E-5

    sol = integrate(ode, LobattoIIIF(2))
    @test relative_maximum_error(sol, ref).q < 4E-8

    sol = integrate(ode, LobattoIIIF̄(2))
    @test relative_maximum_error(sol, ref).q < 4E-8

    sol = integrate(ode, LobattoIIIG(2))
    @test relative_maximum_error(sol, ref).q < 1E-4
end

# OBSOLETE (old-API): `IntegratorIRK(...; exact_jacobian=true)`, `update_params!`,
# `computeJacobian` and the block-Jacobian machinery were removed in the
# method-based rearchitecture (the current IRK integrator builds its Jacobian via
# SimpleSolvers). Reviving this test needs a re-implementation; see docs/src/audit.md.
# @testset "$(rpad("Implicit Runge-Kutta integrators with Block Jacobian",80))" begin

#     # Check Block Jacobian for IRK integrators

#     function test_irk_jacobian(ode, tableau; atol=eps())
#         int1 = IntegratorIRK(ode, tableau; exact_jacobian=false)
#         int2 = IntegratorIRK(ode, tableau; exact_jacobian=true)

#         solstep1 = SolutionStep(ode)
#         solstep2 = SolutionStep(ode)

#         initialize!(int1, solstep2)
#         initialize!(int1, solstep2)

#         update_params!(int1, solstep1)
#         update_params!(int2, solstep2)

#         initial_guess!(int1, solstep1)
#         initial_guess!(int2, solstep2)

#         computeJacobian(int1.solver.x, int1.solver.J, int1.solver.Jparams)
#         computeJacobian(int2.solver.x, int2.solver.J, int2.solver.Jparams)

#         @test int1.solver.J ≈ int2.solver.J atol=atol
#     end

#     int = AbstractIntegrator(ode, TableauImplicitMidpoint())
#     jacobian!(int.solver.x, int.solver.J, IntegratorCache(int.params), int.params)
#     @test int.solver.J == - [1.0  0.0; 0.0  1.0] + timestep(ode) / 2 * [0.0  1.0; -parameters(ode).k  0.0]

#     test_IRK_jacobian(ode, TableauGauss(1))
#     test_IRK_jacobian(ode, TableauGauss(2))
#     test_IRK_jacobian(ode, TableauGauss(3))
#     test_IRK_jacobian(ode, TableauGauss(4))

#     # Test integration with block Jacobian

#     int = IntegratorIRK(ode, TableauGauss(1); exact_jacobian=true)
#     sol = integrate(ode, int)
#     @test relative_maximum_error(sol, ref).q < 5E-4

#     int = IntegratorIRK(ode, TableauGauss(2); exact_jacobian=true)
#     sol = integrate(ode, int)
#     @test relative_maximum_error(sol, ref).q < 1E-7

#     int = IntegratorIRK(ode, TableauGauss(3); exact_jacobian=true)
#     sol = integrate(ode, int)
#     @test relative_maximum_error(sol, ref).q < 1E-11

#     int = IntegratorIRK(ode, TableauGauss(4); exact_jacobian=true)
#     sol = integrate(ode, int)
#     @test relative_maximum_error(sol, ref).q < 1E-15

# end

@testset "$(rpad("Diagonally Implicit Runge-Kutta integrators",80))" begin
    sol = integrate(ode, Crouzeix())
    @test relative_maximum_error(sol, ref).q < 4E-5

    sol = integrate(ode, CrankNicolsonRK())
    @test relative_maximum_error(sol, ref).q < 4E-4

    sol = integrate(ode, KraaijevangerSpijker())
    @test relative_maximum_error(sol, ref).q < 8E-2

    sol = integrate(ode, QinZhang())
    @test relative_maximum_error(sol, ref).q < 8E-5
end

@testset "$(rpad("Letters of the symplectic Euler methods",80))" begin
    # The letters are those of Leimkuhler and Reich (2004), Eqs. (4.6)-(4.9): A evaluates at
    # (qₙ₊₁, pₙ) and B at (qₙ, pₙ₊₁). The expected steps are the closed forms of these formulas.
    q₀, p₀, h = 0.7, 1.1, 0.1
    function step(Hq, Hp, method)
        v!(v, t, q, p, params) = (v[1] = Hp(q[1], p[1]); nothing)
        f!(f, t, q, p, params) = (f[1] = -Hq(q[1], p[1]); nothing)
        sol = integrate(PODEProblem(v!, f!, (0.0, h), h, [q₀], [p₀]), method)
        (sol.q[end][1], sol.p[end][1])
    end

    # separable: H = (p² + q²) / 2
    Hq, Hp = (q, p) -> q, (q, p) -> p
    qA = q₀ + h * p₀
    pB = p₀ - h * q₀
    @test all(step(Hq, Hp, SymplecticEulerARK()) .≈ (qA, p₀ - h * qA))
    @test all(step(Hq, Hp, SymplecticEulerBRK()) .≈ (q₀ + h * pB, pB))

    # the names re-exported from GeometricIntegratorsBase carry the same letters
    @test all(step(Hq, Hp, SymplecticEulerA()) .≈ (qA, p₀ - h * qA))
    @test all(step(Hq, Hp, SymplecticEulerB()) .≈ (q₀ + h * pB, pB))

    # non-separable: H = (1 + q²) p² / 2, where the point is seen by the implicit integrator
    Hq, Hp = (q, p) -> q * p^2, (q, p) -> (1 + q^2) * p
    residual(q₁, p₁, q̃, p̃) = hypot(q₁ - q₀ - h * Hp(q̃, p̃), p₁ - p₀ + h * Hq(q̃, p̃))

    q₁, p₁ = step(Hq, Hp, IPRK(SymplecticEulerARK()))
    @test residual(q₁, p₁, q₁, p₀) < 1E-12
    @test residual(q₁, p₁, q₀, p₁) > 1E-3

    q₁, p₁ = step(Hq, Hp, IPRK(SymplecticEulerBRK()))
    @test residual(q₁, p₁, q₀, p₁) < 1E-12
    @test residual(q₁, p₁, q₁, p₀) > 1E-3
end

@testset "$(rpad("Explicit Partitioned Runge-Kutta integrators",80))" begin
    psol = integrate(pode, SymplecticEulerARK())
    perr = relative_maximum_error(psol, pref)
    @test perr.q < 4E-2
    @test perr.p < 1E-3
    @test psol.q == integrate(hode, SymplecticEulerARK()).q

    psol = integrate(pode, SymplecticEulerBRK())
    perr = relative_maximum_error(psol, pref)
    @test perr.q < 4E-2
    @test perr.p < 1E-3
    @test psol.q == integrate(hode, SymplecticEulerBRK()).q

    psol = integrate(pode, LobattoIIIAIIIB(2))
    perr = relative_maximum_error(psol, pref)
    @test perr.q < 2E-4
    @test perr.p < 8E-4
    @test psol.q == integrate(hode, LobattoIIIAIIIB(2)).q

    psol = integrate(pode, LobattoIIIBIIIA(2))
    perr = relative_maximum_error(psol, pref)
    @test perr.q < 2E-4
    @test perr.p < 1E-3
    @test psol.q == integrate(hode, LobattoIIIBIIIA(2)).q

    psol = integrate(pode, RK4())
    perr = relative_maximum_error(psol, pref)
    @test perr.q < 2E-7
    @test perr.p < 4E-7
    @test psol.q == integrate(hode, RK4()).q
end

@testset "$(rpad("Implicit Partitioned Runge-Kutta integrators",80))" begin
    psol = integrate(pode, Gauss(1))
    perr = relative_maximum_error(psol, pref)
    @test perr.q < 4E-4
    @test perr.p < 8E-4
    @test psol.q == integrate(pode, PartitionedGauss(1)).q
    @test psol.q == integrate(pode, ImplicitMidpointRK()).q
    @test psol.q == integrate(hode, Gauss(1)).q
    @test psol.q == integrate(hode, PartitionedGauss(1)).q
    @test psol.q == integrate(hode, ImplicitMidpointRK()).q

    psol = integrate(pode, Gauss(2))
    perr = relative_maximum_error(psol, pref)
    @test perr.q < 4E-8
    @test perr.p < 4E-8
    @test psol.q == integrate(pode, PartitionedGauss(2)).q
    @test psol.q == integrate(hode, Gauss(2)).q
    @test psol.q == integrate(hode, PartitionedGauss(2)).q

    psol = integrate(pode, Gauss(3))
    perr = relative_maximum_error(psol, pref)
    @test perr.q < 1E-12
    @test perr.p < 2E-12
    @test psol.q == integrate(pode, PartitionedGauss(3)).q
    @test psol.q == integrate(hode, Gauss(3)).q
    @test psol.q == integrate(hode, PartitionedGauss(3)).q

    psol = integrate(pode, Gauss(4))
    perr = relative_maximum_error(psol, pref)
    @test perr.q < 4E-16
    @test perr.p < 8E-16
    @test psol.q == integrate(pode, PartitionedGauss(4)).q
    @test psol.q == integrate(hode, Gauss(4)).q
    @test psol.q == integrate(hode, PartitionedGauss(4)).q
end

@testset "$(rpad("Projected Gauss-Legendre Runge-Kutta integrators",80))" begin

    # `CoefficientsPGLRK` requires s ≥ 3: at s = 2 the skew perturbation occupies the
    # order-determining (2,1)/(1,2) entries of X and destroys consistency, so a
    # two-stage method cannot be built at all. (The old disabled test used
    # `CoefficientsPGLRK(2)`, which is why its tolerance was 6E-6 — four orders of
    # magnitude worse than `Gauss(2)` in this very file.)
    @test_throws AssertionError PGLRK(2)

    # Tolerances measured on the harmonic oscillator (Δt = 0.1, nt = 10):
    #   s = 3: 7.5E-13,  s = 4: 2.0E-16 — matching `Gauss(s)` to within a few ulp,
    # as expected since bᵀA = 0 and A·1 = 0 leave the order conditions intact.
    pgsol = integrate(ode, PGLRK(3))
    @test relative_maximum_error(pgsol.q, ref.q) < 1E-12
    @test relative_maximum_error(pgsol.q[end], reference_solution) < 1E-12

    pgsol = integrate(ode, PGLRK(4))
    @test relative_maximum_error(pgsol.q, ref.q) < 4E-16
    @test relative_maximum_error(pgsol.q[end], reference_solution) < 2E-16

    # The point of the method is exact energy conservation. On this linear problem
    # Gauss already conserves the quadratic invariant, so both are at machine
    # precision; the nonlinear case is covered in
    # test/verification/pglrk_convergence_tests.jl.
    let H = HarmonicOscillator.hamiltonian, ps = parameters(ode)
        for s in 3:4
            sol = integrate(ode, PGLRK(s))
            h = [H(sol.t[i], sol.q[i], ps) for i in eachindex(sol.q)]
            @test maximum(abs.(h .- h[1])) / abs(h[1]) < 2E-16
        end
    end

    # traits
    @test isimplicit(PGLRK(3))
    @test isenergypreserving(PGLRK(3))
    @test order(PGLRK(3)) == 6

    # The *tableau* a(λ) is symplectic for every fixed λ, but λ is solved per step from
    # the energy condition, so the step map is not — and exact energy conservation and
    # symplecticity are mutually exclusive anyway. Measured on a nonlinear pendulum at
    # Δt = 0.8, the defect |JᵀΩJ − Ω| converges to 3.1E-7 as the finite-difference step
    # is refined (Gauss(3): 7.3E-12, i.e. FD noise). The trait must stay `missing`.
    @test ismissing(issymplectic(PGLRK(3)))

    # The λ solve must actually find a root on every step. When it does not, the method
    # silently falls back to plain Gauss, which would otherwise show up only as a
    # mysteriously worse energy error, so the fall-back is counted and asserted here.
    let int = GeometricIntegrator(ode, PGLRK(3))
        integrate(int)
        @test GeometricIntegrators.Integrators.cache(int).nfallback == 0
    end

    # Reusing one integrator must give the same answer twice: the reference energy is read
    # from the problem's initial condition on every step, not latched on the first.
    let int = GeometricIntegrator(ode, PGLRK(3))
        @test relative_maximum_error(integrate(int).q, integrate(int).q) == 0
    end

    # PGLRK needs an invariant named `h` to project onto
    let bare = ODEProblem(
            HarmonicOscillator.oscillator_ode_v, timespan(ode), timestep(ode),
            initial_conditions(ode).q; parameters = parameters(ode))
        @test !hasinvariants(bare)
        @test_throws AssertionError integrate(bare, PGLRK(3))
    end

    # `PGLRK(s, Float32)` holds its coefficients in `Float32`. The result differs from the
    # `Float64` result of the same method by round-off, at most `4nt * eps(Float32)` over `nt`
    # steps (measured 0.11 to 0.15 `eps(Float32)`). Coefficients of another element type than
    # the problem's time type are an error, not a conversion.
    let T = Float32, nt = 10
        setup(T) = (timespan = (T(0), T(nt) / 10), timestep = T(0.1),
            parameters = HarmonicOscillator.default_parameters(T))
        ode32 = odeproblem(T[0.5, 0.0]; setup(T)...)
        ode64 = odeproblem([0.5, 0.0]; setup(Float64)...)
        for s in 3:4
            method32 = PGLRK(s, T)
            @test tableau(initmethod(method32, ode32)) === tableau(method32)
            sol32 = integrate(ode32, method32)
            sol = integrate(ode64, PGLRK(s))
            @test eltype(sol32.q[end]) == T
            @test sol32.q[end] != sol32.q[begin]
            @test maximum(maximum(abs.(sol32.q[i] .- sol.q[i])) for i in eachindex(sol.q)) <
                  4nt * eps(T)
        end
        @test_throws r"^ArgumentError: the tableau of PGLRK has the element type Float64 and the problem has the time type Float32; build the method from a tableau of element type Float32, or from a named method and the type Float32$" integrate(
            ode32, PGLRK(3))
    end
end

@testset "$(rpad("Integrate PODE and HODE with ODE Runge-Kutta integrators",80))" begin
    for s in 1:4
        code = convert(ODEProblem, pode)
        csol = integrate(code, Gauss(s))
        psol = integrate(pode, Gauss(s))

        @test csol.q[end][1] == psol.q[end][1]
        @test csol.q[end][2] == psol.p[end][1]
    end

    for s in 1:4
        code = convert(ODEProblem, hode)
        csol = integrate(code, Gauss(s))
        hsol = integrate(hode, Gauss(s))

        @test csol.q[end][1] == hsol.q[end][1]
        @test csol.q[end][2] == hsol.p[end][1]
    end

    for s in 1:4
        code = convert(PODEProblem, hode)
        csol = integrate(code, Gauss(s))
        hsol = integrate(hode, Gauss(s))

        @test csol.q[end][1] == hsol.q[end][1]
        @test csol.p[end][1] == hsol.p[end][1]
    end
end
