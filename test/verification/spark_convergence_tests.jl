using GeometricIntegrators
using GeometricIntegrators.SPARK
using GeometricProblems.LotkaVolterra2d
using GeometricProblems: HarmonicOscillator
using Logging
using RungeKutta
using Test

import GeometricSolutions: ReturnCode

include("../helpers/verification_utilities.jl")
include("../helpers/rounding_sweep.jl")

# Dynamic (multi-Δt) convergence verification for the SPARK family, mirroring the
# other test/verification/*_convergence_tests.jl suites. SPARK methods integrate the
# degenerate Lotka–Volterra system in its various DAE formulations; the reference is
# a high-order Gauß collocation of the ODE form at the matching Δt. Expected orders
# are the tableau `o` fields (Gauß 2s, Lobatto-pair 2s−2), except for GL-VPRK and
# GL-HPARK, whose order on these DAEs is s + 1 for odd s and s for even s. Confirmed order
# deficiencies / divergent / singular methods are recorded as @test_broken at the
# documented order with a root-cause tag — see the "SPARK submodule" pass in
# docs/src/audit.md for the A/B/C classification.

const q₀ = [1.0, 1.0]
const params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)
const T = 1.0

steps(n0, k) = T ./ (n0 .* 2 .^ (0:k))
emq(sol, ref) = relative_maximum_error(sol.q, ref.q)

# Reference: Gauß(8) collocation of the ODE form at the same Δt.
function href(Δt)
    integrate(odeproblem(q₀; timespan = (0.0, T), timestep = Δt, parameters = params), Gauss(8))
end
ref_ode(prob) = href(timestep(prob))

build_idae(Δt) = idaeproblem(q₀; timespan = (0.0, T), timestep = Δt, parameters = params)
build_pdae(Δt) = pdaeproblem(q₀; timespan = (0.0, T), timestep = Δt, parameters = params)
build_ldae(Δt) = ldaeproblem(q₀; timespan = (0.0, T), timestep = Δt, parameters = params)
build_hdae(Δt) = hdaeproblem(q₀; timespan = (0.0, T), timestep = Δt, parameters = params)
function build_ldae_slrk(Δt)
    ldaeproblem_slrk(q₀; timespan = (0.0, T), timestep = Δt, parameters = params)
end

# @test_broken helper for methods that do not converge, diverge, or have a singular stage
# system. Any thrown exception is recorded as broken (that is exactly the deficiency under
# test).
#
# A failed step does not throw: the time-stepping loop of GeometricIntegratorsBase warns
# naming the timestep and the status code of GeometricSolvers, and a `SINGULAR` or
# `NONFINITE` step ends the run with the trajectory truncated there — so the deficiency
# arrives as a nonsensical convergence order rather than as a throw, and is recorded broken
# either way. A run that ends with `ReturnCode.Unstable` or `ReturnCode.InternalLinearSolveFailed`
# has the error `NaN`, and an order from a sweep with such a run is no estimate: two truncated
# runs of `HPARKLobattoIIIAIIIB(2)`, ended `Unstable` after 4 of 10 and 3 of 20 steps with the
# errors 3.53 and 1.0, gave the order 1.82 (GeometricSolvers 0.1.6, aarch64, Julia 1.13). The
# measurement runs under a `NullLogger`, because these (correct) warnings fire from the
# diverging methods below.
function emq_truncated(sol, ref)
    sol.retcode in (ReturnCode.Unstable, ReturnCode.InternalLinearSolveFailed) ? NaN :
    emq(sol, ref)
end

# An order estimate `r` gives `expected` only where every run of its sweep reached its end: a
# sweep with a truncated run can still fit an order near `expected`, as the two runs of
# `HPARKLobattoIIIAIIIB(2)` above did.
order_holds(r, expected) = !any(isnan, r.errs) && isapprox(r.order, expected; atol = 0.4)

function broken_order(builder, method, tsteps, expected; label)
    @testset "$(label): order ≈ $(expected) (broken)" begin
        ok = try
            r = with_logger(NullLogger()) do
                estimate_convergence_order(builder, method, tsteps;
                    reference = ref_ode, errormetric = emq_truncated, plateau = 5e-13)
            end
            order_holds(r, expected)
        catch
            false
        end
        @test_broken ok  # issue #245
    end
end

# `broken_order` as a rate, for an IDAE method whose order depends on rounding: the order is
# estimated from each start of `perturbed_starts(q₀, 24)`, 50 starts, and the deficiency is that
# fewer than 3/4 of them give `expected`. The sweep runs under a `NullLogger`, because the warning
# of the time-stepping loop of GeometricIntegratorsBase would fire from most starts.
function broken_order_rate(method, tsteps, expected; label)
    @testset "$(label): order ≈ $(expected) over 50 starts (broken)" begin
        hits = map(perturbed_starts(q₀, 24)) do q
            build(Δt) = idaeproblem(q; timespan = (0.0, T), timestep = Δt, parameters = params)
            function reference(prob)
                ode = odeproblem(q; timespan = (0.0, T), timestep = timestep(prob),
                    parameters = params)
                integrate(ode, Gauss(8))
            end
            try
                r = with_logger(NullLogger()) do
                    estimate_convergence_order(build, method, tsteps;
                        reference = reference, errormetric = emq_truncated, plateau = 5e-13)
                end
                order_holds(r, expected)
            catch
                false
            end
        end
        @test_broken count(hits) ≥ 3 * length(hits) / 4  # issue #245
    end
end

function conv(builder, method, tsteps, expected; label)
    test_convergence_order(builder, method, tsteps; reference = ref_ode,
        errormetric = emq, expected = expected, atol = 0.4, plateau = 5e-13, label = label)
end

# The harmonic-oscillator PDAE, against its exact solution. On Lotka–Volterra the internal
# stages of an HSPARK primary projection carry no velocity, and all HSPARK primary symmetric
# methods agree to round-off; here each method shows its own order. The error is absolute,
# because q passes through zero and a relative error there measures nothing.
const T_ho = 10.0
build_ho(Δt) = HarmonicOscillator.pdaeproblem(; timespan = (0.0, T_ho), timestep = Δt)
function ref_ho(prob)
    HarmonicOscillator.exact_solution(HarmonicOscillator.podeproblem(;
        timespan = (0.0, T_ho), timestep = timestep(prob)))
end
emq_abs(sol, ref) = maximum(n -> maximum(abs, sol.q[n] .- ref.q[n]), eachtimestep(sol))

@testset "An order estimate with a truncated run gives no order" begin
    @test order_holds((errs = [4e-3, 1e-3], order = 2.0), 2)
    @test !order_holds((errs = [4e-3, 1e-3], order = 1.5), 2)
    # one run cut short, and an order within the tolerance of `expected`, the order 1.82 of the
    # truncated sweep of `HPARKLobattoIIIAIIIB(2)`
    @test !order_holds((errs = [NaN, 1.0, 0.25], order = 1.82), 2)
end

@testset "SPARK convergence" begin
    @testset "SLRK (LDAE)" begin
        conv(build_ldae_slrk, SLRKLobattoIIIAB(2),
            steps(20, 3), 2; label = "SLRKLobattoIIIAB(2)")
        conv(build_ldae_slrk, SLRKLobattoIIIBA(2),
            steps(20, 3), 2; label = "SLRKLobattoIIIBA(2)")
        conv(build_ldae_slrk, SLRKLobattoIIICC̄(2),
            steps(20, 3), 2; label = "SLRKLobattoIIICC̄(2)")
        conv(build_ldae_slrk, SLRKLobattoIIIC̄C(2),
            steps(20, 3), 2; label = "SLRKLobattoIIIC̄C(2)")
        conv(build_ldae_slrk, SLRKLobattoIIID(2),
            steps(20, 3), 2; label = "SLRKLobattoIIID(2)")
        conv(build_ldae_slrk, SLRKLobattoIIIE(2),
            steps(20, 3), 2; label = "SLRKLobattoIIIE(2)")
        conv(build_ldae_slrk, SLRKLobattoIIIAB(3),
            steps(20, 3), 4; label = "SLRKLobattoIIIAB(3)")
        conv(build_ldae_slrk, SLRKLobattoIIIBA(3),
            steps(20, 3), 4; label = "SLRKLobattoIIIBA(3)")
        conv(build_ldae_slrk, SLRKLobattoIIICC̄(3),
            steps(20, 3), 4; label = "SLRKLobattoIIICC̄(3)")
        conv(build_ldae_slrk, SLRKLobattoIIIC̄C(3),
            steps(20, 3), 4; label = "SLRKLobattoIIIC̄C(3)")
        conv(build_ldae_slrk, SLRKLobattoIIID(3),
            steps(20, 3), 4; label = "SLRKLobattoIIID(3)")
        conv(build_ldae_slrk, SLRKLobattoIIIE(3),
            steps(20, 3), 4; label = "SLRKLobattoIIIE(3)")
    end

    @testset "SPARK (IDAE)" begin
        conv(build_idae, SPARKGLRK(1), steps(20, 3), 2; label = "SPARKGLRK(1)")
        conv(build_idae, SPARKGLRK(2), steps(20, 3), 4; label = "SPARKGLRK(2)")
        conv(build_idae, SPARKGLVPRK(1), steps(20, 3), 2; label = "SPARKGLVPRK(1)")
        # GL-VPRK and GL-HPARK impose the constraint at every internal stage, and their order on
        # these DAEs is s + 1 for odd s and s for even s, not the order 2s of the tableau field
        # `o`, which holds on an ODE. At s = 2 the two methods agree to eight digits. Neither
        # reads a projection parameter: HPARK has none, and SPARKVPRK ignores its keyword R∞
        # (KNOWN_ISSUES K32).
        conv(build_idae, SPARKGLVPRK(2), steps(20, 3), 2; label = "SPARKGLVPRK(2)")
        conv(build_idae, SPARKGLVPRK(3), steps(20, 3), 4; label = "SPARKGLVPRK(3)")
        conv(build_idae, SPARKGLVPRK(4), steps(20, 3), 4; label = "SPARKGLVPRK(4)")
        conv(build_idae, SPARKLobABC(2), steps(20, 3), 2; label = "SPARKLobABC(2)")
        conv(build_idae, SPARKLobABC(3), steps(20, 3), 4; label = "SPARKLobABC(3)")
        conv(build_idae, SPARKLobABD(2), steps(20, 3), 2; label = "SPARKLobABD(2)")
        conv(build_idae, SPARKLobABD(3), steps(20, 3), 4; label = "SPARKLobABD(3)")
    end

    @testset "VPARK / VSPARK primary (IDAE)" begin
        conv(build_idae, TableauGausspSymplectic(2), steps(20, 3),
            4; label = "TableauGausspSymplectic(2)")
        conv(build_idae, TableauLobattoIIIAIIIBpSymplectic(3),
            steps(20, 3), 4; label = "LobattoIIIAIIIBpSymplectic(3)")
        conv(build_idae, TableauLobattoIIIBIIIApSymplectic(3),
            steps(20, 3), 4; label = "LobattoIIIBIIIApSymplectic(3)")
        conv(build_idae, TableauVSPARKGLRKpMidpoint(2),
            steps(20, 3), 4; label = "VSPARKGLRKpMidpoint(2)")
        conv(build_idae, TableauVSPARKGLRKpSymplectic(2),
            steps(20, 3), 4; label = "VSPARKGLRKpSymplectic(2)")
        conv(build_idae, TableauVSPARKGLRKpSymmetric(2),
            steps(20, 3), 4; label = "VSPARKGLRKpSymmetric(2)")

        # Both of these were casualties of the R∞ = -1^(s+1) precedence bug, which
        # pinned R∞ to -1 at every s instead of (-1)^(s+1). At s = 3 the correct value
        # is +1, and restoring it lifts AIIIB from order 3.09 to 3.999 and BIIIA from
        # a failed measurement to 4.000. They are the only two Lobatto-pair projections
        # whose order the sign actually moved, so they are the regression guard for it.
        conv(build_idae, TableauVSPARKLobattoIIIAIIIBpSymmetric(3),
            steps(20, 3), 4; label = "VSPARKLobattoIIIAIIIBpSymmetric(3)")
        conv(build_idae, TableauVSPARKLobattoIIIBIIIApSymmetric(3),
            steps(20, 3), 4; label = "VSPARKLobattoIIIBIIIApSymmetric(3)")
    end

    @testset "VSPARK general (IDAE)" begin
        # Its stage system is singular at s = 2; the SVD solve of VSPARK's default solver
        # converges at every step, with errors 2.46e-4 to 3.84e-6 and order 2.00
        # (GeometricSolvers 0.1.6, aarch64, Julia 1.13).
        conv(build_idae, VSPARK(SPARKLobattoIIIAIIIB(2)), steps(20, 3),
            2; label = "VSPARK(SPARKLobattoIIIAIIIB(2))")
        conv(build_idae, VSPARK(SPARKLobattoIIIAIIIB(3)), steps(20, 3),
            4; label = "VSPARK(SPARKLobattoIIIAIIIB(3))")
    end

    @testset "VSPARK secondary (LDAE)" begin
        conv(build_ldae, TableauVSPARKLobattoIIIAB(2),
            steps(20, 3), 2; label = "VSPARKLobattoIIIAB(2)")
        conv(build_ldae, TableauVSPARKLobattoIIIAB(3),
            steps(20, 3), 4; label = "VSPARKLobattoIIIAB(3)")
        conv(build_ldae, TableauVSPARKGLRKLobattoIIIAB(1),
            steps(20, 3), 2; label = "VSPARKGLRKLobattoIIIAB(1)")
        conv(build_ldae, TableauVSPARKGLRKLobattoIIIAB(2),
            steps(20, 3), 4; label = "VSPARKGLRKLobattoIIIAB(2)")
    end

    @testset "HPARK / HSPARK (PDAE)" begin
        conv(build_pdae, TableauHPARKGLRK(1), steps(20, 3), 2; label = "HPARKGLRK(1)")
        # order s + 1 for odd s and s for even s, as GL-VPRK in "SPARK (IDAE)" above
        conv(build_pdae, TableauHPARKGLRK(2), steps(20, 3), 2; label = "HPARKGLRK(2)")
        conv(build_pdae, TableauHPARKGLRK(3), steps(20, 3), 4; label = "HPARKGLRK(3)")
        conv(build_pdae, TableauHPARKGLRK(4), steps(20, 3), 4; label = "HPARKGLRK(4)")
        conv(build_pdae, HSPARK(SPARKGLRK(1)), steps(20, 3),
            2; label = "HSPARK(SPARKGLRK(1))")
        conv(build_pdae, HSPARK(SPARKGLRK(2)), steps(20, 3),
            4; label = "HSPARK(SPARKGLRK(2))")
        conv(build_pdae, HSPARK(SPARKLobABC(3)), steps(20, 3),
            4; label = "HSPARK(SPARKLobABC(3))")
        conv(build_pdae, HSPARK(SPARKLobABD(3)), steps(20, 3),
            4; label = "HSPARK(SPARKLobABD(3))")
        conv(build_pdae, TableauHSPARKLobattoIIIAIIIBpSymmetric(2),
            steps(20, 3), 2; label = "HSPARKLobattoIIIAIIIBpSymmetric(2)")
    end

    # Each bound is at least 10 times the error at the finest step, measured on Julia 1.13.4 and
    # 1.12.7 with RungeKutta 0.7.0 and GeometricProblems 0.10.2 (the same on both): 6.53e-5,
    # 3.40e-10, 5.20e-5, 4.09e-11, 4.87e-12, 2.25e-5, 1.73e-10 and 1.30e-12, in the order below.
    @testset "HSPARK primary symmetric (harmonic-oscillator PDAE)" begin
        st24 = [0.2, 0.1, 0.05, 0.025]
        st6 = [1.0, 0.5, 0.25, 0.125]
        cases = [
            (TableauHSPARKGLRKpSymmetric(1), st24, 2, 7e-4),
            (TableauHSPARKGLRKpSymmetric(2), st24, 4, 4e-9),
            (TableauHSPARKLobattoIIIAIIIBpSymmetric(2), st24, 2, 6e-4),
            (TableauHSPARKLobattoIIIAIIIBpSymmetric(3), st24, 4, 5e-10),
            (TableauHSPARKLobattoIIIAIIIBpSymmetric(4), st6, 6, 5e-11),
            (TableauHSPARKLobattoIIIBIIIApSymmetric(2), st24, 2, 3e-4),
            (TableauHSPARKLobattoIIIBIIIApSymmetric(3), st24, 4, 2e-9),
            (TableauHSPARKLobattoIIIBIIIApSymmetric(4), st6, 6, 2e-11)
        ]
        for (method, tsteps, expected, bound) in cases
            r = test_convergence_order(build_ho, method, tsteps; reference = ref_ho,
                errormetric = emq_abs, expected = expected, atol = 0.4, plateau = 5e-13,
                label = string(method.tableau.name))
            @test r.errs[end] < bound
        end
    end

    # ---------------------------------------------------------------------------
    # Known deficiencies (see docs/src/audit.md, SPARK submodule pass). These
    # are inherent properties of the methods (category A), not implementation bugs:
    #   * symplectic Lobatto pairs enforcing the constraint at the solution reduce
    #     order or diverge on the degenerate Lagrangian (papers, Sec. 3.4);
    #   * the s = 2 pairs give a degenerate (singular) stage system.
    # HSPARK-secondary Lobatto (below) remains @test_broken for an implementation
    # reason (category B): a residual singularity in the ω secondary-constraint block.
    # ---------------------------------------------------------------------------
    @testset "Known deficiencies (broken)" begin
        # symplectic Lobatto-pair order reduction / divergence on the degenerate system
        broken_order(build_idae, SPARKLobattoIIIAIIIB(3), steps(20, 3),
            4; label = "SPARKLobattoIIIAIIIB(3)")
        broken_order(build_idae, SPARKGLRKLobattoIIIAIIIB(2), steps(20, 3),
            4; label = "SPARKGLRKLobattoIIIAIIIB(2)")
        # its order depends on rounding: ≈ 2 from 1 of 50 starts on aarch64 with Julia 1.12 and
        # 1.13 (`scripts/spark_rounding_sweep.jl`), and ≈ 2 at q₀ on a CI runner
        broken_order_rate(SPARKLobattoIIIBIIIA(2), steps(10, 2), 2;
            label = "SPARKLobattoIIIBIIIA(2)")
        broken_order(build_pdae, TableauHPARKLobattoIIIAIIIB(2),
            steps(10, 2), 2; label = "HPARKLobattoIIIAIIIB(2)")

        # singular stage system at s = 2
        broken_order(build_idae, VSPARK(SPARKLobABC(2)), steps(10, 1),
            2; label = "VSPARK(SPARKLobABC(2))")

        # HSPARK-secondary: residual singularity in the ω secondary-constraint block
        broken_order(build_hdae, TableauHSPARKLobattoIIIAB(2), steps(10, 1),
            2; label = "TableauHSPARKLobattoIIIAB(2)")
        broken_order(build_hdae, TableauHSPARKGLRKLobattoIIIAB(2), steps(10, 1),
            4; label = "TableauHSPARKGLRKLobattoIIIAB(2)")
    end
end
