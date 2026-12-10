using GeometricIntegrators
using GeometricProblems.HarmonicOscillator
using Test

include("../helpers/verification_utilities.jl")

const T = 1.0
build(Δt) = lodeproblem(; timespan = (0.0, T), timestep = Δt)
function pref(prob)
    exact_solution(podeproblem(; timespan = timespan(prob), timestep = timestep(prob)))
end
steps(n0, k) = T ./ (n0 .* 2 .^ (0:k))
emq(sol, ref) = relative_maximum_error(sol.q, ref.q)

# Trivial velocity map φ_h(q̄, q) = (q - q̄)/Δt and its derivatives, matching the
# existing Hamilton-Pontryagin integrator tests.
ϕ(v, q̄, q, a, Δt) = (v .= (q .- q̄) ./ Δt)
function D₁ϕ(d, q̄, q, a, Δt)
    d .= 0
    for i in eachindex(q)
        d[i, i] = -1 / Δt
    end
end
function D₂ϕ(d, q̄, q, a, Δt)
    d .= 0
    for i in eachindex(q)
        d[i, i] = +1 / Δt
    end
end
Dₐϕ(d, q̄, q, a, Δt) = (d .= 0)

@testset "Hamilton-Pontryagin convergence" begin
    # The HP integrators relax the solver residual tolerance to f_abstol = 8e-15. HPI has no
    # solversize method, so GeometricIntegratorsBase's default f_abstol is 8eps ≈ 1.78e-15
    # (KNOWN_ISSUES K44). Under GeometricSolvers 0.1.6 the residual floor of a step grows like
    # 1/Δt: 2.5e-16 at Δt = 1/10, 4.4e-15 at 1/160 and 8.8e-15 at 1/320. At f_abstol = 4e-15
    # the finest step, Δt = 1/160, stalls (18 midpoint and 15 trapezoidal STALLED steps); at
    # 8e-15, no step warns (aarch64, Julia 1.13). @test_nowarn is the tripwire: a converged
    # solve must not warn.
    @test_nowarn test_convergence_order(
        build, HPImidpoint(ϕ, D₁ϕ, D₂ϕ, Dₐϕ, Float64[]), steps(10, 4);
        reference = pref, errormetric = emq, expected = 2, label = "HPImidpoint",
        integrate_options = (f_abstol = 8e-15,))
    @test_nowarn test_convergence_order(
        build, HPItrapezoidal(ϕ, D₁ϕ, D₂ϕ, Dₐϕ, Float64[]), steps(10, 4);
        reference = pref, errormetric = emq, expected = 2, label = "HPItrapezoidal",
        integrate_options = (f_abstol = 8e-15,))
end
