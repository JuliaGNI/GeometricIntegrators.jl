using GeometricIntegrators
using LinearAlgebra: norm
using Test

include("../helpers/verification_utilities.jl")
include("../helpers/nonseparable_oscillator.jl")

# The explicit methods for nonseparable Hamiltonians on H = (q² + 1)(p² + 1)/2: the error of the
# final state at T = 10 against a Gauss(6) reference with Δt = 10⁻³.
const T = 10.0
build(Δt) = nso_problem(; timespan = (0.0, T), timestep = Δt)
const ref = integrate(build(1e-3), Gauss(6))
reference(prob) = ref
efinal(sol, ref) = norm(vcat(sol.q[end] - ref.q[end], sol.p[end] - ref.p[end]))
const timesteps = T ./ (1000 .* 2 .^ (0:3))

@testset "Convergence of the explicit methods for nonseparable Hamiltonians" begin
    test_convergence_order(build, RidgeSplitting(nso_W, nso_dridge), timesteps;
        reference, errormetric = efinal, expected = 2, label = "RidgeSplitting, Strang")
    test_convergence_order(
        build, RidgeSplitting(nso_W, nso_dridge, TripleJump()), timesteps;
        reference, errormetric = efinal, expected = 4, label = "RidgeSplitting, TripleJump")
    test_convergence_order(build, Tao(20.0), timesteps;
        reference, errormetric = efinal, expected = 2, label = "Tao, Strang")
    test_convergence_order(build, Tao(20.0, TripleJump()), timesteps;
        reference, errormetric = efinal, expected = 4, label = "Tao, TripleJump")
    test_convergence_order(build, Pihajoki(), timesteps;
        reference, errormetric = efinal, expected = 2, label = "Pihajoki")

    # at T = 10 a first-order error of Pihajoki's method can still decrease by 4 per halving
    # of Δt on this orbit, so it is also checked at T = 1
    build₁(Δt) = nso_problem(; timespan = (0.0, 1.0), timestep = Δt)
    ref₁ = integrate(build₁(1e-4), Gauss(6))
    test_convergence_order(build₁, Pihajoki(), timesteps ./ T;
        reference = prob -> ref₁, errormetric = efinal, expected = 2, label = "Pihajoki, T = 1")
end
