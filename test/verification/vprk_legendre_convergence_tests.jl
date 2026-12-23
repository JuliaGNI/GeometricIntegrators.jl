using GeometricIntegrators
using GeometricProblems.LotkaVolterra2d
using Test

# `VPRKpLegendre(VPRKGauss(s))` has the order 2s of the Gauss tableau on a degenerate Lagrangian,
# where the unprojected `VPRKGauss(2)` has the observed order 2 at these steps. The final-value
# error at t = 1 is measured against Gauss(8) at the same step. Release v0.11.4 has the observed
# orders 2.000 for s = 1 and 4.000 for s = 2 at these steps; at Δt = 0.1 its solve leaves the
# domain of the logarithm of the Hamiltonian. For s = 3 the error reaches round-off within these
# steps.
const q₀ = [1.0, 1.0]
const params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)

function final_value_error(method, timestep)
    args = (timespan = (0.0, 1.0), timestep = timestep, parameters = params)
    ref = integrate(odeproblem(q₀; args...), Gauss(8)).q[end]
    q = integrate(iodeproblem(q₀; args...), method).q[end]
    maximum(abs, q .- ref) / maximum(abs, ref)
end

@testset "Order of VPRKpLegendre(VPRKGauss($s))" for s in 1:2
    errors = [final_value_error(VPRKpLegendre(VPRKGauss(s)), Δt)
              for Δt in (0.05, 0.025, 0.0125)]
    for i in 1:2
        @test log2(errors[i] / errors[i + 1]) ≥ 2s - 0.1
    end
end
