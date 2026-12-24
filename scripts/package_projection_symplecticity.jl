# The symplecticity defect of one step of the package's projected VPRK methods.
#
# Usage, from the root of the repository, with a resolved Manifest.toml there and TestEnv in the
# default environment:
#
#     julia --startup-file=no --project=. scripts/package_projection_symplecticity.jl
#
# One step of a method from (q, p = ϑ(q)) is a map q ↦ q̂. On the massless charged particle, d = 2
# and both components of ϑ are nonlinear, so the map preserves dϑ exactly when
#
#     det(J) Ω(q̂) = Ω(q) ,   J = ∂q̂/∂q ,   Ω = ∂ϑ₂/∂q₁ - ∂ϑ₁/∂q₂ .
#
# J is a central difference of order four on the package's own integrator. VPRKpVariationalP and
# VPRKpVariationalQ are left out: their step takes the multiplier of the step before, so one step
# is no map of q alone.

using TestEnv
TestEnv.activate()

using GeometricIntegrators
using LinearAlgebra
using Printf

import GeometricProblems.MasslessChargedParticle as MCP

const PARAMS = MCP.default_parameters()

Ω(q) = MCP.dϑ₂dx₁(0.0, q, PARAMS) - MCP.dϑ₁dx₂(0.0, q, PARAMS)

function onestep(method, q, h)
    prob = MCP.iodeproblem(q; timespan = (0.0, h), timestep = h, parameters = PARAMS)
    sol = integrate(prob, method; on_failure = :error)
    return collect(sol.q[1])
end

function defect(method, q, h; δ = 1e-3)
    J = zeros(2, 2)
    for j in 1:2
        e = [j == 1, j == 2] .* δ
        step(k) = onestep(method, q .+ k .* e, h)
        J[:, j] .= (8 .* (step(1) .- step(-1)) .- (step(2) .- step(-2))) ./ (12δ)
    end
    q̂ = onestep(method, q, h)
    return abs(det(J) * Ω(q̂) - Ω(q)) / abs(Ω(q))
end

const STEPS = (0.4, 0.2, 0.1)
const METHODS = (:VPRKpStandard, :VPRKpSymplectic, :VPRKpSymmetric, :VPRKpMidpoint,
    :VPRKpInternal, :VPRKpLegendre)

const DEFECTS = Dict{Tuple{Symbol, Int}, Vector{Float64}}()

for s in 1:2, name in METHODS

    method = getfield(GeometricIntegrators, name)(VPRKGauss(s))
    d = DEFECTS[name, s] = [defect(method, copy(MCP.q₀), h) for h in STEPS]
    defects = join((@sprintf("%.1e", x) for x in d), "  ")
    orders = join((@sprintf("%.1f", log2(d[i] / d[i + 1])) for i in 1:2), "  ")
    @printf("%-16s s=%d  %s  orders %s\n", name, s, defects, orders)
end

# With two stages the smallest defects reach the round-off of J, so only s = 1 is asserted.
for name in METHODS
    d = DEFECTS[name, 1]
    d[1] > 1e-9 || error("$(name): no defect, $(d)")
    all(2.8 .< log2.(d[1:2] ./ d[2:3]) .< 5.3) || error("$(name): the order, $(d)")
end
isapprox(DEFECTS[:VPRKpSymplectic, 1], DEFECTS[:VPRKpStandard, 1]; rtol = 0.01) ||
    error("VPRKpSymplectic and VPRKpStandard differ")
println("H-SYMPLECTICITY")
