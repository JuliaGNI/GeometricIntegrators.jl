# A nonseparable test Hamiltonian, H(q, p) = (q² + 1)(p² + 1)/2, the example of Tao (2016), with its
# initial condition (q, p) = (-3, 0) on the level set H = 5, and its decomposition into five ridges
# for `RidgeSplitting`.

using GeometricIntegrators

nso_hamiltonian(t, q, p, params) = (q[1]^2 + 1) * (p[1]^2 + 1) / 2
nso_v(v, t, q, p, params) = (v[1] = (q[1]^2 + 1) * p[1]; nothing)
nso_f(f, t, q, p, params) = (f[1] = -(p[1]^2 + 1) * q[1]; nothing)

function nso_problem(; timespan = (0.0, 10.0), timestep = 0.01, q₀ = [-3.0], p₀ = [0.0])
    HODEProblem(nso_v, nso_f, nso_hamiltonian, timespan, timestep, q₀, p₀)
end

# H = Σᵢ ϕᵢ(wᵢᵀ z) with wᵢ = (cos θᵢ, sin θᵢ), θᵢ = (i - 1)π/5 and ϕᵢ(u) = 1/10 + u²/5 + αᵢ u⁴:
# Σᵢ (wᵢᵀ z)² = 5|z|²/2 for these five directions, and the αᵢ solve the five equations for the
# coefficients of q⁴, q³p, q²p², qp³ and p⁴ in Σᵢ αᵢ (wᵢᵀ z)⁴ = q²p²/2.
const nso_θ = [(i - 1) * π / 5 for i in 1:5]
const nso_W = permutedims(hcat(cos.(nso_θ), sin.(nso_θ)))
const nso_α = [binomial(4, k) * cos(θ)^(4 - k) * sin(θ)^k for k in 0:4, θ in nso_θ] \
              [0.0, 0.0, 0.5, 0.0, 0.0]

nso_ridge(i, u) = 1 / 10 + u^2 / 5 + nso_α[i] * u^4
nso_dridge(i, u) = 2u / 5 + 4 * nso_α[i] * u^3
