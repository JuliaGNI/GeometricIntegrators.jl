using GeometricIntegrators
using GeometricEquations
using GeometricProblems.HenonHeilesPotential
using GeometricProblems.LotkaVolterra2d
using GeometricSolutions
import GeometricSolutions: ReturnCode
using QuadratureRules
using Test

include("../helpers/verification_utilities.jl")

# Quartic double-well Hamiltonian H(q, p) = p^2 / 2 + (q^2 - 1)^2 / 4.
# Its vector field is cubic, so 2- and 3-point Gauss-Legendre quadrature integrates
# the averaged vector field exactly.
dw_h(t, q, p, params) = p[1]^2 / 2 + (q[1]^2 - 1)^2 / 4
dw_h_ode(t, z, params) = z[2]^2 / 2 + (z[1]^2 - 1)^2 / 4

function dw_v!(v, t, q, p, params)
    v[1] = p[1]
    return nothing
end

function dw_f!(f, t, q, p, params)
    f[1] = -q[1] * (q[1]^2 - 1)
    return nothing
end

function dw_ode_v!(v, t, z, params)
    v[1] = z[2]
    v[2] = -z[1] * (z[1]^2 - 1)
    return nothing
end

function dw_hode(::Type{T} = Float64; tspan = (zero(T), T(2)), dt = T(1) / 10) where {T}
    HODEProblem(dw_v!, dw_f!, dw_h, tspan, dt, T[T(13) / 10], T[T(4) / 10])
end

function dw_ode(::Type{T} = Float64; tspan = (zero(T), T(2)), dt = T(1) / 10) where {T}
    ODEProblem(dw_ode_v!, tspan, dt, T[T(13) / 10, T(4) / 10])
end

function rel_energy_drift_hode(sol, h, ps)
    h0 = h(sol.t[0], sol.q[0], sol.p[0], ps)
    maximum(abs(h(sol.t[n], sol.q[n], sol.p[n], ps) - h0) for n in eachindex(sol.q)) /
    abs(h0)
end

function rel_energy_drift_ode(sol, h, ps)
    h0 = h(sol.t[0], sol.q[0], ps)
    maximum(abs(h(sol.t[n], sol.q[n], ps) - h0) for n in eachindex(sol.q)) / abs(h0)
end

@testset "$(rpad("AVF and AVF4 convergence on nonlinear canonical Hamiltonians",80))" begin
    # 1. Quartic double-well HODEProblem
    dw_build(Δt) = dw_hode(Float64; tspan = (0.0, 2.0), dt = Δt)
    dw_ref(prob) = integrate(prob, Gauss(8))
    dw_steps = 2.0 ./ (8 .* 2 .^ (0:3))

    res_dw_avf = test_convergence_order(
        dw_build, AverageVectorField(GaussLegendreQuadrature(3)), dw_steps;
        reference = dw_ref, expected = 2, atol = 0.35, label = "Double-well AverageVectorField(GL3)")
    test_convergence_order(
        dw_build, AVF4(GaussLegendreQuadrature(3); evalpoint = :initial), dw_steps;
        reference = dw_ref, expected = 3, atol = 0.35, label = "Double-well AVF4(:initial)")
    res_dw_avf4_m = test_convergence_order(
        dw_build, AVF4(GaussLegendreQuadrature(3); evalpoint = :midpoint), dw_steps;
        reference = dw_ref, expected = 4, atol = 0.35, label = "Double-well AVF4(:midpoint)")
    @test res_dw_avf4_m.errs[end] < res_dw_avf.errs[end] / 100

    # 2. Henon-Heiles HODEProblem
    hh_build(Δt) = HenonHeilesPotential.hodeproblem(; timespan = (0.0, 2.0), timestep = Δt)
    hh_ref(prob) = integrate(prob, Gauss(8))
    hh_steps = 2.0 ./ (4 .* 2 .^ (0:3))

    res_hh_avf = test_convergence_order(
        hh_build, AverageVectorField(GaussLegendreQuadrature(3)), hh_steps;
        reference = hh_ref, expected = 2, atol = 0.35, label = "Henon-Heiles AverageVectorField(GL3)")
    test_convergence_order(
        hh_build, AVF4(GaussLegendreQuadrature(3); evalpoint = :initial), hh_steps;
        reference = hh_ref, expected = 3, atol = 0.35, label = "Henon-Heiles AVF4(:initial)")
    res_hh_avf4_m = test_convergence_order(
        hh_build, AVF4(GaussLegendreQuadrature(3); evalpoint = :midpoint), hh_steps;
        reference = hh_ref, expected = 4, atol = 0.35, label = "Henon-Heiles AVF4(:midpoint)")
    @test res_hh_avf4_m.errs[end] < res_hh_avf.errs[end] / 100
end

@testset "$(rpad("Exact energy conservation on constant skew structure (ODE and HODE)",80))" begin
    for (T, tol) in ((Float64, 1e-13), (Float32, 1.0f-5))
        hode = dw_hode(T; tspan = (zero(T), T(10)), dt = T(1) / 10)
        ode = dw_ode(T; tspan = (zero(T), T(10)), dt = T(1) / 10)

        # Control: ImplicitMidpoint does not conserve non-quadratic Hamiltonians.
        im_hode_drift = rel_energy_drift_hode(integrate(hode, ImplicitMidpoint()), dw_h, nothing)
        im_ode_drift = rel_energy_drift_ode(integrate(ode, ImplicitMidpoint()), dw_h_ode, nothing)
        @test im_hode_drift > T(1e-4)
        @test im_ode_drift > T(1e-4)

        for method in (
            AverageVectorField(GaussLegendreQuadrature(T, 3)),
            AVF4(GaussLegendreQuadrature(T, 3); evalpoint = :initial),
            AVF4(GaussLegendreQuadrature(T, 3); evalpoint = :midpoint)
        )
            sol_h = integrate(hode, method)
            @test sol_h.retcode === ReturnCode.Success
            @test eltype(sol_h.q[end]) === T
            @test eltype(sol_h.p[end]) === T
            @test sol_h.q[end] != sol_h.q[0]
            @test rel_energy_drift_hode(sol_h, dw_h, nothing) < tol

            sol_o = integrate(ode, method)
            @test sol_o.retcode === ReturnCode.Success
            @test eltype(sol_o.q[end]) === T
            @test sol_o.q[end] != sol_o.q[0]
            @test rel_energy_drift_ode(sol_o, dw_h_ode, nothing) < tol
        end
    end
end

@testset "$(rpad("Must-fail control: state-dependent Poisson structure (LotkaVolterra2d)",80))" begin
    lv_q0 = [1.0, 1.0]
    lv_params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)

    lv_build(Δt) = LotkaVolterra2d.odeproblem(
        lv_q0; timespan = (0.0, 2.0), timestep = Δt, parameters = lv_params)
    lv_ref(prob) = integrate(prob, Gauss(8))
    lv_steps = 2.0 ./ (8 .* 2 .^ (0:3))

    avf_gl4 = AverageVectorField(GaussLegendreQuadrature(4))
    avf4_gl4 = AVF4(GaussLegendreQuadrature(4); evalpoint = :midpoint)

    # Both methods still converge at their nominal orders (2 and 4).
    test_convergence_order(lv_build, avf_gl4, lv_steps;
        reference = lv_ref, expected = 2, atol = 0.35, label = "Lotka-Volterra AverageVectorField(GL4)")
    test_convergence_order(lv_build, avf4_gl4, lv_steps;
        reference = lv_ref, expected = 4, atol = 0.35, label = "Lotka-Volterra AVF4(GL4)")

    # Because P(q) = q₁ q₂ J is state-dependent, vector-field AVF and AVF4 do NOT conserve H.
    lv_long = LotkaVolterra2d.odeproblem(
        lv_q0; timespan = (0.0, 10.0), timestep = 0.1, parameters = lv_params)
    sol_lv_avf = integrate(lv_long, avf_gl4)
    sol_lv_avf4 = integrate(lv_long, avf4_gl4)
    @test sol_lv_avf.retcode === ReturnCode.Success
    @test sol_lv_avf4.retcode === ReturnCode.Success

    drift_lv_avf = rel_energy_drift_ode(sol_lv_avf, LotkaVolterra2d.hamiltonian, parameters(lv_long))
    drift_lv_avf4 = rel_energy_drift_ode(sol_lv_avf4, LotkaVolterra2d.hamiltonian, parameters(lv_long))
    @test drift_lv_avf > 1e-6
    @test drift_lv_avf4 > 1e-8
end
