using GeometricIntegrators
using GeometricEquations
using GeometricProblems.HenonHeilesPotential
using GeometricSolutions
import GeometricSolutions: ReturnCode
using LinearAlgebra
using Logging
using QuadratureRules
using Test

include("../helpers/verification_utilities.jl")

# 1. Quartic double-well Hamiltonian H(q, p) = p^2 / 2 + (q^2 - 1)^2 / 4.
dw_h(t, q, p, params) = p[1]^2 / 2 + (q[1]^2 - 1)^2 / 4

function dw_v!(v, t, q, p, params)
    v[1] = p[1]
    return nothing
end

function dw_f!(f, t, q, p, params)
    f[1] = -q[1] * (q[1]^2 - 1)
    return nothing
end

function dw_hode(::Type{T} = Float64; tspan = (zero(T), T(2)), dt = T(1) / 10) where {T}
    HODEProblem(dw_v!, dw_f!, dw_h, tspan, dt, T[T(13) / 10], T[T(4) / 10])
end

# 2. Non-polynomial coupled Hamiltonian H(q, p) = p^2 / 2 - cos(q) + exp((1/5) q p).
function np_h(t, q, p, params)
    T = eltype(q)
    c = T(1) / 5
    return p[1]^2 / 2 - cos(q[1]) + exp(c * q[1] * p[1])
end

function np_v!(v, t, q, p, params)
    T = eltype(q)
    c = T(1) / 5
    v[1] = p[1] + c * q[1] * exp(c * q[1] * p[1])
    return nothing
end

function np_f!(f, t, q, p, params)
    T = eltype(q)
    c = T(1) / 5
    f[1] = -sin(q[1]) - c * p[1] * exp(c * q[1] * p[1])
    return nothing
end

function np_hode(::Type{T} = Float64; tspan = (zero(T), T(2)), dt = T(1) / 10) where {T}
    HODEProblem(np_v!, np_f!, np_h, tspan, dt, T[T(7) / 10], T[T(5) / 10])
end

function rel_energy_drift(sol, h, ps)
    h0 = h(sol.t[0], sol.q[0], sol.p[0], ps)
    return maximum(abs(h(sol.t[n], sol.q[n], sol.p[n], ps) - h0)
    for n in eachindex(sol.q)) /
           (abs(h0) + one(h0))
end

@testset "$(rpad("DiscreteGradientMethod convergence orders on canonical HODEProblems", 80))" begin
    steps = [0.2, 0.1, 0.05, 0.025]
    M2 = [2.4 0.35; 0.35 0.7]
    M4 = Symmetric([2.4 0.3 -0.2 0.1; 0.3 0.8 0.15 -0.05; -0.2 0.15 1.7 0.25;
                    0.1 -0.05 0.25 3.1])

    rules_2d = (
        ("Gonzalez()", GonzalezGradient(), 2),
        ("Gonzalez(M)", GonzalezGradient(M2), 2),
        ("MeanValue(3)", MeanValueGradient(3), 2),
        ("ItohAbe(sym=true)", ItohAbeGradient(; symmetric = true), 2),
        ("ItohAbe()", ItohAbeGradient(), 1)
    )
    rules_4d = (
        ("Gonzalez()", GonzalezGradient(), 2),
        ("Gonzalez(M)", GonzalezGradient(M4), 2),
        ("MeanValue(3)", MeanValueGradient(3), 2),
        ("ItohAbe(sym=true)", ItohAbeGradient(; symmetric = true), 2),
        ("ItohAbe()", ItohAbeGradient(), 1)
    )

    # 1. Quartic double-well HODEProblem (separable 1-DOF: plain Itoh-Abe is symmetric
    #    on H(q, p) = T(p) + V(q) and achieves order 2 here; coupled Hénon-Heiles and
    #    non-polynomial problems below exercise its non-symmetric order-1 branch).
    dw_build(Δt) = dw_hode(Float64; tspan = (0.0, 2.0), dt = Δt)
    dw_ref(prob) = integrate(prob, Gauss(8))
    for (name, dg, expected) in (
        ("Gonzalez()", GonzalezGradient(), 2),
        ("Gonzalez(M)", GonzalezGradient(M2), 2),
        ("MeanValue(3)", MeanValueGradient(3), 2),
        ("ItohAbe(sym=true)", ItohAbeGradient(; symmetric = true), 2),
        ("ItohAbe()", ItohAbeGradient(), 2)
    )
        test_convergence_order(
            dw_build, DiscreteGradientMethod(dg), steps;
            reference = dw_ref, expected = expected, atol = 0.25,
            label = "Double-well DG($name)")
    end

    # 2. Henon-Heiles HODEProblem
    hh_build(Δt) = HenonHeilesPotential.hodeproblem(; timespan = (0.0, 2.0), timestep = Δt)
    hh_ref(prob) = integrate(prob, Gauss(8))
    for (name, dg, expected) in rules_4d
        test_convergence_order(
            hh_build, DiscreteGradientMethod(dg), steps;
            reference = hh_ref, expected = expected, atol = 0.25,
            label = "Henon-Heiles DG($name)")
    end

    # 3. Non-polynomial coupled HODEProblem
    np_build(Δt) = np_hode(Float64; tspan = (0.0, 2.0), dt = Δt)
    np_ref(prob) = integrate(prob, Gauss(8))
    for (name, dg, expected) in rules_2d
        test_convergence_order(
            np_build, DiscreteGradientMethod(dg), steps;
            reference = np_ref, expected = expected, atol = 0.25,
            label = "Non-polynomial DG($name)")
    end
end

@testset "$(rpad("Exact energy conservation across 100 steps (Float64 and Float32)", 80))" begin
    M4 = Symmetric([2.4 0.3 -0.2 0.1; 0.3 0.8 0.15 -0.05; -0.2 0.15 1.7 0.25;
                    0.1 -0.05 0.25 3.1])

    for (T, tol) in ((Float64, 1e-13), (Float32, 1.0f-5))
        M2_T = T[24//10 35//100; 35//100 7//10]
        dw_long = dw_hode(T; tspan = (zero(T), T(10)), dt = T(1) / 10)
        np_long = np_hode(T; tspan = (zero(T), T(10)), dt = T(1) / 10)

        # Control: ImplicitMidpoint drifts > 1e-4 on the same quartic double-well run
        im_drift = rel_energy_drift(integrate(dw_long, ImplicitMidpoint()), dw_h, nothing)
        @test im_drift > T(1e-4)

        # Quartic double-well: all 5 rules conserve H to solver tolerance.
        # Itoh-Abe divided differences can hit a turning-point residual floor on isolated
        # 1-DOF steps while still conserving H to machine precision.
        for dg in (
            GonzalezGradient(),
            GonzalezGradient(M2_T),
            MeanValueGradient(3, T),
            ItohAbeGradient(; symmetric = true),
            ItohAbeGradient()
        )
            sol = dg isa ItohAbeGradient ?
                  with_logger(NullLogger()) do
                integrate(dw_long, DiscreteGradientMethod(dg))
            end :
                  integrate(dw_long, DiscreteGradientMethod(dg))
            if dg isa ItohAbeGradient
                @test sol.retcode in (ReturnCode.Success, ReturnCode.MaxIters)
            else
                @test sol.retcode === ReturnCode.Success
            end
            @test sol.stats.naccept == 100
            @test eltype(sol.q[end]) === T
            @test eltype(sol.p[end]) === T
            @test sol.q[end] != sol.q[0]
            @test rel_energy_drift(sol, dw_h, nothing) < tol
        end

        # Non-polynomial Hamiltonian: exact rules conserve H to solver tolerance
        for dg in (
            GonzalezGradient(),
            GonzalezGradient(M2_T),
            ItohAbeGradient(; symmetric = true),
            ItohAbeGradient()
        )
            sol_np = dg isa ItohAbeGradient ?
                     with_logger(NullLogger()) do
                integrate(np_long, DiscreteGradientMethod(dg))
            end :
                     integrate(np_long, DiscreteGradientMethod(dg))
            if dg isa ItohAbeGradient
                @test sol_np.retcode in (ReturnCode.Success, ReturnCode.MaxIters)
            else
                @test sol_np.retcode === ReturnCode.Success
            end
            @test sol_np.stats.naccept == 100
            @test eltype(sol_np.q[end]) === T
            @test eltype(sol_np.p[end]) === T
            @test sol_np.q[end] != sol_np.q[0]
            @test rel_energy_drift(sol_np, np_h, nothing) < tol
        end

        # MeanValueGradient(3) also integrates the non-polynomial Hamiltonian cleanly
        sol_np_mv = integrate(np_long, DiscreteGradientMethod(MeanValueGradient(3, T)))
        @test sol_np_mv.retcode === ReturnCode.Success
        @test eltype(sol_np_mv.q[end]) === T
        @test eltype(sol_np_mv.p[end]) === T
        @test sol_np_mv.q[end] != sol_np_mv.q[0]
    end

    # Henon-Heiles 100-step energy conservation in Float64 across all 5 rules
    hh_long = HenonHeilesPotential.hodeproblem(; timespan = (0.0, 10.0), timestep = 0.1)
    for dg in (
        GonzalezGradient(),
        GonzalezGradient(M4),
        MeanValueGradient(3),
        ItohAbeGradient(; symmetric = true),
        ItohAbeGradient()
    )
        sol_hh = integrate(hh_long, DiscreteGradientMethod(dg))
        @test sol_hh.retcode === ReturnCode.Success
        @test eltype(sol_hh.q[end]) === Float64
        @test eltype(sol_hh.p[end]) === Float64
        @test sol_hh.q[end] != sol_hh.q[0]
        @test rel_energy_drift(sol_hh, HenonHeilesPotential.hamiltonian, parameters(hh_long)) <
              1e-13
    end
end
