using GeometricIntegrators
using GeometricBase
using GeometricEquations
using GeometricIntegratorsBase
using GeometricSolutions
import GeometricSolutions: ReturnCode
using LinearAlgebra
using Logging
using QuadratureRules
using Test

import GeometricSolvers

include("../helpers/verification_utilities.jl")

const GS = GeometricSolvers

# (a) State-dependent PoissonODEProblem fixtures:
#   1. Rigid body with Casimir C(z) = ||z||^2 / 2 and quadratic or non-separable quartic H.
#   2. Lotka-Volterra with state-dependent bracket P(u, v) = [0 -uv; uv 0].
function _rb_poisson!(out, t, q, g, params)
    out[1] = q[2] * g[3] - q[3] * g[2]
    out[2] = q[3] * g[1] - q[1] * g[3]
    out[3] = q[1] * g[2] - q[2] * g[1]
    return nothing
end

function _rb_poisson_dir!(out, t, q, g, dq, params)
    out[1] = dq[2] * g[3] - dq[3] * g[2]
    out[2] = dq[3] * g[1] - dq[1] * g[3]
    out[3] = dq[1] * g[2] - dq[2] * g[1]
    return nothing
end

function _rb_quad_h(t, q, params)
    T = float(eltype(q))
    return (convert(T, params.a1) * q[1]^2 + convert(T, params.a2) * q[2]^2 +
            convert(T, params.a3) * q[3]^2) / 2
end

function _rb_quad_∇H!(g, t, q, params)
    T = float(eltype(q))
    g[1] = convert(T, params.a1) * q[1]
    g[2] = convert(T, params.a2) * q[2]
    g[3] = convert(T, params.a3) * q[3]
    return nothing
end

function _rb_quad_hessH!(H, t, q, params)
    T = float(eltype(q))
    fill!(H, zero(eltype(H)))
    H[1, 1] = convert(T, params.a1)
    H[2, 2] = convert(T, params.a2)
    H[3, 3] = convert(T, params.a3)
    return nothing
end

# Non-separable Hamiltonian on the rigid-body Poisson bracket so plain ItohAbeGradient is O(h).
function _rb_nonsep_h(t, q, params)
    T = float(eltype(q))
    a1, a2, a3 = convert(T, params.a1), convert(T, params.a2), convert(T, params.a3)
    c = convert(T, params.c)
    return (a1 * q[1]^2 + a2 * q[2]^2 + a3 * q[3]^2) / 2 +
           c * (q[1] * q[2] + q[1]^2 * q[3]^2 / 2)
end

function _rb_nonsep_∇H!(g, t, q, params)
    T = float(eltype(q))
    a1, a2, a3 = convert(T, params.a1), convert(T, params.a2), convert(T, params.a3)
    c = convert(T, params.c)
    g[1] = a1 * q[1] + c * (q[2] + q[1] * q[3]^2)
    g[2] = a2 * q[2] + c * q[1]
    g[3] = a3 * q[3] + c * q[1]^2 * q[3]
    return nothing
end

function _rb_nonsep_hessH!(H, t, q, params)
    T = float(eltype(q))
    a1, a2, a3 = convert(T, params.a1), convert(T, params.a2), convert(T, params.a3)
    c = convert(T, params.c)
    fill!(H, zero(eltype(H)))
    H[1, 1] = a1 + c * q[3]^2
    H[1, 2] = c
    H[2, 1] = c
    H[1, 3] = 2 * c * q[1] * q[3]
    H[3, 1] = 2 * c * q[1] * q[3]
    H[2, 2] = a2
    H[3, 3] = a3 + c * q[1]^2
    return nothing
end

function _rb_casimir(t, q, params)
    return (q[1]^2 + q[2]^2 + q[3]^2) / 2
end

function _rb_s(t, q, params)
    return -(q[1]^2 + q[2]^2 + q[3]^2) / 2
end

function _rb_∇S!(g, t, q, params)
    g[1] = -q[1]
    g[2] = -q[2]
    g[3] = -q[3]
    return nothing
end

function _rb_hessS!(H, t, q, params)
    fill!(H, zero(eltype(H)))
    o = -one(eltype(H))
    H[1, 1] = o
    H[2, 2] = o
    H[3, 3] = o
    return nothing
end

# Double-bracket PSD metric G(z) g = γ (||∇H||^2 g - (∇H ⋅ g) ∇H) with G(z) ∇H(z) = 0.
function _rb_metric!(out, t, q, g, params)
    T = float(eltype(q))
    γ = convert(T, params.γ)
    u1 = convert(T, params.a1) * q[1]
    u2 = convert(T, params.a2) * q[2]
    u3 = convert(T, params.a3) * q[3]
    u2n = u1^2 + u2^2 + u3^2
    ug = u1 * g[1] + u2 * g[2] + u3 * g[3]
    out[1] = γ * (u2n * g[1] - ug * u1)
    out[2] = γ * (u2n * g[2] - ug * u2)
    out[3] = γ * (u2n * g[3] - ug * u3)
    return nothing
end

function _rb_metric_dir!(out, t, q, g, dq, params)
    T = float(eltype(q))
    γ = convert(T, params.γ)
    a1, a2, a3 = convert(T, params.a1), convert(T, params.a2), convert(T, params.a3)
    u1, u2, u3 = a1 * q[1], a2 * q[2], a3 * q[3]
    du1, du2, du3 = a1 * dq[1], a2 * dq[2], a3 * dq[3]
    udu = u1 * du1 + u2 * du2 + u3 * du3
    dug = du1 * g[1] + du2 * g[2] + du3 * g[3]
    ug = u1 * g[1] + u2 * g[2] + u3 * g[3]
    out[1] = γ * (2 * udu * g[1] - dug * u1 - ug * du1)
    out[2] = γ * (2 * udu * g[2] - dug * u2 - ug * du2)
    out[3] = γ * (2 * udu * g[3] - dug * u3 - ug * du3)
    return nothing
end

# Lotka-Volterra state-dependent Poisson system.
function _lv_poisson!(out, t, q, g, params)
    uv = q[1] * q[2]
    out[1] = -uv * g[2]
    out[2] = uv * g[1]
    return nothing
end

function _lv_h(t, q, params)
    T = float(eltype(q))
    c1, c2, c3, c4 = convert(T, params.c1), convert(T, params.c2),
    convert(T, params.c3), convert(T, params.c4)
    return c1 * q[1] - c2 * log(q[1]) + c3 * q[2] - c4 * log(q[2])
end

function _lv_∇H!(g, t, q, params)
    T = float(eltype(q))
    g[1] = convert(T, params.c1) - convert(T, params.c2) / q[1]
    g[2] = convert(T, params.c3) - convert(T, params.c4) / q[2]
    return nothing
end

function _rb_params(::Type{T} = Float64) where {T}
    (a1 = T(10) / 13, a2 = T(10) / 21, a3 = T(10) / 37, c = T(15) / 10, γ = T(7) / 10)
end

function _rb_q0(::Type{T} = Float64) where {T}
    T[T(9) / 10, T(7) / 10, -T(6) / 10]
end

function _rel_drift(sol, f, ps)
    f0 = f(sol.t[0], sol.q[0], ps)
    return maximum(abs(f(sol.t[n], sol.q[n], ps) - f0) for n in eachindex(sol.q)) /
           (abs(f0) + one(f0))
end

function _min_step_increment(sol, n)
    return minimum(abs(sol.q[n][k] - sol.q[n - 1][k]) for k in eachindex(sol.q[n]))
end

# Turning-point residual-floor verification for ItohAbeGradient (no blind NullLogger masking).
function _integrate_verify_ia(prob, dg::ItohAbeGradient, h_fn; drift_tol)
    T = datatype(prob)
    sol = GeometricSolution(prob)
    int = GeometricIntegrator(prob, DiscreteGradientMethod(dg))
    rec = Vector{GS.SolverStatus{T}}(undef, ntime(sol))
    logger = Test.TestLogger()
    with_logger(logger) do
        integrate!(sol, int; on_failure = :warn, record = rec)
    end
    @test sol.stats.naccept == ntime(sol)
    bad = [n for n in eachindex(rec) if rec[n].code !== GS.SUCCESS]
    if isempty(bad)
        @test sol.retcode === ReturnCode.Success
        @test isempty(logger.logs)
    else
        @test sol.retcode === ReturnCode.MaxIters
        @test length(logger.logs) == floor(Int, log2(length(bad))) + 1
        @test all(l -> occursin("MAXITERS", string(l.message)), logger.logs)
        h_ref = abs(convert(T, timestep(prob)))
        ps = parameters(prob)
        for n in bad
            @test rec[n].code === GS.MAXITERS
            min_Δ = _min_step_increment(sol, n)
            @test min_Δ < h_ref / 5
            H_mag = abs(h_fn(sol.t[n - 1], sol.q[n - 1], ps))
            floor_bound = 8 * eps(T) * (H_mag + one(T)) / max(min_Δ, floatmin(T))
            @test rec[n].fnorm <= floor_bound
        end
    end
    @test eltype(sol.q[end]) === T
    @test _rel_drift(sol, h_fn, parameters(prob)) < drift_tol
    return sol
end

@testset "$(rpad("Convergence: DG on state-dependent PoissonODEProblem",80))" begin
    M_rb = [1.8 0.3 -0.1; 0.3 1.4 0.2; -0.1 0.2 1.6]
    ps64 = _rb_params(Float64)
    q0_64 = _rb_q0(Float64)
    dts = [0.1, 0.05, 0.025, 0.0125]

    rb_nonsep(dt) = PoissonODEProblem(
        _rb_poisson!, _rb_nonsep_h, (0.0, 1.0), dt, q0_64;
        ∇H = _rb_nonsep_∇H!, hessian = _rb_nonsep_hessH!,
        poisson_directional = _rb_poisson_dir!, parameters = ps64)

    ref_end = integrate(rb_nonsep(0.002), DiscreteGradientMethod(GonzalezGradient())).q[end]

    for (dg, expected) in (
        (GonzalezGradient(), 2),
        (GonzalezGradient(M_rb), 2),
        (MeanValueGradient(3), 2),
        (ItohAbeGradient(; symmetric = true), 2),
        (ItohAbeGradient(), 1)
    )
        errs = map(dts) do dt
            prob_dt = rb_nonsep(dt)
            sol = if dg isa ItohAbeGradient
                _integrate_verify_ia(prob_dt, dg, _rb_nonsep_h; drift_tol = 1e-13)
            else
                s = integrate(prob_dt, DiscreteGradientMethod(dg))
                @test s.retcode === ReturnCode.Success
                s
            end
            norm(sol.q[end] - ref_end) / norm(ref_end)
        end
        @test isapprox(loglog_slope(dts, errs), expected; atol = 0.25)
    end

    # Energy and Casimir conservation on rigid body across Float32, Float64, BigFloat.
    for T in (Float32, Float64, BigFloat)
        drift_tol = T === Float32 ? 1.0f-5 : (T === Float64 ? 1e-13 : BigFloat(1e-50))
        dt = T(1) / 10
        nsteps = T === BigFloat ? 8 : 30
        ps = _rb_params(T)
        q0 = _rb_q0(T)
        prob_rb = PoissonODEProblem(
            _rb_poisson!, _rb_nonsep_h, (zero(T), T(nsteps) * dt), dt, q0;
            ∇H = _rb_nonsep_∇H!, hessian = _rb_nonsep_hessH!,
            poisson_directional = _rb_poisson_dir!, parameters = ps)

        for dg in (
            GonzalezGradient(),
            GonzalezGradient(T.(M_rb)),
            MeanValueGradient(3, T)
        )
            sol = integrate(prob_rb, DiscreteGradientMethod(dg))
            @test sol.retcode === ReturnCode.Success
            @test eltype(sol.q[end]) === T
            @test _rel_drift(sol, _rb_nonsep_h, ps) < drift_tol
            @test _rel_drift(sol, _rb_casimir, ps) < drift_tol
        end

        for dg in (ItohAbeGradient(; symmetric = true), ItohAbeGradient())
            sol_ia = _integrate_verify_ia(prob_rb, dg, _rb_nonsep_h; drift_tol = drift_tol)
            @test _rel_drift(sol_ia, _rb_casimir, ps) < drift_tol
        end
    end

    # Lotka-Volterra state-dependent PoissonODEProblem energy conservation (Float32 & Float64).
    for T in (Float32, Float64)
        drift_tol = T === Float32 ? 1.0f-5 : 1e-13
        ps_lv = (c1 = T(11) / 10, c2 = T(13) / 10, c3 = T(9) / 10, c4 = T(17) / 10)
        q0_lv = T[T(22) / 10, T(7) / 10]
        dt = T(1) / 10
        prob_lv = PoissonODEProblem(
            _lv_poisson!, _lv_h, (zero(T), T(3)), dt, q0_lv;
            ∇H = _lv_∇H!, parameters = ps_lv)
        for dg in (GonzalezGradient(), MeanValueGradient(6, T))
            sol = integrate(prob_lv, DiscreteGradientMethod(dg))
            @test sol.retcode === ReturnCode.Success
            @test eltype(sol.q[end]) === T
            @test _rel_drift(sol, _lv_h, ps_lv) < drift_tol
        end
    end
end

@testset "$(rpad("Convergence and thermodynamics: DG on coupled MetriplecticODEProblem",80))" begin
    M_rb = [1.8 0.3 -0.1; 0.3 1.4 0.2; -0.1 0.2 1.6]
    ps64 = _rb_params(Float64)
    q0_64 = _rb_q0(Float64)
    dts = [0.2, 0.1, 0.05, 0.025]

    mc_builder(dt) = MetriplecticODEProblem(
        _rb_poisson!, _rb_metric!, _rb_quad_h, _rb_s, (0.0, 1.0), dt, q0_64;
        ∇H = _rb_quad_∇H!, ∇S = _rb_∇S!,
        hessian_H = _rb_quad_hessH!, hessian_S = _rb_hessS!,
        poisson_directional = _rb_poisson_dir!, metric_directional = _rb_metric_dir!,
        parameters = ps64)

    ref_end = integrate(mc_builder(0.002), DiscreteGradientMethod(GonzalezGradient())).q[end]

    for dg in (
        GonzalezGradient(),
        GonzalezGradient(M_rb),
        MeanValueGradient(3),
        ItohAbeGradient(; symmetric = true)
    )
        errs = map(dts) do dt
            prob_dt = mc_builder(dt)
            sol = if dg isa ItohAbeGradient
                _integrate_verify_ia(prob_dt, dg, _rb_quad_h; drift_tol = 1e-13)
            else
                s = integrate(prob_dt, DiscreteGradientMethod(dg))
                @test s.retcode === ReturnCode.Success
                s
            end
            norm(sol.q[end] - ref_end) / norm(ref_end)
        end
        @test isapprox(loglog_slope(dts, errs), 2; atol = 0.25)
    end

    # Energy conservation and Morrison discrete entropy production across precisions.
    for T in (Float32, Float64, BigFloat)
        drift_tol = T === Float32 ? 1.0f-5 : (T === Float64 ? 1e-13 : BigFloat(1e-50))
        ent_tol = T === Float32 ? 1.0f-5 : (T === Float64 ? 1e-12 : BigFloat(1e-48))
        dt = T(1) / 10
        nsteps = T === BigFloat ? 8 : 30
        ps = _rb_params(T)
        q0 = _rb_q0(T)
        prob_mc = MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_quad_h, _rb_s, (zero(T), T(nsteps) * dt), dt, q0;
            ∇H = _rb_quad_∇H!, ∇S = _rb_∇S!,
            hessian_H = _rb_quad_hessH!, hessian_S = _rb_hessS!,
            poisson_directional = _rb_poisson_dir!, metric_directional = _rb_metric_dir!,
            parameters = ps)

        for dg in (GonzalezGradient(), GonzalezGradient(T.(M_rb)), MeanValueGradient(3, T))
            sol = integrate(prob_mc, DiscreteGradientMethod(dg))
            @test sol.retcode === ReturnCode.Success
            @test eltype(sol.q[end]) === T
            @test _rel_drift(sol, _rb_quad_h, ps) < drift_tol

            S_vals = [_rb_s(sol.t[n], sol.q[n], ps) for n in eachindex(sol.q)]
            for n in firstindex(S_vals):(lastindex(S_vals) - 1)
                ΔS = S_vals[n + 1] - S_vals[n]
                @test ΔS >= -ent_tol * (abs(S_vals[n]) + one(T))
            end
            @test S_vals[end] - S_vals[begin] > T(1) / 100
        end

        for dg in (ItohAbeGradient(; symmetric = true), ItohAbeGradient())
            sol_ia = _integrate_verify_ia(prob_mc, dg, _rb_quad_h; drift_tol = drift_tol)
            S_vals = [_rb_s(sol_ia.t[n], sol_ia.q[n], ps) for n in eachindex(sol_ia.q)]
            for n in firstindex(S_vals):(lastindex(S_vals) - 1)
                ΔS = S_vals[n + 1] - S_vals[n]
                @test ΔS >= -ent_tol * (abs(S_vals[n]) + one(T))
            end
            @test S_vals[end] - S_vals[begin] > T(1) / 100
        end
    end
end

@testset "$(rpad("Convergence and thermodynamics: DG on purely dissipative 2-arg MetriplecticODEProblem",80))" begin
    ps64 = _rb_params(Float64)
    q0_64 = _rb_q0(Float64)
    dts = [0.2, 0.1, 0.05, 0.025]

    md_builder(dt) = MetriplecticODEProblem(
        _rb_metric!, _rb_s, (0.0, 1.0), dt, q0_64;
        ∇S = _rb_∇S!, hessian_S = _rb_hessS!, metric_directional = _rb_metric_dir!,
        parameters = ps64)

    ref_end = integrate(md_builder(0.002), DiscreteGradientMethod(GonzalezGradient())).q[end]

    for dg in (GonzalezGradient(), MeanValueGradient(3), ItohAbeGradient(;
        symmetric = true))
        errs = map(dts) do dt
            prob_dt = md_builder(dt)
            sol = if dg isa ItohAbeGradient
                _integrate_verify_ia(prob_dt, dg, _rb_quad_h; drift_tol = 1e-13)
            else
                s = integrate(prob_dt, DiscreteGradientMethod(dg))
                @test s.retcode === ReturnCode.Success
                s
            end
            norm(sol.q[end] - ref_end) / norm(ref_end)
        end
        @test isapprox(loglog_slope(dts, errs), 2; atol = 0.25)
    end

    # Purely dissipative system still conserves H (via G ∇H = 0) and produces entropy monotonically.
    for T in (Float32, Float64, BigFloat)
        drift_tol = T === Float32 ? 1.0f-5 : (T === Float64 ? 1e-13 : BigFloat(1e-50))
        ent_tol = T === Float32 ? 1.0f-5 : (T === Float64 ? 1e-12 : BigFloat(1e-48))
        dt = T(1) / 10
        nsteps = T === BigFloat ? 8 : 30
        ps = _rb_params(T)
        q0 = _rb_q0(T)
        prob_md = MetriplecticODEProblem(
            _rb_metric!, _rb_s, (zero(T), T(nsteps) * dt), dt, q0;
            ∇S = _rb_∇S!, hessian_S = _rb_hessS!, metric_directional = _rb_metric_dir!,
            invariants = (H = _rb_quad_h,), parameters = ps)

        for dg in (GonzalezGradient(), MeanValueGradient(3, T))
            sol = integrate(prob_md, DiscreteGradientMethod(dg))
            @test sol.retcode === ReturnCode.Success
            @test eltype(sol.q[end]) === T
            @test _rel_drift(sol, _rb_quad_h, ps) < drift_tol

            S_vals = [_rb_s(sol.t[n], sol.q[n], ps) for n in eachindex(sol.q)]
            for n in firstindex(S_vals):(lastindex(S_vals) - 1)
                ΔS = S_vals[n + 1] - S_vals[n]
                @test ΔS >= -ent_tol * (abs(S_vals[n]) + one(T))
            end
            @test S_vals[end] - S_vals[begin] > T(1) / 100
        end

        for dg in (ItohAbeGradient(; symmetric = true), ItohAbeGradient())
            sol_ia = _integrate_verify_ia(prob_md, dg, _rb_quad_h; drift_tol = drift_tol)
            S_vals = [_rb_s(sol_ia.t[n], sol_ia.q[n], ps) for n in eachindex(sol_ia.q)]
            for n in firstindex(S_vals):(lastindex(S_vals) - 1)
                ΔS = S_vals[n + 1] - S_vals[n]
                @test ΔS >= -ent_tol * (abs(S_vals[n]) + one(T))
            end
            @test S_vals[end] - S_vals[begin] > T(1) / 100
        end
    end
end
