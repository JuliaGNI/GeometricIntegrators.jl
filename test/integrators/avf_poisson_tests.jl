using GeometricIntegrators
using GeometricBase
using GeometricEquations
using GeometricIntegratorsBase
using GeometricIntegratorsBase.Conformance: conformance_violations
using GeometricSolutions
import GeometricSolutions: ReturnCode
using LinearAlgebra
using Logging
using QuadratureRules
using Test

import GeometricSolvers

include("../helpers/allocations.jl")
include("../helpers/verification_utilities.jl")

const GS = GeometricSolvers
const FD = GeometricIntegrators.Integrators.ForwardDiff

struct _AVFPZeroBasedVec{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::_AVFPZeroBasedVec) = size(v.data)
Base.axes(v::_AVFPZeroBasedVec) = (0:(length(v.data) - 1),)
Base.getindex(v::_AVFPZeroBasedVec, i::Int) = v.data[i + 1]
Base.setindex!(v::_AVFPZeroBasedVec, val, i::Int) = (v.data[i + 1] = val; v)

# Fresh module-local outer tag solely for testing AVF4 PoissonODEProblem inner tag
# registration independently of any earlier ODEProblem/PODEProblem call.
struct _AVF4FreshPoissonOuterTag end

# Constant-bracket quartic Hamiltonian PoissonODEProblem:
# S = [0 ω; -ω 0], H(q) = (q₁² + q₂²)/2 + α (q₁⁴/4 + q₁² q₂²/2).
function _cb_h(t, q, params)
    T = float(eltype(q))
    α = convert(T, params.α)
    return (q[1]^2 + q[2]^2) / 2 + α * (q[1]^4 / 4 + q[1]^2 * q[2]^2 / 2)
end

function _cb_∇H!(g, t, q, params)
    T = float(eltype(q))
    α = convert(T, params.α)
    g[1] = q[1] + α * (q[1]^3 + q[1] * q[2]^2)
    g[2] = q[2] + α * q[1]^2 * q[2]
    return nothing
end

function _cb_v!(v, t, q, params)
    T = float(eltype(q))
    ω = convert(T, params.ω)
    α = convert(T, params.α)
    g1 = q[1] + α * (q[1]^3 + q[1] * q[2]^2)
    g2 = q[2] + α * q[1]^2 * q[2]
    v[1] = ω * g2
    v[2] = -ω * g1
    return nothing
end

function _cb_jac!(J, t, q, params)
    T = float(eltype(q))
    ω = convert(T, params.ω)
    α = convert(T, params.α)
    J[1, 1] = ω * (2 * α * q[1] * q[2])
    J[1, 2] = ω * (one(T) + α * q[1]^2)
    J[2, 1] = -ω * (one(T) + α * (3 * q[1]^2 + q[2]^2))
    J[2, 2] = -ω * (2 * α * q[1] * q[2])
    return nothing
end

function _cb_poisson_prob(::Type{T} = Float64; tspan = (zero(T), T(2)), dt = T(1) / 10,
        with_jac = false) where {T}
    ω = T(13) / 10
    α = T(4) / 10
    S = T[0 ω; -ω 0]
    ps = (ω = ω, α = α)
    q0 = T[T(11) / 10, T(4) / 10]
    PoissonODEProblem(
        S, _cb_h, tspan, dt, q0;
        ∇H = _cb_∇H!, v = _cb_v!, jacobian = with_jac ? _cb_jac! : nothing,
        parameters = ps)
end

# Non-autonomous constant-bracket PoissonODEProblem (tests time-dependence in AVF & AVF4).
function _na_h(t, q, params)
    T = float(eltype(q))
    c = convert(T, params.c)
    return ((one(T) + c * cos(t)) * q[1]^2 + q[2]^2) / 2 + q[1]^4 / 4
end

function _na_v!(v, t, q, params)
    T = float(eltype(q))
    c = convert(T, params.c)
    v[1] = q[2]
    v[2] = -(one(T) + c * cos(t)) * q[1] - q[1]^3
    return nothing
end

function _na_jac!(J, t, q, params)
    T = float(eltype(q))
    c = convert(T, params.c)
    J[1, 1] = zero(T)
    J[1, 2] = one(T)
    J[2, 1] = -(one(T) + c * cos(t)) - 3 * q[1]^2
    J[2, 2] = zero(T)
    return nothing
end

# State-dependent Lotka-Volterra PoissonODEProblem (must-fail energy-drift control):
# P(u, v) = [0 -u*v; u*v 0], H(u, v) = c1*u - c2*log(u) + c3*v - c4*log(v).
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

function _lv_v!(v, t, q, params)
    T = float(eltype(q))
    c1, c2, c3, c4 = convert(T, params.c1), convert(T, params.c2),
    convert(T, params.c3), convert(T, params.c4)
    v[1] = q[1] * (c4 - c3 * q[2])
    v[2] = q[2] * (c1 * q[1] - c2)
    return nothing
end

function _lv_jac!(J, t, q, params)
    T = float(eltype(q))
    c1, c2, c3, c4 = convert(T, params.c1), convert(T, params.c2),
    convert(T, params.c3), convert(T, params.c4)
    J[1, 1] = c4 - c3 * q[2]
    J[1, 2] = -c3 * q[1]
    J[2, 1] = c1 * q[2]
    J[2, 2] = c1 * q[1] - c2
    return nothing
end

function _lv_poisson_prob(::Type{T} = Float64; tspan = (zero(T), T(15)), dt = T(3) / 10,
        with_jac = false) where {T}
    ps = (c1 = T(11) / 10, c2 = T(13) / 10, c3 = T(9) / 10, c4 = T(17) / 10)
    q0 = T[T(22) / 10, T(7) / 10]
    PoissonODEProblem(
        _lv_poisson!, _lv_h, tspan, dt, q0;
        ∇H = _lv_∇H!, v = _lv_v!, jacobian = with_jac ? _lv_jac! : nothing,
        parameters = ps)
end

function _rel_energy_drift(sol, h, ps)
    h0 = h(sol.t[0], sol.q[0], ps)
    return maximum(abs(h(sol.t[n], sol.q[n], ps) - h0) for n in eachindex(sol.q)) /
           (abs(h0) + one(h0))
end

@testset "$(rpad("AVF Poisson traits and refusals",80))" begin
    @test ispoissonmethod(AVFMethod) === true
    @test ismetriplecticmethod(AVFMethod) === false
    @test ispoissonmethod(AverageVectorField) === true
    @test ispoissonmethod(AVF4) === true
    @test ismetriplecticmethod(AverageVectorField) === false
    @test ismetriplecticmethod(AVF4) === false

    for m in (AverageVectorField(), AverageVectorField(3), AVF4(), AVF4(;
        evalpoint = :initial))
        @test ispoissonmethod(m) === true
        @test ismetriplecticmethod(m) === false
    end

    prob_const = _cb_poisson_prob(Float64)
    prob_sd = _lv_poisson_prob(Float64)
    @test isconstantbracket(prob_const) === true
    @test isconstantbracket(prob_sd) === false

    for m in (AverageVectorField(), AVF4(), AverageVectorField, AVF4)
        @test isenergypreserving(m, prob_const) === true
        @test isenergypreserving(m, prob_sd) === false
    end

    # Refuse !hasvectorfield(prob) upfront with ArgumentError naming hasvectorfield / vector field.
    prob_novf = PoissonODEProblem(
        _lv_poisson!, _lv_h, (0.0, 1.0), 0.1, [2.2, 0.7];
        parameters = (c1 = 1.1, c2 = 1.3, c3 = 0.9, c4 = 1.7))
    @test !hasvectorfield(prob_novf)

    for m in (AverageVectorField(), AVF4())
        @test_throws r"^ArgumentError: .*(hasvectorfield|vector field)" GeometricIntegrator(
            prob_novf, m)
        @test_throws r"^ArgumentError: .*(hasvectorfield|vector field)" integrate(
            prob_novf, m)
        @test_throws r"^ArgumentError: .*(hasvectorfield|vector field)" GeometricIntegratorsBase.Cache{
            Float64}(prob_novf, m)
    end

    # Refuse MetriplecticODEProblem cleanly (NoCache + ArgumentError).
    prob_met = MetriplecticODEProblem(
        [1.0 0.0; 0.0 1.0], (t, q, p) -> -(q[1]^2 + q[2]^2) / 2,
        (0.0, 0.5), 0.1, [1.0, 0.5];
        ∇S = (g, t, q, p) -> (g .= -q; nothing))
    for m in (AverageVectorField(), AVF4())
        @test GeometricIntegratorsBase.Cache{Float64}(prob_met, m) isa NoCache
        @test_throws r"^ArgumentError: (AverageVectorField|AVF4) does not support problems of type MetriplecticODE\.$" GeometricIntegrator(
            prob_met, m)
        @test_throws r"^ArgumentError: (AverageVectorField|AVF4) does not support problems of type MetriplecticODE\.$" integrate(
            prob_met, m)
    end

    # Auto-derived v (v === nothing, ∇H !== nothing) matches explicit-v integration.
    S_auto = [0.0 1.3; -1.3 0.0]
    ps_auto = (ω = 1.3, α = 0.4)
    prob_auto = PoissonODEProblem(
        S_auto, _cb_h, (0.0, 0.5), 0.1, [1.1, 0.4];
        ∇H = _cb_∇H!, parameters = ps_auto)
    @test hasvectorfield(prob_auto)
    prob_exp = _cb_poisson_prob(Float64; tspan = (0.0, 0.5), dt = 0.1)
    for m in (AverageVectorField(2), AVF4(3))
        sol_auto = integrate(prob_auto, m)
        sol_exp = integrate(prob_exp, m)
        @test sol_auto.retcode === ReturnCode.Success
        @test isapprox(sol_auto.q[end], sol_exp.q[end]; atol = 1e-13, rtol = 1e-13)
    end

    # Conformance check with PoissonODEProblem supported and MetriplecticODEProblem refused.
    for m in (AverageVectorField(), AVF4())
        viols = conformance_violations(
            m, (_cb_poisson_prob(Float64; tspan = (0.0, 0.3)),
                _cb_poisson_prob(Float32; tspan = (0.0f0, 0.3f0)));
            unsupported = (prob_met, prob_novf))
        @test isempty(viols)
    end
end

@testset "$(rpad("AVF and AVF4 constant-bracket order, energy conservation, and precisions",80))" begin
    # Convergence order on constant-bracket PoissonODEProblem (autonomous & non-autonomous).
    dts = [0.2, 0.1, 0.05, 0.025]
    prob_ref = _cb_poisson_prob(Float64; tspan = (0.0, 1.0), dt = 0.002)
    sol_ref = integrate(prob_ref, AVF4(4))
    ref_end = sol_ref.q[end]

    for (m, expected_order) in (
        (AverageVectorField(2), 2),
        (AVF4(3; evalpoint = :midpoint), 4),
        (AVF4(3; evalpoint = :initial), 3)
    )
        errs = map(dts) do dt
            sol = integrate(_cb_poisson_prob(Float64; tspan = (0.0, 1.0), dt = dt), m)
            @test sol.retcode === ReturnCode.Success
            norm(sol.q[end] - ref_end) / norm(ref_end)
        end
        slope = loglog_slope(dts, errs)
        @test isapprox(slope, expected_order; atol = 0.25)
    end

    # Non-autonomous constant-bracket PoissonODEProblem (AVF4 midpoint order 4, initial order 3).
    S_na = [0.0 1.0; -1.0 0.0]
    na_builder(dt) = PoissonODEProblem(
        S_na, _na_h, (0.0, 1.0), dt, [1.1, 0.3];
        v = _na_v!, jacobian = _na_jac!, parameters = (c = 0.3,))
    na_ref_end = integrate(na_builder(0.002), AVF4(4)).q[end]
    for (m, expected_order) in (
        (AverageVectorField(2), 2),
        (AVF4(3; evalpoint = :midpoint), 4),
        (AVF4(3; evalpoint = :initial), 3)
    )
        errs = map(dts) do dt
            sol = integrate(na_builder(dt), m)
            @test sol.retcode === ReturnCode.Success
            norm(sol.q[end] - na_ref_end) / norm(na_ref_end)
        end
        @test isapprox(loglog_slope(dts, errs), expected_order; atol = 0.25)
    end

    # Non-autonomous AVF4 across Float32 and BigFloat (asserting eltype).
    for T in (Float32, BigFloat)
        S_na_T = T[0 1; -1 0]
        prob_na_T = PoissonODEProblem(
            S_na_T, _na_h, (zero(T), T(4) / 10), T(1) / 10, T[T(11) / 10, T(3) / 10];
            v = _na_v!, jacobian = _na_jac!, parameters = (c = T(3) / 10,))
        for m in (AVF4(3, T; evalpoint = :midpoint), AVF4(3, T; evalpoint = :initial))
            sol_na = integrate(prob_na_T, m)
            @test sol_na.retcode === ReturnCode.Success
            @test eltype(sol_na.q[end]) === T
            @test all(isfinite, sol_na.q[end])
        end
    end

    # Exact energy conservation across Float32, Float64, BigFloat (asserting eltype).
    for T in (Float32, Float64, BigFloat)
        drift_tol = T === Float32 ? 1.0f-5 : (T === Float64 ? 1e-13 : BigFloat(1e-50))
        prob_T = _cb_poisson_prob(T; tspan = (zero(T), T(2)), dt = T(1) / 10)
        for m in (
            AverageVectorField(2, T),
            AVF4(3, T; evalpoint = :midpoint),
            AVF4(3, T; evalpoint = :initial)
        )
            sol = integrate(prob_T, m)
            @test sol.retcode === ReturnCode.Success
            @test eltype(sol.q[end]) === T
            @test _rel_energy_drift(sol, _cb_h, parameters(prob_T)) < drift_tol
        end
    end
end

@testset "$(rpad("AverageVectorField Poisson analytic Jacobian parity and fallback",80))" begin
    for T in (Float64, Float32, BigFloat)
        tol = T === Float64 ? 1e-12 : (T === Float32 ? 1.0f-5 : BigFloat(1e-50))
        dt = T(1) / 10

        # Autonomous and non-autonomous constant-bracket + state-dependent PoissonODEProblem.
        S_na = T[0 1; -1 0]
        probs = (
            _cb_poisson_prob(T; tspan = (zero(T), T(5) * dt), dt = dt, with_jac = true),
            _lv_poisson_prob(T; tspan = (zero(T), T(5) * dt), dt = dt, with_jac = true),
            PoissonODEProblem(
                S_na, _na_h, (zero(T), T(5) * dt), dt, T[T(11) / 10, T(3) / 10];
                v = _na_v!, jacobian = _na_jac!, parameters = (c = T(3) / 10,))
        )

        for prob in probs
            ps = parameters(prob)
            q0 = copy(initial_conditions(prob).q)
            ss = (t = dt, q = q0)
            methods_T = T === BigFloat ? (AverageVectorField(2, T),) :
                        (AverageVectorField(2, T),
                AverageVectorField(
                    QuadratureRule(2, T[0, T(1) / 2, T(3) / 4], T[T(1) / 8, T(5) / 8, T(1) / 4])))
            for m in methods_T
                int = GeometricIntegrator(prob, m)
                J_cb = int.solver.prob.J
                @test J_cb !== nothing
                p_tup = (ss, ps, GeometricIntegratorsBase.withoutsolver(int))

                for x in (T[T(4) / 10, -T(3) / 10], zeros(T, 2))
                    J_ana = zeros(T, 2, 2)
                    J_cb(J_ana, x, p_tup)
                    J_ad = FD.jacobian(x) do xv
                        b = similar(xv)
                        GeometricIntegratorsBase.residual!(b, xv, ss, ps, int)
                        return b
                    end
                    @test norm(J_ana - J_ad) < tol * max(one(T), norm(J_ad))
                end
            end
        end
    end

    # Call-counter proving eqs.jacobian runs during integrate, and fallback parity.
    jac_calls = Ref(0)
    jac_cnt!(J, t, q, p) = (jac_calls[] += 1; _lv_jac!(J, t, q, p))
    ps_lv = (c1 = 1.1, c2 = 1.3, c3 = 0.9, c4 = 1.7)
    prob_ana = PoissonODEProblem(
        _lv_poisson!, _lv_h, (0.0, 0.5), 0.1, [2.2, 0.7];
        ∇H = _lv_∇H!, v = _lv_v!, jacobian = jac_cnt!, parameters = ps_lv)
    prob_ad = PoissonODEProblem(
        _lv_poisson!, _lv_h, (0.0, 0.5), 0.1, [2.2, 0.7];
        ∇H = _lv_∇H!, v = _lv_v!, parameters = ps_lv)

    jac_calls[] = 0
    sol_ana = integrate(prob_ana, AverageVectorField(2))
    @test sol_ana.retcode === ReturnCode.Success
    @test jac_calls[] > 0

    int_ad = GeometricIntegrator(prob_ad, AverageVectorField(2))
    @test int_ad.solver.prob.J === nothing
    sol_ad = integrate(int_ad)
    @test isapprox(sol_ana.q[end], sol_ad.q[end]; atol = 1e-12, rtol = 1e-12)

    # AVF4 keeps ForwardDiff outer Jacobian even when eqs.jacobian is supplied.
    int_avf4 = GeometricIntegrator(prob_ana, AVF4(3))
    @test int_avf4.solver.prob.J === nothing
end

@testset "$(rpad("AVF4 Poisson fresh outer ForwardDiff.Dual tag test",80))" begin
    # PoissonODEProblem whose vector field computes ∇H via inner ForwardDiff.gradient,
    # creating 3-level nested AD (outer solver Dual -> AVF4 _AVF4Tag -> callback Dual).
    S_fd = [0.0 1.0; -1.0 0.0]
    function _fd_poisson_v!(v, t, q, params)
        g = FD.gradient(z -> _na_h(t, z, params), q)
        v[1] = g[2]
        v[2] = -g[1]
        return nothing
    end
    ps_fd = (c = 0.3,)
    prob_fd = PoissonODEProblem(
        S_fd, _na_h, (0.0, 0.5), 0.1, [1.1, 0.3];
        v = _fd_poisson_v!, parameters = ps_fd)
    sol_fd = integrate(prob_fd, AVF4(3; evalpoint = :midpoint))
    @test sol_fd.retcode === ReturnCode.Success

    ss = (t = 0.1, q = [1.1, 0.3])
    x0 = [0.3, -0.4]
    # Fresh module-local outer Dual type independent of any ODEProblem/PODEProblem run.
    TagP = typeof(FD.Tag(_AVF4FreshPoissonOuterTag(), Float64))
    STP = FD.Dual{TagP, Float64, 2}
    xd = STP[
        FD.Dual{TagP}(x0[1], 1.0, 0.0),
        FD.Dual{TagP}(x0[2], 0.0, 1.0)
    ]

    for ep in (:midpoint, :initial)
        int_avf4 = GeometricIntegrator(prob_fd, AVF4(3; evalpoint = ep))
        b_ref = zeros(2)
        GeometricIntegratorsBase.residual!(b_ref, x0, ss, ps_fd, int_avf4)

        bd = zeros(STP, 2)
        GeometricIntegratorsBase.residual!(bd, xd, ss, ps_fd, int_avf4)

        @test all(isfinite, FD.value.(bd))
        @test isapprox(FD.value.(bd), b_ref; rtol = 8 * eps(Float64))

        J_dual = [FD.partials(bd[i], j) for i in 1:2, j in 1:2]
        @test all(isfinite, J_dual)

        # Compare against central finite differences.
        δ = 1e-6
        J_fd = zeros(2, 2)
        for j in 1:2
            xp = copy(x0)
            xp[j] += δ
            xm = copy(x0)
            xm[j] -= δ
            bp = zeros(2)
            bm = zeros(2)
            GeometricIntegratorsBase.residual!(bp, xp, ss, ps_fd, int_avf4)
            GeometricIntegratorsBase.residual!(bm, xm, ss, ps_fd, int_avf4)
            J_fd[:, j] .= (bp .- bm) ./ (2 * δ)
        end
        @test norm(J_dual - J_fd) < 1e-7 * max(1.0, norm(J_fd))
    end
end

@testset "$(rpad("Must-fail energy-drift control on state-dependent PoissonODEProblem",80))" begin
    prob_sd = _lv_poisson_prob(Float64; tspan = (0.0, 15.0), dt = 0.3)
    ps = parameters(prob_sd)

    sol_avf = integrate(prob_sd, AverageVectorField(3))
    sol_avf4 = integrate(prob_sd, AVF4(3))
    sol_dg = integrate(prob_sd, DiscreteGradientMethod(GonzalezGradient()))

    @test sol_avf.retcode === ReturnCode.Success
    @test sol_avf4.retcode === ReturnCode.Success
    @test sol_dg.retcode === ReturnCode.Success

    drift_avf = _rel_energy_drift(sol_avf, _lv_h, ps)
    drift_avf4 = _rel_energy_drift(sol_avf4, _lv_h, ps)
    drift_dg = _rel_energy_drift(sol_dg, _lv_h, ps)

    @test drift_avf > 1e-4
    @test drift_avf4 > 1e-4
    @test drift_dg < 1e-13
end

@testset "$(rpad("AVF Poisson edges, guards, aliasing, and allocations",80))" begin
    # 1. 0-DOF PoissonODEProblem
    prob_0 = PoissonODEProblem(
        (out, t, q, g, p) -> nothing, (t, q, p) -> 0.0,
        (0.0, 0.2), 0.1, Float64[];
        v = (v, t, q, p) -> nothing, jacobian = (J, t, q, p) -> nothing)
    for m in (AverageVectorField(2), AVF4(3; evalpoint = :midpoint), AVF4(3;
        evalpoint = :initial))
        int0 = GeometricIntegrator(prob_0, m)
        sol0 = integrate(int0)
        @test sol0.retcode === ReturnCode.Success
        @test isempty(sol0.q[end])
        if m isa AverageVectorField
            J0 = zeros(0, 0)
            p0 = ((t = 0.1, q = Float64[]), NullParameters(),
                GeometricIntegratorsBase.withoutsolver(int0))
            @test int0.solver.prob.J(J0, Float64[], p0) === J0
        end
    end

    # 2. Non-finite IC -> ReturnCode.Unstable (NONFINITE)
    for val in (NaN, Inf, -Inf)
        prob_nf = PoissonODEProblem(
            [0.0 1.3; -1.3 0.0], _cb_h, (0.0, 0.2), 0.1, [val, 0.4];
            ∇H = _cb_∇H!, v = _cb_v!, parameters = (ω = 1.3, α = 0.4))
        for m in (AverageVectorField(2), AVF4(3))
            sol_nf = GeometricSolution(prob_nf)
            rec = Vector{GS.SolverStatus{Float64}}(undef, ntime(sol_nf))
            with_logger(NullLogger()) do
                integrate!(sol_nf, GeometricIntegrator(prob_nf, m);
                    on_failure = :warn, record = rec)
            end
            @test sol_nf.retcode === ReturnCode.Unstable
            @test rec[1].code === GS.NONFINITE
        end
    end

    # 3. Extreme state scaling (3.7 * 10^±8)
    for s in (3.7e-8, 3.7e8)
        ps_s = (s = s,)
        dt_s = 0.1
        s_opts = (
            f_abstol = 16 * eps(Float64) * s / dt_s,
            x_abstol = 16 * eps(Float64) * s,
            f_reltol = 0.0
        )
        h_s(t, q, p) = p.s^2 * (((q[1] / p.s)^2 + (q[2] / p.s)^2) / 2)
        v_s!(v, t, q, p) = (v[1] = q[2]; v[2] = -q[1]; nothing)
        prob_s = PoissonODEProblem(
            [0.0 1.0; -1.0 0.0], h_s, (0.0, 0.5), dt_s, [s * 1.3, s * 0.4];
            v = v_s!, parameters = ps_s)
        for m in (AverageVectorField(2), AVF4(3))
            sol_s = integrate(prob_s, m; s_opts...)
            @test sol_s.retcode === ReturnCode.Success
            @test all(isfinite, sol_s.q[end])
        end
    end

    # 4. Hostile dt in default_options
    for T in (Float32, Float64, BigFloat)
        for dt_h in T[zero(T), -zero(T), nextfloat(zero(T)), floatmin(T), eps(T),
            floatmax(T), T(NaN), T(Inf), -T(Inf)]
            prob_h = _cb_poisson_prob(T; tspan = (zero(T), one(T)), dt = dt_h)
            for m in (AverageVectorField(2, T), AVF4(3, T))
                opts = GeometricIntegratorsBase.default_options(m, prob_h)
                @test typeof(opts.f_abstol) === T
                @test typeof(opts.f_reltol) === T
                @test isfinite(opts.f_abstol) && opts.f_abstol > zero(T)
            end
        end
    end

    # 5. Aliasing, length guards, non-1-based indexing
    prob_p = _cb_poisson_prob(Float64; tspan = (0.0, 0.2), dt = 0.1, with_jac = true)
    ps = parameters(prob_p)
    ss = (t = 0.1, q = copy(initial_conditions(prob_p).q))
    x_val = [0.5, -0.3]

    for m in (AverageVectorField(2), AVF4(3))
        int = GeometricIntegrator(prob_p, m)
        b_ref = zeros(2)
        GeometricIntegratorsBase.residual!(b_ref, x_val, ss, ps, int)

        bx = copy(x_val)
        GeometricIntegratorsBase.residual!(bx, bx, ss, ps, int)
        @test bx == b_ref

        buf = [0.5, -0.3, 0.1]
        bv = @view buf[2:3]
        xv = @view buf[1:2]
        GeometricIntegratorsBase.residual!(bv, xv, ss, ps, int)
        @test bv == b_ref

        C = GeometricIntegratorsBase.cache(int, Float64)
        cfields = m isa AVF4 ? (C.q, C.v, C.v̄, C.q̂, C.w₁, C.w₂) : (C.q, C.v, C.v̄)
        for cf in cfields
            cf .= x_val
            b_al = zeros(2)
            GeometricIntegratorsBase.residual!(b_al, cf, ss, ps, int)
            @test b_al == b_ref
        end

        # Output buffer aliasing cache fields via reversed views (v̄ and w₂).
        bv_vbar = @view C.v̄[2:-1:1]
        GeometricIntegratorsBase.residual!(bv_vbar, x_val, ss, ps, int)
        @test collect(bv_vbar) == b_ref
        if m isa AVF4
            bv_w2 = @view C.w₂[2:-1:1]
            GeometricIntegratorsBase.residual!(bv_w2, x_val, ss, ps, int)
            @test collect(bv_w2) == b_ref

            # Also verify α == 0 branch reversed-view aliasing against C.v̄.
            int_a0 = GeometricIntegrator(prob_p, AVF4(3; α = 0.0))
            b_ref0 = zeros(2)
            GeometricIntegratorsBase.residual!(b_ref0, x_val, ss, ps, int_a0)
            C0 = GeometricIntegratorsBase.cache(int_a0, Float64)
            bv0 = @view C0.v̄[2:-1:1]
            GeometricIntegratorsBase.residual!(bv0, x_val, ss, ps, int_a0)
            @test collect(bv0) == b_ref0
        end

        # Length guards in residual! (5-arg and 3-arg), components!, and update!
        b_bad = [42.0]
        @test_throws r"^DimensionMismatch: residual!: x has length 1, expected 2" GeometricIntegratorsBase.residual!(
            zeros(2), [0.5], ss, ps, int)
        @test_throws r"^DimensionMismatch: residual!: b has length 1, expected 2" GeometricIntegratorsBase.residual!(
            b_bad, x_val, ss, ps, int)
        @test b_bad == [42.0]
        @test_throws r"^DimensionMismatch: components!: sol\.q has length 3, expected 2" GeometricIntegratorsBase.residual!(
            zeros(2), x_val, (t = 0.1, q = [1.1, 0.4, 9.0]), ps, int)

        @test_throws r"^DimensionMismatch: residual!: x has length 1, expected 2" GeometricIntegratorsBase.residual!(
            zeros(2), [0.5], int)
        @test_throws r"^DimensionMismatch: residual!: b has length 1, expected 2" GeometricIntegratorsBase.residual!(
            b_bad, x_val, int)
        @test b_bad == [42.0]

        @test_throws r"^DimensionMismatch: components!: x has length 1, expected 2" GeometricIntegratorsBase.components!(
            [0.5], ss, ps, int)
        @test_throws r"^DimensionMismatch: components!: x has length 3, expected 2" GeometricIntegratorsBase.components!(
            [0.5, -0.3, 9.0], ss, ps, int)
        @test_throws r"^DimensionMismatch: components!: sol\.q has length 1, expected 2" GeometricIntegratorsBase.components!(
            x_val, (t = 0.1, q = [1.1]), ps, int)
        @test_throws r"^DimensionMismatch: components!: sol\.q has length 3, expected 2" GeometricIntegratorsBase.components!(
            x_val, (t = 0.1, q = [1.1, 0.4, 9.0]), ps, int)

        q_orig = collect(ss.q)
        sol_u = (t = 0.1, q = copy(q_orig))
        @test_throws r"^DimensionMismatch: update!: x has length 1, expected 2" GeometricIntegratorsBase.update!(
            sol_u, ps, [0.5], int)
        @test_throws r"^DimensionMismatch: update!: x has length 3, expected 2" GeometricIntegratorsBase.update!(
            sol_u, ps, [0.5, -0.3, 9.0], int)
        @test sol_u.q == q_orig
        sol_short = (t = 0.1, q = [1.1])
        @test_throws r"^DimensionMismatch: update!: sol\.q has length 1, expected 2" GeometricIntegratorsBase.update!(
            sol_short, ps, x_val, int)
        @test sol_short.q == [1.1]

        # Overlapping reversed-view aliasing in update! on PoissonODEProblem and ODEProblem.
        prob_o = ODEProblem(
            (v, t, q, p) -> (v[1] = q[2]; v[2] = -q[1]; nothing),
            (0.0, 0.2), 0.1, [1.1, 0.4])
        for prob_u in (prob_p, prob_o)
            int_u = GeometricIntegrator(prob_u, m)
            buf_u = [1.3, 2.3]
            expected_u = buf_u[2:-1:1] .+ 0.1 .* buf_u[1:2]
            GeometricIntegratorsBase.update!(
                (t = 0.1, q = @view(buf_u[2:-1:1])),
                NullParameters(), @view(buf_u[1:2]), int_u)
            @test buf_u[2:-1:1] == expected_u

            buf_u2 = [1.3, 2.3]
            expected_u2 = buf_u2[1:2] .+ 0.1 .* buf_u2[2:-1:1]
            GeometricIntegratorsBase.update!(
                (t = 0.1, q = @view(buf_u2[1:2])),
                NullParameters(), @view(buf_u2[2:-1:1]), int_u)
            @test buf_u2[1:2] == expected_u2
        end

        # Non-1-based indexing refused before mutation in residual!, components!, and update!.
        zx = _AVFPZeroBasedVec(copy(x_val))
        zb = _AVFPZeroBasedVec([7.0, 8.0])
        zq = _AVFPZeroBasedVec(copy(q_orig))
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.residual!(
            zb, zx, ss, ps, int)
        @test zb.data == [7.0, 8.0]
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.residual!(
            zb, zx, int)
        @test zb.data == [7.0, 8.0]
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.components!(
            zx, ss, ps, int)
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.components!(
            x_val, (t = 0.1, q = zq), ps, int)
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.update!(
            sol_u, ps, zx, int)
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.update!(
            (t = 0.1, q = zq), ps, x_val, int)
        @test sol_u.q == q_orig
        @test zq.data == q_orig

        # Analytic Jacobian guards and J-aliasing-x / J-aliasing-sol.q for AverageVectorField.
        if m isa AverageVectorField
            J_cb = int.solver.prob.J
            p_ok = (ss, ps, GeometricIntegratorsBase.withoutsolver(int))
            J_ref = zeros(2, 2)
            J_cb(J_ref, x_val, p_ok)

            buf_x = [x_val[1], x_val[2], 0.0, 0.0]
            J_ax = reshape(buf_x, 2, 2)
            J_cb(J_ax, @view(buf_x[1:2]), p_ok)
            @test J_ax == J_ref

            buf_q = [q_orig[1], q_orig[2], 0.0, 0.0]
            J_aq = reshape(buf_q, 2, 2)
            p_aq = ((t = 0.1, q = @view(buf_q[1:2])), ps,
                GeometricIntegratorsBase.withoutsolver(int))
            J_cb(J_aq, x_val, p_aq)
            @test J_aq == J_ref

            @test_throws r"^DimensionMismatch: jacobian!: x has length 1, expected 2" J_cb(
                zeros(2, 2), [0.5], p_ok)
            @test_throws r"^DimensionMismatch: jacobian!: sol\.q has length 3, expected 2" J_cb(
                zeros(2, 2), x_val,
                ((t = 0.1, q = [1.1, 0.4, 9.0]), ps,
                    GeometricIntegratorsBase.withoutsolver(int)))
            @test_throws r"^DimensionMismatch: jacobian!: sol\.q has length 1, expected 2" J_cb(
                zeros(2, 2), x_val,
                ((t = 0.1, q = [1.1]), ps, GeometricIntegratorsBase.withoutsolver(int)))
            @test_throws r"^DimensionMismatch: jacobian!: J has size \(2, 3\), expected \(2, 2\)" J_cb(
                zeros(2, 3), x_val, p_ok)
            @test_throws r"^ArgumentError: offset arrays are not supported" J_cb(
                zeros(2, 2), zx, p_ok)
            @test_throws r"^ArgumentError: offset arrays are not supported" J_cb(
                zeros(2, 2), x_val,
                ((t = 0.1, q = zq), ps, GeometricIntegratorsBase.withoutsolver(int)))
        end
    end

    # 6. Allocation-free warm residual! (primal and ForwardDiff.Dual) and analytic J!
    # (skipped where a run forces --check-bounds=yes).
    if Base.JLOptions().check_bounds == 0
        @test min_allocated(collect, 1:4) > 0
        for m in (AverageVectorField(2), AVF4(3))
            int = GeometricIntegrator(prob_p, m)
            b = zeros(2)
            @test min_allocated(
                GeometricIntegratorsBase.residual!, b, x_val, ss, ps, int) == 0

            TagD = typeof(FD.Tag(int, Float64))
            D2 = FD.Dual{TagD, Float64, 2}
            bd = zeros(D2, 2)
            xd = D2[FD.Dual{TagD}(0.5, 1.0, 0.0), FD.Dual{TagD}(-0.3, 0.0, 1.0)]
            @test min_allocated(GeometricIntegratorsBase.residual!, bd, xd, ss, ps, int) ==
                  0

            if m isa AverageVectorField
                J_ana = zeros(2, 2)
                p_tup = (ss, ps, GeometricIntegratorsBase.withoutsolver(int))
                @test min_allocated(int.solver.prob.J, J_ana, x_val, p_tup) == 0
            end
        end
    end
end
