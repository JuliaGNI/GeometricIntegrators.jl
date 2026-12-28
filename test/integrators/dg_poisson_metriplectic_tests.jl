using GeometricIntegrators
using GeometricBase
using GeometricBase: GeometricBase, issymmetric, order
using GeometricEquations
using GeometricIntegrators.Integrators: discrete_gradient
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

const GS = GeometricSolvers
const FD = GeometricIntegrators.Integrators.ForwardDiff

struct _DGPMZeroBasedVec{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::_DGPMZeroBasedVec) = size(v.data)
Base.axes(v::_DGPMZeroBasedVec) = (0:(length(v.data) - 1),)
Base.getindex(v::_DGPMZeroBasedVec, i::Int) = v.data[i + 1]
Base.setindex!(v::_DGPMZeroBasedVec, val, i::Int) = (v.data[i + 1] = val; v)

# Rigid-body Poisson and double-bracket metriplectic fixtures (distinct moments of inertia).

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

function _rb_h(t, q, params)
    T = float(eltype(q))
    a1 = convert(T, params.a1)
    a2 = convert(T, params.a2)
    a3 = convert(T, params.a3)
    c = convert(T, params.c)
    return (a1 * q[1]^2 + a2 * q[2]^2 + a3 * q[3]^2) / 2 +
           c * (q[1]^2 * q[2]^2) / 4
end

function _rb_∇H!(g, t, q, params)
    T = float(eltype(q))
    a1 = convert(T, params.a1)
    a2 = convert(T, params.a2)
    a3 = convert(T, params.a3)
    c = convert(T, params.c)
    g[1] = a1 * q[1] + c * q[1] * q[2]^2 / 2
    g[2] = a2 * q[2] + c * q[1]^2 * q[2] / 2
    g[3] = a3 * q[3]
    return nothing
end

function _rb_hessH!(H, t, q, params)
    T = float(eltype(q))
    a1 = convert(T, params.a1)
    a2 = convert(T, params.a2)
    a3 = convert(T, params.a3)
    c = convert(T, params.c)
    fill!(H, zero(eltype(H)))
    H[1, 1] = a1 + c * q[2]^2 / 2
    H[1, 2] = c * q[1] * q[2]
    H[2, 1] = c * q[1] * q[2]
    H[2, 2] = a2 + c * q[1]^2 / 2
    H[3, 3] = a3
    return nothing
end

# Quadratic rigid-body energy and double-bracket metric (exact degeneracy G(z) ∇H(z) = 0).
function _rb_quad_h(t, q, params)
    T = float(eltype(q))
    a1 = convert(T, params.a1)
    a2 = convert(T, params.a2)
    a3 = convert(T, params.a3)
    return (a1 * q[1]^2 + a2 * q[2]^2 + a3 * q[3]^2) / 2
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

# Non-quadratic entropy S(q) = -||q||^2/2 - β (||q||^2)^2 / 8 for analytic Jacobian testing.
function _rb_s_nl(t, q, params)
    T = float(eltype(q))
    r2 = q[1]^2 + q[2]^2 + q[3]^2
    β = convert(T, params.β)
    return -r2 / 2 - β * r2^2 / 8
end

function _rb_∇S_nl!(g, t, q, params)
    T = float(eltype(q))
    r2 = q[1]^2 + q[2]^2 + q[3]^2
    f = -(one(T) + convert(T, params.β) * r2 / 2)
    g[1] = f * q[1]
    g[2] = f * q[2]
    g[3] = f * q[3]
    return nothing
end

function _rb_hessS_nl!(H, t, q, params)
    T = float(eltype(q))
    r2 = q[1]^2 + q[2]^2 + q[3]^2
    β = convert(T, params.β)
    f = -(one(T) + β * r2 / 2)
    for j in 1:3, i in 1:3

        H[i, j] = -β * q[i] * q[j] + (i == j ? f : zero(T))
    end
    return nothing
end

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
    a1 = convert(T, params.a1)
    a2 = convert(T, params.a2)
    a3 = convert(T, params.a3)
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

function _rb_params(::Type{T} = Float64; c = T(7) / 10, γ = T(7) / 10, β = T(3) /
                                                                           10) where {T}
    (a1 = T(10) / 13, a2 = T(10) / 21, a3 = T(10) / 37, c = c, γ = γ, β = β)
end

function _rb_q0(::Type{T} = Float64) where {T}
    T[T(9) / 10, T(7) / 10, -T(6) / 10]
end

# Constant-bracket 2D non-separable Poisson problem.
const _CONST_S2 = [0.0 1.4; -1.4 0.0]

function _cb_h(t, q, params)
    T = float(eltype(q))
    w1 = convert(T, params.w1)
    w2 = convert(T, params.w2)
    α = convert(T, params.α)
    return (w1 * q[1]^2 + w2 * q[2]^2) / 2 + α * (q[1]^4 / 4 + q[1]^2 * q[2]^2 / 2)
end

function _cb_∇H!(g, t, q, params)
    T = float(eltype(q))
    w1 = convert(T, params.w1)
    w2 = convert(T, params.w2)
    α = convert(T, params.α)
    g[1] = w1 * q[1] + α * (q[1]^3 + q[1] * q[2]^2)
    g[2] = w2 * q[2] + α * q[1]^2 * q[2]
    return nothing
end

function _cb_hessH!(H, t, q, params)
    T = float(eltype(q))
    w1 = convert(T, params.w1)
    w2 = convert(T, params.w2)
    α = convert(T, params.α)
    H[1, 1] = w1 + α * (3 * q[1]^2 + q[2]^2)
    H[1, 2] = 2 * α * q[1] * q[2]
    H[2, 1] = 2 * α * q[1] * q[2]
    H[2, 2] = w2 + α * q[1]^2
    return nothing
end

# Rescaled 2D constant-bracket Poisson problem for extreme-scale testing.
function _scaled_h(t, q, params)
    s = params.s
    u1 = q[1] / s
    u2 = q[2] / s
    return s^2 * ((u1^2 + u2^2) / 2 + (u1^2 - 1)^2 / 4)
end

function _scaled_∇H!(g, t, q, params)
    s = params.s
    u1 = q[1] / s
    g[1] = q[1] * (1 + (u1^2 - 1))
    g[2] = q[2]
    return nothing
end

function _fd_residual_jacobian(int, sol, params, x)
    function f(xv)
        b = similar(xv)
        GeometricIntegratorsBase.residual!(b, xv, sol, params, int)
        return b
    end
    return FD.jacobian(f, x)
end

@testset "$(rpad("DG Poisson and Metriplectic traits and ambiguities",80))" begin
    @test ispoissonmethod(DiscreteGradientMethod) === true
    @test ismetriplecticmethod(DiscreteGradientMethod) === true
    @test ispoissonmethod(DGMethod) === true
    @test ismetriplecticmethod(DGMethod) === true

    for dg in (GonzalezGradient(), MeanValueGradient(2), ItohAbeGradient())
        m = DiscreteGradientMethod(dg)
        @test ispoissonmethod(m) === true
        @test ismetriplecticmethod(m) === true
    end

    # Ensure GeometricIntegrators extends GeometricIntegratorsBase's generics (no shadowing).
    @test GeometricIntegrators.Integrators.ispoissonmethod ===
          GeometricIntegratorsBase.ispoissonmethod
    @test GeometricIntegrators.Integrators.ismetriplecticmethod ===
          GeometricIntegratorsBase.ismetriplecticmethod

    ps = _rb_params(Float64)
    prob_p_const = PoissonODEProblem(
        _CONST_S2, _cb_h, (0.0, 0.2), 0.1, [1.1, 0.4];
        ∇H = _cb_∇H!, parameters = (w1 = 1.3, w2 = 0.7, α = 0.4))
    prob_p_sd = PoissonODEProblem(
        _rb_poisson!, _rb_h, (0.0, 0.2), 0.1, _rb_q0(Float64);
        ∇H = _rb_∇H!, parameters = ps)
    prob_m_coupled = MetriplecticODEProblem(
        _rb_poisson!, _rb_metric!, _rb_quad_h, _rb_s, (0.0, 0.2), 0.1, _rb_q0(Float64);
        ∇H = _rb_quad_∇H!, ∇S = _rb_∇S!, parameters = ps)
    prob_m_diss = MetriplecticODEProblem(
        _rb_metric!, _rb_s, (0.0, 0.2), 0.1, _rb_q0(Float64);
        ∇S = _rb_∇S!, parameters = ps)
    prob_hode = HODEProblem(
        (v, t, q, p, ps) -> (v[1] = p[1]; nothing),
        (f, t, q, p, ps) -> (f[1] = -q[1]; nothing),
        (t, q, p, ps) -> (q[1]^2 + p[1]^2) / 2,
        (0.0, 0.2), 0.1, [1.0], [0.0])

    for m in (DiscreteGradientMethod(), DiscreteGradientMethod(MeanValueGradient(2)),
        DiscreteGradientMethod(ItohAbeGradient()))
        @test isenergypreserving(m, prob_hode) === true
        @test isenergypreserving(m, prob_p_const) === true
        @test isenergypreserving(m, prob_p_sd) === true
        @test isenergypreserving(m, prob_m_coupled) === missing
        @test isenergypreserving(m, prob_m_diss) === false
    end

    @test isenergypreserving(DiscreteGradientMethod, prob_hode) === true
    @test isenergypreserving(DiscreteGradientMethod, prob_p_const) === true
    @test isenergypreserving(DiscreteGradientMethod, prob_p_sd) === true
    @test isenergypreserving(DiscreteGradientMethod, prob_m_coupled) === missing
    @test isenergypreserving(DiscreteGradientMethod, prob_m_diss) === false

    # Zero method ambiguities involving DGMethod / AVFMethod / initsolver.
    ambs = Test.detect_ambiguities(GeometricIntegrators.Integrators)
    dg_avf_ambs = filter(ambs) do (m1, m2)
        s = string(m1, m2)
        occursin("DGMethod", s) || occursin("DiscreteGradient", s) ||
            occursin("AVFMethod", s) || occursin("AverageVectorField", s) ||
            occursin("AVF4", s) || occursin("initsolver", s)
    end
    @test isempty(dg_avf_ambs)
end

@testset "$(rpad("DG Poisson and Metriplectic conformance",80))" begin
    ps64 = _rb_params(Float64)
    ps32 = _rb_params(Float32)
    prob_p64 = PoissonODEProblem(
        _rb_poisson!, _rb_h, (0.0, 0.3), 0.1, _rb_q0(Float64);
        ∇H = _rb_∇H!, hessian = _rb_hessH!, poisson_directional = _rb_poisson_dir!,
        parameters = ps64)
    prob_p32 = PoissonODEProblem(
        _rb_poisson!, _rb_h, (0.0f0, 0.3f0), 0.1f0, _rb_q0(Float32);
        ∇H = _rb_∇H!, hessian = _rb_hessH!, poisson_directional = _rb_poisson_dir!,
        parameters = ps32)
    prob_m64 = MetriplecticODEProblem(
        _rb_poisson!, _rb_metric!, _rb_quad_h, _rb_s, (0.0, 0.3), 0.1, _rb_q0(Float64);
        ∇H = _rb_quad_∇H!, ∇S = _rb_∇S!, hessian_H = _rb_quad_hessH!,
        hessian_S = _rb_hessS!, poisson_directional = _rb_poisson_dir!,
        metric_directional = _rb_metric_dir!, parameters = ps64)
    prob_md32 = MetriplecticODEProblem(
        _rb_metric!, _rb_s, (0.0f0, 0.3f0), 0.1f0, _rb_q0(Float32);
        ∇S = _rb_∇S!, hessian_S = _rb_hessS!, metric_directional = _rb_metric_dir!,
        parameters = ps32)

    prob_ode = ODEProblem((v, t, q, ps) -> (v[1] = -q[1]; nothing), (0.0, 0.2), 0.1, [1.0])

    for dg in (GonzalezGradient(), MeanValueGradient(3),
        ItohAbeGradient(; symmetric = true), ItohAbeGradient())
        m = DiscreteGradientMethod(dg)
        viols = conformance_violations(
            m, (prob_p64, prob_p32, prob_m64, prob_md32); unsupported = (prob_ode,))
        @test isempty(viols)
    end
end

@testset "$(rpad("DG analytic step Jacobian parity, coincident limit, and fallback",80))" begin
    M_sym = [2.0 0.3 -0.2; 0.3 1.5 0.1; -0.2 0.1 1.8]
    M_nonsym = [2.0 0.6 -0.1; -0.2 1.7 0.4; 0.3 -0.2 1.4]
    M2_nonsym = [1.8 0.5; -0.3 1.3]

    for T in (Float64, Float32, BigFloat)
        tol = T === Float64 ? 1e-12 : (T === Float32 ? 1.0f-5 : BigFloat(1e-50))
        ps_rb = _rb_params(T)
        q0_rb = _rb_q0(T)
        dt = T(1) / 10
        ss_rb = (t = dt, q = copy(q0_rb))

        # 1. Constant-bracket PoissonODEProblem
        ps_cb = (w1 = T(13) / 10, w2 = T(7) / 10, α = T(4) / 10)
        q0_cb = T[T(11) / 10, T(4) / 10]
        ss_cb = (t = dt, q = copy(q0_cb))
        S2_T = T[0 T(14) / 10; -T(14) / 10 0]
        prob_cb = PoissonODEProblem(
            S2_T, _cb_h, (zero(T), T(5) * dt), dt, q0_cb;
            ∇H = _cb_∇H!, hessian = _cb_hessH!, parameters = ps_cb)

        dgs_cb = T === BigFloat ?
                 (GonzalezGradient(), MeanValueGradient(3, T)) :
                 (GonzalezGradient(), GonzalezGradient(T.(M2_nonsym)),
            MeanValueGradient(3, T),
            MeanValueGradient(QuadratureRule(1, T[T(1) / 4], T[one(T)])))
        for dg in dgs_cb
            int_cb = GeometricIntegrator(prob_cb, DiscreteGradientMethod(dg))
            J_cb = int_cb.solver.prob.J
            @test J_cb !== nothing
            p_cb = (ss_cb, ps_cb, GeometricIntegratorsBase.withoutsolver(int_cb))
            for x in (T[T(3) / 10, -T(7) / 10], zeros(T, 2))
                J_ana = zeros(T, 2, 2)
                J_cb(J_ana, x, p_cb)
                J_ad = _fd_residual_jacobian(int_cb, ss_cb, ps_cb, x)
                @test norm(J_ana - J_ad) < tol * max(one(T), norm(J_ad))
            end
        end

        # 2. State-dependent PoissonODEProblem (rigid body with quartic coupling)
        prob_sd = PoissonODEProblem(
            _rb_poisson!, _rb_h, (zero(T), T(5) * dt), dt, q0_rb;
            ∇H = _rb_∇H!, hessian = _rb_hessH!, poisson_directional = _rb_poisson_dir!,
            parameters = ps_rb)

        dgs_sd = if T === BigFloat
            (GonzalezGradient(), GonzalezGradient(T.(M_nonsym)), MeanValueGradient(3, T))
        else
            q_asym = QuadratureRule(
                2, T[0, T(1) / 2, T(3) / 4], T[T(1) / 8, T(5) / 8, T(1) / 4])
            (GonzalezGradient(), GonzalezGradient(T.(M_sym)),
                GonzalezGradient(T.(M_nonsym)), MeanValueGradient(3, T),
                MeanValueGradient(q_asym))
        end
        for dg in dgs_sd
            int_sd = GeometricIntegrator(prob_sd, DiscreteGradientMethod(dg))
            J_sd = int_sd.solver.prob.J
            @test J_sd !== nothing
            p_sd = (ss_rb, ps_rb, GeometricIntegratorsBase.withoutsolver(int_sd))
            for x in (T[T(2) / 10, -T(5) / 10, T(3) / 10], zeros(T, 3))
                J_ana = zeros(T, 3, 3)
                J_sd(J_ana, x, p_sd)
                J_ad = _fd_residual_jacobian(int_sd, ss_rb, ps_rb, x)
                @test norm(J_ana - J_ad) < tol * max(one(T), norm(J_ad))
            end
        end

        # 3. Coupled MetriplecticODEProblem (state-dependent P and G, plus mixed const/sd)
        P_const3 = T[0 T(7)/10 -T(3)/10; -T(7)/10 0 T(5)/10; T(3)/10 -T(5)/10 0]
        G_const = T[T(12)/10 T(2)/10 0; T(2)/10 T(9)/10 -T(1)/10; 0 -T(1)/10 T(15)/10]
        prob_mc = MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (zero(T), T(5) * dt), dt, q0_rb;
            ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!,
            hessian_H = _rb_hessH!, hessian_S = _rb_hessS_nl!,
            poisson_directional = _rb_poisson_dir!, metric_directional = _rb_metric_dir!,
            parameters = ps_rb)
        prob_mc_constP_sdG = MetriplecticODEProblem(
            P_const3, _rb_metric!, _rb_h, _rb_s_nl, (zero(T), T(5) * dt), dt, q0_rb;
            ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!,
            hessian_H = _rb_hessH!, hessian_S = _rb_hessS_nl!,
            metric_directional = _rb_metric_dir!, parameters = ps_rb)
        prob_mc_sdP_constG = MetriplecticODEProblem(
            _rb_poisson!, G_const, _rb_h, _rb_s_nl, (zero(T), T(5) * dt), dt, q0_rb;
            ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!,
            hessian_H = _rb_hessH!, hessian_S = _rb_hessS_nl!,
            poisson_directional = _rb_poisson_dir!, parameters = ps_rb)

        mc_probs = T === BigFloat ? (prob_mc,) :
                   (prob_mc, prob_mc_constP_sdG, prob_mc_sdP_constG)
        dgs_mc = T === BigFloat ? (GonzalezGradient(), MeanValueGradient(3, T)) :
                 (GonzalezGradient(), GonzalezGradient(T.(M_nonsym)),
            MeanValueGradient(3, T))
        for prob_m_i in mc_probs
            for dg in dgs_mc
                int_mc = GeometricIntegrator(prob_m_i, DiscreteGradientMethod(dg))
                J_mc = int_mc.solver.prob.J
                @test J_mc !== nothing
                p_mc = (ss_rb, ps_rb, GeometricIntegratorsBase.withoutsolver(int_mc))
                for x in (T[T(4) / 10, -T(2) / 10, T(6) / 10], zeros(T, 3))
                    J_ana = zeros(T, 3, 3)
                    J_mc(J_ana, x, p_mc)
                    J_ad = _fd_residual_jacobian(int_mc, ss_rb, ps_rb, x)
                    @test norm(J_ana - J_ad) < tol * max(one(T), norm(J_ad))
                end
            end
        end

        # 4. Purely dissipative 2-arg MetriplecticODEProblem (both state-dependent and constant G)
        prob_md_sd = MetriplecticODEProblem(
            _rb_metric!, _rb_s_nl, (zero(T), T(5) * dt), dt, q0_rb;
            ∇S = _rb_∇S_nl!, hessian_S = _rb_hessS_nl!,
            metric_directional = _rb_metric_dir!, parameters = ps_rb)
        prob_md_c = MetriplecticODEProblem(
            G_const, _rb_s_nl, (zero(T), T(5) * dt), dt, q0_rb;
            ∇S = _rb_∇S_nl!, hessian_S = _rb_hessS_nl!, parameters = ps_rb)

        md_probs = T === BigFloat ? (prob_md_sd,) : (prob_md_sd, prob_md_c)
        dgs_md = T === BigFloat ? (GonzalezGradient(), MeanValueGradient(3, T)) :
                 (GonzalezGradient(), GonzalezGradient(T.(M_nonsym)),
            MeanValueGradient(3, T))
        for prob_md in md_probs
            for dg in dgs_md
                int_md = GeometricIntegrator(prob_md, DiscreteGradientMethod(dg))
                J_md = int_md.solver.prob.J
                @test J_md !== nothing
                p_md = (ss_rb, ps_rb, GeometricIntegratorsBase.withoutsolver(int_md))
                for x in (T[-T(3) / 10, T(4) / 10, -T(2) / 10], zeros(T, 3))
                    J_ana = zeros(T, 3, 3)
                    J_md(J_ana, x, p_md)
                    J_ad = _fd_residual_jacobian(int_md, ss_rb, ps_rb, x)
                    @test norm(J_ana - J_ad) < tol * max(one(T), norm(J_ad))
                end
            end
        end
    end

    # Direct scale_overflow branch check in _dg_value_and_jacobian! near floatmax(Float64).
    let
        nl2_h(z) = 1.0e300 * sin(1.0e-300 * z[1]) + 0.7 * z[2]
        nl2_g!(g, z) = (g[1] = cos(1.0e-300 * z[1]); g[2] = 0.7; nothing)
        function nl2_H!(H, z)
            fill!(H, 0.0)
            H[1, 1] = -1.0e-300 * sin(1.0e-300 * z[1])
            return nothing
        end
        z0_ov = [1.0e308, -1.0e308]
        z1_ov = [-1.0e308, 1.0e308]
        for dg in (GonzalezGradient(), GonzalezGradient(M2_nonsym), MeanValueGradient(3))
            ws = GeometricIntegrators.Integrators._DGJacobianWorkspace(Float64, 2, dg)
            g_ov = zeros(2)
            D_ana = zeros(2, 2)
            GeometricIntegrators.Integrators._dg_value_and_jacobian!(
                g_ov, D_ana, z0_ov, z1_ov, nl2_h, nl2_g!, nl2_H!, dg, nothing, ws)
            D_ad = FD.jacobian(z1_ov) do z
                g = similar(z)
                discrete_gradient!(g, z0_ov, z, nl2_h, nl2_g!, dg)
                return g
            end
            @test all(isfinite, D_ana)
            @test norm(D_ana - D_ad) < 1e-12 * max(1.0, norm(D_ad))
        end
    end

    # Call-counter tests proving analytic Jacobian hooks run during integrate
    # and automatic ForwardDiff fallback when any hook is missing or dg is ItohAbeGradient.
    ps = _rb_params(Float64)
    q0 = _rb_q0(Float64)
    hess_H_calls = Ref(0)
    hess_S_calls = Ref(0)
    pdir_calls = Ref(0)
    mdir_calls = Ref(0)

    hessH_cnt!(H, t, q, p) = (hess_H_calls[] += 1; _rb_hessH!(H, t, q, p))
    hessS_cnt!(H, t, q, p) = (hess_S_calls[] += 1; _rb_hessS_nl!(H, t, q, p))
    pdir_cnt!(out, t, q, g, dq, p) = (
        pdir_calls[] += 1; _rb_poisson_dir!(out, t, q, g, dq, p))
    mdir_cnt!(out, t, q, g, dq, p) = (
        mdir_calls[] += 1; _rb_metric_dir!(out, t, q, g, dq, p))

    prob_p_ana = PoissonODEProblem(
        _rb_poisson!, _rb_h, (0.0, 0.5), 0.1, q0;
        ∇H = _rb_∇H!, hessian = hessH_cnt!, poisson_directional = pdir_cnt!,
        parameters = ps)
    prob_p_ad = PoissonODEProblem(
        _rb_poisson!, _rb_h, (0.0, 0.5), 0.1, q0;
        ∇H = _rb_∇H!, parameters = ps)
    prob_p_no_dir = PoissonODEProblem(
        _rb_poisson!, _rb_h, (0.0, 0.5), 0.1, q0;
        ∇H = _rb_∇H!, hessian = _rb_hessH!, parameters = ps)
    prob_p_no_grad = PoissonODEProblem(
        _rb_poisson!, _rb_h, (0.0, 0.5), 0.1, q0;
        hessian = _rb_hessH!, poisson_directional = _rb_poisson_dir!, parameters = ps)
    prob_p_no_hess = PoissonODEProblem(
        _rb_poisson!, _rb_h, (0.0, 0.5), 0.1, q0;
        ∇H = _rb_∇H!, poisson_directional = _rb_poisson_dir!, parameters = ps)

    for dg in (GonzalezGradient(), MeanValueGradient(3))
        hess_H_calls[] = 0
        pdir_calls[] = 0
        sol_ana = integrate(prob_p_ana, DiscreteGradientMethod(dg))
        @test sol_ana.retcode === ReturnCode.Success
        @test hess_H_calls[] > 0
        @test pdir_calls[] > 0

        for (idx, prob_fb) in enumerate((
            prob_p_ad, prob_p_no_dir, prob_p_no_grad, prob_p_no_hess))
            int_fb = GeometricIntegrator(prob_fb, DiscreteGradientMethod(dg))
            @test int_fb.solver.prob.J === nothing
            if dg isa GonzalezGradient || idx == 1
                sol_fb = integrate(int_fb)
                @test isapprox(sol_ana.q[end], sol_fb.q[end]; atol = 1e-12, rtol = 1e-12)
            end
        end
    end

    # ItohAbeGradient always falls back to ForwardDiff even when all hooks are present.
    int_ia_p = GeometricIntegrator(prob_p_ana, DiscreteGradientMethod(ItohAbeGradient(;
        symmetric = true)))
    @test int_ia_p.solver.prob.J === nothing
    @test integrate(int_ia_p).retcode === ReturnCode.Success

    # Metriplectic call-counter & individual missing-hook fallback tests.
    prob_m_ana = MetriplecticODEProblem(
        _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (0.0, 0.5), 0.1, q0;
        ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!,
        hessian_H = hessH_cnt!, hessian_S = hessS_cnt!,
        poisson_directional = pdir_cnt!, metric_directional = mdir_cnt!,
        parameters = ps)
    prob_m_fallbacks = (
        MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!, parameters = ps),
        MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇S = _rb_∇S_nl!, hessian_H = _rb_hessH!, hessian_S = _rb_hessS_nl!,
            poisson_directional = _rb_poisson_dir!, metric_directional = _rb_metric_dir!,
            parameters = ps),
        MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇H = _rb_∇H!, hessian_H = _rb_hessH!, hessian_S = _rb_hessS_nl!,
            poisson_directional = _rb_poisson_dir!, metric_directional = _rb_metric_dir!,
            parameters = ps),
        MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!, hessian_S = _rb_hessS_nl!,
            poisson_directional = _rb_poisson_dir!, metric_directional = _rb_metric_dir!,
            parameters = ps),
        MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!, hessian_H = _rb_hessH!,
            poisson_directional = _rb_poisson_dir!, metric_directional = _rb_metric_dir!,
            parameters = ps),
        MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!,
            hessian_H = _rb_hessH!, hessian_S = _rb_hessS_nl!,
            metric_directional = _rb_metric_dir!, parameters = ps),
        MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!,
            hessian_H = _rb_hessH!, hessian_S = _rb_hessS_nl!,
            poisson_directional = _rb_poisson_dir!, parameters = ps)
    )

    for dg in (GonzalezGradient(), MeanValueGradient(3))
        hess_H_calls[] = 0
        hess_S_calls[] = 0
        pdir_calls[] = 0
        mdir_calls[] = 0
        sol_ma = integrate(prob_m_ana, DiscreteGradientMethod(dg))
        @test sol_ma.retcode === ReturnCode.Success
        @test hess_H_calls[] > 0
        @test hess_S_calls[] > 0
        @test pdir_calls[] > 0
        @test mdir_calls[] > 0

        for (idx, prob_fb) in enumerate(prob_m_fallbacks)
            int_fb = GeometricIntegrator(prob_fb, DiscreteGradientMethod(dg))
            @test int_fb.solver.prob.J === nothing
            if dg isa GonzalezGradient || idx == 1
                sol_fb = integrate(int_fb)
                @test isapprox(sol_ma.q[end], sol_fb.q[end]; atol = 1e-12, rtol = 1e-12)
            end
        end
    end

    # Purely dissipative call-counter & individual missing-hook fallbacks.
    prob_md_ana = MetriplecticODEProblem(
        _rb_metric!, _rb_s_nl, (0.0, 0.5), 0.1, q0;
        ∇S = _rb_∇S_nl!, hessian_S = hessS_cnt!, metric_directional = mdir_cnt!,
        parameters = ps)
    prob_md_fallbacks = (
        MetriplecticODEProblem(
            _rb_metric!, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇S = _rb_∇S_nl!, parameters = ps),
        MetriplecticODEProblem(
            _rb_metric!, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            hessian_S = _rb_hessS_nl!, metric_directional = _rb_metric_dir!,
            parameters = ps),
        MetriplecticODEProblem(
            _rb_metric!, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇S = _rb_∇S_nl!, metric_directional = _rb_metric_dir!, parameters = ps),
        MetriplecticODEProblem(
            _rb_metric!, _rb_s_nl, (0.0, 0.5), 0.1, q0;
            ∇S = _rb_∇S_nl!, hessian_S = _rb_hessS_nl!, parameters = ps)
    )

    hess_S_calls[] = 0
    mdir_calls[] = 0
    sol_mda = integrate(prob_md_ana, DiscreteGradientMethod(GonzalezGradient()))
    @test sol_mda.retcode === ReturnCode.Success
    @test hess_S_calls[] > 0
    @test mdir_calls[] > 0
    for prob_fb in prob_md_fallbacks
        int_fb = GeometricIntegrator(prob_fb, DiscreteGradientMethod(GonzalezGradient()))
        @test int_fb.solver.prob.J === nothing
        sol_fb = integrate(int_fb)
        @test isapprox(sol_mda.q[end], sol_fb.q[end]; atol = 1e-12, rtol = 1e-12)
    end
end

@testset "$(rpad("DG gradient-free, !hasinitialguess, and BigFloat precision",80))" begin
    for T in (Float32, Float64, BigFloat)
        tol = T === Float32 ? 1.0f-4 : (T === Float64 ? 1e-12 : BigFloat(1e-50))
        dt = T(1) / 10
        ps = _rb_params(T)
        q0 = _rb_q0(T)

        prob_p_grad = PoissonODEProblem(
            _rb_poisson!, _rb_h, (zero(T), T(4) * dt), dt, q0;
            ∇H = _rb_∇H!, parameters = ps)
        prob_p_gf = PoissonODEProblem(
            _rb_poisson!, _rb_h, (zero(T), T(4) * dt), dt, q0;
            parameters = ps)
        prob_p_noig = PoissonODEProblem(
            _rb_poisson!, _rb_h, (zero(T), T(4) * dt), dt, q0;
            ∇H = _rb_∇H!, v̄ = nothing, parameters = ps)
        @test !hasvectorfield(prob_p_gf)
        @test !hasinitialguess(prob_p_gf)
        @test !hasinitialguess(prob_p_noig)

        dgs_p = T === BigFloat ?
                (GonzalezGradient(), MeanValueGradient(3, T)) :
                (GonzalezGradient(), MeanValueGradient(3, T),
            ItohAbeGradient(; symmetric = true))
        for dg in dgs_p
            m = DiscreteGradientMethod(dg)
            sol_g = integrate(prob_p_grad, m)
            sol_gf = integrate(prob_p_gf, m)
            sol_ni = integrate(prob_p_noig, m)
            @test sol_g.retcode === ReturnCode.Success
            @test sol_gf.retcode === ReturnCode.Success
            @test sol_ni.retcode === ReturnCode.Success
            @test eltype(sol_g.q[end]) === T
            @test eltype(sol_gf.q[end]) === T
            @test eltype(sol_ni.q[end]) === T
            @test isapprox(sol_gf.q[end], sol_g.q[end]; atol = tol, rtol = tol)
            @test isapprox(sol_ni.q[end], sol_g.q[end]; atol = tol, rtol = tol)
        end

        prob_m_grad = MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_quad_h, _rb_s, (zero(T), T(4) * dt), dt, q0;
            ∇H = _rb_quad_∇H!, ∇S = _rb_∇S!, parameters = ps)
        prob_m_gf = MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_quad_h, _rb_s, (zero(T), T(4) * dt), dt, q0;
            parameters = ps)
        prob_m_only_∇H = MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_quad_h, _rb_s, (zero(T), T(4) * dt), dt, q0;
            ∇H = _rb_quad_∇H!, parameters = ps)
        prob_m_only_∇S = MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_quad_h, _rb_s, (zero(T), T(4) * dt), dt, q0;
            ∇S = _rb_∇S!, parameters = ps)
        prob_md_grad = MetriplecticODEProblem(
            _rb_metric!, _rb_s, (zero(T), T(4) * dt), dt, q0;
            ∇S = _rb_∇S!, parameters = ps)
        prob_md_gf = MetriplecticODEProblem(
            _rb_metric!, _rb_s, (zero(T), T(4) * dt), dt, q0;
            parameters = ps)

        for dg in (GonzalezGradient(), MeanValueGradient(3, T))
            m = DiscreteGradientMethod(dg)
            sol_mg = integrate(prob_m_grad, m)
            for prob_mi in (prob_m_gf, prob_m_only_∇H, prob_m_only_∇S)
                sol_mi = integrate(prob_mi, m)
                @test sol_mi.retcode === ReturnCode.Success
                @test eltype(sol_mi.q[end]) === T
                @test isapprox(sol_mi.q[end], sol_mg.q[end]; atol = tol, rtol = tol)
            end

            sol_dg = integrate(prob_md_grad, m)
            sol_dgf = integrate(prob_md_gf, m)
            @test sol_dg.retcode === ReturnCode.Success
            @test sol_dgf.retcode === ReturnCode.Success
            @test eltype(sol_dgf.q[end]) === T
            @test isapprox(sol_dgf.q[end], sol_dg.q[end]; atol = tol, rtol = tol)
        end
    end

    # Non-autonomous DG Poisson and Metriplectic problems (explicit time dependence in H, S, P, G).
    let
        function na_p!(out, t, q, g, p)
            fac = one(eltype(q)) + convert(eltype(q), 0.2) * sin(t)
            _rb_poisson!(out, t, q, g, p)
            out .*= fac
            return nothing
        end
        function na_pdir!(out, t, q, g, dq, p)
            fac = one(eltype(q)) + convert(eltype(q), 0.2) * sin(t)
            _rb_poisson_dir!(out, t, q, g, dq, p)
            out .*= fac
            return nothing
        end
        function na_m!(out, t, q, g, p)
            fac = one(eltype(q)) + convert(eltype(q), 0.3) * cos(t)
            _rb_metric!(out, t, q, g, p)
            out .*= fac
            return nothing
        end
        function na_mdir!(out, t, q, g, dq, p)
            fac = one(eltype(q)) + convert(eltype(q), 0.3) * cos(t)
            _rb_metric_dir!(out, t, q, g, dq, p)
            out .*= fac
            return nothing
        end
        function na_h(t, q, p)
            return (one(eltype(q)) + convert(eltype(q), 0.25) * cos(t)) * _rb_h(t, q, p)
        end
        function na_∇H!(g, t, q, p)
            _rb_∇H!(g, t, q, p)
            g .*= (one(eltype(q)) + convert(eltype(q), 0.25) * cos(t))
            return nothing
        end
        function na_hessH!(H, t, q, p)
            _rb_hessH!(H, t, q, p)
            H .*= (one(eltype(q)) + convert(eltype(q), 0.25) * cos(t))
            return nothing
        end
        function na_s(t, q, p)
            return (one(eltype(q)) + convert(eltype(q), 0.15) * sin(t)) *
                   _rb_s_nl(t, q, p)
        end
        function na_∇S!(g, t, q, p)
            _rb_∇S_nl!(g, t, q, p)
            g .*= (one(eltype(q)) + convert(eltype(q), 0.15) * sin(t))
            return nothing
        end
        function na_hessS!(H, t, q, p)
            _rb_hessS_nl!(H, t, q, p)
            H .*= (one(eltype(q)) + convert(eltype(q), 0.15) * sin(t))
            return nothing
        end
        ps64 = _rb_params(Float64)
        q064 = _rb_q0(Float64)
        prob_nap_ana = PoissonODEProblem(
            na_p!, na_h, (0.0, 0.4), 0.1, q064;
            ∇H = na_∇H!, hessian = na_hessH!, poisson_directional = na_pdir!,
            parameters = ps64)
        prob_nap_ad = PoissonODEProblem(
            na_p!, na_h, (0.0, 0.4), 0.1, q064; ∇H = na_∇H!, parameters = ps64)
        prob_nam_ana = MetriplecticODEProblem(
            na_p!, na_m!, na_h, na_s, (0.0, 0.4), 0.1, q064;
            ∇H = na_∇H!, ∇S = na_∇S!, hessian_H = na_hessH!, hessian_S = na_hessS!,
            poisson_directional = na_pdir!, metric_directional = na_mdir!,
            parameters = ps64)
        prob_nam_ad = MetriplecticODEProblem(
            na_p!, na_m!, na_h, na_s, (0.0, 0.4), 0.1, q064;
            ∇H = na_∇H!, ∇S = na_∇S!, parameters = ps64)

        for (p_ana, p_ad) in ((prob_nap_ana, prob_nap_ad), (prob_nam_ana, prob_nam_ad))
            for dg in (GonzalezGradient(), MeanValueGradient(3))
                int_na = GeometricIntegrator(p_ana, DiscreteGradientMethod(dg))
                ss_na = (t = 0.25, q = copy(q064))
                p_na = (ss_na, ps64, GeometricIntegratorsBase.withoutsolver(int_na))
                for x in ([0.2, -0.3, 0.4], zeros(3))
                    J_ana = zeros(3, 3)
                    int_na.solver.prob.J(J_ana, x, p_na)
                    J_ad = _fd_residual_jacobian(int_na, ss_na, ps64, x)
                    @test norm(J_ana - J_ad) < 1e-12 * max(1.0, norm(J_ad))
                end
                sol_ana = integrate(int_na)
                sol_ad = integrate(p_ad, DiscreteGradientMethod(dg))
                @test sol_ana.retcode === ReturnCode.Success
                @test isapprox(sol_ana.q[end], sol_ad.q[end]; atol = 1e-12, rtol = 1e-12)
            end
        end
    end
end

@testset "$(rpad("DG per-step H0 / S0 cache and finally reset",80))" begin
    ps = _rb_params(Float64)
    q0 = _rb_q0(Float64)

    # 1. PoissonODEProblem: count H evaluations at z₀ vs z₁ during integrate.
    h_at_z0 = Ref(0)
    h_total = Ref(0)
    current_z0 = Ref(copy(q0))
    function h_counted(t, q, p)
        h_total[] += 1
        if q == current_z0[]
            h_at_z0[] += 1
        end
        return _rb_h(t, q, p)
    end
    prob_p = PoissonODEProblem(
        _rb_poisson!, h_counted, (0.0, 0.1), 0.1, q0;
        ∇H = _rb_∇H!, parameters = ps)
    int_p = GeometricIntegrator(prob_p, DiscreteGradientMethod(GonzalezGradient()))
    h_at_z0[] = 0
    h_total[] = 0
    sol_p = integrate(int_p)
    @test sol_p.retcode === ReturnCode.Success
    @test h_at_z0[] == 1
    @test h_total[] > 2
    C_p = GeometricIntegratorsBase.cache(int_p)
    @test C_p.has_H0 === false

    # Direct residual! does not reuse stale C_p.H0.
    C_p.H0 = 1.0e9
    b_p = zeros(3)
    x_p = [0.2, -0.1, 0.3]
    ss_p = (t = 0.1, q = copy(q0))
    GeometricIntegratorsBase.residual!(b_p, x_p, ss_p, ps, int_p)
    C_p.H0 = 0.0
    b_p2 = zeros(3)
    GeometricIntegratorsBase.residual!(b_p2, x_p, ss_p, ps, int_p)
    @test b_p == b_p2

    # Finally block resets has_H0 even if solve throws.
    throw_p = PoissonODEProblem(
        (out, t, q, g, p) -> throw(ArgumentError("boom in poisson")),
        _rb_h, (0.0, 0.1), 0.1, q0;
        ∇H = _rb_∇H!, v̄ = nothing, parameters = ps)
    int_tp = GeometricIntegrator(throw_p, DiscreteGradientMethod(GonzalezGradient()))
    @test_throws r"^ArgumentError: boom in poisson$" integrate(int_tp)
    @test GeometricIntegratorsBase.cache(int_tp).has_H0 === false

    # 2. MetriplecticODEProblem: count H and S evaluations at z₀ and test finally reset.
    s_at_z0 = Ref(0)
    s_total = Ref(0)
    function s_counted(t, q, p)
        s_total[] += 1
        if q == current_z0[]
            s_at_z0[] += 1
        end
        return _rb_s_nl(t, q, p)
    end
    prob_m = MetriplecticODEProblem(
        _rb_poisson!, _rb_metric!, h_counted, s_counted, (0.0, 0.1), 0.1, q0;
        ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!, parameters = ps)
    int_m = GeometricIntegrator(prob_m, DiscreteGradientMethod(GonzalezGradient()))
    h_at_z0[] = 0
    h_total[] = 0
    s_at_z0[] = 0
    s_total[] = 0
    sol_m = integrate(int_m)
    @test sol_m.retcode === ReturnCode.Success
    @test h_at_z0[] == 1
    @test s_at_z0[] == 1
    @test h_total[] > 2
    @test s_total[] > 2
    C_m = GeometricIntegratorsBase.cache(int_m)
    @test C_m.has_H0 === false
    @test C_m.has_S0 === false

    # Direct residual! does not reuse stale C_m.H0 / C_m.S0.
    C_m.H0 = 1.0e9
    C_m.S0 = -1.0e9
    b_m = zeros(3)
    GeometricIntegratorsBase.residual!(b_m, x_p, ss_p, ps, int_m)
    C_m.H0 = 0.0
    C_m.S0 = 0.0
    b_m2 = zeros(3)
    GeometricIntegratorsBase.residual!(b_m2, x_p, ss_p, ps, int_m)
    @test b_m == b_m2

    # Finally block resets has_H0 and has_S0 on throw in metric or in eqs.s.
    throw_m = MetriplecticODEProblem(
        _rb_poisson!, (out, t, q, g, p) -> throw(ArgumentError("boom in metric")),
        _rb_h, _rb_s_nl, (0.0, 0.1), 0.1, q0;
        ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!, v̄ = nothing, parameters = ps)
    int_tm = GeometricIntegrator(throw_m, DiscreteGradientMethod(GonzalezGradient()))
    @test_throws r"^ArgumentError: boom in metric$" integrate(int_tm)
    @test GeometricIntegratorsBase.cache(int_tm).has_H0 === false
    @test GeometricIntegratorsBase.cache(int_tm).has_S0 === false

    throw_ms = MetriplecticODEProblem(
        _rb_poisson!, _rb_metric!, _rb_h,
        (t, q, p) -> throw(ArgumentError("boom in s")),
        (0.0, 0.1), 0.1, q0;
        ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!, v̄ = nothing, parameters = ps)
    int_tms = GeometricIntegrator(throw_ms, DiscreteGradientMethod(GonzalezGradient()))
    @test_throws r"^ArgumentError: boom in s$" integrate(int_tms)
    @test GeometricIntegratorsBase.cache(int_tms).has_H0 === false
    @test GeometricIntegratorsBase.cache(int_tms).has_S0 === false

    # reset!(int) clears cached values and flags.
    C_m.H0 = 3.0
    C_m.S0 = 4.0
    C_m.has_H0 = true
    C_m.has_S0 = true
    reset!(int_m)
    @test C_m.H0 == 0.0 && !C_m.has_H0
    @test C_m.S0 == 0.0 && !C_m.has_S0

    # 3. MeanValueGradient skips scalar H0/S0 pre-evaluation when ∇H / ∇S are supplied.
    h_total[] = 0
    s_total[] = 0
    sol_p_mv = integrate(prob_p, DiscreteGradientMethod(MeanValueGradient(2)))
    @test sol_p_mv.retcode === ReturnCode.Success
    @test h_total[] == 0

    h_total[] = 0
    s_total[] = 0
    sol_m_mv = integrate(prob_m, DiscreteGradientMethod(MeanValueGradient(2)))
    @test sol_m_mv.retcode === ReturnCode.Success
    @test h_total[] == 0
    @test s_total[] == 0

    prob_md = MetriplecticODEProblem(
        _rb_metric!, s_counted, (0.0, 0.1), 0.1, q0;
        ∇S = _rb_∇S_nl!, parameters = ps)
    s_total[] = 0
    sol_md_mv = integrate(prob_md, DiscreteGradientMethod(MeanValueGradient(2)))
    @test sol_md_mv.retcode === ReturnCode.Success
    @test s_total[] == 0

    @test C_p isa GeometricIntegrators.Integrators.DiscreteGradientPoissonCache{Float64}
    @test C_m isa
          GeometricIntegrators.Integrators.DiscreteGradientMetriplecticCache{Float64}
end

@testset "$(rpad("DG Poisson and Metriplectic edges, guards, aliasing, and allocations",80))" begin
    # 1. 0-DOF Poisson and Metriplectic problems.
    prob_p0 = PoissonODEProblem(
        (out, t, q, g, p) -> nothing, (t, q, p) -> zero(eltype(q)),
        (0.0, 0.2), 0.1, Float64[];
        ∇H = (g, t, q, p) -> nothing, hessian = (H, t, q, p) -> nothing,
        poisson_directional = (out, t, q, g, dq, p) -> nothing)
    prob_m0 = MetriplecticODEProblem(
        (out, t, q, g, p) -> nothing, (out, t, q, g, p) -> nothing,
        (t, q, p) -> zero(eltype(q)), (t, q, p) -> zero(eltype(q)),
        (0.0, 0.2), 0.1, Float64[];
        ∇H = (g, t, q, p) -> nothing, ∇S = (g, t, q, p) -> nothing,
        hessian_H = (H, t, q, p) -> nothing, hessian_S = (H, t, q, p) -> nothing,
        poisson_directional = (out, t, q, g, dq, p) -> nothing,
        metric_directional = (out, t, q, g, dq, p) -> nothing)
    prob_md0 = MetriplecticODEProblem(
        (out, t, q, g, p) -> nothing, (t, q, p) -> zero(eltype(q)),
        (0.0, 0.2), 0.1, Float64[];
        ∇S = (g, t, q, p) -> nothing, hessian_S = (H, t, q, p) -> nothing,
        metric_directional = (out, t, q, g, dq, p) -> nothing)

    for prob0 in (prob_p0, prob_m0, prob_md0)
        for dg in (GonzalezGradient(), MeanValueGradient(2), ItohAbeGradient())
            sol0 = integrate(prob0, DiscreteGradientMethod(dg))
            @test sol0.retcode === ReturnCode.Success
            @test isempty(sol0.q[end])
            @test eltype(sol0.q[end]) === Float64
        end
    end

    # 2. Non-finite initial conditions return ReturnCode.Unstable (NONFINITE).
    ps = _rb_params(Float64)
    for val in (NaN, Inf, -Inf)
        q_nf = [val, 0.7, -0.6]
        prob_pnf = PoissonODEProblem(
            _rb_poisson!, _rb_h, (0.0, 0.2), 0.1, q_nf;
            ∇H = _rb_∇H!, parameters = ps)
        prob_mnf = MetriplecticODEProblem(
            _rb_poisson!, _rb_metric!, _rb_quad_h, _rb_s, (0.0, 0.2), 0.1, q_nf;
            ∇H = _rb_quad_∇H!, ∇S = _rb_∇S!, parameters = ps)
        prob_mdnf = MetriplecticODEProblem(
            _rb_metric!, _rb_s, (0.0, 0.2), 0.1, q_nf;
            ∇S = _rb_∇S!, parameters = ps)
        for prob_nf in (prob_pnf, prob_mnf, prob_mdnf)
            for dg in (GonzalezGradient(), MeanValueGradient(2), ItohAbeGradient())
                sol_nf = GeometricSolution(prob_nf)
                rec = Vector{GS.SolverStatus{Float64}}(undef, ntime(sol_nf))
                with_logger(NullLogger()) do
                    integrate!(
                        sol_nf, GeometricIntegrator(prob_nf, DiscreteGradientMethod(dg));
                        on_failure = :warn, record = rec)
                end
                @test sol_nf.retcode === ReturnCode.Unstable
                @test rec[1].code === GS.NONFINITE
            end
        end
    end

    # 3. Extreme state scaling (3.7 * 10^±8 in Float64 and Float32, constant & state-dependent).
    for T in (Float64, Float32)
        drift_tol = T === Float64 ? 1e-13 : 1.0f-5
        S2_T = T.(copy(_CONST_S2))
        dt_s = T(1) / 10
        for s in (T(3.7e-8), T(3.7e8))
            ps_s = (s = s,)
            q0_s = T[s * T(13) / 10, s * T(4) / 10]
            s_opts = (
                f_abstol = 16 * eps(T) * s / dt_s,
                x_abstol = 16 * eps(T) * s,
                f_reltol = zero(T)
            )
            prob_s = PoissonODEProblem(
                S2_T, _scaled_h, (zero(T), T(5) * dt_s), dt_s, q0_s;
                ∇H = _scaled_∇H!, parameters = ps_s)
            for dg in (GonzalezGradient(), MeanValueGradient(3, T))
                sol_s = integrate(prob_s, DiscreteGradientMethod(dg); s_opts...)
                @test sol_s.retcode === ReturnCode.Success
                @test eltype(sol_s.q[end]) === T
                @test all(isfinite, sol_s.q[end])
                h0 = _scaled_h(zero(T), sol_s.q[0], ps_s)
                h1 = _scaled_h(T(5) * dt_s, sol_s.q[end], ps_s)
                @test abs(h1 - h0) / (abs(h0) + s^2) < drift_tol
            end
        end
    end

    # State-dependent Poisson and Metriplectic extreme scaling (3.7e±8 in Float64).
    for s in (3.7e-8, 3.7e8)
        ps_sd = merge(_rb_params(Float64), (s = s,))
        dt_s = 0.1
        q0_sd = s .* _rb_q0(Float64)
        s_opts = (
            f_abstol = 32 * eps(Float64) * s / dt_s,
            x_abstol = 32 * eps(Float64) * s,
            f_reltol = 0.0
        )
        function sd_p!(out, t, q, g, p)
            _rb_poisson!(out, t, q, g, p)
            out ./= p.s
            return nothing
        end
        function sd_m!(out, t, q, g, p)
            u1 = p.a1 * (q[1] / p.s)
            u2 = p.a2 * (q[2] / p.s)
            u3 = p.a3 * (q[3] / p.s)
            u2n = u1^2 + u2^2 + u3^2
            ug = u1 * g[1] + u2 * g[2] + u3 * g[3]
            out[1] = p.γ * (u2n * g[1] - ug * u1)
            out[2] = p.γ * (u2n * g[2] - ug * u2)
            out[3] = p.γ * (u2n * g[3] - ug * u3)
            return nothing
        end
        prob_psd = PoissonODEProblem(
            sd_p!, _rb_quad_h, (0.0, 0.5), dt_s, q0_sd;
            ∇H = _rb_quad_∇H!, parameters = ps_sd)
        prob_msd = MetriplecticODEProblem(
            sd_p!, sd_m!, _rb_quad_h, _rb_s, (0.0, 0.5), dt_s, q0_sd;
            ∇H = _rb_quad_∇H!, ∇S = _rb_∇S!, parameters = ps_sd)
        for prob_s in (prob_psd, prob_msd)
            sol_s = integrate(prob_s, DiscreteGradientMethod(GonzalezGradient()); s_opts...)
            @test sol_s.retcode === ReturnCode.Success
            @test all(isfinite, sol_s.q[end])
            h0 = _rb_quad_h(0.0, sol_s.q[0], ps_sd)
            h1 = _rb_quad_h(0.5, sol_s.q[end], ps_sd)
            @test abs(h1 - h0) / (abs(h0) + s^2) < 1e-12
        end
    end

    # 4. Hostile dt in default_options stays finite in exact T.
    for T in (Float32, Float64, BigFloat)
        hostile_dts = T[
            zero(T), -zero(T), nextfloat(zero(T)), floatmin(T), eps(T),
            one(T), floatmax(T) / 2, floatmax(T), T(NaN), T(Inf), -T(Inf)
        ]
        for dt_h in hostile_dts
            prob_ph = PoissonODEProblem(
                _rb_poisson!, _rb_h, (zero(T), one(T)), dt_h, _rb_q0(T);
                ∇H = _rb_∇H!, parameters = _rb_params(T))
            prob_mh = MetriplecticODEProblem(
                _rb_metric!, _rb_s, (zero(T), one(T)), dt_h, _rb_q0(T);
                ∇S = _rb_∇S!, parameters = _rb_params(T))
            for prob_h in (prob_ph, prob_mh)
                for dg in (GonzalezGradient(), MeanValueGradient(2, T), ItohAbeGradient())
                    opts = GeometricIntegratorsBase.default_options(
                        DiscreteGradientMethod(dg), prob_h)
                    @test typeof(opts.f_abstol) === T
                    @test typeof(opts.f_reltol) === T
                    @test isfinite(opts.f_abstol) && opts.f_abstol > zero(T)
                    @test opts.f_reltol == zero(T)
                end
            end
        end
    end

    # 5. Aliasing, length guards, 1-based indexing guards.
    q0 = _rb_q0(Float64)
    ss = (t = 0.1, q = copy(q0))
    prob_p = PoissonODEProblem(
        _rb_poisson!, _rb_h, (0.0, 0.2), 0.1, q0;
        ∇H = _rb_∇H!, hessian = _rb_hessH!, poisson_directional = _rb_poisson_dir!,
        parameters = ps)
    prob_m = MetriplecticODEProblem(
        _rb_poisson!, _rb_metric!, _rb_h, _rb_s_nl, (0.0, 0.2), 0.1, q0;
        ∇H = _rb_∇H!, ∇S = _rb_∇S_nl!, hessian_H = _rb_hessH!, hessian_S = _rb_hessS_nl!,
        poisson_directional = _rb_poisson_dir!, metric_directional = _rb_metric_dir!,
        parameters = ps)

    prob_md_guard = MetriplecticODEProblem(
        _rb_metric!, _rb_s_nl, (0.0, 0.2), 0.1, q0;
        ∇S = _rb_∇S_nl!, hessian_S = _rb_hessS_nl!,
        metric_directional = _rb_metric_dir!, parameters = ps)

    for prob in (prob_p, prob_m, prob_md_guard)
        int = GeometricIntegrator(prob, DiscreteGradientMethod(GonzalezGradient()))
        x_val = [0.2, -0.3, 0.4]
        b_ref = zeros(3)
        GeometricIntegratorsBase.residual!(b_ref, x_val, ss, ps, int)

        # b === x aliasing
        bx = copy(x_val)
        GeometricIntegratorsBase.residual!(bx, bx, ss, ps, int)
        @test bx == b_ref

        # Overlapping views
        buf = [0.2, -0.3, 0.4, 0.9]
        bv = @view buf[2:4]
        xv = @view buf[1:3]
        GeometricIntegratorsBase.residual!(bv, xv, ss, ps, int)
        @test bv == b_ref

        # Cache buffer aliasing (input x aliasing cache fields)
        C = GeometricIntegratorsBase.cache(int, Float64)
        cfields = prob isa PoissonODEProblem ?
                  (
            C.z₀, C.z₁, C.z̄, C.∇̄, C.p∇̄, C.dg_cache.buf1, C.dg_cache.buf2, C.dg_cache.buf3) :
                  (C.z₀, C.z₁, C.z̄, C.∇̄, C.p∇̄, C.g∇̄, C.dg_cache.buf1,
            C.dg_cache.buf2, C.dg_cache.buf3)
        for cf in cfields
            cf .= x_val
            b_al = zeros(3)
            GeometricIntegratorsBase.residual!(b_al, cf, ss, ps, int)
            @test b_al == b_ref
        end

        # Output buffer b aliasing cache fields via reversed views (p∇̄ and g∇̄).
        if prob isa PoissonODEProblem || haspoisson(prob)
            bv_p = @view C.p∇̄[3:-1:1]
            GeometricIntegratorsBase.residual!(bv_p, x_val, ss, ps, int)
            @test collect(bv_p) == b_ref
        end
        if prob isa MetriplecticODEProblem
            bv_g = @view C.g∇̄[3:-1:1]
            GeometricIntegratorsBase.residual!(bv_g, x_val, ss, ps, int)
            @test collect(bv_g) == b_ref
        end

        # Length guards (without mutating b or sol.q)
        b_bad = [42.0, 43.0]
        @test_throws r"^DimensionMismatch: residual!: x has length 2, expected 3" GeometricIntegratorsBase.residual!(
            zeros(3), [0.1, 0.2], ss, ps, int)
        @test_throws r"^DimensionMismatch: residual!: b has length 2, expected 3" GeometricIntegratorsBase.residual!(
            b_bad, x_val, ss, ps, int)
        @test b_bad == [42.0, 43.0]

        @test_throws r"^DimensionMismatch: components!: x has length 2, expected 3" GeometricIntegratorsBase.components!(
            [0.1, 0.2], ss, ps, int)
        @test_throws r"^DimensionMismatch: components!: sol\.q has length 2, expected 3" GeometricIntegratorsBase.components!(
            x_val, (t = 0.1, q = [1.0, 2.0]), ps, int)

        sol_u = (t = 0.1, q = copy(q0))
        @test_throws r"^DimensionMismatch: update!: x has length 2, expected 3" GeometricIntegratorsBase.update!(
            sol_u, ps, [0.1, 0.2], int)
        @test sol_u.q == q0
        sol_short = (t = 0.1, q = [1.0, 2.0])
        @test_throws r"^DimensionMismatch: update!: sol\.q has length 2, expected 3" GeometricIntegratorsBase.update!(
            sol_short, ps, x_val, int)
        @test sol_short.q == [1.0, 2.0]

        # Overlapping reversed-view aliasing in update!.
        buf_u = [1.3, 2.3, 3.3]
        expected_u = buf_u[3:-1:1] .+ 0.1 .* buf_u[1:3]
        GeometricIntegratorsBase.update!(
            (t = 0.1, q = @view(buf_u[3:-1:1])),
            NullParameters(), @view(buf_u[1:3]), int)
        @test buf_u[3:-1:1] == expected_u

        buf_u2 = [1.3, 2.3, 3.3]
        expected_u2 = buf_u2[1:3] .+ 0.1 .* buf_u2[3:-1:1]
        GeometricIntegratorsBase.update!(
            (t = 0.1, q = @view(buf_u2[1:3])),
            NullParameters(), @view(buf_u2[3:-1:1]), int)
        @test buf_u2[1:3] == expected_u2

        # Non-1-based indexing refused before mutation
        zx = _DGPMZeroBasedVec(copy(x_val))
        zb = _DGPMZeroBasedVec([7.0, 8.0, 9.0])
        zq = _DGPMZeroBasedVec(copy(q0))
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.residual!(
            zb, zx, ss, ps, int)
        @test zb.data == [7.0, 8.0, 9.0]
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.components!(
            zx, ss, ps, int)
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.update!(
            sol_u, ps, zx, int)
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.update!(
            (t = 0.1, q = zq), ps, x_val, int)
        @test sol_u.q == q0
        @test zq.data == q0

        # Analytic Jacobian length/indexing guards and J-aliasing-x / J-aliasing-sol.q.
        J_cb = int.solver.prob.J
        p_ok = (ss, ps, GeometricIntegratorsBase.withoutsolver(int))
        J_ref = zeros(3, 3)
        J_cb(J_ref, x_val, p_ok)

        buf_x = vcat(x_val, zeros(6))
        J_ax = reshape(buf_x, 3, 3)
        J_cb(J_ax, @view(buf_x[1:3]), p_ok)
        @test J_ax == J_ref

        buf_q = vcat(q0, zeros(6))
        J_aq = reshape(buf_q, 3, 3)
        J_cb(J_aq, x_val,
            ((t = 0.1, q = @view(buf_q[1:3])), ps,
                GeometricIntegratorsBase.withoutsolver(int)))
        @test J_aq == J_ref

        @test_throws r"^DimensionMismatch: jacobian!: x has length 2, expected 3" J_cb(
            zeros(3, 3), [0.1, 0.2], p_ok)
        @test_throws r"^DimensionMismatch: jacobian!: sol\.q has length 4, expected 3" J_cb(
            zeros(3, 3), x_val,
            ((t = 0.1, q = [0.9, 0.7, -0.6, 99.0]), ps,
                GeometricIntegratorsBase.withoutsolver(int)))
        @test_throws r"^DimensionMismatch: jacobian!: sol\.q has length 2, expected 3" J_cb(
            zeros(3, 3), x_val,
            ((t = 0.1, q = [0.9, 0.7]), ps, GeometricIntegratorsBase.withoutsolver(int)))
        @test_throws r"^DimensionMismatch: jacobian!: J has size \(2, 3\), expected \(3, 3\)" J_cb(
            zeros(2, 3), x_val, p_ok)
        @test_throws r"^ArgumentError: offset arrays are not supported" J_cb(
            zeros(3, 3), zx, p_ok)
        @test_throws r"^ArgumentError: offset arrays are not supported" J_cb(
            zeros(3, 3), x_val,
            ((t = 0.1, q = zq), ps, GeometricIntegratorsBase.withoutsolver(int)))
    end

    # Non-1D Matrix IC refused at cache construction
    prob_mat_p = PoissonODEProblem(
        (out, t, q, g, p) -> (out .= 0; nothing), (t, q, p) -> 0.0,
        (0.0, 0.2), 0.1, [1.0 2.0; 3.0 4.0])
    @test_throws r"^ArgumentError: DiscreteGradientMethod requires a 1D vector for q" GeometricIntegrator(
        prob_mat_p, DiscreteGradientMethod())

    # 6. Allocation-free warm residual! (primal and ForwardDiff.Dual), analytic J!, and
    # disjoint update! (skipped where a run forces --check-bounds=yes).
    if Base.JLOptions().check_bounds == 0
        @test min_allocated(collect, 1:4) > 0
        for prob in (prob_p, prob_m)
            for dg in (GonzalezGradient(), MeanValueGradient(3))
                int = GeometricIntegrator(prob, DiscreteGradientMethod(dg))
                b = zeros(3)
                x = [0.2, -0.3, 0.4]
                @test min_allocated(
                    GeometricIntegratorsBase.residual!, b, x, ss, ps, int) == 0

                @test min_allocated(
                    GeometricIntegratorsBase.update!, (t = 0.1, q = copy(q0)), ps, x,
                    int) == 0

                TagD = typeof(FD.Tag(int, Float64))
                D3 = FD.Dual{TagD, Float64, 3}
                bd = zeros(D3, 3)
                xd = D3[
                    FD.Dual{TagD}(0.2, 1.0, 0.0, 0.0),
                    FD.Dual{TagD}(-0.3, 0.0, 1.0, 0.0),
                    FD.Dual{TagD}(0.4, 0.0, 0.0, 1.0)
                ]
                @test min_allocated(
                    GeometricIntegratorsBase.residual!, bd, xd, ss, ps, int) == 0

                J_ana = zeros(3, 3)
                p_tup = (ss, ps, GeometricIntegratorsBase.withoutsolver(int))
                @test min_allocated(int.solver.prob.J, J_ana, x, p_tup) == 0
            end
        end
    end
end
