using GeometricIntegrators
using GeometricBase
using GeometricBase: GeometricBase, issymmetric, order
using GeometricEquations
using GeometricIntegrators.Integrators: discrete_gradient, method_list
using GeometricIntegratorsBase
using GeometricIntegratorsBase.Conformance: conformance_violations
using GeometricProblems.HarmonicOscillator
using GeometricProblems.HenonHeilesPotential
using GeometricProblems.LotkaVolterra2d
using GeometricSolutions
import GeometricSolutions: ReturnCode
using LinearAlgebra
using Logging
using QuadratureRules
using Test

import GeometricSolvers

include("../helpers/allocations.jl")

const GS = GeometricSolvers

struct _DGIntZeroBasedVec{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::_DGIntZeroBasedVec) = size(v.data)
Base.axes(v::_DGIntZeroBasedVec) = (0:(length(v.data) - 1),)
Base.getindex(v::_DGIntZeroBasedVec, i::Int) = v.data[i + 1]
Base.setindex!(v::_DGIntZeroBasedVec, val, i::Int) = (v.data[i + 1] = val; v)

struct _DGCustomNoSym <: AbstractDiscreteGradient end
struct _DGCustomSym <: AbstractDiscreteGradient end
GeometricBase.issymmetric(::_DGCustomSym) = true
struct _DGCustomMissingSym <: AbstractDiscreteGradient end
GeometricBase.issymmetric(::_DGCustomMissingSym) = missing

# Precision-generic quartic double-well Hamiltonian H(q, p) = p^2 / 2 + (q^2 - 1)^2 / 4.
_dw_h(t, q, p, params) = p[1]^2 / 2 + (q[1]^2 - 1)^2 / 4

function _dw_v!(v, t, q, p, params)
    v[1] = p[1]
    return nothing
end

function _dw_f!(f, t, q, p, params)
    f[1] = -q[1] * (q[1]^2 - 1)
    return nothing
end

function _dw_hode(::Type{T} = Float64; nsteps = 10, dt = T(1) / 10) where {T}
    HODEProblem(_dw_v!, _dw_f!, _dw_h,
        (zero(T), T(nsteps) * dt), dt, T[T(13) / 10], T[T(4) / 10])
end

# Non-autonomous canonical Hamiltonian:
# H(t, q, p) = p^2 / 2 + (1 + (3/10) cos(t)) q^2 / 2 + q^4 / 4.
function _nonaut_h(t, q, p, params)
    T = eltype(q)
    c = T(3) / 10
    return p[1]^2 / 2 + (one(T) + c * cos(t)) * q[1]^2 / 2 + q[1]^4 / 4
end

function _nonaut_v!(v, t, q, p, params)
    v[1] = p[1]
    return nothing
end

function _nonaut_f!(f, t, q, p, params)
    T = eltype(q)
    c = T(3) / 10
    f[1] = -(one(T) + c * cos(t)) * q[1] - q[1]^3
    return nothing
end

function _nonaut_hode(::Type{T} = Float64; tspan = (zero(T), T(2)), dt = T(1) /
                                                                         10) where {T}
    HODEProblem(_nonaut_v!, _nonaut_f!, _nonaut_h, tspan, dt, T[T(11) / 10], T[T(3) / 10])
end

function _rel_energy_drift(sol, h, ps)
    h0 = h(sol.t[0], sol.q[0], sol.p[0], ps)
    return maximum(abs(h(sol.t[n], sol.q[n], sol.p[n], ps) - h0)
    for n in eachindex(sol.q)) /
           (abs(h0) + one(h0))
end

function _loglog_slope(dts, errs)
    x = log.(dts)
    y = log.(errs)
    x̄ = sum(x) / length(x)
    ȳ = sum(y) / length(y)
    return sum((x .- x̄) .* (y .- ȳ)) / sum((x .- x̄) .^ 2)
end

@testset "$(rpad("DiscreteGradientMethod registration, exports, accessors, and equality", 80))" begin
    exported = Set(names(GeometricIntegrators))
    @test :DGMethod in exported
    @test :DiscreteGradientMethod in exported
    @test DGMethod <: HODEMethod
    @test DiscreteGradientMethod <: DGMethod
    @test DiscreteGradientMethod in method_list

    m_def = DiscreteGradientMethod()
    m_gonz = DiscreteGradientMethod(GonzalezGradient())
    @test discrete_gradient(m_def) == GonzalezGradient()
    @test m_def == m_gonz
    @test isequal(m_def, m_gonz)
    @test hash(m_def) == hash(m_gonz)
    @test length(Set([m_def, m_gonz])) == 1

    m_diag = DiscreteGradientMethod(GonzalezGradient(Diagonal([2.0, 3.0])))
    m_dense = DiscreteGradientMethod(GonzalezGradient([2.0 0.0; 0.0 3.0]))
    @test m_diag == m_dense
    @test isequal(m_diag, m_dense)
    @test hash(m_diag) == hash(m_dense)
    @test length(Set([m_diag, m_dense])) == 1
    @test m_def != m_diag

    m_mv2 = DiscreteGradientMethod(MeanValueGradient(2))
    m_mv3 = DiscreteGradientMethod(MeanValueGradient(3))
    @test discrete_gradient(m_mv3) == MeanValueGradient(3)
    @test m_mv2 != m_mv3
    @test m_mv2 != m_def

    m_ia = DiscreteGradientMethod(ItohAbeGradient())
    m_ias = DiscreteGradientMethod(ItohAbeGradient(; symmetric = true))
    @test discrete_gradient(m_ias) == ItohAbeGradient(; symmetric = true)
    @test m_ia != m_ias
    @test m_ia == DiscreteGradientMethod(ItohAbeGradient(; symmetric = false))
    @test hash(m_ia) == hash(DiscreteGradientMethod(ItohAbeGradient(; symmetric = false)))

    @test default_solver(m_def) isa GS.Newton
    @test default_iguess(m_def) isa HermiteExtrapolation

    prob1 = _dw_hode(Float64)
    prob2 = HenonHeilesPotential.hodeproblem()
    @test GeometricIntegratorsBase.solversize(m_def, prob1) == 2
    @test GeometricIntegratorsBase.solversize(m_def, prob2) == 4
    @test GeometricIntegratorsBase.default_options(m_mv3, prob1).f_abstol ==
          8 * eps(Float64)
    @test GeometricIntegratorsBase.default_options(m_def, prob1).f_abstol ==
          8 * eps(Float64) / 0.1
    prob_small_dt = _dw_hode(Float64; nsteps = 10, dt = 0.001)
    @test integrate(prob_small_dt, m_def).retcode === ReturnCode.Success
end

@testset "$(rpad("DiscreteGradientMethod traits on types and instances", 80))" begin
    # Verify no type piracy on GeometricBase.issymmetric(::AbstractDiscreteGradient)
    @test !applicable(issymmetric, _DGCustomNoSym())

    # Type-level traits
    @test issymmetric(DiscreteGradientMethod) === missing
    @test issymmetric(typeof(DiscreteGradientMethod())) === missing
    @test order(DiscreteGradientMethod) == "1-2"
    @test order(typeof(DiscreteGradientMethod())) == "1-2"

    for T in (DGMethod, DiscreteGradientMethod, typeof(DiscreteGradientMethod()))
        @test isexplicit(T) === false
        @test isimplicit(T) === true
        @test issymplectic(T) === false
        @test isenergypreserving(T) === true
        @test ishodemethod(T) === true
        @test isodemethod(T) === false
        @test ispodemethod(T) === false
        @test isiodemethod(T) === false
        @test islodemethod(T) === false
        @test issodemethod(T) === false
        @test isdaemethod(T) === false
        @test ispdaemethod(T) === false
        @test ishdaemethod(T) === false
        @test isidaemethod(T) === false
        @test isldaemethod(T) === false
    end

    # Instance-level symmetry and order traits across built-in and custom rules
    M2 = [2.3 0.4; 0.4 0.7]
    cases = (
        (DiscreteGradientMethod(), true, 2),
        (DiscreteGradientMethod(GonzalezGradient()), true, 2),
        (DiscreteGradientMethod(GonzalezGradient(M2)), true, 2),
        (DiscreteGradientMethod(MeanValueGradient(3)), true, 2),
        (DiscreteGradientMethod(MeanValueGradient(MidpointQuadrature())), true, 2),
        (DiscreteGradientMethod(MeanValueGradient(QuadratureRule(1, [0.5], [1.0]))),
            true, 1),
        (DiscreteGradientMethod(MeanValueGradient(QuadratureRule(1, [0.0], [1.0]))),
            false, 1),
        (
            DiscreteGradientMethod(MeanValueGradient(
                QuadratureRule(2, [0.0, 0.5, 0.75], [0.125, 0.625, 0.25]))),
            false,
            1),
        (DiscreteGradientMethod(ItohAbeGradient()), false, 1),
        (DiscreteGradientMethod(ItohAbeGradient(; symmetric = true)), true, 2),
        (DiscreteGradientMethod(_DGCustomNoSym()), false, 1),
        (DiscreteGradientMethod(_DGCustomSym()), true, 2),
        (DiscreteGradientMethod(_DGCustomMissingSym()), false, 1)
    )
    for (m, exp_sym, exp_ord) in cases
        @test issymmetric(m) === exp_sym
        @test order(m) == exp_ord
        @test isexplicit(m) === false
        @test isimplicit(m) === true
        @test issymplectic(m) === false
        @test isenergypreserving(m) === true
        @test ishodemethod(m) === true
        @test isodemethod(m) === false
        @test ispodemethod(m) === false
        @test isiodemethod(m) === false
        @test islodemethod(m) === false
        @test issodemethod(m) === false
        @test isdaemethod(m) === false
        @test ispdaemethod(m) === false
        @test ishdaemethod(m) === false
        @test isidaemethod(m) === false
        @test isldaemethod(m) === false
        @test isempty(GeometricBase.interface_violations(m))
    end
end

@testset "$(rpad("Refusal of non-HODEProblem equations, metric mismatch, and bad shapes", 80))" begin
    ode = HarmonicOscillator.odeproblem()
    pode = HarmonicOscillator.podeproblem()
    dae = LotkaVolterra2d.daeproblem()
    pdae = LotkaVolterra2d.pdaeproblem()
    hdae = LotkaVolterra2d.hdaeproblem()
    iode = HarmonicOscillator.iodeproblem()
    lode = HarmonicOscillator.lodeproblem()

    for m in (
        DiscreteGradientMethod(),
        DiscreteGradientMethod(MeanValueGradient(3)),
        DiscreteGradientMethod(ItohAbeGradient())
    )
        for (prob, eqname) in (
            (ode, "ODE"), (pode, "PODE"), (dae, "DAE"), (pdae, "PDAE"),
            (hdae, "HDAE"), (iode, "IODE"), (lode, "LODE"))
            err = try
                GeometricIntegrator(prob, m)
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin("DiscreteGradientMethod", err.msg)
            @test occursin(eqname, err.msg)
        end
    end

    # Protocol conformance check across Float64/Float32 HODEProblems and unsupported problems
    hode64 = _dw_hode(Float64; nsteps = 4)
    hode32 = _dw_hode(Float32; nsteps = 4)
    for m in (
        DiscreteGradientMethod(),
        DiscreteGradientMethod(MeanValueGradient(3)),
        DiscreteGradientMethod(ItohAbeGradient()),
        DiscreteGradientMethod(ItohAbeGradient(; symmetric = true))
    )
        @test isempty(conformance_violations(
            m, (hode64, hode32); unsupported = (ode, pode, dae, pdae, hdae, iode, lode)))
    end

    # Mismatched GonzalezGradient metric size throws DimensionMismatch eagerly
    M3 = [2.0 0.1 0.0; 0.1 1.5 0.2; 0.0 0.2 3.0]
    @test_throws r"^DimensionMismatch: DiscreteGradientCache length 2 does not match GonzalezGradient metric size" GeometricIntegrator(
        hode64, DiscreteGradientMethod(GonzalezGradient(M3)))
    hh = HenonHeilesPotential.hodeproblem()
    @test_throws r"^DimensionMismatch: DiscreteGradientCache length 4 does not match GonzalezGradient metric size" GeometricIntegrator(
        hh, DiscreteGradientMethod(GonzalezGradient([2.0 0.1; 0.1 1.5])))

    # Non-1D (2D matrix) HODEProblem states throw ArgumentError
    prob_mat = HODEProblem(
        (v, t, q, p, params) -> (v .= p; nothing),
        (f, t, q, p, params) -> (f .= -q; nothing),
        (t, q, p, params) -> (sum(abs2, p) + sum(abs2, q)) / 2,
        (0.0, 0.2), 0.1, [1.0 2.0; 3.0 4.0], [0.5 0.1; -0.2 0.3])
    @test_throws r"^ArgumentError: DiscreteGradientMethod requires a 1D vector for q" GeometricIntegrator(
        prob_mat, DiscreteGradientMethod())

    # Direct cache validation guards: non-1D p, non-1-based states, unequal lengths
    @test_throws r"^ArgumentError: DiscreteGradientMethod requires a 1D vector for p" GeometricIntegrators.Integrators.DiscreteGradientPODECache{Float64}(
        (q = [1.0, 2.0], p = [1.0 2.0]), GonzalezGradient())
    @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegrators.Integrators.DiscreteGradientPODECache{Float64}(
        (q = _DGIntZeroBasedVec([1.0]), p = [1.0]), GonzalezGradient())
    @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegrators.Integrators.DiscreteGradientPODECache{Float64}(
        (q = [1.0], p = _DGIntZeroBasedVec([1.0])), GonzalezGradient())
    @test_throws r"^DimensionMismatch: DiscreteGradientPODECache requires equal lengths" GeometricIntegrators.Integrators.DiscreteGradientPODECache{Float64}(
        (q = [1.0, 2.0], p = [1.0]), GonzalezGradient())
end

@testset "$(rpad("Canonical HODE step, AVF equivalence, metric, midpoint time, and H0 cache", 80))" begin
    # 1. Exact equivalence with AverageVectorField(GL3) on autonomous nonlinear HODEs
    quad3 = GaussLegendreQuadrature(3)
    m_mv3 = DiscreteGradientMethod(MeanValueGradient(quad3))
    m_avf3 = AverageVectorField(quad3)
    m_gonz = DiscreteGradientMethod(GonzalezGradient())

    dw = _dw_hode(Float64; nsteps = 20, dt = 0.1)
    sol_dw_mv = integrate(dw, m_mv3)
    sol_dw_avf = integrate(dw, m_avf3)
    sol_dw_gonz = integrate(dw, m_gonz)
    @test sol_dw_mv.retcode === ReturnCode.Success
    @test sol_dw_mv.q[end] != sol_dw_mv.q[0]
    for n in eachindex(sol_dw_mv.q)
        @test maximum(abs.(sol_dw_mv.q[n] .- sol_dw_avf.q[n])) < 1e-12
        @test maximum(abs.(sol_dw_mv.p[n] .- sol_dw_avf.p[n])) < 1e-12
    end
    # MeanValueGradient(3) is genuinely distinct from GonzalezGradient()
    @test maximum(abs.(sol_dw_mv.q[end] .- sol_dw_gonz.q[end])) > 1e-5

    hh = HenonHeilesPotential.hodeproblem(; timespan = (0.0, 2.0), timestep = 0.1)
    sol_hh_mv = integrate(hh, m_mv3)
    sol_hh_avf = integrate(hh, m_avf3)
    sol_hh_gonz = integrate(hh, m_gonz)
    @test sol_hh_mv.retcode === ReturnCode.Success
    @test sol_hh_mv.q[end] != sol_hh_mv.q[0]
    for n in eachindex(sol_hh_mv.q)
        @test maximum(abs.(sol_hh_mv.q[n] .- sol_hh_avf.q[n])) < 1e-12
        @test maximum(abs.(sol_hh_mv.p[n] .- sol_hh_avf.p[n])) < 1e-12
    end

    # 2. Direct sign verification of residual!: b_q = ∇̄_p - x_q, b_p = -∇̄_q - x_p
    int_sign = GeometricIntegrator(dw, m_gonz)
    ss_sign = (t = 0.1, q = [1.3], p = [0.4])
    x_sign = [0.35, -0.75]
    b_sign = zeros(2)
    GeometricIntegratorsBase.residual!(b_sign, x_sign, ss_sign, nothing, int_sign)
    z0_s = [1.3, 0.4]
    z1_s = z0_s .+ 0.1 .* x_sign
    ∇̄_ref = discrete_gradient!(
        zeros(2), z0_s, z1_s,
        z -> _dw_h(0.05, [z[1]], [z[2]], nothing),
        (g, z) -> (g[1] = z[1] * (z[1]^2 - 1); g[2] = z[2]; g),
        GonzalezGradient())
    @test isapprox(b_sign, [∇̄_ref[2] - x_sign[1], -∇̄_ref[1] - x_sign[2]];
        rtol = 16 * eps(Float64), atol = 16 * eps(Float64))

    # 3. Metric distinctness: GonzalezGradient(M) vs GonzalezGradient()
    M_dw = [3.5 0.6; 0.6 0.5]
    sol_dw_gonzM = integrate(dw, DiscreteGradientMethod(GonzalezGradient(M_dw)))
    @test sol_dw_gonzM.retcode === ReturnCode.Success
    @test _rel_energy_drift(sol_dw_gonz, _dw_h, nothing) < 1e-13
    @test _rel_energy_drift(sol_dw_gonzM, _dw_h, nothing) < 1e-13
    @test max(
        maximum(abs.(sol_dw_gonzM.q[end] .- sol_dw_gonz.q[end])),
        maximum(abs.(sol_dw_gonzM.p[end] .- sol_dw_gonz.p[end]))) > 1e-5

    M_hh = Symmetric([2.8 0.4 -0.3 0.2; 0.4 0.7 0.1 -0.15; -0.3 0.1 1.9 0.35;
                      0.2 -0.15 0.35 3.2])
    sol_hh_gonzM = integrate(hh, DiscreteGradientMethod(GonzalezGradient(M_hh)))
    @test sol_hh_gonzM.retcode === ReturnCode.Success
    @test _rel_energy_drift(sol_hh_gonz, HenonHeilesPotential.hamiltonian, parameters(hh)) <
          1e-13
    @test _rel_energy_drift(
        sol_hh_gonzM, HenonHeilesPotential.hamiltonian, parameters(hh)) < 1e-13
    @test max(
        maximum(abs.(sol_hh_gonzM.q[end] .- sol_hh_gonz.q[end])),
        maximum(abs.(sol_hh_gonzM.p[end] .- sol_hh_gonz.p[end]))) > 1e-5

    # ItohAbeGradient (plain and symmetric) also work and conserve H on both problems
    for dg in (ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
        sol_ia_dw = integrate(dw, DiscreteGradientMethod(dg))
        @test sol_ia_dw.retcode === ReturnCode.Success
        @test sol_ia_dw.q[end] != sol_ia_dw.q[0]
        @test _rel_energy_drift(sol_ia_dw, _dw_h, nothing) < 1e-13
    end

    # 4. Non-autonomous canonical HODEProblem: order 2 and frozen-time conservation at t̃_n
    dts_na = [0.2, 0.1, 0.05, 0.025]
    ref_na = integrate(_nonaut_hode(Float64; tspan = (0.0, 2.0), dt = 0.025), Gauss(8))
    errs_na = map(dts_na) do Δt
        prob_na = _nonaut_hode(Float64; tspan = (0.0, 2.0), dt = Δt)
        sol_na = integrate(prob_na, m_gonz)
        @test sol_na.retcode === ReturnCode.Success
        # Frozen-time conservation at midpoint t̃_n = (t_n + t_{n+1}) / 2 on every step
        for n in 0:(ntime(sol_na) - 1)
            t̃ = sol_na.t[n] + Δt / 2
            H_before = _nonaut_h(t̃, sol_na.q[n], sol_na.p[n], nothing)
            H_after = _nonaut_h(t̃, sol_na.q[n + 1], sol_na.p[n + 1], nothing)
            @test abs(H_after - H_before) < 1e-13
        end
        max(abs(sol_na.q[end][1] - ref_na.q[end][1]),
            abs(sol_na.p[end][1] - ref_na.p[end][1]))
    end
    @test all(errs_na[i + 1] < errs_na[i] for i in 1:(length(errs_na) - 1))
    @test isapprox(_loglog_slope(dts_na, errs_na), 2; atol = 0.25)

    # 5. H0 caching: evaluated at z₀ once per step during integrate_step!, cleared afterwards
    q0_cnt = [1.3]
    p0_cnt = [0.4]
    for dg in (GonzalezGradient(), ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
        z0_hits = Ref(0)
        total_h_calls = Ref(0)
        function h_counted(t, q, p, params)
            total_h_calls[] += 1
            if GeometricIntegrators.Integrators._dg_primal_value(q[1]) == q0_cnt[1] &&
               GeometricIntegrators.Integrators._dg_primal_value(p[1]) == p0_cnt[1]
                z0_hits[] += 1
            end
            return _dw_h(t, q, p, params)
        end
        prob_cnt = HODEProblem(
            _dw_v!, _dw_f!, h_counted, (0.0, 0.2), 0.2, copy(q0_cnt), copy(p0_cnt))
        int_cnt = GeometricIntegrator(prob_cnt, DiscreteGradientMethod(dg))
        sol_cnt = integrate(int_cnt)
        @test sol_cnt.retcode === ReturnCode.Success
        @test sol_cnt.stats.nnonliniter >= 2
        @test z0_hits[] == 1
        @test GeometricIntegratorsBase.cache(int_cnt).has_H0 === false

        # Direct residual! at a shifted state evaluates H(z₀) freshly with no stale H0
        ss_shift = (t = 0.2, q = [2.1], p = [-1.2])
        x_shift = [0.3, -0.5]
        b_after = zeros(2)
        h_before_direct = total_h_calls[]
        GeometricIntegratorsBase.residual!(b_after, x_shift, ss_shift, nothing, int_cnt)
        @test total_h_calls[] > h_before_direct

        int_fresh = GeometricIntegrator(prob_cnt, DiscreteGradientMethod(dg))
        b_fresh = zeros(2)
        GeometricIntegratorsBase.residual!(b_fresh, x_shift, ss_shift, nothing, int_fresh)
        @test b_after == b_fresh

        # reset! clears any cached H0 flag and value
        C_cnt = GeometricIntegratorsBase.cache(int_cnt)
        C_cnt.H0 = 123.45
        C_cnt.has_H0 = true
        reset!(int_cnt)
        @test C_cnt.has_H0 === false
        @test C_cnt.H0 == 0.0
    end

    # Exception during solve_step! clears has_H0 via finally block
    boom = Ref(false)
    prob_throw = HODEProblem(
        (v, t, q, p, params) -> (
            boom[] && error("intentional step failure"); v[1] = p[1]; nothing),
        _dw_f!, _dw_h, (0.0, 0.2), 0.2, [1.3], [0.4])
    run_throw = GeometricIntegratorsBase.init(prob_throw, DiscreteGradientMethod(GonzalezGradient()))
    boom[] = true
    @test_throws r"^ErrorException: intentional step failure$" GeometricIntegratorsBase.step!(
        run_throw)
    @test GeometricIntegratorsBase.cache(run_throw.integrator).has_H0 === false
end

@testset "$(rpad("Decided numeric edges: precisions, periodicity, 0-DOF, non-finite, scales, aliasing, allocs", 80))" begin
    # (a) Precisions: Float32, Float64, BigFloat
    for T in (Float32, Float64, BigFloat)
        prob_T = _dw_hode(T; nsteps = 10, dt = T(1) / 10)
        M_T = T[23//10 4//10; 4//10 7//10]
        for dg in (
            GonzalezGradient(),
            GonzalezGradient(M_T),
            MeanValueGradient(3, T),
            ItohAbeGradient(),
            ItohAbeGradient(; symmetric = true)
        )
            sol_T = integrate(prob_T, DiscreteGradientMethod(dg))
            @test sol_T.retcode === ReturnCode.Success
            @test eltype(sol_T.q[end]) === T
            @test eltype(sol_T.p[end]) === T
            @test sol_T.q[end] != sol_T.q[0]
            drift = _rel_energy_drift(sol_T, _dw_h, nothing)
            if T === BigFloat
                @test drift < big"1e-50"
            elseif T === Float64
                @test drift < 1e-13
            else
                @test drift < 1.0f-5
            end
        end
    end

    # BigFloat exact 1-step Cayley map on harmonic oscillator with dt = big(1)/10:
    # converting timestep(int) to Float64 injects ~5.5e-18 error into q1 and p1.
    dt_bf = big"1" / 10
    q0_bf = big"13" / 10
    p0_bf = big"4" / 10
    prob_ho_bf = HODEProblem(
        (v, t, q, p, params) -> (v[1] = p[1]; nothing),
        (f, t, q, p, params) -> (f[1] = -q[1]; nothing),
        (t, q, p, params) -> (p[1]^2 + q[1]^2) / 2,
        (big"0", dt_bf), dt_bf, [q0_bf], [p0_bf])
    denom_bf = 1 + dt_bf^2 / 4
    q1_exact_bf = ((1 - dt_bf^2 / 4) * q0_bf + dt_bf * p0_bf) / denom_bf
    p1_exact_bf = ((1 - dt_bf^2 / 4) * p0_bf - dt_bf * q0_bf) / denom_bf
    sol_ho_bf = integrate(prob_ho_bf, DiscreteGradientMethod(GonzalezGradient()))
    @test sol_ho_bf.retcode === ReturnCode.Success
    @test eltype(sol_ho_bf.q[end]) === BigFloat
    @test abs(sol_ho_bf.q[1][1] - q1_exact_bf) < big"1e-50"
    @test abs(sol_ho_bf.p[1][1] - p1_exact_bf) < big"1e-50"

    # Non-autonomous BigFloat frozen-time conservation at t̃ = dt_bf / 2
    prob_na_bf = _nonaut_hode(BigFloat; tspan = (big"0", dt_bf), dt = dt_bf)
    sol_na_bf = integrate(prob_na_bf, DiscreteGradientMethod(GonzalezGradient()))
    @test sol_na_bf.retcode === ReturnCode.Success
    t̃_bf = dt_bf / 2
    @test abs(_nonaut_h(t̃_bf, sol_na_bf.q[1], sol_na_bf.p[1], nothing) -
              _nonaut_h(t̃_bf, sol_na_bf.q[0], sol_na_bf.p[0], nothing)) < big"1e-50"

    # (b) Periodic pendulum HODEProblem crossing [0, 2π)
    pend_h(t, q, p, params) = p[1]^2 / 2 - cos(q[1])
    pend_v!(v, t, q, p, params) = (v[1] = p[1]; nothing)
    pend_f!(f, t, q, p, params) = (f[1] = -sin(q[1]); nothing)
    prob_per = HODEProblem(
        pend_v!, pend_f!, pend_h, (0.0, 2.0), 0.05, [6.0], [2.5];
        periodicity = ([0.0], [2π]))
    for dg in (
        GonzalezGradient(),
        MeanValueGradient(4),
        ItohAbeGradient(),
        ItohAbeGradient(; symmetric = true)
    )
        sol_per = dg isa ItohAbeGradient ?
                  with_logger(NullLogger()) do
            integrate(prob_per, DiscreteGradientMethod(dg))
        end :
                  integrate(prob_per, DiscreteGradientMethod(dg))
        if dg isa ItohAbeGradient
            @test sol_per.retcode in (ReturnCode.Success, ReturnCode.MaxIters)
        else
            @test sol_per.retcode === ReturnCode.Success
        end
        @test sol_per.stats.naccept == ntime(sol_per)
        # Verify the trajectory actually wrapped across 2π
        @test any(n -> sol_per.q[n][1] < sol_per.q[n - 1][1], 1:ntime(sol_per))
        @test all(n -> 0.0 <= sol_per.q[n][1] <= 2π, eachindex(sol_per.q))
        @test _rel_energy_drift(sol_per, pend_h, nothing) < 1e-13
    end

    # (c) 0-DOF and 1+1 HODEProblems
    prob_0dof = HODEProblem(
        (v, t, q, p, params) -> nothing,
        (f, t, q, p, params) -> nothing,
        (t, q, p, params) -> 0.0,
        (0.0, 0.5), 0.1, Float64[], Float64[])
    for dg in (
        GonzalezGradient(),
        GonzalezGradient(zeros(0, 0)),
        MeanValueGradient(3),
        ItohAbeGradient(),
        ItohAbeGradient(; symmetric = true)
    )
        sol_0 = integrate(prob_0dof, DiscreteGradientMethod(dg))
        @test sol_0.retcode === ReturnCode.Success
        @test isempty(sol_0.q[end])
        @test isempty(sol_0.p[end])
    end

    prob_1p1 = _dw_hode(Float64; nsteps = 20, dt = 0.05)
    sol_1p1 = integrate(prob_1p1, DiscreteGradientMethod())
    @test sol_1p1.retcode === ReturnCode.Success
    @test sol_1p1.q[end] != sol_1p1.q[0]
    @test _rel_energy_drift(sol_1p1, _dw_h, nothing) < 1e-13

    # (d) Non-finite initial conditions (NaN, Inf, -Inf) return ReturnCode.Unstable (NONFINITE)
    for val in (NaN, Inf, -Inf)
        for (q_bad, p_bad) in (([val], [0.4]), ([1.3], [val]))
            prob_nf = HODEProblem(_dw_v!, _dw_f!, _dw_h, (0.0, 0.2), 0.1, q_bad, p_bad)
            for dg in (
                GonzalezGradient(),
                MeanValueGradient(3),
                ItohAbeGradient(),
                ItohAbeGradient(; symmetric = true)
            )
                sol_nf = GeometricSolution(prob_nf)
                int_nf = GeometricIntegrator(prob_nf, DiscreteGradientMethod(dg))
                rec = Vector{GS.SolverStatus{Float64}}(undef, ntime(sol_nf))
                with_logger(NullLogger()) do
                    integrate!(sol_nf, int_nf; on_failure = :warn, record = rec)
                end
                @test sol_nf.retcode === ReturnCode.Unstable
                @test rec[1].code === GS.NONFINITE
            end
        end
    end

    # (e) Extreme scales s = 3.7 * 10^±8 in Float32 and Float64
    for T in (Float32, Float64)
        ω = T(13) / 10
        dt = T(1) / 20
        nsteps = 10
        T_end = T(nsteps) * dt
        tol = T === Float32 ? T(1e-5) : T(1e-12)

        unit_h(t, q, p, params) = p[1]^2 / 2 + ω^2 * q[1]^2 / 2 + q[1]^4 / 4
        unit_prob = HODEProblem(
            (v, t, q, p, params) -> (v[1] = p[1]; nothing),
            (f, t, q, p, params) -> (f[1] = -ω^2 * q[1] - q[1]^3; nothing),
            unit_h, (zero(T), T_end), dt, T[T(9) / 10], T[T(3) / 10])

        for dg in (GonzalezGradient(), MeanValueGradient(3, T), ItohAbeGradient())
            method = DiscreteGradientMethod(dg)
            sol_unit = integrate(unit_prob, method)
            @test sol_unit.retcode === ReturnCode.Success

            for expo in (-8, 8)
                s = T(37) / 10 * T(10)^expo
                s_opts = (
                    f_abstol = T(16) * eps(T) * s / dt,
                    x_abstol = T(16) * eps(T) * s,
                    f_reltol = zero(T)
                )
                scaled_h(t, q, p, params) = (p[1] / s)^2 / 2 +
                                            ω^2 * (q[1] / s)^2 / 2 +
                                            (q[1] / s)^4 / 4
                prob_s = HODEProblem(
                    (v, t, q, p, params) -> (v[1] = p[1]; nothing),
                    (f, t, q, p, params) -> (
                        u = q[1] / s; f[1] = -ω^2 * q[1] - (u^2) * q[1]; nothing),
                    (t, q, p, params) -> s^2 * scaled_h(t, q, p, params),
                    (zero(T), T_end), dt, T[s * T(9) / 10], T[s * T(3) / 10])
                sol_s = dg isa ItohAbeGradient ?
                        with_logger(NullLogger()) do
                    integrate(prob_s, method; s_opts...)
                end :
                        integrate(prob_s, method; s_opts...)
                if dg isa ItohAbeGradient
                    @test sol_s.retcode in (ReturnCode.Success, ReturnCode.MaxIters)
                else
                    @test sol_s.retcode === ReturnCode.Success
                end
                @test sol_s.stats.naccept == nsteps
                @test eltype(sol_s.q[end]) === T
                @test eltype(sol_s.p[end]) === T
                @test all(isfinite, sol_s.q[end]) && all(isfinite, sol_s.p[end])
                @test abs(sol_s.q[end][1] / s - sol_unit.q[end][1]) < tol
                @test abs(sol_s.p[end][1] / s - sol_unit.p[end][1]) < tol
                @test _rel_energy_drift(sol_s, scaled_h, nothing) < tol
            end
        end
    end

    # (f) Aliasing, shape, and 1-based indexing guards in residual!
    dw_a = _dw_hode(Float64; nsteps = 5, dt = 0.1)
    ss_a = (t = 0.1, q = [1.3], p = [0.4])
    x_a = [0.45, -0.85]
    M_a = [2.3 0.4; 0.4 0.7]
    for dg in (
        GonzalezGradient(),
        GonzalezGradient(M_a),
        MeanValueGradient(3),
        ItohAbeGradient(),
        ItohAbeGradient(; symmetric = true)
    )
        int_a = GeometricIntegrator(dw_a, DiscreteGradientMethod(dg))
        b_ref = zeros(2)
        GeometricIntegratorsBase.residual!(b_ref, x_a, ss_a, nothing, int_a)

        # b === x
        bx = copy(x_a)
        GeometricIntegratorsBase.residual!(bx, bx, ss_a, nothing, int_a)
        @test bx == b_ref

        # Overlapping views between b and x
        ov = [x_a[1], x_a[2], 0.1]
        xv = @view ov[1:2]
        bv = @view ov[2:3]
        GeometricIntegratorsBase.residual!(bv, xv, ss_a, nothing, int_a)
        @test bv == b_ref

        # x === nlsolution(cache(int))
        C = GeometricIntegratorsBase.cache(int_a, Float64)
        C.x .= x_a
        b_nl = zeros(2)
        GeometricIntegratorsBase.residual!(b_nl, C.x, ss_a, nothing, int_a)
        @test b_nl == b_ref

        # x aliased to every internal cache buffer
        for cf in (C.z₀, C.z₁, C.∇̄, C.dg_cache.buf1, C.dg_cache.buf2, C.dg_cache.buf3)
            cf .= x_a
            b_cf = zeros(2)
            GeometricIntegratorsBase.residual!(b_cf, cf, ss_a, nothing, int_a)
            @test b_cf == b_ref
        end

        # b aliased to C.∇̄
        GeometricIntegratorsBase.residual!(C.∇̄, x_a, ss_a, nothing, int_a)
        @test C.∇̄ == b_ref

        # Wrong lengths throw DimensionMismatch without mutating b
        b_sent = [9.0, 10.0, 11.0]
        b_bad = copy(b_sent)
        @test_throws r"^DimensionMismatch: residual!: x has length 3, expected 2" GeometricIntegratorsBase.residual!(
            b_bad, [0.45, -0.85, 0.1], ss_a, nothing, int_a)
        @test b_bad == b_sent

        @test_throws r"^DimensionMismatch: residual!: b has length 3, expected 2" GeometricIntegratorsBase.residual!(
            b_bad, x_a, ss_a, nothing, int_a)
        @test b_bad == b_sent

        # Non-1-based vectors throw ArgumentError without mutating b
        zx = _DGIntZeroBasedVec(copy(x_a))
        zb = _DGIntZeroBasedVec([7.0, 8.0])
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.residual!(
            zb, zx, ss_a, nothing, int_a)
        @test zb.data == [7.0, 8.0]
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.residual!(
            zb, x_a, ss_a, nothing, int_a)
        @test zb.data == [7.0, 8.0]
        b_plain = [7.0, 8.0]
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.residual!(
            b_plain, zx, ss_a, nothing, int_a)
        @test b_plain == [7.0, 8.0]
    end

    # (g) Zero allocations and type stability on warm residual! (primal and ForwardDiff.Dual);
    # skipped where a run forces --check-bounds=yes.
    if Base.JLOptions().check_bounds == 0
        FD = GeometricIntegrators.Integrators.ForwardDiff
        @test min_allocated(collect, 1:4) > 0
        for dg in (
            GonzalezGradient(),
            GonzalezGradient(M_a),
            MeanValueGradient(3),
            ItohAbeGradient(),
            ItohAbeGradient(; symmetric = true)
        )
            int_al = GeometricIntegrator(dw_a, DiscreteGradientMethod(dg))
            b_al = zeros(2)
            @inferred GeometricIntegratorsBase.residual!(b_al, x_a, ss_a, nothing, int_al)
            @test min_allocated(
                GeometricIntegratorsBase.residual!, b_al, x_a, ss_a, nothing, int_al) == 0

            # Also verify 0 allocations on ForwardDiff.Dual cache path
            TagD = typeof(FD.Tag(int_al, Float64))
            D2 = FD.Dual{TagD, Float64, 2}
            x_d = D2[FD.Dual{TagD}(x_a[1], 1.0, 0.0), FD.Dual{TagD}(x_a[2], 0.0, 1.0)]
            b_d = zeros(D2, 2)
            @inferred GeometricIntegratorsBase.residual!(b_d, x_d, ss_a, nothing, int_al)
            @test min_allocated(
                GeometricIntegratorsBase.residual!, b_d, x_d, ss_a, nothing, int_al) == 0
        end
    end
end
