using GeometricIntegrators
using GeometricBase
using GeometricEquations
using GeometricIntegratorsBase
using GeometricIntegratorsBase.Conformance: conformance_violations
using GeometricProblems.HarmonicOscillator
using GeometricProblems.LotkaVolterra2d
using GeometricProblems.Pendulum
using GeometricSolutions
import GeometricSolutions: ReturnCode
using Logging
using QuadratureRules
using Test

import GeometricSolvers

include("../helpers/allocations.jl")

const GS = GeometricSolvers

# Quartic double-well Hamiltonian H(q, p) = p^2 / 2 + (q^2 - 1)^2 / 4 (cubic vector field,
# integrated exactly by 2- and 3-point Gauss-Legendre quadrature).
doublewell_h(t, q, p, params) = p[1]^2 / 2 + (q[1]^2 - 1)^2 / 4
doublewell_h_ode(t, z, params) = z[2]^2 / 2 + (z[1]^2 - 1)^2 / 4

function doublewell_v!(v, t, q, p, params)
    v[1] = p[1]
    return nothing
end

function doublewell_f!(f, t, q, p, params)
    f[1] = -q[1] * (q[1]^2 - 1)
    return nothing
end

function doublewell_ode_v!(v, t, z, params)
    v[1] = z[2]
    v[2] = -z[1] * (z[1]^2 - 1)
    return nothing
end

function doublewell_hode(::Type{T} = Float64; nsteps = 10, dt = T(1) / 10) where {T}
    HODEProblem(doublewell_v!, doublewell_f!, doublewell_h,
        (zero(T), T(nsteps) * dt), dt, T[T(13) / 10], T[T(4) / 10])
end

function doublewell_ode(::Type{T} = Float64; nsteps = 10, dt = T(1) / 10) where {T}
    ODEProblem(doublewell_ode_v!, (zero(T), T(nsteps) * dt), dt,
        T[T(13) / 10, T(4) / 10])
end

function loglog_slope(dts, errs)
    x = log.(dts)
    y = log.(errs)
    x̄ = sum(x) / length(x)
    ȳ = sum(y) / length(y)
    return sum((x .- x̄) .* (y .- ȳ)) / sum((x .- x̄) .^ 2)
end

@testset "$(rpad("AVF registration, accessors, and equality",80))" begin
    @test AverageVectorField <: AVFMethod
    @test AVF4 <: AVFMethod
    @test AVFMethod <: ODEMethod

    @test AverageVectorField in GeometricIntegrators.Integrators.method_list
    @test AVF4 in GeometricIntegrators.Integrators.method_list

    m_avf = AverageVectorField()
    m_avf4 = AVF4()
    @test default_solver(m_avf) isa GS.Newton
    @test default_solver(m_avf4) isa GS.Newton
    @test default_iguess(m_avf) isa HermiteExtrapolation
    @test default_iguess(m_avf4) isa HermiteExtrapolation

    @test nnodes(m_avf) == 2
    @test nnodes(m_avf4) == 3
    @test GeometricIntegrators.Integrators.quadrature(m_avf) == GaussLegendreQuadrature(2)
    @test GeometricIntegrators.Integrators.quadrature(m_avf4) == GaussLegendreQuadrature(3)

    @test m_avf == AverageVectorField(2)
    @test hash(m_avf) == hash(AverageVectorField(2))
    @test m_avf != AverageVectorField(3)
    @test m_avf4 == AVF4(3)
    @test hash(m_avf4) == hash(AVF4(3))
    @test m_avf4 != AVF4(; evalpoint = :initial)
    @test m_avf4 != AVF4(; α = 0.0)

    # Signed zero in α is normalized so ==, isequal, hash, and Set agree.
    for T in (Float32, Float64)
        a_nz = AVF4(3, T; α = -zero(T))
        b_pz = AVF4(3, T; α = zero(T))
        @test a_nz == b_pz
        @test isequal(a_nz, b_pz)
        @test hash(a_nz) == hash(b_pz)
        @test b_pz in Set([a_nz])
        @test !signbit(a_nz.α)

        # Signed zero in quadrature nodes or weights is normalized so ==, isequal, hash, and Set agree.
        qn_neg = QuadratureRule(1, T[-zero(T)], T[one(T)])
        qn_pos = QuadratureRule(1, T[zero(T)], T[one(T)])
        qw_neg = QuadratureRule(2, T[zero(T), T(0.5), one(T)], T[-zero(T), one(T), zero(T)])
        qw_pos = QuadratureRule(2, T[zero(T), T(0.5), one(T)], T[zero(T), one(T), zero(T)])
        for (qneg, qpos) in ((qn_neg, qn_pos), (qw_neg, qw_pos))
            for ctor in (AverageVectorField, AVF4)
                mn = ctor(qneg)
                mp = ctor(qpos)
                @test mn == mp
                @test isequal(mn, mp)
                @test hash(mn) == hash(mp)
                @test mp in Set([mn])
                q_stored = GeometricIntegrators.Integrators.quadrature(mn)
                @test !any(signbit, QuadratureRules.nodes(q_stored))
                @test !any(signbit, QuadratureRules.weights(q_stored))
            end
        end
    end

    # Constructor copies the quadrature buffers so caller mutation cannot corrupt invariants.
    c = [0.5]
    b = [1.0]
    qrule = QuadratureRule(2, c, b)
    m_copy = AverageVectorField(qrule)
    m4_copy = AVF4(qrule)
    c[1] = 42.0
    b[1] = -99.0
    @test QuadratureRules.nodes(GeometricIntegrators.Integrators.quadrature(m_copy)) ==
          [0.5]
    @test QuadratureRules.weights(GeometricIntegrators.Integrators.quadrature(m_copy)) ==
          [1.0]
    @test QuadratureRules.nodes(GeometricIntegrators.Integrators.quadrature(m4_copy)) ==
          [0.5]
    @test QuadratureRules.weights(GeometricIntegrators.Integrators.quadrature(m4_copy)) ==
          [1.0]
end

@testset "$(rpad("AVF constructor validation",80))" begin
    # Valid constructors across precisions and options.
    for T in (Float32, Float64, BigFloat)
        m2 = AverageVectorField(2, T)
        @test eltype(GeometricIntegrators.Integrators.quadrature(m2)) === T
        @test nnodes(m2) == 2

        m4m = AVF4(3, T; evalpoint = :midpoint)
        @test eltype(GeometricIntegrators.Integrators.quadrature(m4m)) === T
        @test typeof(m4m.α) === T
        @test m4m.α == -one(T) / 12
        @test m4m.evalpoint === :midpoint

        m4i = AVF4(3, T; evalpoint = :initial, α = 0)
        @test typeof(m4i.α) === T
        @test m4i.α == zero(T)
        @test m4i.evalpoint === :initial
    end

    # Non-Int64 Integer stage counts convert cleanly to Int.
    for s in (Int32(2), Int16(2), UInt8(2), UInt(2), BigInt(2))
        @test nnodes(AverageVectorField(s)) == 2
        @test nnodes(AVF4(s)) == 2
    end

    # Invalid stage count s (including values exceeding typemax(Int)).
    for s in (0, -1, -4, false, true)
        @test_throws r"^ArgumentError: number of quadrature nodes s must be an integer ≥ 1" AverageVectorField(s)
        @test_throws r"^ArgumentError: number of quadrature nodes s must be an integer ≥ 1" AVF4(s)
    end
    for big_s in (Int128(typemax(Int)) + 1, typemax(UInt64), big(typemax(Int)) + 1)
        @test_throws r"^ArgumentError: number of quadrature nodes s must be ≤" AverageVectorField(big_s)
        @test_throws r"^ArgumentError: number of quadrature nodes s must be ≤" AVF4(big_s)
    end

    # Non-float or abstract element types T.
    for T in (Any, Real, Number, AbstractFloat, Int, Bool)
        @test_throws r"^ArgumentError: element type T must be a concrete AbstractFloat" AverageVectorField(2, T)
        @test_throws r"^ArgumentError: element type T must be a concrete AbstractFloat" AVF4(3, T)
    end

    # QuadratureRule with non-float or abstract element type.
    for bad_q in (
        QuadratureRule(1, [0], [1]),
        QuadratureRule(1, Any[0.5], Any[1.0]),
        QuadratureRule(1, Real[0.5], Real[1.0])
    )
        @test_throws r"^ArgumentError: element type T must be a concrete AbstractFloat" AverageVectorField(bad_q)
        @test_throws r"^ArgumentError: element type T must be a concrete AbstractFloat" AVF4(bad_q)
    end

    # QuadratureRule with zero nodes.
    empty_q = QuadratureRule(0, Float64[], Float64[])
    @test_throws r"^ArgumentError: quadrature rule must have at least 1 node" AverageVectorField(empty_q)
    @test_throws r"^ArgumentError: quadrature rule must have at least 1 node" AVF4(empty_q)

    # QuadratureRule with non-positive order.
    for bad_ord in (0, -1, -3)
        q_bad_ord = QuadratureRule(bad_ord, [0.5], [1.0])
        @test_throws r"^ArgumentError: quadrature order must be ≥ 1" AverageVectorField(q_bad_ord)
        @test_throws r"^ArgumentError: quadrature order must be ≥ 1" AVF4(q_bad_ord)
    end

    # QuadratureRule with nodes outside [0, 1].
    for bad_nodes in ([-0.1, 0.5], [0.5, 1.1], [-1.0, 2.0])
        q_oob = QuadratureRule(1, bad_nodes, [0.5, 0.5])
        @test_throws r"^ArgumentError: quadrature nodes must lie in \[0, 1\]" AverageVectorField(q_oob)
        @test_throws r"^ArgumentError: quadrature nodes must lie in \[0, 1\]" AVF4(q_oob)
    end

    # QuadratureRule with non-finite nodes or weights.
    for nf in (NaN, Inf, -Inf)
        q_nfn = QuadratureRule(1, [nf], [1.0])
        @test_throws r"^ArgumentError: quadrature nodes must be finite" AverageVectorField(q_nfn)
        @test_throws r"^ArgumentError: quadrature nodes must be finite" AVF4(q_nfn)

        q_nfw = QuadratureRule(1, [0.5], [nf])
        @test_throws r"^ArgumentError: quadrature weights must be finite" AverageVectorField(q_nfw)
        @test_throws r"^ArgumentError: quadrature weights must be finite" AVF4(q_nfw)
    end

    # QuadratureRule whose weights do not sum to 1.
    for bad_w in ([0.5], [0.6, 0.6], [0.4, 0.4])
        ns = length(bad_w) == 1 ? [0.5] : collect(range(0.0, 1.0; length = length(bad_w)))
        q_sum = QuadratureRule(1, ns, bad_w)
        @test_throws r"^ArgumentError: quadrature weights must sum to 1" AverageVectorField(q_sum)
        @test_throws r"^ArgumentError: quadrature weights must sum to 1" AVF4(q_sum)
    end

    # Invalid α in AVF4 (including explicit nothing and silent underflow to zero).
    for bad_α in (NaN, Inf, -Inf, true, "bad", nothing)
        @test_throws r"^ArgumentError: α must be a finite real number" AVF4(; α = bad_α)
    end
    @test_throws r"^ArgumentError: α = .* is not finite in Float32" AVF4(3, Float32; α = floatmax(Float64))
    @test_throws r"^ArgumentError: α = .* underflows to zero in Float32" AVF4(3, Float32; α = 1e-46)

    # Invalid evalpoint in AVF4.
    for bad_ep in (:final, :end, :center, "midpoint")
        @test_throws r"^ArgumentError: evalpoint must be :midpoint or :initial" AVF4(;
            evalpoint = bad_ep)
    end
end

@testset "$(rpad("AVF method traits on types and instances",80))" begin
    avf = AverageVectorField()
    avf4_mid = AVF4(; evalpoint = :midpoint)
    avf4_init = AVF4(; evalpoint = :initial)
    avf4_zero = AVF4(; α = 0.0)
    avf4_other = AVF4(; α = -0.25)

    # order
    @test order(AverageVectorField) == 2
    @test order(avf) == 2
    @test order(AVF4) == 4
    @test order(avf4_mid) == 4
    @test order(avf4_init) == 3
    @test order(avf4_zero) == 2
    @test order(avf4_other) == 2
    @test order(AVF4(3, Float32; evalpoint = :midpoint)) == 4
    @test order(AVF4(3, Float32; evalpoint = :initial)) == 3
    @test order(AVF4(3, BigFloat; evalpoint = :midpoint)) == 4
    @test order(AVF4(3, Float32; α = -1 // 12, evalpoint = :midpoint)) == 4
    @test order(AVF4(3, Float64; α = -1 // 12, evalpoint = :initial)) == 3
    @test order(AVF4(3, BigFloat; α = -1 // 12, evalpoint = :midpoint)) == 4
    @test order(AVF4(3, Float32; α = -1.0f0 / 12 + 8 * eps(Float32))) == 2
    @test order(AVF4(3, Float32; α = -1.0f0 / 12 + 8 * eps(Float32), evalpoint = :initial)) ==
          2
    @test order(AVF4(3, Float64; α = -1.0 / 12 + 8 * eps(Float64))) == 2
    @test order(AVF4(3, Float64; α = -1.0 / 12 + 8 * eps(Float64), evalpoint = :initial)) ==
          2
    @test order(AVF4(MidpointQuadrature())) == 2
    @test order(AVF4(QuadratureRule(3, [0.0, 1.0], [0.5, 0.5]))) == 3
    @test order(AVF4(QuadratureRule(3, [0.0, 1.0], [0.5, 0.5]); evalpoint = :initial)) == 3
    @test order(AVF4(QuadratureRule(1, [0.0], [1.0]))) == 1
    @test order(AverageVectorField(QuadratureRule(1, [0.0], [1.0]))) == 1

    # issymmetric (type-level and instance-level, including custom symmetric/asymmetric rules)
    @test issymmetric(AverageVectorField) === true
    @test issymmetric(avf) === true
    @test issymmetric(AVF4) === true
    @test issymmetric(avf4_mid) === true
    @test issymmetric(avf4_init) === false

    for T in (Float32, Float64, BigFloat)
        for q_sym in (
            GaussLegendreQuadrature(T, 2),
            GaussLegendreQuadrature(T, 3),
            LobattoLegendreQuadrature(T, 4),
            ClenshawCurtisQuadrature(T, 6),
            MidpointQuadrature(T),
            TrapezoidalQuadrature(T),
            QuadratureRule(2, T[T(3) / 4, T(1) / 4], T[T(1) / 2, T(1) / 2]),
            QuadratureRule(2, T[T(1) / 2, one(T), zero(T)],
            T[T(1) / 2, T(1) / 4, T(1) / 4]),
            QuadratureRule(2, T[T(1) / 4, T(1) / 4, T(3) / 4],
            T[T(1) / 4, T(1) / 4, T(1) / 2]),
            QuadratureRule(2, T[zero(T), T(1) / 2], T[zero(T), one(T)])
        )
            @test @inferred(issymmetric(AverageVectorField(q_sym))) === true
            @test @inferred(issymmetric(AVF4(q_sym; evalpoint = :midpoint))) === true
            @test @inferred(issymmetric(AVF4(q_sym; evalpoint = :initial))) === false
        end

        for q_asym in (
            QuadratureRule(2, T[zero(T), T(1) / 2, T(3) / 4],
            T[T(1) / 8, T(5) / 8, T(1) / 4]),
            QuadratureRule(2, T[zero(T), one(T)], T[T(1) / 4, T(3) / 4]),
            QuadratureRule(1, T[zero(T)], T[one(T)]),
            RadauLegendreQuadrature(T, 2, Val(:left)),
            RadauLegendreQuadrature(T, 2, Val(:right)),
            RiemannQuadratureLeft(T),
            RiemannQuadratureRight(T)
        )
            @test @inferred(issymmetric(AverageVectorField(q_asym))) === false
            @test @inferred(issymmetric(AVF4(q_asym; evalpoint = :midpoint))) === false
            @test @inferred(issymmetric(AVF4(q_asym; evalpoint = :initial))) === false
        end
    end

    if Base.JLOptions().check_bounds == 0
        @test min_allocated(collect, 1:4) > 0
        @test min_allocated(issymmetric, avf) == 0
        @test min_allocated(issymmetric, avf4_mid) == 0
        @test min_allocated(
            issymmetric, AverageVectorField(QuadratureRule(
                2, [0.0, 0.5, 0.75], [0.125, 0.625, 0.25]))) == 0
    end

    # shared traits on both types and instances
    for m in (AverageVectorField, avf, AVF4, avf4_mid, avf4_init, avf4_zero)
        @test isexplicit(m) === false
        @test isimplicit(m) === true
        @test issymplectic(m) === false
        @test isenergypreserving(m) === true

        @test isodemethod(m) === true
        @test ispodemethod(m) === true
        @test ishodemethod(m) === true

        @test isiodemethod(m) === false
        @test islodemethod(m) === false
        @test issodemethod(m) === false
        @test isdaemethod(m) === false
        @test ispdaemethod(m) === false
        @test ishdaemethod(m) === false
        @test isidaemethod(m) === false
        @test isldaemethod(m) === false
    end
end

@testset "$(rpad("Equivalence of 1-point AVF to ImplicitMidpoint",80))" begin
    avf_mid = AverageVectorField(MidpointQuadrature())
    im = ImplicitMidpoint()
    tol = 64 * eps(Float64)

    # Pendulum ODE
    pode_ref = Pendulum.odeproblem(; timespan = (0.0, 2.0), timestep = 0.1)
    sol_avf = integrate(pode_ref, avf_mid)
    sol_im = integrate(pode_ref, im)
    @test sol_avf.retcode === ReturnCode.Success
    @test sol_avf.q[end] != sol_avf.q[0]
    for n in eachindex(sol_avf.q)
        @test maximum(abs.(sol_avf.q[n] .- sol_im.q[n])) ≤ tol
    end

    # Pendulum PODE
    ppode_ref = Pendulum.podeproblem(; timespan = (0.0, 2.0), timestep = 0.1)
    sol_avf_p = integrate(ppode_ref, avf_mid)
    sol_im_p = integrate(ppode_ref, im)
    @test sol_avf_p.retcode === ReturnCode.Success
    @test sol_avf_p.q[end] != sol_avf_p.q[0]
    for n in eachindex(sol_avf_p.q)
        @test maximum(abs.(sol_avf_p.q[n] .- sol_im_p.q[n])) ≤ tol
        @test maximum(abs.(sol_avf_p.p[n] .- sol_im_p.p[n])) ≤ tol
    end

    # Pendulum HODE
    phode_ref = Pendulum.hodeproblem(; timespan = (0.0, 2.0), timestep = 0.1)
    sol_avf_h = integrate(phode_ref, avf_mid)
    sol_im_h = integrate(phode_ref, im)
    @test sol_avf_h.retcode === ReturnCode.Success
    @test sol_avf_h.q[end] != sol_avf_h.q[0]
    for n in eachindex(sol_avf_h.q)
        @test maximum(abs.(sol_avf_h.q[n] .- sol_im_h.q[n])) ≤ tol
        @test maximum(abs.(sol_avf_h.p[n] .- sol_im_h.p[n])) ≤ tol
    end

    # Non-autonomous ODE: q̇ = cos(t) - q
    nonaut = ODEProblem((v, t, q, params) -> (v[1] = cos(t) - q[1]; nothing),
        (0.0, 2.0), 0.1, [1.3])
    sol_avf_na = integrate(nonaut, avf_mid)
    sol_im_na = integrate(nonaut, im)
    @test sol_avf_na.retcode === ReturnCode.Success
    @test sol_avf_na.q[end] != sol_avf_na.q[0]
    for n in eachindex(sol_avf_na.q)
        @test maximum(abs.(sol_avf_na.q[n] .- sol_im_na.q[n])) ≤ tol
    end

    # SubstepProblem support (via SODEProblem and Composition)
    sode = HarmonicOscillator.sodeproblem(; timespan = (0.0, 0.5), timestep = 0.1)
    sub = SubstepProblem(sode, 1.0, 1)
    for m in (AverageVectorField(), AVF4())
        int_sub = GeometricIntegrator(sub, m)
        @test int_sub isa GeometricIntegrator
        sol_comp = integrate(sode, Composition((m, m), Strang()))
        @test sol_comp.retcode === ReturnCode.Success
        @test sol_comp.q[end] != sol_comp.q[0]
    end
end

@testset "$(rpad("Non-autonomous ODE and PODE convergence (orders 2, 3, 4)",80))" begin
    # Exact solution of q̇ = cos(t) - q, q(0) = q₀:
    # q(t) = (sin(t) + cos(t))/2 + (q₀ - 1/2) * exp(-t).
    q0 = 1.3
    T_end = 2.0
    exact_q(t) = (sin(t) + cos(t)) / 2 + (q0 - 0.5) * exp(-t)
    dts = [0.4, 0.2, 0.1, 0.05]

    for (label, method, expected) in (
        ("AverageVectorField(GL2)", AverageVectorField(GaussLegendreQuadrature(2)), 2),
        ("AVF4(:initial)", AVF4(; evalpoint = :initial), 3),
        ("AVF4(:midpoint)", AVF4(; evalpoint = :midpoint), 4)
    )
        errs = map(dts) do Δt
            prob = ODEProblem((v, t, q, params) -> (v[1] = cos(t) - q[1]; nothing),
                (0.0, T_end), Δt, [q0])
            sol = integrate(prob, method)
            @test sol.retcode === ReturnCode.Success
            maximum(abs(sol.q[n][1] - exact_q(sol.t[n])) for n in eachindex(sol.t))
        end
        ord = loglog_slope(dts, errs)
        @testset "$label" begin
            @test all(errs[i + 1] < errs[i] for i in 1:(length(errs) - 1))
            @test isapprox(ord, expected; atol = 0.2)
        end
    end

    # Non-autonomous PODE: q̇ = p + sin(t), ṗ = -q + cos(2t) (exercises ∂_t v and ∂_t f in AVF4)
    # Differentiating q̇ gives q̈ + q = cos(t) + cos(2t), with particular solution
    # (1/2)*t*sin(t) - (1/3)*cos(2t). For q(0) = 1.2, p(0) = -0.5:
    exact_pode_q(t) = (1.2 + 1 / 3) * cos(t) - 0.5 * sin(t) + 0.5 * t * sin(t) - cos(2t) / 3
    exact_pode_p(t) = -(1.2 + 1 / 3) * sin(t) - 0.5 * cos(t) + 0.5 * t * cos(t) -
                      0.5 * sin(t) + (2 / 3) * sin(2t)
    for (label, method, expected) in (
        ("PODE AverageVectorField(GL2)", AverageVectorField(GaussLegendreQuadrature(2)), 2),
        ("PODE AVF4(:initial)", AVF4(; evalpoint = :initial), 3),
        ("PODE AVF4(:midpoint)", AVF4(; evalpoint = :midpoint), 4)
    )
        errs = map(dts) do Δt
            prob = PODEProblem(
                (v, t, q, p, params) -> (v[1] = p[1] + sin(t); nothing),
                (f, t, q, p, params) -> (f[1] = -q[1] + cos(2t); nothing),
                (0.0, T_end), Δt, [1.2], [-0.5])
            sol = integrate(prob, method)
            @test sol.retcode === ReturnCode.Success
            maximum(max(abs(sol.q[n][1] - exact_pode_q(sol.t[n])),
                        abs(sol.p[n][1] - exact_pode_p(sol.t[n])))
            for n in eachindex(sol.t))
        end
        ord = loglog_slope(dts, errs)
        @testset "$label" begin
            @test all(errs[i + 1] < errs[i] for i in 1:(length(errs) - 1))
            @test isapprox(ord, expected; atol = 0.2)
        end
    end
end

@testset "$(rpad("Refusal of constrained problems and Conformance check",80))" begin
    dae = LotkaVolterra2d.daeproblem()
    pdae = LotkaVolterra2d.pdaeproblem()
    hdae = LotkaVolterra2d.hdaeproblem()

    for method in (AverageVectorField(), AVF4())
        mname = string(nameof(typeof(method)))
        for (prob, eqname) in ((dae, "DAE"), (pdae, "PDAE"), (hdae, "HDAE"))
            err = try
                GeometricIntegrator(prob, method)
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin(mname, err.msg)
            @test occursin(eqname, err.msg)
        end
    end

    # Protocol conformance check across ODE, PODE, HODE in Float64 and Float32.
    ode32 = doublewell_ode(Float32; nsteps = 4)
    ode64 = doublewell_ode(Float64; nsteps = 4)
    hode32 = doublewell_hode(Float32; nsteps = 4)
    hode64 = doublewell_hode(Float64; nsteps = 4)
    pode64 = Pendulum.podeproblem(; timespan = (0.0, 0.4), timestep = 0.1)
    for method in (AverageVectorField(), AVF4(), AVF4(; evalpoint = :initial))
        @test isempty(conformance_violations(
            method, (ode64, ode32, pode64, hode64, hode32);
            unsupported = (dae, pdae, hdae)))
    end
end

@testset "$(rpad("Precision preservation (Float32, Float64, BigFloat)",80))" begin
    for T in (Float32, Float64, BigFloat)
        prob_ode = doublewell_ode(T; nsteps = 10, dt = T(1) / 10)
        prob_hode = doublewell_hode(T; nsteps = 10, dt = T(1) / 10)

        for method in (
            AverageVectorField(3, T),
            AVF4(3, T; evalpoint = :initial),
            AVF4(3, T; evalpoint = :midpoint)
        )
            sol_ode = integrate(prob_ode, method)
            @test sol_ode.retcode === ReturnCode.Success
            @test eltype(sol_ode.q[end]) === T
            @test sol_ode.q[end] != sol_ode.q[0]

            sol_hode = integrate(prob_hode, method)
            @test sol_hode.retcode === ReturnCode.Success
            @test eltype(sol_hode.q[end]) === T
            @test eltype(sol_hode.p[end]) === T
            @test sol_hode.q[end] != sol_hode.q[0]

            if T === BigFloat
                h0_ode = doublewell_h_ode(zero(T), sol_ode.q[0], nothing)
                drift_ode = maximum(abs(doublewell_h_ode(sol_ode.t[n], sol_ode.q[n], nothing) -
                                        h0_ode)
                for n in eachindex(sol_ode.q)) / abs(h0_ode)
                @test drift_ode < big"1e-30"

                h0_hode = doublewell_h(zero(T), sol_hode.q[0], sol_hode.p[0], nothing)
                drift_hode = maximum(abs(doublewell_h(sol_hode.t[n], sol_hode.q[n], sol_hode.p[n], nothing) -
                                         h0_hode)
                for n in eachindex(sol_hode.q)) / abs(h0_hode)
                @test drift_hode < big"1e-30"
            end
        end
    end

    # BigFloat α precision check: on q̇ = -q and q̇ = p, ṗ = -q, 1 step of h = 1e-10 has
    # O(h^5) ≈ 8.3e-53 error for exact BigFloat α = -1/12, whereas truncating α to Float64
    # injects |Float64(-1/12) - (-1/12)| * h^3 ≈ 4.6e-48.
    h_bf = big"1e-10"
    prob_lin_bf = ODEProblem((v, t, q, params) -> (v[1] = -q[1]; nothing),
        (big"0.0", h_bf), h_bf, [big"1.0"])
    sol_lin_bf = integrate(prob_lin_bf, AVF4(3, BigFloat; evalpoint = :midpoint))
    @test sol_lin_bf.retcode === ReturnCode.Success
    @test abs(sol_lin_bf.q[end][1] - exp(-h_bf)) < big"1e-50"

    prob_pode_bf = PODEProblem(
        (v, t, q, p, params) -> (v[1] = p[1]; nothing),
        (f, t, q, p, params) -> (f[1] = -q[1]; nothing),
        (big"0.0", h_bf), h_bf, [big"1.0"], [big"0.0"])
    sol_pode_bf = integrate(prob_pode_bf, AVF4(3, BigFloat; evalpoint = :midpoint))
    @test sol_pode_bf.retcode === ReturnCode.Success
    @test max(abs(sol_pode_bf.q[end][1] - cos(h_bf)),
        abs(sol_pode_bf.p[end][1] + sin(h_bf))) < big"1e-50"

    # Mixed precision (Float32 state + Float64 time) near t = 1e8: Float32 spacing at 1e8 is 8,
    # so rounding t̂ to Float32 degrades AVF4 from order 4 to order 2 on non-autonomous systems.
    t0_big = 1.0e8 + 2.0
    ps_mix = (t0 = t0_big,)
    q0_mix = 1.3f0
    exact_mix_ode(t) = (sin(t - t0_big) + cos(t - t0_big)) / 2 +
                       (Float64(q0_mix) - 0.5) * exp(-(t - t0_big))
    dts_mix = [0.8, 0.4, 0.2, 0.1]
    errs_mix_mid = map(dts_mix) do Δt
        prob = ODEProblem(
            (v, t, q, params) -> (v[1] = cos(t - params.t0) - q[1]; nothing),
            (t0_big, t0_big + 1.6), Δt, Float32[q0_mix]; parameters = ps_mix)
        sol = integrate(prob, AVF4(3, Float32; evalpoint = :midpoint))
        @test sol.retcode === ReturnCode.Success
        @test eltype(sol.q[end]) === Float32
        maximum(abs(Float64(sol.q[n][1]) - exact_mix_ode(sol.t[n]))
        for n in eachindex(sol.t))
    end
    @test all(errs_mix_mid[i + 1] < errs_mix_mid[i] for i in 1:(length(errs_mix_mid) - 1))
    @test errs_mix_mid[end] < 1e-6
    @test isapprox(loglog_slope(dts_mix, errs_mix_mid), 4; atol = 0.25)

    # Also verify :initial mixed-precision ODE and mixed-precision non-autonomous PODE near t = 1e8.
    prob_mix_init = ODEProblem(
        (v, t, q, params) -> (v[1] = cos(t - params.t0) - q[1]; nothing),
        (t0_big, t0_big + 1.6), 0.05, Float32[q0_mix]; parameters = ps_mix)
    sol_mix_init = integrate(prob_mix_init, AVF4(3, Float32; evalpoint = :initial))
    @test sol_mix_init.retcode === ReturnCode.Success
    @test eltype(sol_mix_init.q[end]) === Float32
    @test abs(Float64(sol_mix_init.q[end][1]) - exact_mix_ode(t0_big + 1.6)) < 5e-5

    exact_mix_pode_q(t) = (Float64(1.2f0) + 1 / 3) * cos(t - t0_big) -
                          Float64(0.5f0) * sin(t - t0_big) +
                          0.5 * (t - t0_big) * sin(t - t0_big) -
                          cos(2 * (t - t0_big)) / 3
    exact_mix_pode_p(t) = -(Float64(1.2f0) + 1 / 3) * sin(t - t0_big) -
                          Float64(0.5f0) * cos(t - t0_big) +
                          0.5 * (t - t0_big) * cos(t - t0_big) -
                          0.5 * sin(t - t0_big) + (2 / 3) * sin(2 * (t - t0_big))
    prob_mix_pode = PODEProblem(
        (v, t, q, p, params) -> (v[1] = p[1] + sin(t - params.t0); nothing),
        (f, t, q, p, params) -> (f[1] = -q[1] + cos(2 * (t - params.t0)); nothing),
        (t0_big, t0_big + 1.6), 0.1, Float32[1.2f0], Float32[-0.5f0]; parameters = ps_mix)
    sol_mix_pode = integrate(prob_mix_pode, AVF4(3, Float32; evalpoint = :midpoint))
    @test sol_mix_pode.retcode === ReturnCode.Success
    @test eltype(sol_mix_pode.q[end]) === Float32
    @test eltype(sol_mix_pode.p[end]) === Float32
    @test abs(Float64(sol_mix_pode.q[end][1]) - exact_mix_pode_q(t0_big + 1.6)) < 5e-5
    @test abs(Float64(sol_mix_pode.p[end][1]) - exact_mix_pode_p(t0_big + 1.6)) < 5e-5

    # Reverse mixed precision (Float64 state + Float32 time) preserves state precision in
    # the time dual so `inv(t)` differentiation (-1 / t^2 ≈ -1e40) does not overflow Float32.
    prob_rev_mix = ODEProblem(
        (v, t, q, params) -> (v[1] = cos(t) - q[1]; nothing),
        (0.0f0, 0.5f0), 0.1f0, Float64[1.3])
    sol_rev_mix = integrate(prob_rev_mix, AVF4(3, Float64; evalpoint = :midpoint))
    @test sol_rev_mix.retcode === ReturnCode.Success
    @test eltype(sol_rev_mix.q[end]) === Float64

    t0_tiny = 1.0f-20
    h_tiny = 1.0f-21
    prob_rev_inv_ode = ODEProblem(
        (v, t, q, params) -> (v[1] = inv(t) - q[1]; nothing),
        (t0_tiny, t0_tiny + h_tiny), h_tiny, Float64[1.0])
    for ep in (:midpoint, :initial)
        sol_rev_inv = integrate(prob_rev_inv_ode, AVF4(3, Float64; evalpoint = ep);
            initialguess = NoInitialGuess(), f_reltol = 1e-12)
        @test sol_rev_inv.retcode === ReturnCode.Success
        @test eltype(sol_rev_inv.q[end]) === Float64
        @test isfinite(sol_rev_inv.q[end][1])
        @test isapprox(sol_rev_inv.q[end][1],
            1.0 + log(Float64(t0_tiny + h_tiny) / Float64(t0_tiny)); rtol = 1e-5)
    end

    prob_rev_inv_pode = PODEProblem(
        (v, t, q, p, params) -> (v[1] = inv(t) - q[1] + p[1]; nothing),
        (f, t, q, p, params) -> (f[1] = inv(t) - p[1]; nothing),
        (t0_tiny, t0_tiny + h_tiny), h_tiny, Float64[1.0], Float64[0.5])
    for ep in (:midpoint, :initial)
        sol_rev_inv_p = integrate(prob_rev_inv_pode, AVF4(3, Float64; evalpoint = ep);
            initialguess = NoInitialGuess(), f_reltol = 1e-12)
        @test sol_rev_inv_p.retcode === ReturnCode.Success
        @test eltype(sol_rev_inv_p.q[end]) === Float64
        @test eltype(sol_rev_inv_p.p[end]) === Float64
        @test isfinite(sol_rev_inv_p.q[end][1]) && isfinite(sol_rev_inv_p.p[end][1])
        @test isapprox(sol_rev_inv_p.p[end][1],
            0.5 + log(Float64(t0_tiny + h_tiny) / Float64(t0_tiny)); rtol = 1e-5)
    end

    # Allocation-free mixed-precision residual! (primal and nested outer Dual);
    # skipped where a run forces --check-bounds=yes.
    if Base.JLOptions().check_bounds == 0
        FD = GeometricIntegrators.Integrators.ForwardDiff
        @test min_allocated(collect, 1:4) > 0
        int_mix_o = GeometricIntegrator(
            prob_mix_init, AVF4(3, Float32; evalpoint = :midpoint))
        b_mix_o = zeros(Float32, 1)
        x_mix_o = Float32[0.5f0]
        ss_mix_o = (t = t0_big + 0.05, q = Float32[q0_mix])
        @test min_allocated(
            GeometricIntegratorsBase.residual!, b_mix_o, x_mix_o, ss_mix_o, ps_mix, int_mix_o) ==
              0

        TagM = typeof(FD.Tag(int_mix_o, Float32))
        DM1 = FD.Dual{TagM, Float32, 1}
        b_mix_od = zeros(DM1, 1)
        x_mix_od = DM1[FD.Dual{TagM}(0.5f0, 1.0f0)]
        @test min_allocated(
            GeometricIntegratorsBase.residual!, b_mix_od, x_mix_od, ss_mix_o, ps_mix, int_mix_o) ==
              0

        int_mix_p = GeometricIntegrator(
            prob_mix_pode, AVF4(3, Float32; evalpoint = :midpoint))
        b_mix_p = zeros(Float32, 2)
        x_mix_p = Float32[0.5f0, -0.3f0]
        ss_mix_p = (t = t0_big + 0.1, q = Float32[1.2f0], p = Float32[-0.5f0])
        @test min_allocated(
            GeometricIntegratorsBase.residual!, b_mix_p, x_mix_p, ss_mix_p, ps_mix, int_mix_p) ==
              0

        DM2 = FD.Dual{TagM, Float32, 2}
        b_mix_pd = zeros(DM2, 2)
        x_mix_pd = DM2[FD.Dual{TagM}(0.5f0, 1.0f0, 0.0f0),
            FD.Dual{TagM}(-0.3f0, 0.0f0, 1.0f0)]
        @test min_allocated(
            GeometricIntegratorsBase.residual!, b_mix_pd, x_mix_pd, ss_mix_p, ps_mix, int_mix_p) ==
              0

        # Float64 state + Float32 time allocation-free residual! (primal and nested outer Dual)
        int_rev_o = GeometricIntegrator(
            prob_rev_inv_ode, AVF4(3, Float64; evalpoint = :midpoint))
        b_rev_o = zeros(Float64, 1)
        x_rev_o = Float64[1.0e20]
        ss_rev_o = (t = t0_tiny + h_tiny, q = Float64[1.0])
        @test min_allocated(
            GeometricIntegratorsBase.residual!, b_rev_o, x_rev_o, ss_rev_o, nothing, int_rev_o) ==
              0
        @test isfinite(b_rev_o[1])

        TagR = typeof(FD.Tag(int_rev_o, Float64))
        DR1 = FD.Dual{TagR, Float64, 1}
        b_rev_od = zeros(DR1, 1)
        x_rev_od = DR1[FD.Dual{TagR}(1.0e20, 1.0)]
        @test min_allocated(
            GeometricIntegratorsBase.residual!, b_rev_od, x_rev_od, ss_rev_o, nothing, int_rev_o) ==
              0
        @test isfinite(FD.value(b_rev_od[1])) && isfinite(FD.partials(b_rev_od[1], 1))

        int_rev_p = GeometricIntegrator(
            prob_rev_inv_pode, AVF4(3, Float64; evalpoint = :midpoint))
        b_rev_p = zeros(Float64, 2)
        x_rev_p = Float64[1.0e20, 1.0e20]
        ss_rev_p = (t = t0_tiny + h_tiny, q = Float64[1.0], p = Float64[0.5])
        @test min_allocated(
            GeometricIntegratorsBase.residual!, b_rev_p, x_rev_p, ss_rev_p, nothing, int_rev_p) ==
              0
        @test all(isfinite, b_rev_p)

        DR2 = FD.Dual{TagR, Float64, 2}
        b_rev_pd = zeros(DR2, 2)
        x_rev_pd = DR2[FD.Dual{TagR}(1.0e20, 1.0, 0.0), FD.Dual{TagR}(1.0e20, 0.0, 1.0)]
        @test min_allocated(
            GeometricIntegratorsBase.residual!, b_rev_pd, x_rev_pd, ss_rev_p, nothing, int_rev_p) ==
              0
        @test all(isfinite ∘ FD.value, b_rev_pd)
        @test all(d -> isfinite(FD.partials(d, 1)) && isfinite(FD.partials(d, 2)), b_rev_pd)
    end
end

@testset "$(rpad("Decided numeric edges: empty, 1-element, non-finite, extreme scales",80))" begin
    # (a) Empty (0-DOF) ODEProblem
    prob_empty = ODEProblem((v, t, q, params) -> nothing, (0.0, 0.5), 0.1, Float64[])
    for method in (AverageVectorField(), AVF4(), AVF4(; evalpoint = :initial))
        sol = integrate(prob_empty, method)
        @test sol.retcode === ReturnCode.Success
        @test isempty(sol.q[end])
    end

    # (a) 1-element ODEProblem and 1+1 HODEProblem
    # Leading global truncation errors on q̇ = -λ q over [0, 1] with step h are
    # λ^3 h^2 / 12 (AverageVectorField) and λ^5 h^4 / 120 (AVF4).
    λ = 1.7
    h_1d = 0.05
    prob_1d = ODEProblem((v, t, q, params) -> (v[1] = -λ * q[1]; nothing),
        (0.0, 1.0), h_1d, [1.3])
    for (method, tol) in (
        (AverageVectorField(), 2 * λ^3 * h_1d^2 / 12),
        (AVF4(), 2 * λ^5 * h_1d^4 / 120)
    )
        sol = integrate(prob_1d, method)
        @test sol.retcode === ReturnCode.Success
        @test sol.q[end] != sol.q[0]
        @test isapprox(sol.q[end][1], 1.3 * exp(-λ); rtol = tol)
    end

    prob_1p1 = doublewell_hode(Float64; nsteps = 20, dt = 0.05)
    for method in (AverageVectorField(), AVF4())
        sol = integrate(prob_1p1, method)
        @test sol.retcode === ReturnCode.Success
        h0 = doublewell_h(0.0, sol.q[0], sol.p[0], nothing)
        drift = maximum(abs(doublewell_h(sol.t[n], sol.q[n], sol.p[n], nothing) - h0)
        for n in eachindex(sol.q)) / abs(h0)
        @test drift < 1e-13
    end

    # (b) Non-finite inputs (NaN, Inf, -Inf) via integrate! with on_failure = :warn
    for val in (NaN, Inf, -Inf)
        prob_nf = ODEProblem((v, t, q, params) -> (v[1] = -1.7 * q[1]; nothing),
            (0.0, 0.2), 0.1, [val])
        for method in (AverageVectorField(), AVF4())
            sol = GeometricSolution(prob_nf)
            int = GeometricIntegrator(prob_nf, method)
            rec = Vector{GS.SolverStatus{Float64}}(undef, ntime(sol))
            with_logger(NullLogger()) do
                integrate!(sol, int; on_failure = :warn, record = rec)
            end
            @test sol.retcode === ReturnCode.Unstable
            @test rec[1].code === GS.NONFINITE
        end
    end

    # (c) Extreme scales s = 3.7 * 10^±8 in Float32 and Float64 (linear & nonlinear oscillators)
    for T in (Float32, Float64)
        ω = T(1.3)
        dt = T(0.05)
        nsteps = 10
        T_end = T(nsteps) * dt
        tol = T === Float32 ? T(1e-5) : T(1e-12)

        # Reference unscaled nonlinear Duffing oscillator: q̇ = p, ṗ = -ω^2 q - q^3
        duffing_unit_hode = HODEProblem(
            (v, t, q, p, params) -> (v[1] = p[1]; nothing),
            (f, t, q, p, params) -> (f[1] = -ω^2 * q[1] - q[1]^3; nothing),
            (t, q, p, params) -> p[1]^2 / 2 + ω^2 * q[1]^2 / 2 + q[1]^4 / 4,
            (zero(T), T_end), dt, T[T(0.9)], T[T(0.3)])

        for method in (AverageVectorField(3, T), AVF4(3, T; evalpoint = :midpoint))
            sol_unit = integrate(duffing_unit_hode, method)
            @test sol_unit.retcode === ReturnCode.Success

            for exponent in (-8, 8)
                s = T(3.7) * T(10.0)^exponent

                # Scale-matched solver tolerance so both s = 3.7e-8 and s = 3.7e+8 are solved
                # to the same relative precision rather than hitting unscaled default f_abstol.
                s_opts = (f_abstol = T(16) * eps(T) * s, f_reltol = zero(T))

                # Rescaled linear harmonic ODE
                prob_harm = ODEProblem(
                    (v, t, q, params) -> (v[1] = ω * q[2]; v[2] = -ω * q[1]; nothing),
                    (zero(T), T_end), dt, T[s * T(1.1), s * T(0.4)])
                sol_harm = integrate(prob_harm, method; s_opts...)
                @test sol_harm.retcode === ReturnCode.Success
                @test eltype(sol_harm.q[end]) === T
                # Exact linear oscillator solution (compare rescaled against unscaled method run)
                prob_harm_unit = ODEProblem(
                    (v, t, q, params) -> (v[1] = ω * q[2]; v[2] = -ω * q[1]; nothing),
                    (zero(T), T_end), dt, T[T(1.1), T(0.4)])
                sol_harm_unit = integrate(prob_harm_unit, method)
                @test maximum(abs.(sol_harm.q[end] ./ s .- sol_harm_unit.q[end])) < tol

                # Rescaled nonlinear Duffing HODE (q̃ = q / s, p̃ = p / s)
                prob_duff = HODEProblem(
                    (v, t, q, p, params) -> (v[1] = p[1]; nothing),
                    (f, t, q, p, params) -> (
                        u = q[1] / s; f[1] = -ω^2 * q[1] - (u^2) * q[1]; nothing),
                    (t, q, p, params) -> p[1]^2 / 2 + ω^2 * q[1]^2 / 2 +
                                         ((q[1] / s)^2) * q[1]^2 / 4,
                    (zero(T), T_end), dt, T[s * T(0.9)], T[s * T(0.3)])
                sol_duff = integrate(prob_duff, method; s_opts...)
                @test sol_duff.retcode === ReturnCode.Success
                @test eltype(sol_duff.q[end]) === T
                @test eltype(sol_duff.p[end]) === T
                @test abs(sol_duff.q[end][1] / s - sol_unit.q[end][1]) < tol
                @test abs(sol_duff.p[end][1] / s - sol_unit.p[end][1]) < tol
            end
        end
    end

    # (c) Large-Jacobian / tiny-step Float32 check for AVF4:
    # Naive `h^2 * (J * (J * f̄))` underflows/overflows to `0 * Inf = NaN`, while
    # `(h * J) * ((h * J) * f̄)` keeps every intermediate finite and accurate.
    # Uses `NoInitialGuess()` because `default_iguess(::AVFMethod)` (`HermiteExtrapolation`)
    # reads history populated by `GeometricIntegratorsBase.default_extrapolation`
    # (`MidpointExtrapolation`), which squares `h` into `σ² = 0.0f0` at `h = 1.0f-26`,
    # and `f_reltol = 1.0f-6` because `||v|| ≈ 1.0f25` sits 25 orders above unscaled `eps(Float32)`.
    ω32 = 1.0f25
    h32 = 1.0f-26
    nsteps_stiff = 5
    T32 = Float32(nsteps_stiff) * h32
    θ = ω32 * T32
    q0_32 = Float32[1.1f0, 0.4f0]
    q_exact = Float32[
        cos(θ) * q0_32[1] + sin(θ) * q0_32[2],
        -sin(θ) * q0_32[1] + cos(θ) * q0_32[2]
    ]

    prob_stiff_ode = ODEProblem(
        (v, t, q, params) -> (v[1] = ω32 * q[2]; v[2] = -ω32 * q[1]; nothing),
        (0.0f0, T32), h32, q0_32)
    sol_stiff_ode = integrate(prob_stiff_ode, AVF4(3, Float32; evalpoint = :midpoint);
        initialguess = NoInitialGuess(), f_reltol = 1.0f-6)
    @test sol_stiff_ode.retcode === ReturnCode.Success
    @test all(isfinite, sol_stiff_ode.q[end])
    @test isapprox(sol_stiff_ode.q[end], q_exact; rtol = 1.0f-5)

    prob_stiff_pode = PODEProblem(
        (v, t, q, p, params) -> (v[1] = ω32 * p[1]; nothing),
        (f, t, q, p, params) -> (f[1] = -ω32 * q[1]; nothing),
        (0.0f0, T32), h32, Float32[q0_32[1]], Float32[q0_32[2]])
    sol_stiff_pode = integrate(prob_stiff_pode, AVF4(3, Float32; evalpoint = :midpoint);
        initialguess = NoInitialGuess(), f_reltol = 1.0f-6)
    @test sol_stiff_pode.retcode === ReturnCode.Success
    @test isfinite(sol_stiff_pode.q[end][1]) && isfinite(sol_stiff_pode.p[end][1])
    @test isapprox([sol_stiff_pode.q[end][1], sol_stiff_pode.p[end][1]], q_exact; rtol = 1.0f-5)
end

struct _AVFZeroBasedVec{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::_AVFZeroBasedVec) = size(v.data)
Base.axes(v::_AVFZeroBasedVec) = (0:(length(v.data) - 1),)
Base.getindex(v::_AVFZeroBasedVec, i::Int) = v.data[i + 1]
Base.setindex!(v::_AVFZeroBasedVec, val, i::Int) = (v.data[i + 1] = val; v)

struct _AVF4FreshODEOuterTag end
struct _AVF4FreshPODEOuterTag end

@testset "$(rpad("AVF4 nested AD callbacks, α = 0 fast path, aliasing, and shape guards",80))" begin
    FD = GeometricIntegrators.Integrators.ForwardDiff

    # Fresh-closure ForwardDiff.derivative callback on ODEProblem
    prob_fd_ode = ODEProblem(
        (v, t, q, p) -> (v[1] = FD.derivative(s -> sin(s * q[1]), t) - q[1]; nothing),
        (0.0, 0.5), 0.1, [1.2])
    sol_fd_ref = integrate(prob_fd_ode, AverageVectorField())
    sol_fd_avf4 = integrate(prob_fd_ode, AVF4())
    @test sol_fd_avf4.retcode === ReturnCode.Success
    @test isapprox(sol_fd_avf4.q[end][1], sol_fd_ref.q[end][1]; atol = 1e-3)

    # Non-autonomous ForwardDiff.gradient callback on HODEProblem
    H_na(z, t) = z[2]^2 / 2 + (z[1]^2 - 1)^2 / 4 + 0.1 * cos(t) * z[1]^2
    v_na!(v, t, q, p, ps) = (
        g = FD.gradient(z -> H_na(z, t), [q[1], p[1]]); v[1] = g[2]; nothing)
    f_na!(f, t, q, p, ps) = (
        g = FD.gradient(z -> H_na(z, t), [q[1], p[1]]); f[1] = -g[1]; nothing)
    prob_fd_hode = HODEProblem(
        v_na!, f_na!, (t, q, p, ps) -> H_na([q[1], p[1]], t),
        (0.0, 0.5), 0.1, [1.3], [0.4])
    sol_fd_h_ref = integrate(prob_fd_hode, AverageVectorField())
    sol_fd_h_avf4 = integrate(prob_fd_hode, AVF4())
    @test sol_fd_h_avf4.retcode === ReturnCode.Success
    @test isapprox(sol_fd_h_avf4.q[end][1], sol_fd_h_ref.q[end][1]; atol = 1e-2)
    @test isapprox(sol_fd_h_avf4.p[end][1], sol_fd_h_ref.p[end][1]; atol = 1e-2)

    # Fresh module-local outer Dual types exercise inner tag registration independently
    # for ODE and PODE components!, preventing an earlier ODE call from masking an
    # unregistered PODE tag in ForwardDiff's global tagcount table.
    TagO = typeof(FD.Tag(_AVF4FreshODEOuterTag(), Float64))
    STO = FD.Dual{TagO, Float64, 1}
    int_o_fd = GeometricIntegrator(prob_fd_ode, AVF4())
    ss_o_fd = (t = 0.1, q = [1.2])
    GeometricIntegratorsBase.components!([0.5], ss_o_fd, nothing, int_o_fd)
    w2_o_ref = copy(GeometricIntegratorsBase.cache(int_o_fd, Float64).w₂)
    x_ode_d = STO[FD.Dual{TagO}(0.5, 1.0)]
    GeometricIntegratorsBase.components!(x_ode_d, ss_o_fd, nothing, int_o_fd)
    w2_o_d = GeometricIntegratorsBase.cache(int_o_fd, STO).w₂
    @test all(isfinite, FD.value.(w2_o_d))
    @test all(isfinite, FD.partials.(w2_o_d, 1))
    @test isapprox(FD.value.(w2_o_d), w2_o_ref; rtol = 8 * eps(Float64))

    TagP = typeof(FD.Tag(_AVF4FreshPODEOuterTag(), Float64))
    STP = FD.Dual{TagP, Float64, 1}
    int_p_fd = GeometricIntegrator(prob_fd_hode, AVF4())
    ss_p_fd = (t = 0.1, q = [1.3], p = [0.4])
    GeometricIntegratorsBase.components!([0.5, -0.3], ss_p_fd, nothing, int_p_fd)
    C_p_ref = GeometricIntegratorsBase.cache(int_p_fd, Float64)
    w2q_p_ref = copy(C_p_ref.w₂q)
    w2p_p_ref = copy(C_p_ref.w₂p)
    x_pode_d = STP[FD.Dual{TagP}(0.5, 1.0), FD.Dual{TagP}(-0.3, 0.0)]
    GeometricIntegratorsBase.components!(x_pode_d, ss_p_fd, nothing, int_p_fd)
    C_p_d = GeometricIntegratorsBase.cache(int_p_fd, STP)
    @test all(isfinite, FD.value.(C_p_d.w₂q))
    @test all(isfinite, FD.partials.(C_p_d.w₂q, 1))
    @test all(isfinite, FD.value.(C_p_d.w₂p))
    @test all(isfinite, FD.partials.(C_p_d.w₂p, 1))
    @test isapprox(FD.value.(C_p_d.w₂q), w2q_p_ref; rtol = 8 * eps(Float64))
    @test isapprox(FD.value.(C_p_d.w₂p), w2p_p_ref; rtol = 8 * eps(Float64))

    # α == 0 skips both ForwardDiff JVP evaluations (ODE and PODE) and avoids 0 * Inf = NaN
    v_calls = Ref(0)
    f_calls = Ref(0)
    prob_cnt_ode = ODEProblem(
        (v, t, q, p) -> (v_calls[] += 1; v[1] = -q[1]; nothing),
        (0.0, 0.1), 0.1, [1.0])
    int_z_ode = GeometricIntegrator(prob_cnt_ode, AVF4(2; α = 0.0))
    b1 = zeros(1)
    v_calls[] = 0
    GeometricIntegratorsBase.residual!(b1, [0.0], (t = 0.1, q = [1.0]), nothing, int_z_ode)
    @test v_calls[] == 2

    prob_cnt_pode = PODEProblem(
        (v, t, q, p, ps) -> (v_calls[] += 1; v[1] = p[1]; nothing),
        (f, t, q, p, ps) -> (f_calls[] += 1; f[1] = -q[1]; nothing),
        (0.0, 0.1), 0.1, [1.0], [0.0])
    int_z_pode = GeometricIntegrator(prob_cnt_pode, AVF4(2; α = 0.0))
    b2 = zeros(2)
    v_calls[] = 0
    f_calls[] = 0
    GeometricIntegratorsBase.residual!(
        b2, [0.0, 0.0], (t = 0.1, q = [1.0], p = [0.0]), nothing, int_z_pode)
    @test v_calls[] == 2
    @test f_calls[] == 2

    prob_infd = ODEProblem(
        (v, t, q, p) -> (v[1] = -(q[1] >= 0 ? sqrt(q[1]) : -sqrt(-q[1])); nothing),
        (0.0, 0.1), 0.1, [0.0])
    int_infd = GeometricIntegrator(prob_infd, AVF4(2; α = 0.0, evalpoint = :initial))
    b_infd = zeros(1)
    GeometricIntegratorsBase.residual!(
        b_infd, [0.0], (t = 0.1, q = [0.0]), nothing, int_infd)
    @test all(isfinite, b_infd) && b_infd == [0.0]

    # Overlapping views and cache aliasing in residual! (ODE and PODE)
    prob_dw_ode = doublewell_ode(Float64; nsteps = 5)
    ss_ode = (t = 0.1, q = [1.3, 0.4])
    for m in (AverageVectorField(), AVF4())
        int_o = GeometricIntegrator(prob_dw_ode, m)
        b_ref = zeros(2)
        GeometricIntegratorsBase.residual!(b_ref, [0.5, -0.3], ss_ode, nothing, int_o)

        buf = [0.5, -0.3, 0.1]
        bv = @view buf[2:3]
        xv = @view buf[1:2]
        GeometricIntegratorsBase.residual!(bv, xv, ss_ode, nothing, int_o)
        @test bv == b_ref

        C = GeometricIntegratorsBase.cache(int_o, Float64)
        cache_fields = m isa AVF4 ? (C.q, C.v, C.v̄, C.q̂, C.w₁, C.w₂) : (C.q, C.v, C.v̄)
        for cf in cache_fields
            cf .= [0.5, -0.3]
            b_al = zeros(2)
            GeometricIntegratorsBase.residual!(b_al, cf, ss_ode, nothing, int_o)
            @test b_al == b_ref
        end

        # Wrong lengths throw DimensionMismatch without mutating b
        b_short = [42.0]
        @test_throws r"^DimensionMismatch: residual!: x has length 1, expected 2" GeometricIntegratorsBase.residual!(
            b_short, [0.5], ss_ode, nothing, int_o)
        @test b_short == [42.0]

        b_long = [42.0, 43.0, 44.0]
        @test_throws r"^DimensionMismatch: residual!: b has length 3, expected 2" GeometricIntegratorsBase.residual!(
            b_long, [0.5, -0.3], ss_ode, nothing, int_o)
        @test b_long == [42.0, 43.0, 44.0]

        # Non-1-based axes refused before mutation
        z_x = _AVFZeroBasedVec([0.5, -0.3])
        z_b = _AVFZeroBasedVec([7.0, 8.0])
        @test_throws r"^ArgumentError: offset arrays are not supported" GeometricIntegratorsBase.residual!(
            z_b, z_x, ss_ode, nothing, int_o)
        @test z_b.data == [7.0, 8.0]
    end

    prob_dw_p = PODEProblem(doublewell_v!, doublewell_f!, (0.0, 0.5), 0.1, [1.3], [0.4])
    ss_p = (t = 0.1, q = [1.3], p = [0.4])
    for m in (AverageVectorField(), AVF4())
        int_p = GeometricIntegrator(prob_dw_p, m)
        b_ref_p = zeros(2)
        GeometricIntegratorsBase.residual!(b_ref_p, [0.5, -0.3], ss_p, nothing, int_p)

        buf_p = [0.5, -0.3, 0.1]
        bv_p = @view buf_p[2:3]
        xv_p = @view buf_p[1:2]
        GeometricIntegratorsBase.residual!(bv_p, xv_p, ss_p, nothing, int_p)
        @test bv_p == b_ref_p

        b_wrong_p = [9.0, 10.0, 11.0]
        @test_throws r"^DimensionMismatch: residual!: x has length 3, expected 2" GeometricIntegratorsBase.residual!(
            b_wrong_p, [0.5, -0.3, 0.1], ss_p, nothing, int_p)
        @test b_wrong_p == [9.0, 10.0, 11.0]

        @test_throws r"^DimensionMismatch: residual!: b has length 3, expected 2" GeometricIntegratorsBase.residual!(
            b_wrong_p, [0.5, -0.3], ss_p, nothing, int_p)
        @test b_wrong_p == [9.0, 10.0, 11.0]
    end

    # Non-vector (2D Matrix) initial conditions refused with ArgumentError at cache construction
    prob_mat = ODEProblem((v, t, q, p) -> (v .= -q; nothing),
        (0.0, 0.2), 0.1, [1.0 2.0; 3.0 4.0])
    for m in (AverageVectorField(), AVF4())
        @test_throws r"^ArgumentError: AVF integrators require a 1D vector for q" GeometricIntegrator(
            prob_mat, m)
    end
    @test_throws r"^DimensionMismatch: AVF partitioned cache requires equal lengths" GeometricIntegrators.Integrators.AVFPODECache{Float64}(
        (q = [1.0, 2.0], p = [1.0]))
    @test_throws r"^DimensionMismatch: AVF partitioned cache requires equal lengths" GeometricIntegrators.Integrators.AVF4PODECache{Float64}(
        (q = [1.0, 2.0], p = [1.0]))
end
