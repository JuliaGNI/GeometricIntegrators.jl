using GeometricIntegrators
using GeometricBase: GeometricBase, issymmetric, nnodes
using GeometricIntegrators.Integrators: quadrature
using LinearAlgebra
using QuadratureRules
using Test

include("../helpers/allocations.jl")

struct _DGZeroBasedVec{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(v::_DGZeroBasedVec) = size(v.data)
Base.axes(v::_DGZeroBasedVec) = (0:(length(v.data) - 1),)
Base.getindex(v::_DGZeroBasedVec, i::Int) = v.data[i + 1]
Base.setindex!(v::_DGZeroBasedVec, val, i::Int) = (v.data[i + 1] = val; v)

struct _DGZeroBasedMat{T} <: AbstractMatrix{T}
    data::Matrix{T}
end
Base.size(m::_DGZeroBasedMat) = size(m.data)
Base.axes(m::_DGZeroBasedMat) = (0:(size(m.data, 1) - 1), 0:(size(m.data, 2) - 1))
Base.getindex(m::_DGZeroBasedMat, i::Int, j::Int) = m.data[i + 1, j + 1]

struct _DGFreshOuterTagGonzalez end
struct _DGFreshOuterTagGonzalezM end
struct _DGFreshOuterTagMeanValue end
struct _DGFreshOuterTagItohAbe end
struct _DGFreshOuterTagItohAbeSym end

# Quartic double-well + Henon-Heiles polynomial Hamiltonian (degree 4) on R^4
function _dg_H_poly4(z)
    z1, z2, z3, z4 = z[1], z[2], z[3], z[4]
    return (z3^2 + z4^2 + z1^2 + z2^2) / 2 + z1^2 * z2 - z2^3 / 3 + (z1^4 + z2^4) / 4
end

function _dg_∇H_poly4!(g, z)
    z1, z2, z3, z4 = z[1], z[2], z[3], z[4]
    g[1] = z1 + 2 * z1 * z2 + z1^3
    g[2] = z2 + z1^2 - z2^2 + z2^3
    g[3] = z3
    g[4] = z4
    return g
end

# 2D coupled quartic polynomial Hamiltonian (degree 4)
function _dg_H_poly2(z)
    z1, z2 = z[1], z[2]
    return (z1^2 + z2^2) / 2 + z1^2 * z2 - z2^3 / 3 + (z1^4 + z2^4) / 4
end

function _dg_∇H_poly2!(g, z)
    z1, z2 = z[1], z[2]
    g[1] = z1 + 2 * z1 * z2 + z1^3
    g[2] = z2 + z1^2 - z2^2 + z2^3
    return g
end

# 1D quartic polynomial Hamiltonian (degree 4)
_dg_H_poly1(z) = z[1]^2 / 2 - z[1]^3 / 3 + z[1]^4 / 4
_dg_∇H_poly1!(g, z) = (g[1] = z[1] - z[1]^2 + z[1]^3; g)

# Non-polynomial Hamiltonian on R^2
function _dg_H_nonpoly2(z)
    z1, z2 = z[1], z[2]
    T = typeof(z1)
    c = convert(T, 3 // 10)
    return z2^2 / 2 - cos(z1) + exp(c * z1 * z2)
end

function _dg_∇H_nonpoly2!(g, z)
    z1, z2 = z[1], z[2]
    T = typeof(z1)
    c = convert(T, 3 // 10)
    e = exp(c * z1 * z2)
    g[1] = sin(z1) + c * z2 * e
    g[2] = z2 + c * z1 * e
    return g
end

function _dg_central_fd_jacobian(f, z; ε = 1e-6)
    n = length(z)
    J = zeros(eltype(z), n, n)
    zp = copy(z)
    zm = copy(z)
    for j in 1:n
        zp .= z
        zm .= z
        zp[j] += ε
        zm[j] -= ε
        J[:, j] .= (f(zp) .- f(zm)) ./ (2 * ε)
    end
    return J
end

@testset "$(rpad("Discrete-gradient rule exports and hierarchy", 80))" begin
    exported = Set(names(GeometricIntegrators))
    for sym in (:AbstractDiscreteGradient, :discrete_gradient!, :GonzalezGradient,
        :MeanValueGradient, :AVFGradient, :ItohAbeGradient, :DiscreteGradientCache)
        @test sym in exported
        @test isdefined(GeometricIntegrators, sym)
    end
    @test GonzalezGradient <: AbstractDiscreteGradient
    @test MeanValueGradient <: AbstractDiscreteGradient
    @test AVFGradient === MeanValueGradient
    @test ItohAbeGradient <: AbstractDiscreteGradient
end

@testset "$(rpad("Discrete-gradient constructors, validation, traits, and equality", 80))" begin
    # GonzalezGradient valid constructors and traits
    dg_g = GonzalezGradient()
    @test dg_g isa GonzalezGradient
    @test issymmetric(dg_g) === true

    M_raw = [2.3 0.4; 0.4 0.7]
    dg_gm = GonzalezGradient(M_raw)
    @test dg_gm isa GonzalezGradient
    @test issymmetric(dg_gm) === true
    # Mutating caller matrix must not change stored metric
    M_raw[1, 1] = 99.0
    @test dg_gm.metric[1, 1] == 2.3

    d_raw = [2.5, 0.6]
    dg_gd = GonzalezGradient(Diagonal(d_raw))
    @test issymmetric(dg_gd) === true
    d_raw[1] = -5.0
    @test dg_gd.metric[1, 1] == 2.5

    S_raw = [2.0 0.3; 0.3 1.5]
    dg_gs = GonzalezGradient(Symmetric(S_raw))
    @test issymmetric(dg_gs) === true
    S_raw[1, 2] = 7.0
    @test dg_gs.metric[1, 2] == 0.3

    dg_g0 = GonzalezGradient(zeros(0, 0))
    @test size(dg_g0.metric) == (0, 0)

    # GonzalezGradient invalid inputs
    @test_throws r"^ArgumentError: GonzalezGradient metric matrix M must be square" GonzalezGradient(ones(2, 3))
    @test_throws r"^ArgumentError: GonzalezGradient metric matrix M must be square" GonzalezGradient(ones(3, 2))
    @test_throws r"^ArgumentError: GonzalezGradient metric matrix M must contain only finite" GonzalezGradient([1.0 NaN;
                                                                                                                0.0 1.0])
    @test_throws r"^ArgumentError: GonzalezGradient metric matrix M must contain only finite" GonzalezGradient([1.0 Inf;
                                                                                                                0.0 1.0])
    @test_throws r"^ArgumentError: GonzalezGradient metric matrix M must contain only finite" GonzalezGradient([1.0 -Inf;
                                                                                                                0.0 1.0])
    @test_throws r"^ArgumentError: offset arrays are not supported" GonzalezGradient(_DGZeroBasedMat([1.0 0.0;
                                                                                                      0.0 1.0]))
    @test_throws r"^ArgumentError: GonzalezGradient metric matrix M must have a concrete real element type" GonzalezGradient(ComplexF64[2.0 0.5im;
                                                                                                                                        -0.5im 3.0])
    @test_throws r"^ArgumentError: GonzalezGradient metric matrix M must have a concrete real element type" GonzalezGradient(Matrix{Any}([1.0 0.0;
                                                                                                                                          0.0 1.0]))
    @test_throws r"^ArgumentError: GonzalezGradient metric matrix M must have a concrete real element type" GonzalezGradient(Matrix{Real}([1.0 0.0;
                                                                                                                                           0.0 1.0]))

    # MeanValueGradient and AVFGradient valid constructors and traits
    dg_mv_def = MeanValueGradient()
    @test dg_mv_def isa MeanValueGradient
    @test AVFGradient() == dg_mv_def
    @test nnodes(dg_mv_def) == 2
    @test quadrature(dg_mv_def) == GaussLegendreQuadrature(2)
    @test issymmetric(dg_mv_def) === true

    for s in (Int32(2), UInt(3), BigInt(2))
        for T in (Float32, Float64, BigFloat)
            dg_mv = MeanValueGradient(s, T)
            @test nnodes(dg_mv) == Int(s)
            @test eltype(QuadratureRules.nodes(quadrature(dg_mv))) === T
            @test issymmetric(dg_mv) === true
            @test AVFGradient(s, T) == dg_mv
        end
    end

    # Mutation isolation for QuadratureRule inputs
    cs_mut = [0.0, 1.0]
    bs_mut = [0.5, 0.5]
    dg_mv_mut = MeanValueGradient(QuadratureRule(1, cs_mut, bs_mut))
    cs_mut[1] = 0.25
    bs_mut[1] = 0.1
    @test QuadratureRules.nodes(quadrature(dg_mv_mut)) == [0.0, 1.0]
    @test QuadratureRules.weights(quadrature(dg_mv_mut)) == [0.5, 0.5]
    @test issymmetric(dg_mv_mut) === true

    # Asymmetric quadrature rules
    dg_mv_asym1 = MeanValueGradient(QuadratureRule(1, [0.0], [1.0]))
    @test issymmetric(dg_mv_asym1) === false
    @test nnodes(dg_mv_asym1) == 1
    dg_mv_asym3 = MeanValueGradient(
        QuadratureRule(2, [0.0, 0.5, 0.75], [0.125, 0.625, 0.25]))
    @test issymmetric(dg_mv_asym3) === false
    @test nnodes(dg_mv_asym3) == 3

    # MeanValueGradient invalid stage counts, types, and quadrature rules
    for bad_s in (true, false, 0, -1, Int128(typemax(Int)) + 1)
        @test_throws r"^ArgumentError: number of quadrature nodes s must be" MeanValueGradient(bad_s)
    end
    for bad_T in (Real, AbstractFloat, Int, Bool)
        @test_throws r"^ArgumentError: element type T must be a concrete AbstractFloat" MeanValueGradient(
            2, bad_T)
    end
    @test_throws r"^ArgumentError: quadrature order must be ≥ 1" MeanValueGradient(QuadratureRule(
        0, [0.5], [1.0]))
    @test_throws r"^ArgumentError: quadrature order must be ≥ 1" MeanValueGradient(QuadratureRule(
        -1, [0.5], [1.0]))
    @test_throws r"^ArgumentError: quadrature nodes must be finite" MeanValueGradient(QuadratureRule(
        1, [NaN], [1.0]))
    @test_throws r"^ArgumentError: quadrature nodes must be finite" MeanValueGradient(QuadratureRule(
        1, [Inf], [1.0]))
    @test_throws r"^ArgumentError: quadrature nodes must lie in \[0, 1\]" MeanValueGradient(QuadratureRule(
        1, [-0.1, 0.5], [0.5, 0.5]))
    @test_throws r"^ArgumentError: quadrature nodes must lie in \[0, 1\]" MeanValueGradient(QuadratureRule(
        1, [0.5, 1.1], [0.5, 0.5]))
    @test_throws r"^ArgumentError: quadrature weights must be finite" MeanValueGradient(QuadratureRule(
        1, [0.5], [NaN]))
    @test_throws r"^ArgumentError: quadrature weights must sum to 1" MeanValueGradient(QuadratureRule(
        1, [0.5], [0.9]))
    @test_throws r"^ArgumentError: quadrature weights must sum to 1" MeanValueGradient(QuadratureRule(
        1, [0.5], [1.1]))

    # ItohAbeGradient valid constructors and traits
    dg_ia = ItohAbeGradient()
    dg_ia_f = ItohAbeGradient(; symmetric = false)
    dg_ia_t = ItohAbeGradient(; symmetric = true)
    @test issymmetric(dg_ia) === false
    @test issymmetric(dg_ia_f) === false
    @test issymmetric(dg_ia_t) === true

    # DiscreteGradientCache constructors and validation
    for dg in (dg_g, dg_mv_def, dg_ia, dg_ia_t)
        C1 = DiscreteGradientCache(dg, [1.0, 2.0])
        C2 = DiscreteGradientCache(dg, Float64, 2)
        @test C1 isa DiscreteGradientCache{Float64}
        @test C2 isa DiscreteGradientCache{Float64}
        @test length(C1.buf1) == 2
        C0 = DiscreteGradientCache(dg, Float32, 0)
        @test C0 isa DiscreteGradientCache{Float32}
        @test isempty(C0.buf1)
        Cbf = DiscreteGradientCache(dg, BigFloat, 3)
        @test Cbf isa DiscreteGradientCache{BigFloat}
        @test all(iszero, Cbf.buf1)
    end
    @test_throws r"^ArgumentError: DiscreteGradientCache length n must be" DiscreteGradientCache(
        dg_g, Float64, -1)
    @test_throws r"^ArgumentError: DiscreteGradientCache length n must be" DiscreteGradientCache(
        dg_g, Float64, true)
    @test_throws r"^ArgumentError: DiscreteGradientCache length n must be" DiscreteGradientCache(
        dg_g, Float64, Int128(typemax(Int)) + 1)
    @test_throws r"^ArgumentError: DiscreteGradientCache element type ST must be concrete" DiscreteGradientCache(
        dg_g, Real, 2)
    @test_throws r"^ArgumentError: DiscreteGradientCache element type ST must be a Real type" DiscreteGradientCache(
        dg_g, String, 2)
    @test_throws r"^ArgumentError: DiscreteGradientCache element type ST must be a Real type" DiscreteGradientCache(
        dg_g, ComplexF64, 2)
    @test_throws r"^ArgumentError: DiscreteGradientCache state vector z₀ must have a concrete Real element type" DiscreteGradientCache(
        dg_g, Any[1.0, 2.0])
    @test_throws r"^ArgumentError: DiscreteGradientCache state vector z₀ must have a concrete Real element type" DiscreteGradientCache(
        dg_g, Real[1.0, 2.0])
    @test !hasmethod(DiscreteGradientCache, Tuple{Type{Float64}, Int})
    @test_throws r"^ArgumentError: offset arrays are not supported" DiscreteGradientCache(
        dg_g, _DGZeroBasedVec([1.0, 2.0]))
    @test_throws r"^DimensionMismatch: DiscreteGradientCache length 3 does not match GonzalezGradient metric size" DiscreteGradientCache(
        dg_gm, Float64, 3)

    # == / isequal / hash / Set contracts
    @test GonzalezGradient() == GonzalezGradient()
    @test isequal(GonzalezGradient(), GonzalezGradient())
    @test hash(GonzalezGradient()) == hash(GonzalezGradient())
    @test length(Set([GonzalezGradient(), GonzalezGradient()])) == 1
    @test GonzalezGradient() != dg_gm

    dg_diag = GonzalezGradient(Diagonal([2.0, 3.0]))
    dg_dense = GonzalezGradient([2.0 0.0; 0.0 3.0])
    @test dg_diag == dg_dense
    @test isequal(dg_diag, dg_dense)
    @test hash(dg_diag) == hash(dg_dense)
    @test length(Set([dg_diag, dg_dense])) == 1
    @test dg_diag != dg_gm

    dg_mv_neg0 = MeanValueGradient(QuadratureRule(1, [-0.0, 1.0], [0.5, 0.5]))
    dg_mv_pos0 = MeanValueGradient(QuadratureRule(1, [0.0, 1.0], [0.5, 0.5]))
    @test dg_mv_neg0 == dg_mv_pos0
    @test isequal(dg_mv_neg0, dg_mv_pos0)
    @test hash(dg_mv_neg0) == hash(dg_mv_pos0)
    @test length(Set([dg_mv_neg0, dg_mv_pos0])) == 1

    dg_mv_wneg0 = MeanValueGradient(QuadratureRule(1, [0.0, 0.5, 1.0], [-0.0, 1.0, 0.0]))
    dg_mv_wpos0 = MeanValueGradient(QuadratureRule(1, [0.0, 0.5, 1.0], [0.0, 1.0, 0.0]))
    @test dg_mv_wneg0 == dg_mv_wpos0
    @test isequal(dg_mv_wneg0, dg_mv_wpos0)
    @test hash(dg_mv_wneg0) == hash(dg_mv_wpos0)
    @test length(Set([dg_mv_wneg0, dg_mv_wpos0])) == 1

    @test dg_ia == dg_ia_f
    @test isequal(dg_ia, dg_ia_f)
    @test hash(dg_ia) == hash(dg_ia_f)
    @test dg_ia != dg_ia_t
    @test length(Set([dg_ia, dg_ia_f, dg_ia_t])) == 2
end

@testset "$(rpad("Discrete chain rule, consistency, symmetry, metric, H0, and 5-arg overloads", 80))" begin
    # 4D polynomial Hamiltonian
    z0_4 = [0.65, -0.45, 1.15, -0.85]
    z1_4 = [1.10, 0.35, 0.40, 0.25]
    M_4 = Symmetric([2.4 0.3 -0.2 0.1; 0.3 0.8 0.15 -0.05; -0.2 0.15 1.7 0.25;
                     0.1 -0.05 0.25 3.1])
    rules_4 = (
        GonzalezGradient(),
        GonzalezGradient(M_4),
        MeanValueGradient(GaussLegendreQuadrature(3)),
        ItohAbeGradient(),
        ItohAbeGradient(; symmetric = true)
    )

    g_mid_4 = _dg_∇H_poly4!(zeros(4), (z0_4 .+ z1_4) ./ 2)
    g_z0_4 = _dg_∇H_poly4!(zeros(4), z0_4)
    H0_4 = _dg_H_poly4(z0_4)
    H1_4 = _dg_H_poly4(z1_4)
    Δ_4 = z1_4 .- z0_4

    ∇̄_gonz_4 = zeros(4)
    ∇̄_gonzM_4 = zeros(4)

    for dg in rules_4
        ∇̄ = zeros(4)
        ret = discrete_gradient!(∇̄, z0_4, z1_4, _dg_H_poly4, _dg_∇H_poly4!, dg)
        @test ret === ∇̄

        # Discrete chain rule
        dcr_err = abs(dot(∇̄, Δ_4) - (H1_4 - H0_4))
        @test dcr_err < 64 * eps(Float64) * (abs(H1_4) + abs(H0_4) + 1)

        # Consistency at z1 == z0
        ∇̄_eq = zeros(4)
        ret_eq = discrete_gradient!(∇̄_eq, z0_4, z0_4, _dg_H_poly4, _dg_∇H_poly4!, dg)
        @test ret_eq === ∇̄_eq
        @test isapprox(∇̄_eq, g_z0_4; rtol = 8 * eps(Float64), atol = 8 * eps(Float64))

        # Symmetry / asymmetry
        ∇̄_rev = zeros(4)
        discrete_gradient!(∇̄_rev, z1_4, z0_4, _dg_H_poly4, _dg_∇H_poly4!, dg)
        if issymmetric(dg)
            @test isapprox(∇̄, ∇̄_rev; rtol = 16 * eps(Float64), atol = 16 * eps(Float64))
        else
            @test norm(∇̄ - ∇̄_rev) > 1e-2
        end

        # 5-arg H-only ForwardDiff fallback matches 6-arg
        ∇̄_fd = zeros(4)
        ret_fd = discrete_gradient!(∇̄_fd, z0_4, z1_4, _dg_H_poly4, dg)
        @test ret_fd === ∇̄_fd
        @test isapprox(∇̄_fd, ∇̄; rtol = 32 * eps(Float64), atol = 32 * eps(Float64))

        # H0 keyword matches without H0
        ∇̄_h0 = zeros(4)
        discrete_gradient!(∇̄_h0, z0_4, z1_4, _dg_H_poly4, _dg_∇H_poly4!, dg; H0 = H0_4)
        @test isapprox(∇̄_h0, ∇̄; rtol = 8 * eps(Float64), atol = 8 * eps(Float64))

        if dg isa GonzalezGradient && dg.metric === nothing
            ∇̄_gonz_4 .= ∇̄
        elseif dg isa GonzalezGradient
            ∇̄_gonzM_4 .= ∇̄
        end
    end

    # Gonzalez rank-one correction is active and metric-weighted
    @test norm(∇̄_gonz_4 - g_mid_4) > 1e-3
    @test norm(∇̄_gonzM_4 - ∇̄_gonz_4) > 1e-3
    corr_M = ∇̄_gonzM_4 - g_mid_4
    MΔ = M_4 * Δ_4
    @test isapprox(corr_M / norm(corr_M), sign(dot(corr_M, MΔ)) * MΔ / norm(MΔ); rtol = 1e-12)

    # 5-arg MeanValueGradient ∇H!-only overload matches 6-arg
    dg_mv3 = MeanValueGradient(GaussLegendreQuadrature(3))
    ∇̄_mv6 = discrete_gradient!(zeros(4), z0_4, z1_4, _dg_H_poly4, _dg_∇H_poly4!, dg_mv3)
    ∇̄_mv5 = zeros(4)
    ret_mv5 = discrete_gradient!(∇̄_mv5, z0_4, z1_4, _dg_∇H_poly4!, dg_mv3)
    @test ret_mv5 === ∇̄_mv5
    @test isapprox(∇̄_mv5, ∇̄_mv6; rtol = 8 * eps(Float64), atol = 8 * eps(Float64))

    # 5-arg MeanValueGradient disambiguation: H with default parameter or varargs, and H0 guard
    H_def(z, p = one(eltype(z))) = p * (z[1]^2 + z[2]^2) / 2
    H_va(z, args...) = (z[1]^2 + z[2]^2) / 2
    ∇H_quad2!(g, z) = (g[1] = z[1]; g[2] = z[2]; g)
    ∇H_quad2_opt!(g, z, p = one(eltype(z))) = (g[1] = p * z[1]; g[2] = p * z[2]; g)
    for T in (Float32, Float64)
        z0_d = T[0.5, -0.3]
        z1_d = T[1.2, 0.4]
        exp_d = (z0_d .+ z1_d) ./ 2
        dg_mv_t = MeanValueGradient(3, T)
        @test isapprox(
            discrete_gradient!(zeros(T, 2), z0_d, z1_d, H_def, dg_mv_t),
            exp_d; rtol = 16 * eps(T))
        @test isapprox(
            discrete_gradient!(zeros(T, 2), z0_d, z1_d, H_va, dg_mv_t),
            exp_d; rtol = 16 * eps(T))
        @test isapprox(
            discrete_gradient!(zeros(T, 2), z0_d, z1_d, H_def, dg_mv_t; H0 = H_def(z0_d)),
            exp_d; rtol = 16 * eps(T))
        @test isapprox(
            discrete_gradient!(zeros(T, 2), z0_d, z1_d, ∇H_quad2_opt!, dg_mv_t),
            exp_d; rtol = 16 * eps(T))
        sent_d = T[7.0, -3.0]
        ∇̄_h0_bad = copy(sent_d)
        @test_throws r"^ArgumentError: discrete_gradient!: H0 is not accepted with 5-argument ∇H!" discrete_gradient!(
            ∇̄_h0_bad, z0_d, z1_d, ∇H_quad2!, dg_mv_t; H0 = T(0.17))
        @test ∇̄_h0_bad == sent_d
    end

    # 5-arg MeanValueGradient ∇H!-only across Float32, BigFloat, aliasing, and guards
    for T in (Float32, BigFloat)
        z0_t = T[65 // 100, -45 // 100, 115 // 100, -85 // 100]
        z1_t = T[11 // 10, 35 // 100, 4 // 10, 25 // 100]
        dg_mv_t = MeanValueGradient(3, T)
        ∇̄_t5 = discrete_gradient!(zeros(T, 4), z0_t, z1_t, _dg_∇H_poly4!, dg_mv_t)
        @test eltype(∇̄_t5) === T
        dcr_t5 = abs(dot(∇̄_t5, z1_t - z0_t) - (_dg_H_poly4(z1_t) - _dg_H_poly4(z0_t)))
        @test dcr_t5 <
              64 * eps(T) * (abs(_dg_H_poly4(z1_t)) + abs(_dg_H_poly4(z0_t)) + one(T))
        if T === BigFloat
            @test dcr_t5 < BigFloat("1e-60")
        end
    end
    a_mv5 = copy(z0_4)
    discrete_gradient!(a_mv5, a_mv5, z1_4, _dg_∇H_poly4!, dg_mv3)
    @test a_mv5 == ∇̄_mv6
    b_mv5 = copy(z1_4)
    discrete_gradient!(b_mv5, z0_4, b_mv5, _dg_∇H_poly4!, dg_mv3)
    @test b_mv5 == ∇̄_mv6
    sent_mv = [11.0, 22.0, 33.0]
    ∇̄_mv_bad = copy(sent_mv)
    @test_throws r"^DimensionMismatch: discrete_gradient!: output ∇̄ has length 3, expected 4" discrete_gradient!(
        ∇̄_mv_bad, z0_4, z1_4, _dg_∇H_poly4!, dg_mv3)
    @test ∇̄_mv_bad == sent_mv
    @test_throws r"^ArgumentError: offset arrays are not supported" discrete_gradient!(
        zeros(4), _DGZeroBasedVec(copy(z0_4)), z1_4, _dg_∇H_poly4!, dg_mv3)

    # H0 reuse reduces H evaluations
    for dg in (GonzalezGradient(), GonzalezGradient(M_4))
        h_calls = Ref(0)
        H_counted(z) = (h_calls[] += 1; _dg_H_poly4(z))
        ∇̄_a = discrete_gradient!(zeros(4), z0_4, z1_4, H_counted, _dg_∇H_poly4!, dg)
        @test h_calls[] == 2
        h_calls[] = 0
        ∇̄_b = discrete_gradient!(
            zeros(4), z0_4, z1_4, H_counted, _dg_∇H_poly4!, dg; H0 = H0_4)
        @test h_calls[] == 1
        @test isapprox(∇̄_a, ∇̄_b; rtol = 8 * eps(Float64))
    end
    for dg in (ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
        h_calls = Ref(0)
        H_counted(z) = (h_calls[] += 1; _dg_H_poly4(z))
        ∇̄_a = discrete_gradient!(zeros(4), z0_4, z1_4, H_counted, _dg_∇H_poly4!, dg)
        calls_no_h0 = h_calls[]
        h_calls[] = 0
        ∇̄_b = discrete_gradient!(
            zeros(4), z0_4, z1_4, H_counted, _dg_∇H_poly4!, dg; H0 = H0_4)
        @test h_calls[] == calls_no_h0 - 1
        @test isapprox(∇̄_a, ∇̄_b; rtol = 8 * eps(Float64))
    end
    # 1D Itoh-Abe with H0 evaluates H only once (at z1)
    for dg in (ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
        h_calls = Ref(0)
        H1_counted(z) = (h_calls[] += 1; _dg_H_poly1(z))
        discrete_gradient!(zeros(1), [0.4], [1.1], H1_counted, _dg_∇H_poly1!, dg;
            H0 = _dg_H_poly1([0.4]))
        @test h_calls[] == 1
    end

    # 2D non-polynomial Hamiltonian: exact rules + MeanValueGradient convergence order
    z0_2 = [0.75, -0.55]
    z1_2 = [1.35, 0.45]
    M_2 = [2.3 0.4; 0.4 0.7]
    H0_2 = _dg_H_nonpoly2(z0_2)
    H1_2 = _dg_H_nonpoly2(z1_2)
    Δ_2 = z1_2 .- z0_2
    g_z0_2 = _dg_∇H_nonpoly2!(zeros(2), z0_2)

    for dg in (GonzalezGradient(), GonzalezGradient(M_2),
        ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
        ∇̄ = discrete_gradient!(zeros(2), z0_2, z1_2, _dg_H_nonpoly2, _dg_∇H_nonpoly2!, dg)
        @test abs(dot(∇̄, Δ_2) - (H1_2 - H0_2)) <
              64 * eps(Float64) * (abs(H1_2) + abs(H0_2) + 1)
        ∇̄_eq = discrete_gradient!(
            zeros(2), z0_2, z0_2, _dg_H_nonpoly2, _dg_∇H_nonpoly2!, dg)
        @test isapprox(∇̄_eq, g_z0_2; rtol = 8 * eps(Float64), atol = 8 * eps(Float64))
        ∇̄_rev = discrete_gradient!(
            zeros(2), z1_2, z0_2, _dg_H_nonpoly2, _dg_∇H_nonpoly2!, dg)
        if issymmetric(dg)
            @test isapprox(∇̄, ∇̄_rev; rtol = 16 * eps(Float64), atol = 16 * eps(Float64))
        else
            @test norm(∇̄ - ∇̄_rev) > 1e-2
        end
    end

    # MeanValueGradient(s) convergence on non-polynomial H: order 2s for ∇̄H and 2s+1 for DCR
    dir_2 = [0.6, 0.8]
    hs = [0.4, 0.2, 0.1]
    for s in (1, 2, 3)
        dg_s = MeanValueGradient(s)
        dg_ref = MeanValueGradient(10)
        grad_errs = Float64[]
        dcr_errs = Float64[]
        for h in hs
            z1_h = z0_2 .+ h .* dir_2
            ∇̄_s = discrete_gradient!(
                zeros(2), z0_2, z1_h, _dg_H_nonpoly2, _dg_∇H_nonpoly2!, dg_s)
            ∇̄_ref = discrete_gradient!(
                zeros(2), z0_2, z1_h, _dg_H_nonpoly2, _dg_∇H_nonpoly2!, dg_ref)
            push!(grad_errs, norm(∇̄_s - ∇̄_ref))
            push!(dcr_errs, abs(dot(∇̄_s, z1_h - z0_2) - (_dg_H_nonpoly2(z1_h) - H0_2)))
        end
        rate_grad = log2(grad_errs[end - 1] / grad_errs[end])
        rate_dcr = log2(dcr_errs[end - 1] / dcr_errs[end])
        @test rate_grad > 2 * s - 0.15
        @test rate_dcr > 2 * s + 1 - 0.15
    end
    # DCR defect decreases rapidly with stage count s
    dcr_by_s = [begin
                    ∇̄_s = discrete_gradient!(
                        zeros(2), z0_2, z1_2, _dg_H_nonpoly2, _dg_∇H_nonpoly2!,
                        MeanValueGradient(s))
                    abs(dot(∇̄_s, Δ_2) - (H1_2 - H0_2))
                end
                for s in 1:4]
    for k in 1:3
        @test dcr_by_s[k + 1] < 0.05 * dcr_by_s[k]
    end
end

@testset "$(rpad("ForwardDiff.Dual composability, nested AD, and cached allocations", 80))" begin
    FD = GeometricIntegrators.Integrators.ForwardDiff
    z0_4 = [0.65, -0.45, 1.15, -0.85]
    z1_4 = [1.10, 0.35, 0.40, 0.25]
    M_4 = Symmetric([2.4 0.3 -0.2 0.1; 0.3 0.8 0.15 -0.05; -0.2 0.15 1.7 0.25;
                     0.1 -0.05 0.25 3.1])
    rules_4 = (
        GonzalezGradient(),
        GonzalezGradient(M_4),
        MeanValueGradient(3),
        ItohAbeGradient(),
        ItohAbeGradient(; symmetric = true)
    )

    H_hess_0 = FD.hessian(_dg_H_poly4, z0_4)
    J_ia_limit = Matrix(LowerTriangular(H_hess_0)) - Diagonal(H_hess_0) / 2

    # Jacobian at z1 != z0 and at coincident point z1 == z0
    for dg in rules_4
        J_neq = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z1_4)
        J_fd = _dg_central_fd_jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z1_4; ε = 1e-6)
        @test all(isfinite, J_neq)
        @test maximum(abs.(J_neq .- J_fd)) < 1e-6

        J_eq = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z0_4)
        @test all(isfinite, J_eq)
        J_expected = issymmetric(dg) ? H_hess_0 / 2 : J_ia_limit
        @test isapprox(J_eq, J_expected; rtol = 32 * eps(Float64), atol = 32 * eps(Float64))
    end

    # Float32 ForwardDiff.jacobian at z1 != z0 and z1 == z0
    z0_f32 = Float32.(z0_4)
    z1_f32 = Float32.(z1_4)
    M_f32 = Symmetric(Float32.(Matrix(M_4)))
    H_hess_f32 = FD.hessian(_dg_H_poly4, z0_f32)
    J_ia_f32 = Matrix(LowerTriangular(H_hess_f32)) - Diagonal(H_hess_f32) / 2
    for dg in (GonzalezGradient(), GonzalezGradient(M_f32), MeanValueGradient(3, Float32),
        ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
        J_neq = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_f32, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z1_f32)
        J_fd = _dg_central_fd_jacobian(
            z -> discrete_gradient!(similar(z), z0_f32, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z1_f32; ε = 1.0f-3)
        @test all(isfinite, J_neq)
        # Central FD bound: 8 * (ε^2 + eps(Float32) / ε) ≈ 9.6e-4 < 1.0f-3 for ε = 1f-3
        @test maximum(abs.(J_neq .- J_fd)) < 1.0f-3

        J_eq = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_f32, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z0_f32)
        @test all(isfinite, J_eq)
        J_expected = issymmetric(dg) ? H_hess_f32 / 2 : J_ia_f32
        @test isapprox(J_eq, J_expected; rtol = 32 * eps(Float32), atol = 32 * eps(Float32))
    end

    # 5-arg MeanValueGradient ∇H!-only ForwardDiff.jacobian at z1 != z0 and z1 == z0
    dg_mv3_ad = MeanValueGradient(3)
    J_mv5_neq = FD.jacobian(
        z -> discrete_gradient!(similar(z), z0_4, z, _dg_∇H_poly4!, dg_mv3_ad), z1_4)
    J_mv6_neq = FD.jacobian(
        z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, _dg_∇H_poly4!, dg_mv3_ad),
        z1_4)
    @test isapprox(J_mv5_neq, J_mv6_neq; rtol = 8 * eps(Float64), atol = 8 * eps(Float64))
    J_mv5_eq = FD.jacobian(
        z -> discrete_gradient!(similar(z), z0_4, z, _dg_∇H_poly4!, dg_mv3_ad), z0_4)
    @test isapprox(J_mv5_eq, H_hess_0 / 2; rtol = 32 * eps(Float64), atol = 32 *
                                                                            eps(Float64))

    # ForwardDiff.Dual non-finite propagation writes NaN to both values and partials
    z0_nf = [0.75, -0.55]
    for bad in (NaN, Inf, -Inf)
        for dg in (GonzalezGradient(), GonzalezGradient([2.3 0.4; 0.4 0.7]),
            MeanValueGradient(3), ItohAbeGradient(; symmetric = true))
            J_bad = FD.jacobian(
                z -> discrete_gradient!(
                    similar(z), z0_nf, z, _dg_H_poly2, _dg_∇H_poly2!, dg),
                [0.5, bad])
            @test all(isnan, J_bad)
        end
        J_bad_ia2 = FD.jacobian(
            z -> discrete_gradient!(
                similar(z), z0_nf, z, _dg_H_poly2, _dg_∇H_poly2!, ItohAbeGradient()),
            [0.5, bad])
        @test all(isnan, J_bad_ia2[2, :])
        J_bad_ia1 = FD.jacobian(
            z -> discrete_gradient!(
                similar(z), z0_nf, z, _dg_H_poly2, _dg_∇H_poly2!, ItohAbeGradient()),
            [bad, 0.5])
        @test all(isnan, J_bad_ia1)
    end

    # Equal Dual inputs z0 === z1 preserve exact Hessian-vector product ∂(∇H(z))/∂z
    for dg in (MeanValueGradient(3), ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
        J_diag = FD.jacobian(
            z -> discrete_gradient!(similar(z), z, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z0_4)
        @test isapprox(J_diag, H_hess_0; rtol = 32 * eps(Float64), atol = 32 * eps(Float64))
    end

    # Partial coordinate match (z1[1] == z0[1] and z1[3] == z0[3]) for ItohAbeGradient
    # Reference uses BigFloat central differences so second-difference cancellation at Δi = 0
    # stays far below Float64 rounding.
    z1_partial = [z0_4[1], 0.35, z0_4[3], 0.25]
    z0_bf = BigFloat.(z0_4)
    z1_part_bf = BigFloat.(z1_partial)
    for dg in (ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
        J_part = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z1_partial)
        J_part_ref = Float64.(_dg_central_fd_jacobian(
            z -> discrete_gradient!(similar(z), z0_bf, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z1_part_bf; ε = BigFloat("1e-20")))
        @test all(isfinite, J_part)
        @test isapprox(J_part, J_part_ref; rtol = 32 * eps(Float64), atol = 32 *
                                                                            eps(Float64))
    end

    # Nested ForwardDiff: ∇H! calls FD.gradient! and 5-arg H-only fallback inside FD.jacobian
    ∇H_fd_inner!(g, z) = FD.gradient!(g, _dg_H_poly4, z)
    outer_tags = (
        _DGFreshOuterTagGonzalez,
        _DGFreshOuterTagGonzalezM,
        _DGFreshOuterTagMeanValue,
        _DGFreshOuterTagItohAbe,
        _DGFreshOuterTagItohAbeSym
    )
    for (dg, TagMarker) in zip(rules_4, outer_tags)
        J_ref = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z1_4)
        J_nested_grad = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, ∇H_fd_inner!, dg),
            z1_4)
        @test all(isfinite, J_nested_grad)
        @test isapprox(J_nested_grad, J_ref; rtol = 32 * eps(Float64), atol = 32 *
                                                                              eps(Float64))

        J_nested_5arg = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, dg),
            z1_4)
        @test all(isfinite, J_nested_5arg)
        @test isapprox(J_nested_5arg, J_ref; rtol = 32 * eps(Float64), atol = 32 *
                                                                              eps(Float64))

        J_nested_5arg_eq = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, dg),
            z0_4)
        J_expected = issymmetric(dg) ? H_hess_0 / 2 : J_ia_limit
        @test all(isfinite, J_nested_5arg_eq)
        @test isapprox(J_nested_5arg_eq, J_expected; rtol = 32 * eps(Float64), atol = 32 *
                                                                                      eps(Float64))

        # Fresh test-local outer Dual type per rule dispatch
        TagO = typeof(FD.Tag(TagMarker(), Float64))
        STO = FD.Dual{TagO, Float64, 1}
        z1_d = STO[FD.Dual{TagO}(z1_4[k], k == 1 ? 1.0 : 0.0) for k in 1:4]
        ∇̄_d = similar(z1_d)
        discrete_gradient!(∇̄_d, z0_4, z1_d, _dg_H_poly4, dg)
        @test all(isfinite, FD.value.(∇̄_d))
        @test all(isfinite, FD.partials.(∇̄_d, 1))
        @test isapprox(FD.partials.(∇̄_d, 1), J_ref[:, 1]; rtol = 32 * eps(Float64), atol = 32 *
                                                                                           eps(Float64))
    end

    # Primal cache passed through ForwardDiff.jacobian still succeeds cleanly
    for dg in rules_4
        C_primal = DiscreteGradientCache(dg, z0_4)
        J_cached_ad = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, _dg_∇H_poly4!, dg;
                cache = C_primal),
            z1_4)
        J_ref = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_4, z, _dg_H_poly4, _dg_∇H_poly4!, dg),
            z1_4)
        @test isapprox(J_cached_ad, J_ref; rtol = 8 * eps(Float64), atol = 8 * eps(Float64))
    end

    # Type inference and zero allocations on cached hot path (positive control first)
    @test min_allocated(collect, z0_4) > 0
    for dg in rules_4
        C = DiscreteGradientCache(dg, z0_4)
        ∇̄ = zeros(4)
        @inferred discrete_gradient!(
            ∇̄, z0_4, z1_4, _dg_H_poly4, _dg_∇H_poly4!, dg; cache = C)
        @inferred discrete_gradient!(∇̄, z0_4, z1_4, _dg_H_poly4, _dg_∇H_poly4!, dg;
            H0 = _dg_H_poly4(z0_4), cache = C)
        @test min_allocated(
            discrete_gradient!, ∇̄, z0_4, z1_4, _dg_H_poly4, _dg_∇H_poly4!, dg;
            cache = C) == 0
        @test min_allocated(
            discrete_gradient!, ∇̄, z0_4, z1_4, _dg_H_poly4, _dg_∇H_poly4!, dg;
            H0 = _dg_H_poly4(z0_4), cache = C) == 0
    end
    # Also verify zero allocations for Diagonal and dense Matrix metrics in GonzalezGradient
    for M_alloc in (Diagonal([2.4, 0.8, 1.7, 3.1]), Matrix(M_4))
        dg_ma = GonzalezGradient(M_alloc)
        C_ma = DiscreteGradientCache(dg_ma, z0_4)
        ∇̄_ma = zeros(4)
        @inferred discrete_gradient!(
            ∇̄_ma, z0_4, z1_4, _dg_H_poly4, _dg_∇H_poly4!, dg_ma; cache = C_ma)
        @test min_allocated(
            discrete_gradient!, ∇̄_ma, z0_4, z1_4, _dg_H_poly4, _dg_∇H_poly4!, dg_ma;
            cache = C_ma) == 0
    end
    # Also verify zero allocations on 5-arg MeanValueGradient ∇H!-only cached path
    dg_mv3 = MeanValueGradient(3)
    C_mv = DiscreteGradientCache(dg_mv3, z0_4)
    ∇̄_mv = zeros(4)
    @inferred discrete_gradient!(∇̄_mv, z0_4, z1_4, _dg_∇H_poly4!, dg_mv3; cache = C_mv)
    @test min_allocated(discrete_gradient!, ∇̄_mv, z0_4, z1_4, _dg_∇H_poly4!, dg_mv3;
        cache = C_mv) == 0
end

@testset "$(rpad("Precision preservation (Float32, Float64, BigFloat) and extreme scales", 80))" begin
    # Precision preservation across Float32, Float64, BigFloat
    for T in (Float32, Float64, BigFloat)
        z0 = T[65 // 100, -45 // 100, 115 // 100, -85 // 100]
        z1 = T[11 // 10, 35 // 100, 4 // 10, 25 // 100]
        M = Symmetric(T[24//10 3//10 -2//10 1//10;
                        3//10 8//10 15//100 -5//100;
                        -2//10 15//100 17//10 25//100;
                        1//10 -5//100 25//100 31//10])
        H0 = _dg_H_poly4(z0)
        H1 = _dg_H_poly4(z1)
        Δ = z1 .- z0

        for dg in (GonzalezGradient(), GonzalezGradient(M), MeanValueGradient(3, T),
            ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
            ∇̄ = zeros(T, 4)
            ret = discrete_gradient!(∇̄, z0, z1, _dg_H_poly4, _dg_∇H_poly4!, dg)
            @test ret === ∇̄
            @test eltype(∇̄) === T
            dcr_err = abs(dot(∇̄, Δ) - (H1 - H0))
            @test dcr_err < 64 * eps(T) * (abs(H1) + abs(H0) + one(T))
            if T === BigFloat
                @test dcr_err < BigFloat("1e-60")
            end
        end
    end

    # Extreme scales in Float32 where unscaled dot(Δ, c) underflows to 0.0f0 or overflows to Inf32
    M2_f32 = Float32[2.3 0.4; 0.4 0.7]
    for s_f32 in (Float32(3.7e-24), Float32(3.7e20))
        z0 = s_f32 .* Float32[0.45, -0.35]
        z1 = z0 .+ s_f32 .* Float32[0.8, -0.6]
        Δ = z1 .- z0
        # Verify the test fixture actually triggers unscaled float underflow/overflow
        @test (dot(Δ, Δ) == 0.0f0) || isinf(dot(Δ, Δ))
        H_scaled(z) = _dg_H_poly2(z ./ s_f32)
        function ∇H_scaled!(g, z)
            _dg_∇H_poly2!(g, z ./ s_f32)
            g ./= s_f32
            return g
        end
        H0_s = H_scaled(z0)
        H1_s = H_scaled(z1)
        for dg in (GonzalezGradient(), GonzalezGradient(M2_f32))
            ∇̄ = zeros(Float32, 2)
            discrete_gradient!(∇̄, z0, z1, H_scaled, ∇H_scaled!, dg)
            @test all(isfinite, ∇̄)
            @test abs(dot(∇̄, Δ) - (H1_s - H0_s)) <
                  64 * eps(Float32) * (abs(H1_s) + abs(H0_s) + 1.0f0)
        end
    end

    # Scale sweep s = 3.7 * 10^k across k = -8:4:8 in Float32 and Float64
    for T in (Float32, Float64)
        M2 = T[23 // 10 4 // 10; 4 // 10 7 // 10]
        for k in (-8, -4, 0, 4, 8)
            s = T(3.7) * T(10)^k
            z0 = s .* T[0.45, -0.35]
            z1 = s .* T[1.25, 0.55]
            H_s(z) = _dg_H_poly2(z ./ s)
            ∇H_s!(g, z) = (_dg_∇H_poly2!(g, z ./ s); g ./= s; g)
            H0_s = H_s(z0)
            H1_s = H_s(z1)
            for dg in (GonzalezGradient(), GonzalezGradient(M2))
                ∇̄ = zeros(T, 2)
                discrete_gradient!(∇̄, z0, z1, H_s, ∇H_s!, dg)
                @test all(isfinite, ∇̄)
                @test abs(dot(∇̄, z1 - z0) - (H1_s - H0_s)) <
                      64 * eps(T) * (abs(H1_s) + abs(H0_s) + one(T))
            end
        end
    end

    # Hostile 1D scalar inputs: 0, -0, nextfloat(0), floatmin, eps, 1
    for T in (Float32, Float64, BigFloat)
        for x in (zero(T), -zero(T), nextfloat(zero(T)), floatmin(T), eps(T), one(T))
            z0 = T[x]
            z1 = T[x]
            for dg in (GonzalezGradient(), GonzalezGradient(fill(T(2), 1, 1)),
                MeanValueGradient(3, T), ItohAbeGradient(),
                ItohAbeGradient(; symmetric = true))
                ∇̄ = zeros(T, 1)
                discrete_gradient!(∇̄, z0, z1, _dg_H_poly1, _dg_∇H_poly1!, dg)
                @test all(isfinite, ∇̄)
                g_ref = _dg_∇H_poly1!(zeros(T, 1), z0)
                @test isapprox(∇̄, g_ref; rtol = 8 * eps(T), atol = zero(T))
            end
        end
    end

    # Midpoint and difference overflow resistance near floatmax(T)
    FD = GeometricIntegrators.Integrators.ForwardDiff
    H_q1(z) = z[1]^2 / 2
    ∇H_q1!(g, z) = (g[1] = z[1]; g)
    for T in (Float32, Float64)
        for x in (floatmax(T) / 2, floatmax(T))
            z0 = T[x]
            for dg in (GonzalezGradient(), GonzalezGradient(fill(T(2), 1, 1)),
                MeanValueGradient(3, T), ItohAbeGradient(),
                ItohAbeGradient(; symmetric = true))
                ∇̄ = zeros(T, 1)
                discrete_gradient!(∇̄, z0, copy(z0), H_q1, ∇H_q1!, dg)
                @test isfinite(∇̄[1])
                @test ∇̄[1] == x
            end
            d = FD.Dual(x, one(T))
            for dg in (GonzalezGradient(), ItohAbeGradient(),
                ItohAbeGradient(; symmetric = true))
                ∇̄_d = [zero(d)]
                discrete_gradient!(∇̄_d, z0, [d], H_q1, ∇H_q1!, dg)
                @test isfinite(FD.value(∇̄_d[1]))
                @test FD.value(∇̄_d[1]) == x
                @test FD.partials(∇̄_d[1], 1) == T(0.5)
            end
        end

        s = floatmax(T) * T(0.6)
        inv_s = inv(s)
        H_c(z) = (z[1] * inv_s) * z[2]
        ∇H_c!(g, z) = (g[1] = inv_s * z[2]; g[2] = z[1] * inv_s; g)

        # Same-sign huge finite z0, z1 where (z0[1] + z1[1]) / 2 overflows
        z0_same = T[floatmax(T) * T(0.75), zero(T)]
        z1_same = T[floatmax(T) * T(0.80), one(T)]
        ∇̄_same = discrete_gradient!(
            zeros(T, 2), z0_same, z1_same, H_c, ∇H_c!, GonzalezGradient())
        @test all(isfinite, ∇̄_same)

        # Opposite-sign huge finite z0, z1 where z1[1] - z0[1] overflows
        z0_opp = T[-s, zero(T)]
        z1_opp = T[s, one(T)]
        H_opp(z) = (z[1] * inv_s) * (one(T) + z[2])
        ∇H_opp!(g, z) = (g[1] = inv_s * (one(T) + z[2]); g[2] = z[1] * inv_s; g)
        for dg in (GonzalezGradient(), GonzalezGradient(T[2 0; 0 3]),
            MeanValueGradient(3, T), ItohAbeGradient(),
            ItohAbeGradient(; symmetric = true))
            ∇̄_c = discrete_gradient!(zeros(T, 2), z0_opp, z1_opp, H_c, ∇H_c!, dg)
            @test all(isfinite, ∇̄_c)
            if dg isa ItohAbeGradient && !dg.symmetric
                @test ∇̄_c[1] == zero(T)
                @test isapprox(∇̄_c[2], one(T); rtol = 16 * eps(T), atol = zero(T))
            else
                @test isapprox(∇̄_c[1], T(0.5) * inv_s; rtol = 16 * eps(T), atol = zero(T))
                @test abs(∇̄_c[2]) <= 16 * eps(T)
            end

            ∇̄_opp = discrete_gradient!(zeros(T, 2), z0_opp, z1_opp, H_opp, ∇H_opp!, dg)
            @test all(isfinite, ∇̄_opp)
            if dg isa ItohAbeGradient && !dg.symmetric
                @test isapprox(∇̄_opp[1], inv_s; rtol = 16 * eps(T), atol = zero(T))
                @test isapprox(∇̄_opp[2], one(T); rtol = 16 * eps(T), atol = zero(T))
            else
                @test isapprox(∇̄_opp[1], T(1.5) * inv_s; rtol = 16 * eps(T), atol = zero(T))
                @test abs(∇̄_opp[2]) <= 16 * eps(T)
            end
        end

        # Partial coordinate match at huge finite z0[1] in ItohAbeGradient
        s2 = floatmax(T) * T(0.75)
        inv_s2 = inv(s2)
        H_sq(z) = ((z[1] * inv_s2)^2 + z[2]^2) / 2
        ∇H_sq!(g, z) = (g[1] = (z[1] * inv_s2) * inv_s2; g[2] = z[2]; g)
        for dg in (ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
            ∇̄_p = discrete_gradient!(
                zeros(T, 2), T[s2, zero(T)], T[s2, one(T)], H_sq, ∇H_sq!, dg)
            @test all(isfinite, ∇̄_p)
        end
    end

    # ΔH overflow while ΔH / scale is finite (GonzalezGradient and ItohAbeGradient)
    H_big_lin(z) = 0.8 * floatmax(Float64) * z[1]
    ∇H_big_lin!(g, z) = (g[1] = 0.8 * floatmax(Float64); g[2] = 0.0; g)
    ∇̄_big_g = discrete_gradient!(
        zeros(2), [-1.0, 0.0], [1.0, 0.0], H_big_lin, ∇H_big_lin!, GonzalezGradient())
    @test all(isfinite, ∇̄_big_g)
    @test isapprox(∇̄_big_g[1], 0.8 * floatmax(Float64); rtol = 8 * eps(Float64))
    H_big_ia(z) = z[1] == 0.0 ? -0.8 * floatmax(Float64) : 0.8 * floatmax(Float64)
    ∇H_big_ia!(g, z) = (g[1] = 0.0; g)
    ∇̄_big_ia = discrete_gradient!(
        zeros(1), [0.0], [4.0], H_big_ia, ∇H_big_ia!, ItohAbeGradient())
    @test all(isfinite, ∇̄_big_ia)
    @test isapprox(∇̄_big_ia[1], 0.4 * floatmax(Float64); rtol = 8 * eps(Float64))

    # Symmetric ItohAbeGradient midpoint averaging at floatmax(T) sweep entries
    for T in (Float32, Float64)
        H_lin_max(z) = floatmax(T) * z[1]
        ∇H_lin_max!(g, z) = (g[1] = floatmax(T); g)
        ∇̄_max = discrete_gradient!(zeros(T, 1), T[0], T[1], H_lin_max, ∇H_lin_max!,
            ItohAbeGradient(; symmetric = true))
        @test isfinite(∇̄_max[1])
        @test ∇̄_max[1] == floatmax(T)
    end

    # Metric-scaling invariance and direct-then-active-scaled fallback in GonzalezGradient(M)
    H_q4(z) = (z[1]^2 + z[2]^2) / 2 + (z[1]^4 + z[2]^4) / 4
    ∇H_q4!(g, z) = (g[1] = z[1] + z[1]^3; g[2] = z[2] + z[2]^3; g)

    # Ill-conditioned SPD metrics where global maxabs scaling underflows active entries
    for (T, M) in (
        (Float32, Diagonal(Float32[1.0f-10, 1.0f30])),
        (Float32, Float32[1.0f-10 0.0f0; 0.0f0 1.0f30]),
        (Float32, Diagonal(Float32[1.0f-20, 1.0f20])),
        (Float32, Diagonal(Float32[1.0f-25, 1.0f25])),
        (Float64, Diagonal([1.0e-160, 1.0e160])),
        (Float64, Diagonal([1.0e-100, 1.0e250])),
        (Float64, Diagonal([1.0e-200, 1.0e200])),
        (Float32, Diagonal([floatmax(Float32) / 2.0f0, floatmin(Float32)])),
        (Float32, Diagonal([floatmin(Float32), floatmax(Float32) / 2.0f0])),
        (Float64, Diagonal([floatmax(Float64) / 2.0, floatmin(Float64)])),
        (Float64, Diagonal([floatmin(Float64), floatmax(Float64) / 2.0]))
    )
        z0 = T[0.5, 0.3]
        z1 = T[1.5, 0.3]
        ∇̄ = discrete_gradient!(zeros(T, 2), z0, z1, H_q4, ∇H_q4!, GonzalezGradient(M))
        @test eltype(∇̄) === T
        @test all(isfinite, ∇̄)
        @test isapprox(∇̄, T[2.25, 0.327]; rtol = 16 * eps(T))
    end
    for (T, M) in (
        (Float32, Diagonal(Float32[1.0f0, 1.0f38])),
        (Float64, Diagonal([1.0, 1.0e308]))
    )
        z0 = T[0.5, 0.3]
        z1 = T[3.5, 0.3]
        ∇̄ = discrete_gradient!(zeros(T, 2), z0, z1, H_q4, ∇H_q4!, GonzalezGradient(M))
        @test eltype(∇̄) === T
        @test all(isfinite, ∇̄)
        @test isapprox(∇̄, T[14.5, 0.327]; rtol = 16 * eps(T))
    end
    # Coincident z1 == z0 near floatmax with floatmin metric
    for T in (Float32, Float64)
        z0_fm = T[floatmax(T) * T(0.75)]
        ∇̄_fm = discrete_gradient!(zeros(T, 1), z0_fm, copy(z0_fm), H_q1, ∇H_q1!,
            GonzalezGradient(fill(floatmin(T), 1, 1)))
        @test isfinite(∇̄_fm[1])
        @test ∇̄_fm[1] == floatmax(T) * T(0.75)
    end

    # Metric-vector product cs overflows to Inf32 in Float32 (both Float32 M and Float64 M)
    z0_cs = Float32[0.0, 0.0]
    z1_cs = Float32[1.0, 1.0]
    H0_cs = _dg_H_poly2(z0_cs)
    H1_cs = _dg_H_poly2(z1_cs)
    for M_cs in (Float32[3.0f38 3.0f38; 3.0f38 3.0f38], Float64[1.0e100 0.0; 0.0 1.0e100])
        ∇̄_cs = discrete_gradient!(zeros(Float32, 2), z0_cs, z1_cs,
            _dg_H_poly2, _dg_∇H_poly2!, GonzalezGradient(M_cs))
        @test all(isfinite, ∇̄_cs)
        @test abs(dot(∇̄_cs, z1_cs - z0_cs) - (H1_cs - H0_cs)) <
              64 * eps(Float32) * (abs(H1_cs) + abs(H0_cs) + 1.0f0)
    end

    # Finite cs ([3f38, 3f38]) whose inner product denom = dot(Δs, cs) overflows to Inf32
    ∇̄_id32_diag = discrete_gradient!(zeros(Float32, 2), z0_cs, z1_cs,
        _dg_H_poly2, _dg_∇H_poly2!, GonzalezGradient())
    ∇̄_dinf = discrete_gradient!(
        zeros(Float32, 2), z0_cs, z1_cs, _dg_H_poly2, _dg_∇H_poly2!,
        GonzalezGradient(Diagonal(Float32[3.0f38, 3.0f38])))
    @test all(isfinite, ∇̄_dinf)
    @test isapprox(∇̄_dinf, ∇̄_id32_diag; rtol = 16 * eps(Float32))

    # Direct denom underflows to 0.0f0 in Float32 while active Float64 entry is positive
    ∇̄_dzero = discrete_gradient!(zeros(Float32, 2), Float32[0.5, 0.3], Float32[1.5, 0.3],
        H_q4, ∇H_q4!, GonzalezGradient(Diagonal(Float64[1.0e-300, 1.0e300])))
    @test all(isfinite, ∇̄_dzero)
    @test isapprox(∇̄_dzero, Float32[2.25, 0.327]; rtol = 16 * eps(Float32))

    # Subnormal direct denom loses precision unless active-column scaling fallback runs
    z0_ms32 = Float32[0.45, -0.35]
    z1_ms32 = Float32[1.25, 0.55]
    ∇̄_id32 = discrete_gradient!(
        zeros(Float32, 2), z0_ms32, z1_ms32, _dg_H_poly2, _dg_∇H_poly2!, GonzalezGradient())
    for M_ext in (Float32[1.0f-40 0.0f0; 0.0f0 1.0f-40],
        Float32[1.0f-44 0.0f0; 0.0f0 1.0f-44],
        Float64[1e100 0.0; 0.0 1e100],
        Diagonal(Float32[1.0f-40, 1.0f-40]),
        Diagonal(Float32[1.0f-44, 1.0f-44]))
        ∇̄_ext = discrete_gradient!(zeros(Float32, 2), z0_ms32, z1_ms32,
            _dg_H_poly2, _dg_∇H_poly2!, GonzalezGradient(M_ext))
        @test all(isfinite, ∇̄_ext)
        @test isapprox(∇̄_ext, ∇̄_id32; rtol = 16 * eps(Float32))
    end

    # Keep finite positive subnormal direct cs/denom when scaled fallback collapses denom to zero
    z0_kds = Float32[0.5, 0.0]
    z1_kds = Float32[1.5, 1.0f-35]
    ∇̄_kds = discrete_gradient!(zeros(Float32, 2), z0_kds, z1_kds, H_q4, ∇H_q4!,
        GonzalezGradient(Diagonal(Float32[1.0f-40, 1.0f30])))
    @test all(isfinite, ∇̄_kds)
    # Subnormal denom ≈ 2f-40 has ULP floor nextfloat(0.0f0) / 2f-40 ≈ 7f-6
    @test isapprox(∇̄_kds, Float32[2.125, 1.25f34]; rtol = 1.0f-4)
    @test abs(dot(∇̄_kds, z1_kds - z0_kds) - (H_q4(z1_kds) - H_q4(z0_kds))) <
          64 * eps(Float32) * (abs(H_q4(z1_kds)) + abs(H_q4(z0_kds)) + 1.0f0)

    # Normal denom >= floatmin(T) where scalar α = r / denom overflows to Inf
    for (T, M_ao) in (
        (Float64, Diagonal([3.0e-308, 1.0])),
        (Float32, Diagonal(Float32[2.0f-38, 1.0f0]))
    )
        z0_ao = T[0.5, 0.3]
        z1_ao = T[4.5, 0.3]
        ∇̄_ao = discrete_gradient!(zeros(T, 2), z0_ao, z1_ao, H_q4, ∇H_q4!,
            GonzalezGradient(M_ao))
        @test all(isfinite, ∇̄_ao)
        @test isapprox(∇̄_ao, T[28.125, 0.327]; rtol = 16 * eps(T))
    end

    # Nonzero r with large denom where scalar α = r / denom underflows to zero
    for (T, s_au, M_au) in (
        (Float64, 1.0e-200, Diagonal([1.0e200, 1.0e200])),
        (Float32, 1.0f-20, Diagonal(Float32[1.0f30, 1.0f30]))
    )
        H_tiny(z) = s_au * H_q4(z)
        ∇H_tiny!(g, z) = (∇H_q4!(g, z); g .*= s_au; g)
        z0_au = T[0.5, 0.3]
        z1_au = T[1.5, 0.3]
        ∇̄_au = discrete_gradient!(zeros(T, 2), z0_au, z1_au, H_tiny, ∇H_tiny!,
            GonzalezGradient(M_au))
        @test all(isfinite, ∇̄_au)
        @test isapprox(∇̄_au, s_au .* T[2.25, 0.327]; rtol = 16 * eps(T), atol = zero(T))
    end

    # Dense AbstractMatrix active-column skip when need_scale == true
    for M_dense_skip in (
        Float32[1.0f-40 0.0f0; 0.0f0 1.0f30],
        Float64[1.0e-300 0.0; 0.0 1.0e300]
    )
        ∇̄_ds = discrete_gradient!(zeros(Float32, 2), Float32[0.5, 0.3], Float32[1.5, 0.3],
            H_q4, ∇H_q4!, GonzalezGradient(M_dense_skip))
        @test all(isfinite, ∇̄_ds)
        @test isapprox(∇̄_ds, Float32[2.25, 0.327]; rtol = 16 * eps(Float32))
    end

    # Subnormal α = r / denom uses r * (dir[i] / denom) without precision loss
    for (T, s_H, M_sa, exact_sa) in (
        (Float64, 1.0e-8, Diagonal([1.0e308, 1.0e308]), [2.25e-8, 3.27e-9]),
        (Float64, 1.0e-15, Diagonal([1.0e308, 1.0e308]), [2.25e-15, 3.27e-16]),
        (Float64, 1.0e-15, [1.0e308 0.5e308; 0.5e308 1.0e308], [2.25e-15, 4.52e-16]),
        (Float64, 1.0e-100, Diagonal([1.0e220, 1.0e220]), [2.25e-100, 3.27e-101]),
        (Float32, 1.0f-14, Diagonal(Float32[1.0f30, 1.0f30]), Float32[2.25f-14, 3.27f-15])
    )
        H_sa(z) = s_H * H_q4(z)
        ∇H_sa!(g, z) = (∇H_q4!(g, z); g .*= s_H; g)
        z0_sa = T[0.5, 0.3]
        z1_sa = T[1.5, 0.3]
        ∇̄_sa = discrete_gradient!(zeros(T, 2), z0_sa, z1_sa, H_sa, ∇H_sa!,
            GonzalezGradient(M_sa))
        @test all(isfinite, ∇̄_sa)
        @test isapprox(∇̄_sa, exact_sa; rtol = 64 * eps(T), atol = zero(T))
        @test abs(dot(∇̄_sa, z1_sa - z0_sa) - (H_sa(z1_sa) - H_sa(z0_sa))) <
              64 * eps(T) * (abs(H_sa(z1_sa)) + abs(H_sa(z0_sa)) + s_H)
    end
    for (s_H, M_sa) in (
        (1.0e-15, Diagonal([1.0e308, 1.0e308])),
        (1.0e-120, Diagonal([1.0e200, 1.0e200]))
    )
        H_saj(z) = s_H * H_q4(z)
        ∇H_saj!(g, z) = (∇H_q4!(g, z); g .*= s_H; g)
        J_sa = FD.jacobian(
            z -> discrete_gradient!(similar(z), [0.5, 0.3], z, H_saj, ∇H_saj!,
                GonzalezGradient(M_sa)),
            [1.5, 0.3])
        @test all(isfinite, J_sa)
        @test isapprox(J_sa, s_H .* [2.625 0.0; 0.0 0.885];
            rtol = 64 * eps(Float64), atol = 0.0)
    end

    # ForwardDiff.Dual denom partial overflow triggers scaled fallback
    H_quad2(z) = (z[1]^2 + z[2]^2) / 2
    ∇H_quad2!(g, z) = (g[1] = z[1]; g[2] = z[2]; g)
    for (T, M_do, H_do, ∇H_do!, expected_do) in (
        (Float64, Diagonal([1.0e308, 1.0e308]), H_quad2, ∇H_quad2!, [0.5 0.0; 0.0 0.5]),
        (Float64, Diagonal([1.0e308, 1.0]), H_quad2, ∇H_quad2!, [0.5 0.0; 0.0 0.5]),
        (Float64, Diagonal([1.0e308, 1.0e308]), H_q4, ∇H_q4!, [2.625 0.0; 0.0 0.885]),
        (Float64, [1.0e308 0.5e308; 0.5e308 1.0e308], H_q4, ∇H_q4!,
        [2.625 -0.125; 0.3125 0.76]),
        (Float32, Diagonal(Float32[3.0f38, 3.0f38]), H_quad2, ∇H_quad2!,
        Float32[0.5 0.0; 0.0 0.5]),
        (Float32, Diagonal(Float32[2.0f38, 2.0f38]), H_q4, ∇H_q4!,
        Float32[2.625 0.0; 0.0 0.885])
    )
        z0_do = T[0.5, 0.3]
        z1_do = T[1.5, 0.3]
        J_do = FD.jacobian(
            z -> discrete_gradient!(similar(z), z0_do, z, H_do, ∇H_do!,
                GonzalezGradient(M_do)),
            z1_do)
        @test all(isfinite, J_do)
        @test isapprox(J_do, expected_do; rtol = 32 * eps(T), atol = 32 * eps(T))
    end

    # Safe α preserves α * cs[2] when dir[2] / denom would underflow to zero
    H_r200(z) = 4.0e200 * z[1]^3
    ∇H_r200!(g, z) = (g[1] = 12.0e200 * z[1]^2; g[2] = zero(z[1]); g)
    ∇̄_r200 = discrete_gradient!(zeros(2), [0.0, 0.0], [1.0, 1.0], H_r200, ∇H_r200!,
        GonzalezGradient(Diagonal([1.0e200, 1.0e-150])))
    @test all(isfinite, ∇̄_r200)
    @test ∇̄_r200[2] == 1.0e-150

    # Dual r with zero primal and subnormal or underflowing partial against denom = 1e308
    for s_dp in (4.0e-15, 4.0e-120)
        H_dp(z) = s_dp * z[1]^2 * (z[1] - 1)^2
        ∇H_dp!(g, z) = (
            g[1] = 2 * s_dp * z[1] * (z[1] - 1) * (2z[1] - 1); g[2] = zero(z[1]); g)
        z1_dp = [FD.Dual(1.0, 0.5), FD.Dual(0.0, 0.0)]
        ∇̄_dp = discrete_gradient!(similar(z1_dp), [0.0, 0.0], z1_dp, H_dp, ∇H_dp!,
            GonzalezGradient([1.0e308 0.5e308; 0.5e308 1.0e308]))
        @test isfinite(FD.value(∇̄_dp[1])) && isfinite(FD.partials(∇̄_dp[1], 1))
        @test isfinite(FD.value(∇̄_dp[2])) && isfinite(FD.partials(∇̄_dp[2], 1))
        @test isapprox(FD.partials(∇̄_dp[2], 1), 0.125 * s_dp;
            rtol = 16 * eps(Float64), atol = 0.0)
    end

    # Dual α partial underflow from nonzero primal r and nonzero denom partial
    H_dpu(z) = 1.0e-150 * z[1]^4 / 4
    ∇H_dpu!(g, z) = (g[1] = 1.0e-150 * z[1]^3; g[2] = zero(z[1]); g)
    z1_dpu = [FD.Dual(1.5, 0.0), FD.Dual(0.3, 1.0)]
    ∇̄_dpu = discrete_gradient!(similar(z1_dpu), [0.5, 0.3], z1_dpu, H_dpu, ∇H_dpu!,
        GonzalezGradient([1.0e150 1.0e10; 1.0e10 1.0e10]))
    @test isfinite(FD.value(∇̄_dpu[1])) && isfinite(FD.partials(∇̄_dpu[1], 1))
    @test isapprox(FD.partials(∇̄_dpu[1], 1), -2.5e-291;
        rtol = 16 * eps(Float64), atol = 0.0)

    # Keep-direct guard refuses non-finite direct Dual denom partial and non-finite fallback denom
    z1_kds_ovf = [FD.Dual(1.5f0, 0.0f0), FD.Dual(0.3f0, 1.0f20)]
    @test_throws r"^ArgumentError: GonzalezGradient: metric inner product" discrete_gradient!(
        similar(z1_kds_ovf), Float32[0.5, 0.3], z1_kds_ovf, H_q4, ∇H_q4!,
        GonzalezGradient(Float32[1.0f-40 0.0f0; 1.0f20 1.0f0]))
    H_fb(z) = (1.0f-5 * z[1])^3 / 3
    ∇H_fb!(g, z) = (t = 1.0f-5 * z[1]; g[1] = 1.0f-5 * t^2; g[2] = zero(z[1]); g)
    z1_fb_ovf = [FD.Dual(1.5f0, 2.0f38), FD.Dual(0.3f0, 0.0f0)]
    ∇̄_fb_ovf = discrete_gradient!(similar(z1_fb_ovf), Float32[0.5, 0.3], z1_fb_ovf,
        H_fb, ∇H_fb!, GonzalezGradient(Diagonal(Float32[1.0f-40, 1.0f-40])))
    @test all(x -> isfinite(FD.value(x)) && isfinite(FD.partials(x, 1)), ∇̄_fb_ovf)
    @test isapprox(FD.value(∇̄_fb_ovf[1]), Float32(13 / 12) * 1.0f-15; rtol = 1.0f-4)
    @test isapprox(FD.partials(∇̄_fb_ovf[1], 1), Float32(7 / 3) * 1.0f23; rtol = 1.0f-4)

    # Active-column scaling retains Dual columns with zero primal and nonzero partial
    dg_asd = GonzalezGradient(Diagonal(Float32[1.0f-40, 1.0f30]))
    J_asd = FD.jacobian(
        z -> discrete_gradient!(similar(z), Float32[0.5, 0.3], z, H_q4, ∇H_q4!, dg_asd),
        Float32[1.5, 0.3])
    @test !any(isnan, J_asd)
    @test isfinite(J_asd[1, 1]) && isfinite(J_asd[1, 2]) && isfinite(J_asd[2, 1])
    @test J_asd[2, 1] == 0.0f0
    H_q4_asd(z) = 1.0e-10 * H_q4(z)
    ∇H_q4_asd!(g, z) = (∇H_q4!(g, z); g .*= 1.0e-10; g)
    for M_asd_fb in (Diagonal([3.0, 1.0e308]), [3.0 0.0; 0.0 1.0e308])
        J_asd_fb = FD.jacobian(
            z -> discrete_gradient!(similar(z), [0.5, 0.3], z, H_q4_asd, ∇H_q4_asd!,
                GonzalezGradient(M_asd_fb)),
            [0.625, 0.3])
        @test all(isfinite, J_asd_fb)
        @test isapprox(J_asd_fb[1, 1], 1.01171875e-10; rtol = 64 * eps(Float64), atol = 0.0)
        @test isapprox(J_asd_fb[2, 2], 5.859375e295; rtol = 1.0e-12, atol = 0.0)
        @test J_asd_fb[1, 2] == 0.0 && J_asd_fb[2, 1] == 0.0
    end

    # Near-floatmin Diagonal metric across Float32, Float64, and BigFloat
    for (T, m_lo) in (
        (Float32, 1.0f-38),
        (Float64, 1.0e-308),
        (BigFloat, floatmin(BigFloat))
    )
        z0_lo = T[5 // 10, 3 // 10]
        z1_lo = T[15 // 10, 3 // 10]
        ∇̄_lo = discrete_gradient!(zeros(T, 2), z0_lo, z1_lo, H_q4, ∇H_q4!,
            GonzalezGradient(Diagonal(T[m_lo, m_lo])))
        @test eltype(∇̄_lo) === T
        @test all(isfinite, ∇̄_lo)
        @test isapprox(∇̄_lo, T[225 // 100, 327 // 1000]; rtol = 64 * eps(T))
    end

    # Non-power-of-2 scale extremes in Float32, Float64, and BigFloat
    for T in (Float32, Float64, BigFloat)
        M_np_diag = Diagonal(T[T(37 // 10) * T(10) ^ (-8), T(37 // 10) * T(10) ^ 8])
        for k in (-8, 8)
            s_np = T(37 // 10) * T(10)^k
            H_np(z) = s_np * _dg_H_poly2(z)
            ∇H_np!(g, z) = (_dg_∇H_poly2!(g, z); g .*= s_np; g)
            z0_np = T[45 // 100, -35 // 100]
            z1_np = T[125 // 100, 55 // 100]
            H0_np = H_np(z0_np)
            H1_np = H_np(z1_np)
            for M_np in (M_np_diag, Diagonal(T[s_np, inv(s_np)]), Diagonal(T[one(T), one(T)]))
                ∇̄_np = discrete_gradient!(zeros(T, 2), z0_np, z1_np,
                    H_np, ∇H_np!, GonzalezGradient(M_np))
                @test eltype(∇̄_np) === T
                @test all(isfinite, ∇̄_np)
                @test abs(dot(∇̄_np, z1_np - z0_np) - (H1_np - H0_np)) <
                      64 * eps(T) * (abs(H1_np) + abs(H0_np) + abs(s_np))
            end
        end
    end

    # Extreme 1D, zero, empty, and non-finite inputs with scaled metrics across precisions
    for T in (Float32, Float64, BigFloat)
        # Zero state
        z0_z = T[0]
        ∇̄_z = discrete_gradient!(zeros(T, 1), z0_z, copy(z0_z), _dg_H_poly1, _dg_∇H_poly1!,
            GonzalezGradient(fill(T(1e20), 1, 1)))
        @test eltype(∇̄_z) === T
        @test ∇̄_z == _dg_∇H_poly1!(zeros(T, 1), z0_z)

        # Empty state
        ∇̄_em = T[]
        @test isempty(discrete_gradient!(
            ∇̄_em, T[], T[], z -> zero(T), (g, z) -> g, GonzalezGradient(zeros(T, 0, 0))))

        # 1-element extreme metrics at floatmin(T) and floatmax(T) / 2
        z0_1m = T[13 // 10]
        z1_1m = T[21 // 10]
        for m_val in (floatmin(T), floatmax(T) / 2)
            ∇̄_1m = discrete_gradient!(
                zeros(T, 1), z0_1m, z1_1m, _dg_H_poly1, _dg_∇H_poly1!,
                GonzalezGradient(fill(m_val, 1, 1)))
            @test eltype(∇̄_1m) === T
            @test all(isfinite, ∇̄_1m)
            @test abs(dot(∇̄_1m, z1_1m - z0_1m) -
                      (_dg_H_poly1(z1_1m) - _dg_H_poly1(z0_1m))) <
                  64 * eps(T) * (abs(_dg_H_poly1(z1_1m)) + abs(_dg_H_poly1(z0_1m)) + one(T))
        end

        # Non-finite z0 or z1 with ill-conditioned Diagonal metric
        dg_nf_m = GonzalezGradient(Diagonal(T[one(T), T(1e20)]))
        for bad_v in (T(NaN), T(Inf), -T(Inf))
            ∇̄_nf1 = discrete_gradient!(zeros(T, 2), T[0.5, 0.3], T[1.5, bad_v],
                _dg_H_poly2, _dg_∇H_poly2!, dg_nf_m)
            @test !all(isfinite, ∇̄_nf1)
            ∇̄_nf0 = discrete_gradient!(zeros(T, 2), T[bad_v, 0.3], T[1.5, 0.3],
                _dg_H_poly2, _dg_∇H_poly2!, dg_nf_m)
            @test !all(isfinite, ∇̄_nf0)
        end
    end

    z0_ms64 = [0.45, -0.35]
    z1_ms64 = [1.25, 0.55]
    ∇̄_id64 = discrete_gradient!(
        zeros(2), z0_ms64, z1_ms64, _dg_H_poly2, _dg_∇H_poly2!, GonzalezGradient())
    ∇̄_sub64 = discrete_gradient!(zeros(2), z0_ms64, z1_ms64, _dg_H_poly2, _dg_∇H_poly2!,
        GonzalezGradient([nextfloat(0.0) 0.0; 0.0 nextfloat(0.0)]))
    @test all(isfinite, ∇̄_sub64)
    @test isapprox(∇̄_sub64, ∇̄_id64; rtol = 16 * eps(Float64))
    ∇̄_hm64 = discrete_gradient!(
        zeros(2), [0.0, 0.0], [1.0, 1.0], _dg_H_poly2, _dg_∇H_poly2!,
        GonzalezGradient([1e308 1e308; 1e308 1e308]))
    @test all(isfinite, ∇̄_hm64)
end

@testset "$(rpad("Empty/1D, non-finite inputs, singular metric, shape/indexing guards, and aliasing", 80))" begin
    M2 = [2.3 0.4; 0.4 0.7]
    rules_2 = (
        GonzalezGradient(),
        GonzalezGradient(M2),
        MeanValueGradient(3),
        ItohAbeGradient(),
        ItohAbeGradient(; symmetric = true)
    )

    # (a) Empty 0-element and 1-element states
    for T in (Float32, Float64, BigFloat)
        H0_empty(z) = zero(T)
        ∇H0_empty!(g, z) = g
        for dg in (GonzalezGradient(), GonzalezGradient(zeros(T, 0, 0)),
            MeanValueGradient(3, T), ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
            ∇̄_e = T[]
            ret = discrete_gradient!(∇̄_e, T[], T[], H0_empty, ∇H0_empty!, dg)
            @test ret === ∇̄_e
            @test isempty(∇̄_e)
            ret5 = discrete_gradient!(∇̄_e, T[], T[], H0_empty, dg)
            @test ret5 === ∇̄_e
            @test isempty(∇̄_e)
        end

        z0_1 = T[13 // 10]
        z1_1 = T[21 // 10]
        for dg in (GonzalezGradient(), GonzalezGradient(fill(T(2), 1, 1)),
            MeanValueGradient(3, T), ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
            ∇̄_1 = zeros(T, 1)
            ret = discrete_gradient!(∇̄_1, z0_1, z1_1, _dg_H_poly1, _dg_∇H_poly1!, dg)
            @test ret === ∇̄_1
            @test eltype(∇̄_1) === T
            @test abs(dot(∇̄_1, z1_1 - z0_1) - (_dg_H_poly1(z1_1) - _dg_H_poly1(z0_1))) <
                  64 * eps(T) * (abs(_dg_H_poly1(z1_1)) + abs(_dg_H_poly1(z0_1)) + one(T))
        end
    end

    # (b) Non-finite z1 or z0 (NaN, Inf, -Inf) propagates non-finite entries into ∇̄
    z0_2 = [0.75, -0.55]
    H_decoupled(z) = z[1]^2 / 2
    ∇H_decoupled!(g, z) = (g[1] = z[1]; g[2] = zero(z[1]); g)
    for bad_val in (NaN, Inf, -Inf)
        z1_bad = [0.75, bad_val]
        for dg in rules_2
            ∇̄ = zeros(2)
            discrete_gradient!(∇̄, z0_2, z1_bad, _dg_H_poly2, _dg_∇H_poly2!, dg)
            @test !all(isfinite, ∇̄)
        end
        for dg in (GonzalezGradient(), GonzalezGradient(M2),
            MeanValueGradient(1), MeanValueGradient(3),
            ItohAbeGradient(), ItohAbeGradient(; symmetric = true))
            ∇̄ = zeros(2)
            discrete_gradient!(∇̄, z0_2, z1_bad, H_decoupled, ∇H_decoupled!, dg)
            @test !all(isfinite, ∇̄)
            ∇̄_z0bad = zeros(2)
            discrete_gradient!(∇̄_z0bad, z1_bad, z0_2, H_decoupled, ∇H_decoupled!, dg)
            @test !all(isfinite, ∇̄_z0bad)
            ∇̄_bothbad = zeros(2)
            discrete_gradient!(∇̄_bothbad, z1_bad, z1_bad, H_decoupled, ∇H_decoupled!, dg)
            @test !all(isfinite, ∇̄_bothbad)
        end
    end

    # (c) Singular, negative-definite, and indefinite M in GonzalezGradient(M) with z1 != z0
    z1_2 = [1.35, 0.45]
    for (bad_M, z_end) in (
        (zeros(2, 2), z1_2),
        ([1.0 0.0; 0.0 0.0], [z0_2[1], z0_2[2] + 0.5]),
        ([1.0 -1.0; -1.0 1.0], [z0_2[1] + 1.0, z0_2[2] + 1.0]),
        (-Matrix{Float64}(I, 2, 2), z1_2),
        (Diagonal([1.0, -5.0]), [z0_2[1] + 0.2, z0_2[2] + 1.0])
    )
        dg_bad = GonzalezGradient(bad_M)
        sentinel = [42.0, -17.0]
        ∇̄ = copy(sentinel)
        @test_throws r"^ArgumentError: GonzalezGradient: metric inner product" discrete_gradient!(
            ∇̄, z0_2, z_end, _dg_H_poly2, _dg_∇H_poly2!, dg_bad)
        @test ∇̄ == sentinel
    end
    # At z1 == z0, singular M still satisfies consistency
    ∇̄_sing_eq = discrete_gradient!(
        zeros(2), z0_2, z0_2, _dg_H_poly2, _dg_∇H_poly2!, GonzalezGradient(zeros(2, 2)))
    @test isapprox(∇̄_sing_eq, _dg_∇H_poly2!(zeros(2), z0_2); rtol = 8 * eps(Float64))

    # (d) Mismatched shapes throw DimensionMismatch without mutating ∇̄
    for dg in rules_2
        sentinel3 = [11.0, 22.0, 33.0]
        ∇̄3 = copy(sentinel3)
        @test_throws r"^DimensionMismatch: discrete_gradient!: output ∇̄ has length 3, expected 2" discrete_gradient!(
            ∇̄3, z0_2, z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄3 == sentinel3

        sentinel2 = [11.0, 22.0]
        ∇̄2 = copy(sentinel2)
        @test_throws r"^DimensionMismatch: discrete_gradient!: z₁ has length 3, expected 2" discrete_gradient!(
            ∇̄2, z0_2, [1.0, 2.0, 3.0], _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄2 == sentinel2

        C_bad = DiscreteGradientCache(GonzalezGradient(), Float64, 3)
        @test_throws r"^DimensionMismatch: discrete_gradient!: cache has length 3, expected 2" discrete_gradient!(
            ∇̄2, z0_2, z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg; cache = C_bad)
        @test ∇̄2 == sentinel2
    end
    sentinel3 = [11.0, 22.0, 33.0]
    ∇̄3 = copy(sentinel3)
    @test_throws r"^DimensionMismatch: discrete_gradient!: metric matrix M has size \(2, 2\), expected \(3, 3\)" discrete_gradient!(
        ∇̄3, [1.0, 2.0, 3.0], [1.5, 2.5, 3.5], _dg_H_poly2, _dg_∇H_poly2!, GonzalezGradient(M2))
    @test ∇̄3 == sentinel3

    # (e) Non-1-based vectors throw ArgumentError without mutating ∇̄
    for dg in rules_2
        ov_out = _DGZeroBasedVec([11.0, 22.0])
        @test_throws r"^ArgumentError: offset arrays are not supported" discrete_gradient!(
            ov_out, z0_2, z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ov_out.data == [11.0, 22.0]

        ∇̄2 = [11.0, 22.0]
        @test_throws r"^ArgumentError: offset arrays are not supported" discrete_gradient!(
            ∇̄2, _DGZeroBasedVec(copy(z0_2)), z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄2 == [11.0, 22.0]

        @test_throws r"^ArgumentError: offset arrays are not supported" discrete_gradient!(
            ∇̄2, z0_2, _DGZeroBasedVec(copy(z1_2)), _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄2 == [11.0, 22.0]

        # Non-Real / non-concrete / narrow output buffer refusals without mutating ∇̄
        @test_throws r"^ArgumentError: discrete_gradient!: state vectors z₀ and z₁ must have concrete Real" discrete_gradient!(
            ∇̄2, Any[0.75, -0.55], z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄2 == [11.0, 22.0]
        @test_throws r"^ArgumentError: discrete_gradient!: state vectors z₀ and z₁ must have concrete Real" discrete_gradient!(
            ∇̄2, z0_2, ComplexF64[1.0, 2.0], _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄2 == [11.0, 22.0]
        @test_throws r"^ArgumentError: discrete_gradient!: state vectors z₀ and z₁ must have concrete Real" discrete_gradient!(
            ∇̄2, Real[0.75, -0.55], z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄2 == [11.0, 22.0]
        @test_throws r"^ArgumentError: discrete_gradient!: state vectors z₀ and z₁ must have concrete Real" discrete_gradient!(
            Float64[], Any[], Any[], _dg_H_poly2, _dg_∇H_poly2!, dg)

        ∇̄_narrow = Float32[11.0, 22.0]
        @test_throws r"^ArgumentError: discrete_gradient!: output buffer element type Float32 cannot hold Float64" discrete_gradient!(
            ∇̄_narrow, Float32.(z0_2), z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄_narrow == Float32[11.0, 22.0]

        ∇̄_int = [11, 22]
        @test_throws r"^ArgumentError: discrete_gradient!: output buffer element type Int" discrete_gradient!(
            ∇̄_int, [1, 2], [3, 4], _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄_int == [11, 22]

        FD_chk = GeometricIntegrators.Integrators.ForwardDiff
        z1_dual_chk = [FD_chk.Dual(z1_2[1], 1.0), FD_chk.Dual(z1_2[2], 0.0)]
        @test_throws r"^ArgumentError: discrete_gradient!: output buffer element type Float64 cannot hold" discrete_gradient!(
            ∇̄2, z0_2, z1_dual_chk, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄2 == [11.0, 22.0]

        ∇̄_any = Any[11.0, 22.0]
        @test_throws r"^ArgumentError: discrete_gradient!: output buffer ∇̄ must have a concrete Real element type" discrete_gradient!(
            ∇̄_any, z0_2, z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄_any == Any[11.0, 22.0]
        ∇̄_real = Real[11.0, 22.0]
        @test_throws r"^ArgumentError: discrete_gradient!: output buffer ∇̄ must have a concrete Real element type" discrete_gradient!(
            ∇̄_real, z0_2, z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ∇̄_real == Real[11.0, 22.0]
    end

    # (f) Aliasing and overlapping views produce exact non-aliased result
    for dg in rules_2
        ref = discrete_gradient!(zeros(2), z0_2, z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg)

        # ∇̄ === z0 (z1 must remain unmutated)
        a_z0 = copy(z0_2)
        a_z1 = copy(z1_2)
        ret1 = discrete_gradient!(a_z0, a_z0, a_z1, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ret1 === a_z0
        @test a_z0 == ref
        @test a_z1 == z1_2

        # ∇̄ === z1 (z0 must remain unmutated)
        b_z0 = copy(z0_2)
        b_z1 = copy(z1_2)
        ret2 = discrete_gradient!(b_z1, b_z0, b_z1, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test ret2 === b_z1
        @test b_z1 == ref
        @test b_z0 == z0_2

        # Overlapping views: ∇̄ = @view buf[1:2], z0 = @view buf[2:3], separate z1
        buf1 = [9.0, z0_2[1], z0_2[2]]
        v_out1 = @view buf1[1:2]
        v_z0 = @view buf1[2:3]
        c_z1 = copy(z1_2)
        discrete_gradient!(v_out1, v_z0, c_z1, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test v_out1 == ref
        @test c_z1 == z1_2

        # Overlapping views: ∇̄ = @view buf[2:3], z1 = @view buf[1:2], separate z0
        buf2 = [z1_2[1], z1_2[2], 9.0]
        v_z1 = @view buf2[1:2]
        v_out2 = @view buf2[2:3]
        c_z0 = copy(z0_2)
        discrete_gradient!(v_out2, c_z0, v_z1, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test v_out2 == ref
        @test c_z0 == z0_2

        # Overlapping z0 and z1 views with separate ∇̄: neither z0 nor z1 is mutated
        buf3 = [z0_2[1], z0_2[2], z1_2[2]]
        buf3_orig = copy(buf3)
        v3_z0 = @view buf3[1:2]
        v3_z1 = @view buf3[2:3]
        ref3 = discrete_gradient!(
            zeros(2), collect(v3_z0), collect(v3_z1), _dg_H_poly2, _dg_∇H_poly2!, dg)
        out3 = zeros(2)
        discrete_gradient!(out3, v3_z0, v3_z1, _dg_H_poly2, _dg_∇H_poly2!, dg)
        @test out3 == ref3
        @test buf3 == buf3_orig

        # Aliased cache buffers (against z0, z1, and ∇̄) still produce exact non-aliased result
        C_alias = DiscreteGradientCache(dg, z0_2)
        C_alias.buf1 .= z0_2
        out_alias = zeros(2)
        discrete_gradient!(
            out_alias, C_alias.buf1, z1_2, _dg_H_poly2, _dg_∇H_poly2!, dg; cache = C_alias)
        @test out_alias == ref

        C_alias_z1 = DiscreteGradientCache(dg, z0_2)
        C_alias_z1.buf1 .= z1_2
        out_alias_z1 = zeros(2)
        discrete_gradient!(out_alias_z1, z0_2, C_alias_z1.buf1,
            _dg_H_poly2, _dg_∇H_poly2!, dg; cache = C_alias_z1)
        @test out_alias_z1 == ref
        @test C_alias_z1.buf1 == z1_2

        C_alias_out1 = DiscreteGradientCache(dg, z0_2)
        discrete_gradient!(C_alias_out1.buf1, z0_2, z1_2,
            _dg_H_poly2, _dg_∇H_poly2!, dg; cache = C_alias_out1)
        @test C_alias_out1.buf1 == ref

        C_alias_out2 = DiscreteGradientCache(dg, z0_2)
        discrete_gradient!(C_alias_out2.buf2, z0_2, z1_2,
            _dg_H_poly2, _dg_∇H_poly2!, dg; cache = C_alias_out2)
        @test C_alias_out2.buf2 == ref

        C_alias_out3 = DiscreteGradientCache(dg, z0_2)
        discrete_gradient!(C_alias_out3.buf3, z0_2, z1_2,
            _dg_H_poly2, _dg_∇H_poly2!, dg; cache = C_alias_out3)
        @test C_alias_out3.buf3 == ref
    end
end
