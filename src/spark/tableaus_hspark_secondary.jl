
function getTableauHSPARK(s, σ, o, tsym, g::Tableau{T}, h, lq, lp, ω, d = nothing) where {T}
    # α_q_1 and α_p_2 need to be conjugate symplectic
    # α_q_1 and α_p_3 need to be conjugate symplectic
    # α_q_2 and α_p_2 need to be conjugate symplectic
    # α_q_2 and α_p_3 need to be conjugate symplectic
    # -> α_q_1 and α_q_2 need to be identical
    # -> α_p_2 and α_p_3 need to be identical

    α_q_2 = lq.a
    α_q_3 = lq.a
    α_p_2 = lp.a
    α_p_3 = lp.a

    b_q_2 = lq.b
    b_q_3 = lq.b
    b_p_2 = lp.b
    b_p_3 = lp.b

    # α_p_1 is free, but determines a_q_1 and a_q_2
    α_q_1 = h.a
    α_p_1 = h.a

    a_q_1 = g.a
    b_q_1 = g.b

    a_p_1 = g.a
    b_p_1 = g.b

    # a_p_2 and a_p_3 couple the internal momentum increment Z_i (i = 1..s) to the
    # projective forces G_p / G̅_p (j = 1..σ) in the HSPARKsecondary residual, so they
    # must be s×σ, not s×s. They are the conjugate-symplectic partners of the projective
    # position coefficients α_q_2 / α_q_3 (mirroring the a_q_2 / a_q_3 construction below
    # with the roles of q and p swapped): b_p_2_j a_p_2_ij + b_q_1_i α_q_2_ji = b_q_1_i b_p_2_j.
    a_p_2 = zeros(T, s, σ)
    for i in 1:s
        for j in 1:σ
            a_p_2[i, j] = b_p_2[j] / b_q_1[i] * (b_q_1[i] - α_q_2[j, i])
        end
    end

    a_p_3 = zeros(T, s, σ)
    for i in 1:s
        for j in 1:σ
            a_p_3[i, j] = b_p_3[j] / b_q_1[i] * (b_q_1[i] - α_q_3[j, i])
        end
    end

    β_q_1 = lq.b
    β_q_2 = lq.b
    β_q_3 = lq.b

    β_p_1 = lp.b
    β_p_2 = lp.b
    β_p_3 = lp.b

    # a_q_1_ij = b_q_1_j / b_p_1_i * (b_p_1_i - α_p_1_ji)
    # a_q_1 = zeros(s,σ)
    # for i in 1:s
    #     for j in 1:σ
    #         a_q_1[i,j] = b_q_1[j] / b_p_1[i] * (b_p_1[i] - α_p_1[j,i])
    #     end
    # end

    # a_q_1_ij = b_q_1_j / b_p_1_i * (b_p_1_i - α_p_1_ji)
    # TODO check this
    a_q_2 = zeros(T, s, σ)
    for i in 1:s
        for j in 1:σ
            a_q_2[i, j] = b_q_2[j] / b_p_1[i] * (b_p_1[i] - α_p_2[j, i])
        end
    end

    # a_q_2_ij = b_q_2_j / b_p_1_i * (b_p_1_i - α_p_1_ji)
    # TODO check this
    a_q_3 = zeros(T, s, σ)
    for i in 1:s
        for j in 1:σ
            a_q_3[i, j] = b_q_3[j] / b_p_1[i] * (b_p_1[i] - α_p_3[j, i])
        end
    end

    a_q = Array.((a_q_1, a_q_2, a_q_3))
    b_q = Array.((b_q_1, b_q_2, b_q_3))
    c_q = Array(g.c)

    a_p = Array.((a_p_1, a_p_2, a_p_3))
    b_p = Array.((b_p_1, b_p_2, b_p_3))
    c_p = Array(g.c)

    α_q = Array.((α_q_1, α_q_2, α_q_3))
    β_q = Array.((β_q_1, β_q_2, β_q_3))
    γ_q = Array(lq.c)

    α_p = Array.((α_p_1, α_p_2, α_p_3))
    β_p = Array.((β_p_1, β_p_2, β_p_3))
    γ_p = Array(lp.c)

    coeff_q = CoefficientsSPARK(tsym, o, s, σ, a_q, b_q, c_q)
    coeff_p = CoefficientsSPARK(tsym, o, s, σ, a_p, b_p, c_p)
    coeff_q̃ = CoefficientsSPARK(tsym, o, σ, s, α_q, β_q, γ_q)
    coeff_p̃ = CoefficientsSPARK(tsym, o, σ, s, α_p, β_p, γ_p)

    HSPARKsecondary(tsym, o, s, σ, coeff_q, coeff_p, coeff_q̃, coeff_p̃, ω, d)
end

function TableauHSPARKLobattoIII(
        s, lq::Tableau{T}, lp::Tableau{T}; name = Symbol("HSPARKLobattoIII")) where {T}
    o = 2s-2
    getTableauHSPARK(
        s, s, o, name, lq, lp, lq, lp, lobatto_ω_matrix(s, T), lobatto_nullvector(T, s))
end

function TableauHSPARKLobattoIIIAB(s, ::Type{T} = Float64) where {T}
    lq = TableauLobattoIIIA(T, s)
    lp = TableauLobattoIIIB(T, s)
    TableauHSPARKLobattoIII(s, lq, lp; name = Symbol("HSPARKLobattoIIIAIIIB"))
end

function TableauHSPARKLobattoIIIBA(s, ::Type{T} = Float64) where {T}
    lq = TableauLobattoIIIB(T, s)
    lp = TableauLobattoIIIA(T, s)
    TableauHSPARKLobattoIII(s, lq, lp; name = Symbol("HSPARKLobattoIIIBIIIA"))
end

function TableauHSPARKLobattoIIICC̄(s, ::Type{T} = Float64) where {T}
    lq = TableauLobattoIIIC(T, s)
    lp = TableauLobattoIIIC̄(T, s)
    TableauHSPARKLobattoIII(s, lq, lp; name = Symbol("HSPARKLobattoIIICIIIC̄"))
end

function TableauHSPARKLobattoIIIC̄C(s, ::Type{T} = Float64) where {T}
    lq = TableauLobattoIIIC̄(T, s)
    lp = TableauLobattoIIIC(T, s)
    TableauHSPARKLobattoIII(s, lq, lp; name = Symbol("HSPARKLobattoIIIC̄IIIC"))
end

function TableauHSPARKLobattoIIID(s, ::Type{T} = Float64) where {T}
    l = TableauLobattoIIID(T, s)
    TableauHSPARKLobattoIII(s, l, l; name = Symbol("HSPARKLobattoIIID"))
end

function TableauHSPARKLobattoIIIE(s, ::Type{T} = Float64) where {T}
    l = TableauLobattoIIIE(T, s)
    TableauHSPARKLobattoIII(s, l, l; name = Symbol("HSPARKLobattoIIIE"))
end

function TableauHSPARKGLRKLobattoIII(s, σ, lq::Tableau{T}, lp::Tableau{T};
        name = Symbol("HSPARKGLRKLobattoIII")) where {T}
    o = 2s
    g = TableauGauss(T, s)
    getTableauHSPARK(s, σ, o, name, g, lobatto_gauss_coefficients(s, σ, T),
        lq, lp, gauss_ω_matrix(σ, T), lobatto_nullvector(T, σ))
end

function TableauHSPARKGLRKLobattoIIIAB(s, ::Type{T}) where {T}
    TableauHSPARKGLRKLobattoIIIAB(s, s + 1, T)
end

function TableauHSPARKGLRKLobattoIIIAB(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauHSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIA(T, σ), TableauLobattoIIIB(T, σ);
        name = Symbol("HSPARKGLRKLobattoIIIAIIIB"))
end

function TableauHSPARKGLRKLobattoIIIBA(s, ::Type{T}) where {T}
    TableauHSPARKGLRKLobattoIIIBA(s, s + 1, T)
end

function TableauHSPARKGLRKLobattoIIIBA(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauHSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIB(T, σ), TableauLobattoIIIA(T, σ);
        name = Symbol("HSPARKGLRKLobattoIIIBIIIA"))
end

function TableauHSPARKGLRKLobattoIIICC̄(s, ::Type{T}) where {T}
    TableauHSPARKGLRKLobattoIIICC̄(s, s + 1, T)
end

function TableauHSPARKGLRKLobattoIIICC̄(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauHSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIC(T, σ), TableauLobattoIIIC̄(T, σ);
        name = Symbol("HSPARKGLRKLobattoIIICIIIC̄"))
end

function TableauHSPARKGLRKLobattoIIIC̄C(s, ::Type{T}) where {T}
    TableauHSPARKGLRKLobattoIIIC̄C(s, s + 1, T)
end

function TableauHSPARKGLRKLobattoIIIC̄C(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauHSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIC̄(T, σ), TableauLobattoIIIC(T, σ);
        name = Symbol("HSPARKGLRKLobattoIIIC̄IIIC"))
end

function TableauHSPARKGLRKLobattoIIID(s, ::Type{T}) where {T}
    TableauHSPARKGLRKLobattoIIID(s, s + 1, T)
end

function TableauHSPARKGLRKLobattoIIID(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauHSPARKGLRKLobattoIII(s, σ, TableauLobattoIIID(T, σ), TableauLobattoIIID(T, σ);
        name = Symbol("HSPARKGLRKLobattoIIID"))
end

function TableauHSPARKGLRKLobattoIIIE(s, ::Type{T}) where {T}
    TableauHSPARKGLRKLobattoIIIE(s, s + 1, T)
end

function TableauHSPARKGLRKLobattoIIIE(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauHSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIE(T, σ), TableauLobattoIIIE(T, σ);
        name = Symbol("HSPARKGLRKLobattoIIIE"))
end
