
function getTableauVSPARK(s, σ, o, tsym, g::Tableau{T}, h, lq, lp, ω, d = Nothing) where {T}
    # α_q_1 and α_p_2 need to be conjugate symplectic
    # α_q_1 and α_p_3 need to be conjugate symplectic
    # α_q_2 and α_p_2 need to be conjugate symplectic
    # α_q_2 and α_p_3 need to be conjugate symplectic
    # -> α_q_1 and α_q_2 need to be identical
    # -> α_p_2 and α_p_3 need to be identical

    α_q_1 = lq.a
    α_q_2 = lq.a
    α_p_2 = lp.a
    α_p_3 = lp.a

    b_q_1 = lq.b
    b_q_2 = lq.b
    b_p_2 = lp.b
    b_p_3 = lp.b

    # α_p_1 is free, but determines a_q_1 and a_q_2
    α_p_1 = h.a

    # a_p_1, a_p_2 and a_p_3 are free (they are not used in VSPARKpSecondary integrators anymore)
    a_p_1 = g.a
    b_p_1 = g.b

    a_p_2 = g.a
    a_p_3 = g.a

    β_q_1 = lq.b
    β_q_2 = lq.b

    β_p_1 = lp.b
    β_p_2 = lp.b
    β_p_3 = lp.b

    # a_q_1_ij = b_q_1_j / b_p_1_i * (b_p_1_i - α_p_1_ji)
    a_q_1 = zeros(T, s, σ)
    for i in 1:s
        for j in 1:σ
            a_q_1[i, j] = b_q_1[j] / b_p_1[i] * (b_p_1[i] - α_p_1[j, i])
        end
    end

    # a_q_2_ij = b_q_2_j / b_p_1_i * (b_p_1_i - α_p_1_ji)
    a_q_2 = zeros(T, s, σ)
    for i in 1:s
        for j in 1:σ
            a_q_2[i, j] = b_q_2[j] / b_p_1[i] * (b_p_1[i] - α_p_1[j, i])
        end
    end

    a_q = Array.((a_q_1, a_q_2))
    b_q = Array.((b_q_1, b_q_2))
    c_q = Array(g.c)

    a_p = Array.((a_p_1, a_p_2, a_p_3))
    b_p = Array.((b_p_1, b_p_2, b_p_3))
    c_p = Array(g.c)

    α_q = Array.((α_q_1, α_q_2))
    β_q = Array.((β_q_1, β_q_2))
    γ_q = Array(lq.c)

    α_p = Array.((α_p_1, α_p_2, α_p_3))
    β_p = Array.((β_p_1, β_p_2, β_p_3))
    γ_p = Array(lp.c)

    coeff_q = CoefficientsSPARK(tsym, o, s, σ, a_q, b_q, c_q)
    coeff_p = CoefficientsSPARK(tsym, o, s, σ, a_p, b_p, c_p)
    coeff_q̃ = CoefficientsSPARK(tsym, o, σ, s, α_q, β_q, γ_q)
    coeff_p̃ = CoefficientsSPARK(tsym, o, σ, s, α_p, β_p, γ_p)

    VSPARKsecondary(tsym, o, s, σ, coeff_q, coeff_p, coeff_q̃, coeff_p̃, ω, d)
end

function TableauVSPARKLobattoIII(
        s, lq::Tableau{T}, lp::Tableau{T}; name = Symbol("VSPARKLobattoIII")) where {T}
    o = 2s-2
    getTableauVSPARK(
        s, s, o, name, lq, lp, lq, lp, lobatto_ω_matrix(s, T), lobatto_nullvector(T, s))
end

function TableauVSPARKLobattoIIIAB(s, ::Type{T} = Float64) where {T}
    lq = TableauLobattoIIIA(T, s)
    lp = TableauLobattoIIIB(T, s)
    TableauVSPARKLobattoIII(s, lq, lp; name = Symbol("VSPARKLobattoIIIAIIIB"))
end

function TableauVSPARKLobattoIIIBA(s, ::Type{T} = Float64) where {T}
    lq = TableauLobattoIIIB(T, s)
    lp = TableauLobattoIIIA(T, s)
    TableauVSPARKLobattoIII(s, lq, lp; name = Symbol("VSPARKLobattoIIIBIIIA"))
end

function TableauVSPARKLobattoIIICC̄(s, ::Type{T} = Float64) where {T}
    lq = TableauLobattoIIIC(T, s)
    lp = TableauLobattoIIIC̄(T, s)
    TableauVSPARKLobattoIII(s, lq, lp; name = Symbol("VSPARKLobattoIIICIIIC̄"))
end

function TableauVSPARKLobattoIIIC̄C(s, ::Type{T} = Float64) where {T}
    lq = TableauLobattoIIIC̄(T, s)
    lp = TableauLobattoIIIC(T, s)
    TableauVSPARKLobattoIII(s, lq, lp; name = Symbol("VSPARKLobattoIIIC̄IIIC"))
end

function TableauVSPARKLobattoIIID(s, ::Type{T} = Float64) where {T}
    l = TableauLobattoIIID(T, s)
    TableauVSPARKLobattoIII(s, l, l; name = Symbol("VSPARKLobattoIIID"))
end

function TableauVSPARKLobattoIIIE(s, ::Type{T} = Float64) where {T}
    l = TableauLobattoIIIE(T, s)
    TableauVSPARKLobattoIII(s, l, l; name = Symbol("VSPARKLobattoIIIE"))
end

function TableauVSPARKGLRKLobattoIII(s, σ, lq::Tableau{T}, lp::Tableau{T};
        name = Symbol("VSPARKGLRKLobattoIII")) where {T}
    o = 2s
    g = TableauGauss(T, s)
    getTableauVSPARK(s, σ, o, name, g, lobatto_gauss_coefficients(s, σ, T),
        lq, lp, gauss_ω_matrix(σ, T), lobatto_nullvector(T, σ))
end

function TableauVSPARKGLRKLobattoIIIAB(s, ::Type{T}) where {T}
    TableauVSPARKGLRKLobattoIIIAB(s, s + 1, T)
end

function TableauVSPARKGLRKLobattoIIIAB(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauVSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIA(T, σ), TableauLobattoIIIB(T, σ);
        name = Symbol("VSPARKGLRKLobattoIIIAIIIB"))
end

function TableauVSPARKGLRKLobattoIIIBA(s, ::Type{T}) where {T}
    TableauVSPARKGLRKLobattoIIIBA(s, s + 1, T)
end

function TableauVSPARKGLRKLobattoIIIBA(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauVSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIB(T, σ), TableauLobattoIIIA(T, σ);
        name = Symbol("VSPARKGLRKLobattoIIIBIIIA"))
end

function TableauVSPARKGLRKLobattoIIICC̄(s, ::Type{T}) where {T}
    TableauVSPARKGLRKLobattoIIICC̄(s, s + 1, T)
end

function TableauVSPARKGLRKLobattoIIICC̄(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauVSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIC(T, σ), TableauLobattoIIIC̄(T, σ);
        name = Symbol("VSPARKGLRKLobattoIIICIIIC̄"))
end

function TableauVSPARKGLRKLobattoIIIC̄C(s, ::Type{T}) where {T}
    TableauVSPARKGLRKLobattoIIIC̄C(s, s + 1, T)
end

function TableauVSPARKGLRKLobattoIIIC̄C(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauVSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIC̄(T, σ), TableauLobattoIIIC(T, σ);
        name = Symbol("VSPARKGLRKLobattoIIIC̄IIIC"))
end

function TableauVSPARKGLRKLobattoIIID(s, ::Type{T}) where {T}
    TableauVSPARKGLRKLobattoIIID(s, s + 1, T)
end

function TableauVSPARKGLRKLobattoIIID(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauVSPARKGLRKLobattoIII(s, σ, TableauLobattoIIID(T, σ), TableauLobattoIIID(T, σ);
        name = Symbol("VSPARKGLRKLobattoIIID"))
end

function TableauVSPARKGLRKLobattoIIIE(s, ::Type{T}) where {T}
    TableauVSPARKGLRKLobattoIIIE(s, s + 1, T)
end

function TableauVSPARKGLRKLobattoIIIE(s, σ::Integer = s + 1, ::Type{T} = Float64) where {T}
    TableauVSPARKGLRKLobattoIII(s, σ, TableauLobattoIIIE(T, σ), TableauLobattoIIIE(T, σ);
        name = Symbol("VSPARKGLRKLobattoIIIE"))
end
