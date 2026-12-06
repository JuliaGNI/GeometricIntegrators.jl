
function TableauHSPARKSymmetricProjection(
        name, q::Tableau{T}, p::Tableau{T}, d = nothing; R∞ = 1) where {T}
    @assert q.s == p.s

    o = min(q.o, p.o)

    a_q = q.a
    a_p = p.a

    α_q = zeros(T, q.s, 2)
    α_q[:, 1] .= T(1) / 2

    α_p = zeros(T, p.s, 2)
    α_p[:, 1] .= T(1) / 2

    a_q̃ = vcat(zero(q.b)', q.b')
    a_p̃ = vcat(zero(p.b)', p.b')

    α_q̃ = T[0 0
            T(1)/2 T(1)/2]
    α_p̃ = T[0 0
            T(1)/2 T(1)/2]

    b_q = q.b
    b_p = p.b
    β_q = [T(1) / 2, T(1) / 2]
    β_p = [T(1) / 2, T(1) / 2]

    c_q = q.c
    c_p = p.c
    c_λ = T[0, 1]
    d_λ = [T(1) / 2, T(R∞) / 2]

    ω_λ = reshape(T[1 1 0], (1, 3))
    δ_λ = reshape(T[-1 R∞], (1, 2))

    return HSPARKprimary(TableauHSPARKprimary(name, o,
        a_q, a_p, α_q, α_p,
        a_q̃, a_p̃, α_q̃, α_p̃,
        b_q, b_p, β_q, β_p,
        c_q, c_p, c_λ, d_λ,
        ω_λ, δ_λ, d))
end

"""
Tableau for Gauss-Lobatto IIIA-IIIB method with s stages and symmetric projection.

The projection parameter `R∞` is 1, also for even s, where R(∞) of the tableau is -1. The
projection sets its second multiplier to the first divided by `R∞`. For a constraint
`ϕ = p - ϑ(q)`, its share of the update of q is then `h (1 + 1/R∞) Λ₁ / 2`, which is zero for
`R∞ = -1`. On a degenerate system whose dynamics the projection carries, such as
`LotkaVolterra2d.pdaeproblem`, q then stays constant. On the harmonic oscillator, R(∞) and 1 give
the same order.
"""
function TableauHSPARKLobattoIIIAIIIBpSymmetric(s, ::Type{T} = Float64) where {T}
    TableauHSPARKSymmetricProjection(Symbol("HSPARKLobattoIIIAIIIB($s)pSymmetric"),
        TableauLobattoIIIA(T, s), TableauLobattoIIIĀ(T, s))
end

"""
Tableau for Gauss-Lobatto IIIB-IIIA method with s stages and symmetric projection.

The projection parameter `R∞` is 1, also for even s, where R(∞) of the tableau is -1; the
docstring of `TableauHSPARKLobattoIIIAIIIBpSymmetric` gives the reason.
"""
function TableauHSPARKLobattoIIIBIIIApSymmetric(s, ::Type{T} = Float64) where {T}
    TableauHSPARKSymmetricProjection(Symbol("HSPARKLobattoIIIBIIIA($s)pSymmetric"),
        TableauLobattoIIIB(T, s), TableauLobattoIIIB̄(T, s))
end

"""
Tableau for Gauss-Legendre method with s stages and symmetric projection.

The projection parameter `R∞` is 1, also for odd s, where R(∞) of the tableau is -1; the
docstring of `TableauHSPARKLobattoIIIAIIIBpSymmetric` gives the reason.
"""
function TableauHSPARKGLRKpSymmetric(s, ::Type{T} = Float64) where {T}
    glrk = TableauGauss(T, s)
    TableauHSPARKSymmetricProjection(Symbol("HSPARKGLRK($s)"), glrk, glrk)
end
