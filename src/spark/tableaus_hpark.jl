
function getTableauHPARK(name, q::Tableau{T}, p::Tableau{T}, d = nothing) where {T}
    @assert q.s == p.s

    o = min(q.o, p.o)

    a_q = q.a
    a_p = p.a
    b_q = q.b
    b_p = p.b
    c_q = q.c
    c_p = p.c

    return HPARK(TableauHPARK(name, o,
        a_q, a_p, a_q, a_p,
        a_q, a_p, a_q, a_p,
        b_q, b_p, b_q, b_p,
        c_q, c_p, c_q, c_p,
        d))
end

"SPARK tableau for Gauss-Lobatto IIIA-IIIB HPARK method with s stages."
function TableauHPARKLobattoIIIAIIIB(s, ::Type{T} = Float64) where {T}
    getTableauHPARK(Symbol("HPARKLobattoIIIAIIIB($s)"), TableauLobattoIIIA(T, s), TableauLobattoIIIB(T, s))
end

"SPARK tableau for Gauss-Lobatto IIIB-IIIA  method with s stages."
function TableauHPARKLobattoIIIBIIIA(s, ::Type{T} = Float64) where {T}
    getTableauHPARK(Symbol("HPARKLobattoIIIBIIIA($s)"), TableauLobattoIIIB(T, s), TableauLobattoIIIA(T, s))
end

"""
Tableau for Gauss-Legendre HPARK method with s stages.

The order `o = 2s` of the tableau is the order on an ODE. On a DAE the method imposes the
constraint at every internal stage, and its order measured on the Lotka–Volterra DAE is s + 1
for odd s and s for even s.
"""
function TableauHPARKGLRK(s, ::Type{T} = Float64) where {T}
    glrk = TableauGauss(T, s)
    getTableauHPARK(Symbol("HPARKGLRK", s), glrk, glrk)
end
