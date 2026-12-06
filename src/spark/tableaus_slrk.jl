
function SLRKLobattoIII(tsym, s, q::Tableau{T}, p::Tableau{T}) where {T}
    o = 2s-2
    SLRK(tsym, o, s, q, p, q, p, lobatto_ω_matrix(s, T), lobatto_nullvector(T, s))
end

function SLRKLobattoIIIAB(s, ::Type{T} = Float64) where {T}
    q = TableauLobattoIIIA(T, s)
    p = TableauLobattoIIIĀ(T, s)
    SLRKLobattoIII(Symbol("SLRKLobattoIIIAIIIĀ"), s, q, p)
end

function SLRKLobattoIIIBA(s, ::Type{T} = Float64) where {T}
    q = TableauLobattoIIIB(T, s)
    p = TableauLobattoIIIB̄(T, s)
    SLRKLobattoIII(Symbol("SLRKLobattoIIIBIIIB̄"), s, q, p)
end

function SLRKLobattoIIICC̄(s, ::Type{T} = Float64) where {T}
    q = TableauLobattoIIIC(T, s)
    p = TableauLobattoIIIC̄(T, s)
    SLRKLobattoIII(Symbol("SLRKLobattoIIICIIIC̄"), s, q, p)
end

function SLRKLobattoIIIC̄C(s, ::Type{T} = Float64) where {T}
    q = TableauLobattoIIIC̄(T, s)
    p = TableauLobattoIIIC(T, s)
    SLRKLobattoIII(Symbol("SLRKLobattoIIIC̄IIIC"), s, q, p)
end

function SLRKLobattoIIID(s, ::Type{T} = Float64) where {T}
    q = TableauLobattoIIID(T, s)
    p = TableauLobattoIIID̄(T, s)
    SLRKLobattoIII(Symbol("SLRKLobattoIIID"), s, q, p)
end

function SLRKLobattoIIIE(s, ::Type{T} = Float64) where {T}
    q = TableauLobattoIIIE(T, s)
    p = TableauLobattoIIIĒ(T, s)
    SLRKLobattoIII(Symbol("SLRKLobattoIIIE"), s, q, p)
end
