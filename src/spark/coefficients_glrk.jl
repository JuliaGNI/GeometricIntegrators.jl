function gauss_ω_matrix(s, ::Type{T} = Float64) where {T}
    ω = zeros(T, s, s+1)
    g = TableauGauss(T, s)
    ω[s, s + 1] = 1
    for i in 1:(s - 1)
        for j in 1:s
            ω[i, j] = g.b[j] * g.c[j]^(i-1)
        end
    end
    return ω
end
