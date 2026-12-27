@doc raw"""
    ItohAbeGradient(; symmetric::Bool = false)

The coordinate-increment discrete-gradient rule of Itoh & Abe (1988, doi
`10.1016/0021-9991(88)90132-5`):

```math
\big(\bar{\nabla}_{\mathrm{IA}} H(z_0, z_1)\big)_i =
\begin{cases}
\dfrac{H(z_{1,1}, \dots, z_{1,i}, z_{0,i+1}, \dots, z_{0,d})
     - H(z_{1,1}, \dots, z_{1,i-1}, z_{0,i}, \dots, z_{0,d})}{z_{1,i} - z_{0,i}},
  & z_{1,i} \neq z_{0,i}, \\[8pt]
\partial_i H\!\left(z_{1,1}, \dots, z_{1,i-1}, \tfrac{1}{2}(z_{0,i} + z_{1,i}),
                    z_{0,i+1}, \dots, z_{0,d}\right),
  & z_{1,i} = z_{0,i}.
\end{cases}
```

With `symmetric = false` (default), `issymmetric(dg)` is `false` and the derivative with
respect to ``z_1`` at ``z_1 = z_0`` is
``\operatorname{LowerTriangular}(\nabla^2 H(z_0)) - \frac{1}{2}\operatorname{Diagonal}(\nabla^2 H(z_0))``.
With `symmetric = true`, `discrete_gradient!` evaluates the symmetric average
``\frac{1}{2}(\bar{\nabla}_{\mathrm{IA}} H(z_0, z_1) + \bar{\nabla}_{\mathrm{IA}} H(z_1, z_0))``,
`issymmetric(dg)` is `true`, and the derivative at ``z_1 = z_0`` is
``\frac{1}{2} \nabla^2 H(z_0)``. Both variants satisfy the discrete chain rule to rounding
for any differentiable ``H``.
"""
struct ItohAbeGradient <: AbstractDiscreteGradient
    symmetric::Bool
end

ItohAbeGradient(; symmetric::Bool = false) = ItohAbeGradient(symmetric)

issymmetric(dg::ItohAbeGradient) = dg.symmetric

function _itoh_abe_sweep!(out::AbstractVector, z_start::AbstractVector,
        z_end::AbstractVector, H, ∇H!, w::Vector{ST}, g_tmp::Vector{ST},
        H_start, H_end_known, need_end::Bool) where {ST}
    n = length(z_start)
    copyto!(w, z_start)
    H_prev = H_start === nothing ? convert(ST, H(w)) : convert(ST, H_start)

    @inbounds for i in 1:n
        z_s_i = convert(ST, z_start[i])
        z_e_i = convert(ST, z_end[i])
        if !isfinite(_dg_primal_value(z_s_i)) || !isfinite(_dg_primal_value(z_e_i))
            w[i] = z_e_i
            out[i] = _dg_nan(eltype(out))
            if i < n || need_end
                H_prev = convert(ST, H(w))
            end
            continue
        end
        Δi = z_e_i - z_s_i
        Δi_val = _dg_primal_value(Δi)
        if iszero(Δi_val)
            w[i] = _dg_midpoint(z_s_i, z_e_i)
            ∇H!(g_tmp, w)
            out[i] = g_tmp[i]
            w[i] = z_e_i
            if (i < n || need_end) && (ST <: ForwardDiff.Dual)
                H_prev = convert(ST, H(w))
            end
        else
            w[i] = z_e_i
            H_next = (i == n && H_end_known !== nothing) ? convert(ST, H_end_known) :
                     convert(ST, H(w))
            out[i] = isfinite(Δi_val) ? _dg_safe_diff_div(H_next, H_prev, Δi) :
                     (_dg_safe_diff_div(H_next, H_prev, z_e_i / 2 - z_s_i / 2) / 2)
            H_prev = H_next
        end
    end
    return H_prev
end

function discrete_gradient!(∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector,
        H, ∇H!, dg::ItohAbeGradient; H0 = nothing, cache = nothing)
    n, ST = _validate_dg_vectors(∇̄, z₀, z₁, cache)
    n == 0 && return ∇̄

    z₀_u = Base.unalias(∇̄, z₀)
    z₁_u = Base.unalias(∇̄, z₁)
    w, g_tmp, g_back = _dg_get_buffers(cache, ST, n, ∇̄, z₀_u, z₁_u)

    all_zero = true
    @inbounds for i in 1:n
        if !iszero(convert(ST, z₁_u[i]) - convert(ST, z₀_u[i]))
            all_zero = false
            break
        end
    end
    if all_zero
        copyto!(w, z₀_u)
        ∇H!(∇̄, w)
        return ∇̄
    end

    if !dg.symmetric
        _itoh_abe_sweep!(∇̄, z₀_u, z₁_u, H, ∇H!, w, g_tmp, H0, nothing, false)
    else
        copyto!(w, z₀_u)
        H_z0 = H0 === nothing ? convert(ST, H(w)) : convert(ST, H0)
        H_z1 = _itoh_abe_sweep!(∇̄, z₀_u, z₁_u, H, ∇H!, w, g_tmp, H_z0, nothing, true)
        _itoh_abe_sweep!(g_back, z₁_u, z₀_u, H, ∇H!, w, g_tmp, H_z1, H_z0, false)
        @inbounds for i in 1:n
            ∇̄[i] = _dg_midpoint(∇̄[i], g_back[i])
        end
    end
    return ∇̄
end

function discrete_gradient!(∇̄::AbstractVector, z₀::AbstractVector, z₁::AbstractVector,
        H, dg::ItohAbeGradient; H0 = nothing, cache = nothing)
    return _discrete_gradient_fd!(∇̄, z₀, z₁, H, dg; H0 = H0, cache = cache)
end
