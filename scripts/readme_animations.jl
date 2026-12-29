# Generate dark and light animated WebP figures for the GeometricIntegrators.jl README:
#   1. Eccentric Kepler two-body problem (canonical Hamiltonian: Gauss(2) vs RK4)
#   2. Tokamak guiding-centre banana orbit (degenerate Lagrangian: VPRKpSymmetric(Gauss(2)) vs RK4)
#
# Run from the repository root using the docs environment (which provides CairoMakie and
# GeometricProblems), with `img2webp` (from the `webp` package) on PATH:
#
#   julia --startup-file=no --project=docs scripts/readme_animations.jl --results-dir <dir>
#
# Pass `--keyframes-only` to render static keyframe PNGs without encoding animations.

using CairoMakie
using CairoMakie: Point2f, RGBf, RGBAf
using GeometricBase: parameters
using GeometricIntegrators
using GeometricProblems.GuidingCenter4d

# -----------------------------------------------------------------------------
# Theme palettes (matched natively to GitHub Dark #0D1117 and Light #FFFFFF)
# -----------------------------------------------------------------------------

struct ThemeSpec
    name::String
    bg::RGBf
    panel_bg::RGBf
    border::RGBf
    grid::RGBAf
    text::RGBf
    subtext::RGBf
    ref_line::RGBAf
    flux_line::RGBAf
    geo_color::RGBf
    geo_glow::RGBAf
    rk4_color::RGBf
    rk4_glow::RGBAf
    star_core::RGBf
    star_glow::RGBAf
    axis_mark::RGBf
    tail_glow_alpha::Float64
end

const DARK_THEME = ThemeSpec(
    "dark",
    RGBf(0.051, 0.067, 0.090),        # #0D1117 GitHub Dark
    RGBf(0.075, 0.098, 0.133),        # #131922 elevated slate
    RGBf(0.165, 0.208, 0.275),        # #2A3546 card border
    RGBAf(1.0, 1.0, 1.0, 0.065),      # subtle grid
    RGBf(0.902, 0.929, 0.953),        # #E6EDF3 primary text
    RGBf(0.580, 0.635, 0.714),        # #94A2B6 muted text
    RGBAf(0.65, 0.74, 0.86, 0.25),    # reference contour
    RGBAf(0.60, 0.70, 0.84, 0.20),    # magnetic flux surfaces
    RGBf(0.220, 0.741, 0.973),        # #38BDF8 sky cyan (geometric)
    RGBAf(0.220, 0.741, 0.973, 0.30),
    RGBf(0.984, 0.573, 0.235),        # #FB923C coral-amber (RK4)
    RGBAf(0.984, 0.573, 0.235, 0.28),
    RGBf(0.996, 0.878, 0.278),        # #FEE047 star core
    RGBAf(0.980, 0.749, 0.141, 0.24), # star halo
    RGBf(0.66, 0.74, 0.86),           # magnetic axis crosshair
    0.26
)

const LIGHT_THEME = ThemeSpec(
    "light",
    RGBf(1.0, 1.0, 1.0),              # #FFFFFF GitHub Light
    RGBf(0.973, 0.980, 0.988),        # #F8FAFC slate-50
    RGBf(0.847, 0.878, 0.914),        # #D8E0E9 card border
    RGBAf(0.05, 0.10, 0.20, 0.065),   # subtle grid
    RGBf(0.059, 0.090, 0.165),        # #0F172A slate text
    RGBf(0.329, 0.392, 0.482),        # #54647B muted text
    RGBAf(0.15, 0.25, 0.40, 0.22),    # reference contour
    RGBAf(0.15, 0.25, 0.40, 0.18),    # magnetic flux surfaces
    RGBf(0.008, 0.518, 0.780),        # #0284C7 ocean blue (geometric)
    RGBAf(0.008, 0.518, 0.780, 0.22),
    RGBf(0.918, 0.345, 0.047),        # #EA580C vermilion-orange (RK4)
    RGBAf(0.918, 0.345, 0.047, 0.20),
    RGBf(0.918, 0.600, 0.031),        # #EA9908 golden star
    RGBAf(0.961, 0.620, 0.043, 0.22),
    RGBf(0.35, 0.42, 0.52),
    0.16
)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

# Cubic Hermite interpolation through exact solution nodes and tangents for smooth tails.
function hermite_sample(xs::Vector{Float64}, ys::Vector{Float64},
        vxs::Vector{Float64}, vys::Vector{Float64},
        ts::Vector{Float64}, sub::Int)
    n = length(ts)
    m = (n - 1) * sub + 1
    hx = Vector{Float64}(undef, m)
    hy = Vector{Float64}(undef, m)
    ht = Vector{Float64}(undef, m)
    idx = 1
    for k in 1:(n - 1)
        h = ts[k + 1] - ts[k]
        x0, x1 = xs[k], xs[k + 1]
        y0, y1 = ys[k], ys[k + 1]
        vx0, vx1 = vxs[k] * h, vxs[k + 1] * h
        vy0, vy1 = vys[k] * h, vys[k + 1] * h
        for j in 0:(sub - 1)
            s = j / sub
            s2 = s * s
            s3 = s2 * s
            h00 = 2s3 - 3s2 + 1
            h10 = s3 - 2s2 + s
            h01 = -2s3 + 3s2
            h11 = s3 - s2
            hx[idx] = h00 * x0 + h10 * vx0 + h01 * x1 + h11 * vx1
            hy[idx] = h00 * y0 + h10 * vy0 + h01 * y1 + h11 * vy1
            ht[idx] = ts[k] + s * h
            idx += 1
        end
    end
    hx[m] = xs[n]
    hy[m] = ys[n]
    ht[m] = ts[n]
    return ht, hx, hy
end

function tail_colors(base::RGBf, n::Int; power::Float64 = 2.2, max_alpha::Float64 = 1.0)
    n <= 1 && return [RGBAf(base.r, base.g, base.b, max_alpha)]
    return [RGBAf(base.r, base.g, base.b, max_alpha * ((i - 1) / (n - 1))^power)
            for i in 1:n]
end

function safe_log_err(vals::Vector{Float64}; floor::Float64 = 1e-16)
    return [max(abs(v), floor) for v in vals]
end

function style_axis!(ax::Axis, th::ThemeSpec)
    ax.backgroundcolor = th.panel_bg
    ax.xgridcolor = th.grid
    ax.ygridcolor = th.grid
    ax.xminorgridvisible = false
    ax.yminorgridvisible = false
    ax.topspinecolor = th.border
    ax.bottomspinecolor = th.border
    ax.leftspinecolor = th.border
    ax.rightspinecolor = th.border
    ax.spinewidth = 1.0
    ax.xlabelcolor = th.subtext
    ax.ylabelcolor = th.subtext
    ax.xticklabelcolor = th.subtext
    ax.yticklabelcolor = th.subtext
    ax.xtickcolor = th.border
    ax.ytickcolor = th.border
    ax.titlecolor = th.text
    ax.xlabelsize = 12.5
    ax.ylabelsize = 12.5
    ax.xticklabelsize = 10.5
    ax.yticklabelsize = 10.5
    ax.titlesize = 12.5
    ax.titlegap = 6
    return ax
end

function build_header!(fig::Figure, th::ThemeSpec, title::String, subtitle::String,
        geo_label::String, rk4_label::String, time_str::Observable{String})
    left = fig[1, 1] = GridLayout(; halign = :left)
    Label(left[1, 1], title;
        fontsize = 16.5, font = :bold, color = th.text, halign = :left, tellwidth = false)
    Label(left[2, 1], subtitle;
        fontsize = 11.5, color = th.subtext, halign = :left, tellwidth = false)
    rowgap!(left, 1, 2)

    right = fig[1, 2] = GridLayout(; halign = :right)
    leg_elems = [
        [LineElement(color = th.geo_color, linewidth = 2.6),
            MarkerElement(color = th.geo_color, marker = :circle, markersize = 8)],
        [LineElement(color = th.rk4_color, linewidth = 2.6),
            MarkerElement(color = th.rk4_color, marker = :circle, markersize = 8)]
    ]
    Legend(right[1, 1], leg_elems, [geo_label, rk4_label];
        orientation = :horizontal, framevisible = false, labelcolor = th.text,
        labelsize = 12.0, patchsize = (22, 12), colgap = 18, halign = :right,
        padding = (0, 0, 0, 0))
    Label(right[2, 1], time_str;
        fontsize = 11.5, color = th.subtext, halign = :right, tellwidth = false)
    rowgap!(right, 1, 2)

    return (left, right)
end

function encode_webp(frames_dir::String, out_webp::String; fps::Int = 28,
        hold_ms::Int = 1400, quality::Int = 82)
    img2webp = Sys.which("img2webp")
    img2webp === nothing &&
        error("`img2webp` is not on PATH; install `webp` (e.g. `brew install webp` or `apt install webp`)")
    pngs = sort(filter(f -> endswith(f, ".png"), readdir(frames_dir; join = true)))
    frame_ms = round(Int, 1000 / fps)
    args = String["-loop", "0", "-mixed", "-q", string(quality), "-m", "4"]
    for (i, p) in enumerate(pngs)
        d = (i == length(pngs)) ? hold_ms : frame_ms
        push!(args, "-d", string(d), p)
    end
    push!(args, "-o", out_webp)
    run(pipeline(Cmd([img2webp; args]); stdout = devnull, stderr = devnull))
    return filesize(out_webp)
end

# -----------------------------------------------------------------------------
# Example 1: Eccentric Kepler Two-Body Problem (Canonical Hamiltonian)
# -----------------------------------------------------------------------------

function compute_kepler_data()
    e = 0.6
    q₀ = [1.0 - e, 0.0]
    p₀ = [0.0, sqrt((1.0 + e) / (1.0 - e))]

    function v!(v, t, q, p, params)
        v[1] = p[1]
        v[2] = p[2]
        nothing
    end
    function f!(f, t, q, p, params)
        r³ = (q[1]^2 + q[2]^2)^1.5
        f[1] = -q[1] / r³
        f[2] = -q[2] / r³
        nothing
    end
    hamiltonian(t, q, p, params) = 0.5 * (p[1]^2 + p[2]^2) - 1.0 / sqrt(q[1]^2 + q[2]^2)
    angular_momentum(t, q, p, params) = q[1] * p[2] - q[2] * p[1]

    T = 12 * 2π
    Δt = 0.14
    prob = HODEProblem(v!, f!, hamiltonian, (0.0, T), Δt, q₀, p₀;
        invariants = (h = hamiltonian, L = angular_momentum))

    sol_rk4 = integrate(prob, RK4())
    sol_gl2 = integrate(prob, Gauss(2))

    n = ntime(sol_rk4)
    ts = [sol_rk4.t[i] for i in 0:n]
    H0 = hamiltonian(0.0, q₀, p₀, nothing)
    L0 = angular_momentum(0.0, q₀, p₀, nothing)

    function extract(sol)
        xs = [sol.q[i][1] for i in 0:n]
        ys = [sol.q[i][2] for i in 0:n]
        vxs = [sol.p[i][1] for i in 0:n]
        vys = [sol.p[i][2] for i in 0:n]
        dH = [(hamiltonian(sol.t[i], sol.q[i], sol.p[i], nothing) - H0) / abs(H0)
              for i in 0:n]
        dL = [(angular_momentum(sol.t[i], sol.q[i], sol.p[i], nothing) - L0) / abs(L0)
              for i in 0:n]
        ht, hx, hy = hermite_sample(xs, ys, vxs, vys, ts, 4)
        return (; xs, ys, dH, dL, ht, hx, hy)
    end

    θ = range(0, 2π; length = 300)
    ref_x = cos.(θ) .- e
    ref_y = sqrt(1 - e^2) .* sin.(θ)

    return (;
        e, T, Δt, ts, n,
        rk4 = extract(sol_rk4),
        gl2 = extract(sol_gl2),
        ref_x,
        ref_y
    )
end

function render_kepler(data, th::ThemeSpec, outdir::String;
        nframes::Int = 240, fps::Int = 28, keyframes_only::Bool = false)
    fig = Figure(size = (960, 500), backgroundcolor = th.bg,
        figure_padding = (14, 18, 12, 14))

    time_str = Observable("t =  0.0   (0.0 orbits)")
    build_header!(fig, th,
        "Kepler Two-Body Problem",
        "Canonical Hamiltonian  •  eccentricity e = 0.6,  Δt = 0.14  (4th-order methods)",
        "Gauss(2)  (symplectic)", "RK4  (classical)", time_str)

    ax_orb = Axis(fig[2:3, 1];
        title = "Physical Orbit  (q₁, q₂)",
        xlabel = L"q_1", ylabel = L"q_2",
        aspect = DataAspect(),
        limits = ((-1.78, 0.62), (-1.06, 1.06)),
        xticks = [-1.5, -1.0, -0.5, 0.0, 0.5],
        yticks = [-1.0, -0.5, 0.0, 0.5, 1.0]
    )
    style_axis!(ax_orb, th)

    θc = range(0, 2π; length = 200)
    for r in (0.5, 1.0, 1.5)
        lines!(ax_orb, r .* cos.(θc), r .* sin.(θc);
            color = RGBAf(th.ref_line.r, th.ref_line.g, th.ref_line.b, 0.09),
            linewidth = 0.8)
    end
    lines!(ax_orb, data.ref_x, data.ref_y;
        color = th.ref_line, linestyle = :dash, linewidth = 1.1)

    scatter!(ax_orb, [0.0], [0.0];
        color = RGBAf(th.star_glow.r, th.star_glow.g, th.star_glow.b, 0.14),
        markersize = 32)
    scatter!(ax_orb, [0.0], [0.0];
        color = RGBAf(th.star_glow.r, th.star_glow.g, th.star_glow.b, 0.30),
        markersize = 19)
    scatter!(ax_orb, [0.0], [0.0]; color = th.star_core, markersize = 9.5)

    ax_H = Axis(fig[2, 2];
        title = "Relative Energy Error",
        ylabel = L"|\Delta H / H_0|",
        yscale = log10,
        limits = ((0.0, data.T), (1e-6, 0.5)),
        xticks = [0, 15, 30, 45, 60, 75],
        yticks = ([1e-5, 1e-4, 1e-3, 1e-2, 1e-1],
            [L"10^{-5}", L"10^{-4}", L"10^{-3}", L"10^{-2}", L"10^{-1}"]),
        xticklabelsvisible = false
    )
    style_axis!(ax_H, th)

    ax_L = Axis(fig[3, 2];
        title = "Relative Angular Momentum Error",
        xlabel = L"t",
        ylabel = L"|\Delta L / L_0|",
        yscale = log10,
        limits = ((0.0, data.T), (1e-16, 0.1)),
        xticks = [0, 15, 30, 45, 60, 75],
        yticks = ([1e-15, 1e-12, 1e-9, 1e-6, 1e-3],
            [L"10^{-15}", L"10^{-12}", L"10^{-9}", L"10^{-6}", L"10^{-3}"])
    )
    style_axis!(ax_L, th)

    hlines!(ax_L, [eps(Float64)]; color = th.ref_line, linestyle = :dot, linewidth = 1.0)
    text!(ax_L, data.T * 0.98, 4.5e-14; text = "machine precision (~10⁻¹⁵)",
        color = th.subtext, fontsize = 9.5, align = (:right, :bottom))

    colsize!(fig.layout, 1, Relative(0.49))
    colsize!(fig.layout, 2, Relative(0.51))
    rowsize!(fig.layout, 1, Auto())
    rowgap!(fig.layout, 1, 10)
    rowgap!(fig.layout, 2, 10)
    colgap!(fig.layout, 1, 16)

    rk4_dH = safe_log_err(data.rk4.dH; floor = 1.1e-6)
    gl2_dH = safe_log_err(data.gl2.dH; floor = 1.1e-6)
    rk4_dL = safe_log_err(data.rk4.dL; floor = 1.2e-16)
    gl2_dL = safe_log_err(data.gl2.dL; floor = 1.2e-16)

    rk4_wake = Observable(Point2f[Point2f(data.rk4.hx[1], data.rk4.hy[1])])
    gl2_wake = Observable(Point2f[Point2f(data.gl2.hx[1], data.gl2.hy[1])])

    rk4_tail = Observable(Point2f[Point2f(data.rk4.hx[1], data.rk4.hy[1])])
    gl2_tail = Observable(Point2f[Point2f(data.gl2.hx[1], data.gl2.hy[1])])
    rk4_tail_col = Observable(RGBAf[RGBAf(th.rk4_color.r, th.rk4_color.g, th.rk4_color.b, 1.0)])
    gl2_tail_col = Observable(RGBAf[RGBAf(th.geo_color.r, th.geo_color.g, th.geo_color.b, 1.0)])
    rk4_glow_col = Observable(RGBAf[RGBAf(th.rk4_color.r, th.rk4_color.g, th.rk4_color.b, th.tail_glow_alpha)])
    gl2_glow_col = Observable(RGBAf[RGBAf(th.geo_color.r, th.geo_color.g, th.geo_color.b, th.tail_glow_alpha)])

    rk4_head = Observable(Point2f[Point2f(data.rk4.hx[1], data.rk4.hy[1])])
    gl2_head = Observable(Point2f[Point2f(data.gl2.hx[1], data.gl2.hy[1])])

    t_obs = Observable(Float64[data.ts[1]])
    rk4_H_obs = Observable(Float64[rk4_dH[1]])
    gl2_H_obs = Observable(Float64[gl2_dH[1]])
    rk4_L_obs = Observable(Float64[rk4_dL[1]])
    gl2_L_obs = Observable(Float64[gl2_dL[1]])

    rk4_H_pt = Observable(Point2f[Point2f(data.ts[1], rk4_dH[1])])
    gl2_H_pt = Observable(Point2f[Point2f(data.ts[1], gl2_dH[1])])
    rk4_L_pt = Observable(Point2f[Point2f(data.ts[1], rk4_dL[1])])
    gl2_L_pt = Observable(Point2f[Point2f(data.ts[1], gl2_dL[1])])

    lines!(ax_orb, rk4_wake;
        color = RGBAf(th.rk4_color.r, th.rk4_color.g, th.rk4_color.b, 0.24),
        linewidth = 1.05)
    lines!(ax_orb, gl2_wake;
        color = RGBAf(th.geo_color.r, th.geo_color.g, th.geo_color.b, 0.16),
        linewidth = 1.0)

    lines!(ax_orb, rk4_tail; color = rk4_glow_col, linewidth = 6.5, linecap = :round)
    lines!(ax_orb, gl2_tail; color = gl2_glow_col, linewidth = 6.8, linecap = :round)
    lines!(ax_orb, rk4_tail; color = rk4_tail_col, linewidth = 2.6, linecap = :round)
    lines!(ax_orb, gl2_tail; color = gl2_tail_col, linewidth = 2.8, linecap = :round)

    scatter!(ax_orb, rk4_head; color = th.rk4_glow, markersize = 20)
    scatter!(ax_orb, rk4_head; color = th.rk4_color, markersize = 8.5,
        strokecolor = th.bg, strokewidth = 1.1)
    scatter!(ax_orb, gl2_head; color = th.geo_glow, markersize = 20)
    scatter!(ax_orb, gl2_head; color = th.geo_color, markersize = 8.5,
        strokecolor = th.bg, strokewidth = 1.1)

    lines!(ax_H, t_obs, rk4_H_obs; color = th.rk4_color, linewidth = 1.8)
    lines!(ax_H, t_obs, gl2_H_obs; color = th.geo_color, linewidth = 1.65)
    scatter!(ax_H, rk4_H_pt; color = th.rk4_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)
    scatter!(ax_H, gl2_H_pt; color = th.geo_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)

    lines!(ax_L, t_obs, rk4_L_obs; color = th.rk4_color, linewidth = 1.8)
    lines!(ax_L, t_obs, gl2_L_obs; color = th.geo_color, linewidth = 1.65)
    scatter!(ax_L, rk4_L_pt; color = th.rk4_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)
    scatter!(ax_L, gl2_L_pt; color = th.geo_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)

    total_dense = length(data.rk4.ht)
    tail_len = round(Int, total_dense / 12.0 * 0.95)

    function update_frame!(frac::Float64)
        k_dense = clamp(round(Int, 1 + frac * (total_dense - 1)), 2, total_dense)
        k_step = clamp(round(Int, 1 + frac * (length(data.ts) - 1)), 2, length(data.ts))
        k0 = max(1, k_dense - tail_len)

        t_now = data.rk4.ht[k_dense]
        orbits = t_now / (2π)
        time_str[] = "t = $(lpad(string(round(t_now; digits = 1)), 4))   ($(round(orbits; digits = 1)) orbits)"

        rk4_wake[] = [Point2f(data.rk4.hx[i], data.rk4.hy[i]) for i in 1:k_dense]
        gl2_wake[] = [Point2f(data.gl2.hx[i], data.gl2.hy[i]) for i in 1:k_dense]

        ntail = k_dense - k0 + 1
        rk4_tail[] = [Point2f(data.rk4.hx[i], data.rk4.hy[i]) for i in k0:k_dense]
        gl2_tail[] = [Point2f(data.gl2.hx[i], data.gl2.hy[i]) for i in k0:k_dense]
        rk4_tail_col[] = tail_colors(th.rk4_color, ntail; power = 2.2, max_alpha = 1.0)
        gl2_tail_col[] = tail_colors(th.geo_color, ntail; power = 2.2, max_alpha = 1.0)
        rk4_glow_col[] = tail_colors(th.rk4_color, ntail; power = 2.6,
            max_alpha = th.tail_glow_alpha)
        gl2_glow_col[] = tail_colors(th.geo_color, ntail; power = 2.6,
            max_alpha = th.tail_glow_alpha)

        rk4_head[] = [Point2f(data.rk4.hx[k_dense], data.rk4.hy[k_dense])]
        gl2_head[] = [Point2f(data.gl2.hx[k_dense], data.gl2.hy[k_dense])]

        t_obs[] = data.ts[2:k_step]
        rk4_H_obs[] = rk4_dH[2:k_step]
        gl2_H_obs[] = gl2_dH[2:k_step]
        rk4_L_obs[] = rk4_dL[2:k_step]
        gl2_L_obs[] = gl2_dL[2:k_step]

        rk4_H_pt[] = [Point2f(data.ts[k_step], rk4_dH[k_step])]
        gl2_H_pt[] = [Point2f(data.ts[k_step], gl2_dH[k_step])]
        rk4_L_pt[] = [Point2f(data.ts[k_step], rk4_dL[k_step])]
        gl2_L_pt[] = [Point2f(data.ts[k_step], gl2_dL[k_step])]
    end

    if keyframes_only
        update_frame!(0.95)
        out_png = joinpath(outdir, "kepler_$(th.name)_keyframe.png")
        save(out_png, fig; px_per_unit = 1.5)
        return out_png
    end

    out_webp = joinpath(outdir, "kepler_$(th.name).webp")
    mktempdir() do fdir
        for fi in 1:nframes
            update_frame!((fi - 1) / (nframes - 1))
            save(joinpath(fdir, "frame_$(lpad(fi, 4, '0')).png"), fig; px_per_unit = 1.25)
        end
        encode_webp(fdir, out_webp; fps = fps, hold_ms = 1400, quality = 82)
    end
    return out_webp
end

# -----------------------------------------------------------------------------
# Example 2: Tokamak Guiding-Centre Banana Orbit (Degenerate Lagrangian)
# -----------------------------------------------------------------------------

function compute_gc4d_data()
    Δt = 1.5
    T = 1000.0
    ode = GuidingCenter4d.odeproblem(; timespan = (0.0, T), timestep = Δt)
    lode = GuidingCenter4d.lodeproblem(; timespan = (0.0, T), timestep = Δt)

    sol_rk4 = integrate(ode, RK4())
    sol_vprk = integrate(lode, VPRKpSymmetric(Gauss(2)))

    ode_ref = GuidingCenter4d.odeproblem(; timespan = (0.0, 30.0), timestep = 0.05)
    sol_ref = integrate(ode_ref, Gauss(2))
    ref_R = [hypot(sol_ref.q[i][1], sol_ref.q[i][2]) for i in 0:ntime(sol_ref)]
    ref_Z = [sol_ref.q[i][3] for i in 0:ntime(sol_ref)]

    params = parameters(ode)
    n = ntime(sol_rk4)
    ts = [sol_rk4.t[i] for i in 0:n]
    H0 = GuidingCenter4d.hamiltonian(0.0, sol_rk4.q[0], params)
    P0 = GuidingCenter4d.toroidal_momentum(0.0, sol_rk4.q[0], params)

    vfun = functions(ode).v

    function extract(sol)
        Rs = Vector{Float64}(undef, n + 1)
        Zs = Vector{Float64}(undef, n + 1)
        vRs = Vector{Float64}(undef, n + 1)
        vZs = Vector{Float64}(undef, n + 1)
        dH = Vector{Float64}(undef, n + 1)
        dP = Vector{Float64}(undef, n + 1)
        vel = similar(sol.q[0])
        for i in 0:n
            q = sol.q[i]
            R = hypot(q[1], q[2])
            vfun(vel, sol.t[i], q, params)
            k = i + 1
            Rs[k] = R
            Zs[k] = q[3]
            vRs[k] = (q[1] * vel[1] + q[2] * vel[2]) / R
            vZs[k] = vel[3]
            dH[k] = (GuidingCenter4d.hamiltonian(sol.t[i], q, params) - H0) / abs(H0)
            dP[k] = (GuidingCenter4d.toroidal_momentum(sol.t[i], q, params) - P0) / abs(P0)
        end
        ht, hR, hZ = hermite_sample(Rs, Zs, vRs, vZs, ts, 4)
        return (; Rs, Zs, dH, dP, ht, hR, hZ)
    end

    return (;
        Δt, T, ts, n, R₀ = params.R₀,
        rk4 = extract(sol_rk4),
        vprk = extract(sol_vprk),
        ref_R, ref_Z
    )
end

function render_gc4d(data, th::ThemeSpec, outdir::String;
        nframes::Int = 250, fps::Int = 24, keyframes_only::Bool = false)
    fig = Figure(size = (960, 500), backgroundcolor = th.bg,
        figure_padding = (14, 18, 12, 14))

    time_str = Observable("t =    0.0")
    build_header!(fig, th,
        "Tokamak Guiding-Centre Banana Orbit",
        "Non-canonical degenerate Lagrangian  •  Δt = 1.5  (4th-order methods)",
        "VPRKpSymmetric(Gauss(2))", "RK4", time_str)

    ax_pol = Axis(fig[2:3, 1];
        title = "Poloidal Cross-Section  (R, Z)",
        xlabel = L"R", ylabel = L"Z",
        aspect = DataAspect(),
        limits = ((0.90, 1.68), (-0.46, 0.46)),
        xticks = [1.0, 1.2, 1.4, 1.6],
        yticks = [-0.4, -0.2, 0.0, 0.2, 0.4]
    )
    style_axis!(ax_pol, th)

    θf = range(-π / 2, π / 2; length = 200)
    for r in (0.15, 0.30, 0.45, 0.60)
        lines!(ax_pol, data.R₀ .+ r .* cos.(θf), r .* sin.(θf);
            color = th.flux_line, linestyle = :dot, linewidth = 1.0)
    end
    scatter!(ax_pol, [data.R₀], [0.0];
        color = th.axis_mark, marker = :cross, markersize = 10)
    text!(ax_pol, data.R₀ + 0.015, -0.025; text = "mag. axis",
        color = th.subtext, fontsize = 9.0, align = (:left, :top))

    lines!(ax_pol, data.ref_R, data.ref_Z;
        color = th.ref_line, linestyle = :dash, linewidth = 1.1)

    ax_H = Axis(fig[2, 2];
        title = "Relative Energy Error",
        ylabel = L"|\Delta H / H_0|",
        yscale = log10,
        limits = ((0.0, data.T), (3e-7, 0.06)),
        xticks = [0, 250, 500, 750, 1000],
        yticks = ([1e-6, 1e-5, 1e-4, 1e-3, 1e-2],
            [L"10^{-6}", L"10^{-5}", L"10^{-4}", L"10^{-3}", L"10^{-2}"]),
        xticklabelsvisible = false
    )
    style_axis!(ax_H, th)

    ax_P = Axis(fig[3, 2];
        title = "Relative Toroidal Momentum Error",
        xlabel = L"t",
        ylabel = L"|\Delta P_\zeta / P_{\zeta,0}|",
        yscale = log10,
        limits = ((0.0, data.T), (2e-8, 3.0)),
        xticks = [0, 250, 500, 750, 1000],
        yticks = ([1e-7, 1e-5, 1e-3, 1e-1, 1.0],
            [L"10^{-7}", L"10^{-5}", L"10^{-3}", L"10^{-1}", L"10^{0}"])
    )
    style_axis!(ax_P, th)

    colsize!(fig.layout, 1, Relative(0.49))
    colsize!(fig.layout, 2, Relative(0.51))
    rowsize!(fig.layout, 1, Auto())
    rowgap!(fig.layout, 1, 10)
    rowgap!(fig.layout, 2, 10)
    colgap!(fig.layout, 1, 16)

    rk4_dH = safe_log_err(data.rk4.dH; floor = 3.5e-7)
    vp_dH = safe_log_err(data.vprk.dH; floor = 3.5e-7)
    rk4_dP = safe_log_err(data.rk4.dP; floor = 2.5e-8)
    vp_dP = safe_log_err(data.vprk.dP; floor = 2.5e-8)

    rk4_wake = Observable(Point2f[Point2f(data.rk4.hR[1], data.rk4.hZ[1])])
    vp_wake = Observable(Point2f[Point2f(data.vprk.hR[1], data.vprk.hZ[1])])

    rk4_tail = Observable(Point2f[Point2f(data.rk4.hR[1], data.rk4.hZ[1])])
    vp_tail = Observable(Point2f[Point2f(data.vprk.hR[1], data.vprk.hZ[1])])
    rk4_tail_col = Observable(RGBAf[RGBAf(th.rk4_color.r, th.rk4_color.g, th.rk4_color.b, 1.0)])
    vp_tail_col = Observable(RGBAf[RGBAf(th.geo_color.r, th.geo_color.g, th.geo_color.b, 1.0)])
    rk4_glow_col = Observable(RGBAf[RGBAf(th.rk4_color.r, th.rk4_color.g, th.rk4_color.b, th.tail_glow_alpha)])
    vp_glow_col = Observable(RGBAf[RGBAf(th.geo_color.r, th.geo_color.g, th.geo_color.b, th.tail_glow_alpha)])

    rk4_head = Observable(Point2f[Point2f(data.rk4.hR[1], data.rk4.hZ[1])])
    vp_head = Observable(Point2f[Point2f(data.vprk.hR[1], data.vprk.hZ[1])])

    t_obs = Observable(Float64[data.ts[1]])
    rk4_H_obs = Observable(Float64[rk4_dH[1]])
    vp_H_obs = Observable(Float64[vp_dH[1]])
    rk4_P_obs = Observable(Float64[rk4_dP[1]])
    vp_P_obs = Observable(Float64[vp_dP[1]])

    rk4_H_pt = Observable(Point2f[Point2f(data.ts[1], rk4_dH[1])])
    vp_H_pt = Observable(Point2f[Point2f(data.ts[1], vp_dH[1])])
    rk4_P_pt = Observable(Point2f[Point2f(data.ts[1], rk4_dP[1])])
    vp_P_pt = Observable(Point2f[Point2f(data.ts[1], vp_dP[1])])

    lines!(ax_pol, rk4_wake;
        color = RGBAf(th.rk4_color.r, th.rk4_color.g, th.rk4_color.b, 0.22),
        linewidth = 1.0)
    lines!(ax_pol, vp_wake;
        color = RGBAf(th.geo_color.r, th.geo_color.g, th.geo_color.b, 0.16),
        linewidth = 1.0)

    lines!(ax_pol, rk4_tail; color = rk4_glow_col, linewidth = 6.5, linecap = :round)
    lines!(ax_pol, vp_tail; color = vp_glow_col, linewidth = 6.8, linecap = :round)
    lines!(ax_pol, rk4_tail; color = rk4_tail_col, linewidth = 2.6, linecap = :round)
    lines!(ax_pol, vp_tail; color = vp_tail_col, linewidth = 2.8, linecap = :round)

    scatter!(ax_pol, rk4_head; color = th.rk4_glow, markersize = 20)
    scatter!(ax_pol, rk4_head; color = th.rk4_color, markersize = 8.5,
        strokecolor = th.bg, strokewidth = 1.1)
    scatter!(ax_pol, vp_head; color = th.geo_glow, markersize = 20)
    scatter!(ax_pol, vp_head; color = th.geo_color, markersize = 8.5,
        strokecolor = th.bg, strokewidth = 1.1)

    lines!(ax_H, t_obs, rk4_H_obs; color = th.rk4_color, linewidth = 1.65)
    lines!(ax_H, t_obs, vp_H_obs; color = th.geo_color, linewidth = 1.2)
    scatter!(ax_H, rk4_H_pt; color = th.rk4_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)
    scatter!(ax_H, vp_H_pt; color = th.geo_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)

    lines!(ax_P, t_obs, rk4_P_obs; color = th.rk4_color, linewidth = 1.65)
    lines!(ax_P, t_obs, vp_P_obs; color = th.geo_color, linewidth = 1.2)
    scatter!(ax_P, rk4_P_pt; color = th.rk4_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)
    scatter!(ax_P, vp_P_pt; color = th.geo_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)

    total_dense = length(data.rk4.ht)
    tail_len = round(Int, total_dense * (34.0 / data.T))

    function update_frame!(frac::Float64)
        k_dense = clamp(round(Int, 1 + frac * (total_dense - 1)), 2, total_dense)
        k_step = clamp(round(Int, 1 + frac * (length(data.ts) - 1)), 2, length(data.ts))
        k0 = max(1, k_dense - tail_len)

        t_now = data.rk4.ht[k_dense]
        time_str[] = "t = $(lpad(string(round(t_now; digits = 1)), 6))"

        rk4_wake[] = [Point2f(data.rk4.hR[i], data.rk4.hZ[i]) for i in 1:k_dense]
        vp_wake[] = [Point2f(data.vprk.hR[i], data.vprk.hZ[i]) for i in 1:k_dense]

        ntail = k_dense - k0 + 1
        rk4_tail[] = [Point2f(data.rk4.hR[i], data.rk4.hZ[i]) for i in k0:k_dense]
        vp_tail[] = [Point2f(data.vprk.hR[i], data.vprk.hZ[i]) for i in k0:k_dense]
        rk4_tail_col[] = tail_colors(th.rk4_color, ntail; power = 2.0, max_alpha = 1.0)
        vp_tail_col[] = tail_colors(th.geo_color, ntail; power = 2.0, max_alpha = 1.0)
        rk4_glow_col[] = tail_colors(th.rk4_color, ntail; power = 2.4,
            max_alpha = th.tail_glow_alpha)
        vp_glow_col[] = tail_colors(th.geo_color, ntail; power = 2.4,
            max_alpha = th.tail_glow_alpha)

        rk4_head[] = [Point2f(data.rk4.hR[k_dense], data.rk4.hZ[k_dense])]
        vp_head[] = [Point2f(data.vprk.hR[k_dense], data.vprk.hZ[k_dense])]

        t_obs[] = data.ts[2:k_step]
        rk4_H_obs[] = rk4_dH[2:k_step]
        vp_H_obs[] = vp_dH[2:k_step]
        rk4_P_obs[] = rk4_dP[2:k_step]
        vp_P_obs[] = vp_dP[2:k_step]

        rk4_H_pt[] = [Point2f(data.ts[k_step], rk4_dH[k_step])]
        vp_H_pt[] = [Point2f(data.ts[k_step], vp_dH[k_step])]
        rk4_P_pt[] = [Point2f(data.ts[k_step], rk4_dP[k_step])]
        vp_P_pt[] = [Point2f(data.ts[k_step], vp_dP[k_step])]
    end

    if keyframes_only
        update_frame!(0.95)
        out_png = joinpath(outdir, "guiding_center_$(th.name)_keyframe.png")
        save(out_png, fig; px_per_unit = 1.5)
        return out_png
    end

    out_webp = joinpath(outdir, "guiding_center_$(th.name).webp")
    mktempdir() do fdir
        for fi in 1:nframes
            update_frame!((fi - 1) / (nframes - 1))
            save(joinpath(fdir, "frame_$(lpad(fi, 4, '0')).png"), fig; px_per_unit = 1.25)
        end
        encode_webp(fdir, out_webp; fps = fps, hold_ms = 1400, quality = 82)
    end
    return out_webp
end

# -----------------------------------------------------------------------------
# CLI entry point
# -----------------------------------------------------------------------------

function parse_args(args::Vector{String})
    results_dir = joinpath(pwd(), "results")
    keyframes_only = false
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--results-dir"
            i < length(args) || error("--results-dir requires a path argument")
            results_dir = args[i + 1]
            i += 2
        elseif startswith(arg, "--results-dir=")
            results_dir = String(split(arg, "="; limit = 2)[2])
            isempty(results_dir) && error("--results-dir requires a path argument")
            i += 1
        elseif arg == "--keyframes-only"
            keyframes_only = true
            i += 1
        else
            error("unknown argument: $arg")
        end
    end
    return (; results_dir, keyframes_only)
end

function main(args::Vector{String} = ARGS)
    opts = parse_args(args)
    mkpath(opts.results_dir)
    kepler_data = compute_kepler_data()
    gc4d_data = compute_gc4d_data()
    outputs = String[]
    for th in (DARK_THEME, LIGHT_THEME)
        push!(outputs, render_kepler(kepler_data, th, opts.results_dir;
            keyframes_only = opts.keyframes_only))
        push!(outputs, render_gc4d(gc4d_data, th, opts.results_dir;
            keyframes_only = opts.keyframes_only))
    end
    return outputs
end

if abspath(PROGRAM_FILE) == @__FILE__
    for path in main()
        println("Wrote ", path, " (", round(filesize(path) / 1024; digits = 1), " KiB)")
    end
end
