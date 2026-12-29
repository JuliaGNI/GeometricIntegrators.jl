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

function find_img2webp()
    img2webp = Sys.which("img2webp")
    img2webp === nothing &&
        error("`img2webp` is not on PATH; install `webp` (e.g. `brew install webp` or `apt install webp`)")
    return img2webp
end

function encode_webp(frames_dir::String, out_webp::String; fps::Int = 28,
        hold_ms::Int = 1400, quality::Int = 82)
    img2webp = find_img2webp()
    pngs = sort(filter(f -> endswith(f, ".png"), readdir(frames_dir; join = true)))
    frame_ms = round(Int, 1000 / fps)
    args = String["-loop", "0", "-mixed", "-q", string(quality), "-m", "4"]
    for (i, p) in enumerate(pngs)
        d = (i == length(pngs)) ? hold_ms : frame_ms
        push!(args, "-d", string(d), p)
    end
    out_dir = dirname(abspath(out_webp))
    tmp_webp = tempname(out_dir; cleanup = false) * ".webp"
    push!(args, "-o", tmp_webp)
    errbuf = IOBuffer()
    try
        run(pipeline(Cmd([img2webp; args]); stdout = devnull, stderr = errbuf))
        mv(tmp_webp, out_webp; force = true)
    catch err
        isfile(tmp_webp) && rm(tmp_webp; force = true)
        msg = strip(String(take!(errbuf)))
        isempty(msg) ? rethrow(err) : error("img2webp failed: $msg")
    end
    return filesize(out_webp)
end

function render_comparison(
        decorate_orbit!::F1, decorate_err2!::F2, format_time::F3,
        th::ThemeSpec, outdir::String;
        stem::String, title::String, subtitle::String,
        geo_label::String, rk4_label::String, init_time_str::String,
        orbit_title::String, orbit_xlabel, orbit_ylabel,
        orbit_limits, orbit_xticks, orbit_yticks,
        err1_title::String, err1_ylabel, err1_limits, err1_xticks, err1_yticks,
        err1_floor::Float64, err1_rk4_lw::Float64, err1_geo_lw::Float64,
        err2_title::String, err2_xlabel, err2_ylabel, err2_limits, err2_xticks, err2_yticks,
        err2_floor::Float64, err2_rk4_lw::Float64, err2_geo_lw::Float64,
        ts::Vector{Float64},
        rk4_hx::Vector{Float64}, rk4_hy::Vector{Float64}, rk4_ht::Vector{Float64},
        geo_hx::Vector{Float64}, geo_hy::Vector{Float64},
        rk4_e1::Vector{Float64}, geo_e1::Vector{Float64},
        rk4_e2::Vector{Float64}, geo_e2::Vector{Float64},
        wake_rk4_alpha::Float64, wake_rk4_lw::Float64,
        tail_len::Int, tail_power::Float64, glow_power::Float64,
        nframes::Int, fps::Int, keyframes_only::Bool = false) where {F1, F2, F3}
    fig = Figure(size = (960, 500), backgroundcolor = th.bg,
        figure_padding = (14, 18, 12, 14))

    time_str = Observable(init_time_str)
    build_header!(fig, th, title, subtitle, geo_label, rk4_label, time_str)

    ax_orb = Axis(fig[2:3, 1];
        title = orbit_title,
        xlabel = orbit_xlabel, ylabel = orbit_ylabel,
        aspect = DataAspect(),
        limits = orbit_limits,
        xticks = orbit_xticks,
        yticks = orbit_yticks
    )
    style_axis!(ax_orb, th)
    decorate_orbit!(ax_orb)

    ax_e1 = Axis(fig[2, 2];
        title = err1_title,
        ylabel = err1_ylabel,
        yscale = log10,
        limits = err1_limits,
        xticks = err1_xticks,
        yticks = err1_yticks,
        xticklabelsvisible = false
    )
    style_axis!(ax_e1, th)

    ax_e2 = Axis(fig[3, 2];
        title = err2_title,
        xlabel = err2_xlabel,
        ylabel = err2_ylabel,
        yscale = log10,
        limits = err2_limits,
        xticks = err2_xticks,
        yticks = err2_yticks
    )
    style_axis!(ax_e2, th)
    decorate_err2!(ax_e2)

    colsize!(fig.layout, 1, Relative(0.49))
    colsize!(fig.layout, 2, Relative(0.51))
    rowsize!(fig.layout, 1, Auto())
    rowgap!(fig.layout, 1, 10)
    rowgap!(fig.layout, 2, 10)
    colgap!(fig.layout, 1, 16)

    rk4_d1 = safe_log_err(rk4_e1; floor = err1_floor)
    geo_d1 = safe_log_err(geo_e1; floor = err1_floor)
    rk4_d2 = safe_log_err(rk4_e2; floor = err2_floor)
    geo_d2 = safe_log_err(geo_e2; floor = err2_floor)

    rk4_wake = Observable(Point2f[Point2f(rk4_hx[1], rk4_hy[1])])
    geo_wake = Observable(Point2f[Point2f(geo_hx[1], geo_hy[1])])

    rk4_tail = Observable(Point2f[Point2f(rk4_hx[1], rk4_hy[1])])
    geo_tail = Observable(Point2f[Point2f(geo_hx[1], geo_hy[1])])
    rk4_tail_col = Observable(RGBAf[RGBAf(th.rk4_color.r, th.rk4_color.g, th.rk4_color.b, 1.0)])
    geo_tail_col = Observable(RGBAf[RGBAf(th.geo_color.r, th.geo_color.g, th.geo_color.b, 1.0)])
    rk4_glow_col = Observable(RGBAf[RGBAf(th.rk4_color.r, th.rk4_color.g, th.rk4_color.b, th.tail_glow_alpha)])
    geo_glow_col = Observable(RGBAf[RGBAf(th.geo_color.r, th.geo_color.g, th.geo_color.b, th.tail_glow_alpha)])

    rk4_head = Observable(Point2f[Point2f(rk4_hx[1], rk4_hy[1])])
    geo_head = Observable(Point2f[Point2f(geo_hx[1], geo_hy[1])])

    t_obs = Observable(Float64[ts[1]])
    rk4_e1_obs = Observable(Float64[rk4_d1[1]])
    geo_e1_obs = Observable(Float64[geo_d1[1]])
    rk4_e2_obs = Observable(Float64[rk4_d2[1]])
    geo_e2_obs = Observable(Float64[geo_d2[1]])

    rk4_e1_pt = Observable(Point2f[Point2f(ts[1], rk4_d1[1])])
    geo_e1_pt = Observable(Point2f[Point2f(ts[1], geo_d1[1])])
    rk4_e2_pt = Observable(Point2f[Point2f(ts[1], rk4_d2[1])])
    geo_e2_pt = Observable(Point2f[Point2f(ts[1], geo_d2[1])])

    lines!(ax_orb, rk4_wake;
        color = RGBAf(th.rk4_color.r, th.rk4_color.g, th.rk4_color.b, wake_rk4_alpha),
        linewidth = wake_rk4_lw)
    lines!(ax_orb, geo_wake;
        color = RGBAf(th.geo_color.r, th.geo_color.g, th.geo_color.b, 0.16),
        linewidth = 1.0)

    lines!(ax_orb, rk4_tail; color = rk4_glow_col, linewidth = 6.5, linecap = :round)
    lines!(ax_orb, geo_tail; color = geo_glow_col, linewidth = 6.8, linecap = :round)
    lines!(ax_orb, rk4_tail; color = rk4_tail_col, linewidth = 2.6, linecap = :round)
    lines!(ax_orb, geo_tail; color = geo_tail_col, linewidth = 2.8, linecap = :round)

    scatter!(ax_orb, rk4_head; color = th.rk4_glow, markersize = 20)
    scatter!(ax_orb, rk4_head; color = th.rk4_color, markersize = 8.5,
        strokecolor = th.bg, strokewidth = 1.1)
    scatter!(ax_orb, geo_head; color = th.geo_glow, markersize = 20)
    scatter!(ax_orb, geo_head; color = th.geo_color, markersize = 8.5,
        strokecolor = th.bg, strokewidth = 1.1)

    lines!(ax_e1, t_obs, rk4_e1_obs; color = th.rk4_color, linewidth = err1_rk4_lw)
    lines!(ax_e1, t_obs, geo_e1_obs; color = th.geo_color, linewidth = err1_geo_lw)
    scatter!(ax_e1, rk4_e1_pt; color = th.rk4_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)
    scatter!(ax_e1, geo_e1_pt; color = th.geo_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)

    lines!(ax_e2, t_obs, rk4_e2_obs; color = th.rk4_color, linewidth = err2_rk4_lw)
    lines!(ax_e2, t_obs, geo_e2_obs; color = th.geo_color, linewidth = err2_geo_lw)
    scatter!(ax_e2, rk4_e2_pt; color = th.rk4_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)
    scatter!(ax_e2, geo_e2_pt; color = th.geo_color, markersize = 7,
        strokecolor = th.bg, strokewidth = 1.0)

    total_dense = length(rk4_ht)

    function update_frame!(frac::Float64)
        k_dense = clamp(round(Int, 1 + frac * (total_dense - 1)), 2, total_dense)
        k_step = clamp(round(Int, 1 + frac * (length(ts) - 1)), 2, length(ts))
        k0 = max(1, k_dense - tail_len)

        time_str[] = format_time(rk4_ht[k_dense])

        rk4_wake[] = [Point2f(rk4_hx[i], rk4_hy[i]) for i in 1:k_dense]
        geo_wake[] = [Point2f(geo_hx[i], geo_hy[i]) for i in 1:k_dense]

        ntail = k_dense - k0 + 1
        rk4_tail[] = [Point2f(rk4_hx[i], rk4_hy[i]) for i in k0:k_dense]
        geo_tail[] = [Point2f(geo_hx[i], geo_hy[i]) for i in k0:k_dense]
        rk4_tail_col[] = tail_colors(th.rk4_color, ntail; power = tail_power, max_alpha = 1.0)
        geo_tail_col[] = tail_colors(th.geo_color, ntail; power = tail_power, max_alpha = 1.0)
        rk4_glow_col[] = tail_colors(th.rk4_color, ntail; power = glow_power,
            max_alpha = th.tail_glow_alpha)
        geo_glow_col[] = tail_colors(th.geo_color, ntail; power = glow_power,
            max_alpha = th.tail_glow_alpha)

        rk4_head[] = [Point2f(rk4_hx[k_dense], rk4_hy[k_dense])]
        geo_head[] = [Point2f(geo_hx[k_dense], geo_hy[k_dense])]

        t_obs[] = ts[2:k_step]
        rk4_e1_obs[] = rk4_d1[2:k_step]
        geo_e1_obs[] = geo_d1[2:k_step]
        rk4_e2_obs[] = rk4_d2[2:k_step]
        geo_e2_obs[] = geo_d2[2:k_step]

        rk4_e1_pt[] = [Point2f(ts[k_step], rk4_d1[k_step])]
        geo_e1_pt[] = [Point2f(ts[k_step], geo_d1[k_step])]
        rk4_e2_pt[] = [Point2f(ts[k_step], rk4_d2[k_step])]
        geo_e2_pt[] = [Point2f(ts[k_step], geo_d2[k_step])]
    end

    if keyframes_only
        update_frame!(0.95)
        out_png = joinpath(outdir, "$(stem)_$(th.name)_keyframe.png")
        save(out_png, fig; px_per_unit = 1.5)
        return out_png
    end

    out_webp = joinpath(outdir, "$(stem)_$(th.name).webp")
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
    decorate_orbit! = ax_orb -> begin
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
    end

    decorate_err2! = ax_L -> begin
        hlines!(
            ax_L, [eps(Float64)]; color = th.ref_line, linestyle = :dot, linewidth = 1.0)
        text!(ax_L, data.T * 0.98, 4.5e-14; text = "machine precision (~10⁻¹⁵)",
            color = th.subtext, fontsize = 9.5, align = (:right, :bottom))
    end

    format_time = t_now -> begin
        orbits = t_now / (2π)
        "t = $(lpad(string(round(t_now; digits = 1)), 4))   ($(round(orbits; digits = 1)) orbits)"
    end

    return render_comparison(decorate_orbit!, decorate_err2!, format_time, th, outdir;
        stem = "kepler",
        title = "Kepler Two-Body Problem",
        subtitle = "Canonical Hamiltonian  •  eccentricity e = 0.6,  Δt = 0.14  (4th-order methods)",
        geo_label = "Gauss(2)  (symplectic)",
        rk4_label = "RK4  (classical)",
        init_time_str = "t =  0.0   (0.0 orbits)",
        orbit_title = "Physical Orbit  (q₁, q₂)",
        orbit_xlabel = L"q_1", orbit_ylabel = L"q_2",
        orbit_limits = ((-1.78, 0.62), (-1.06, 1.06)),
        orbit_xticks = [-1.5, -1.0, -0.5, 0.0, 0.5],
        orbit_yticks = [-1.0, -0.5, 0.0, 0.5, 1.0],
        err1_title = "Relative Energy Error",
        err1_ylabel = L"|\Delta H / H_0|",
        err1_limits = ((0.0, data.T), (1e-6, 0.5)),
        err1_xticks = [0, 15, 30, 45, 60, 75],
        err1_yticks = ([1e-5, 1e-4, 1e-3, 1e-2, 1e-1],
            [L"10^{-5}", L"10^{-4}", L"10^{-3}", L"10^{-2}", L"10^{-1}"]),
        err1_floor = 1.1e-6, err1_rk4_lw = 1.8, err1_geo_lw = 1.65,
        err2_title = "Relative Angular Momentum Error",
        err2_xlabel = L"t", err2_ylabel = L"|\Delta L / L_0|",
        err2_limits = ((0.0, data.T), (1e-16, 0.1)),
        err2_xticks = [0, 15, 30, 45, 60, 75],
        err2_yticks = ([1e-15, 1e-12, 1e-9, 1e-6, 1e-3],
            [L"10^{-15}", L"10^{-12}", L"10^{-9}", L"10^{-6}", L"10^{-3}"]),
        err2_floor = 1.2e-16, err2_rk4_lw = 1.8, err2_geo_lw = 1.65,
        ts = data.ts,
        rk4_hx = data.rk4.hx, rk4_hy = data.rk4.hy, rk4_ht = data.rk4.ht,
        geo_hx = data.gl2.hx, geo_hy = data.gl2.hy,
        rk4_e1 = data.rk4.dH, geo_e1 = data.gl2.dH,
        rk4_e2 = data.rk4.dL, geo_e2 = data.gl2.dL,
        wake_rk4_alpha = 0.24, wake_rk4_lw = 1.05,
        tail_len = round(Int, length(data.rk4.ht) / 12.0 * 0.95),
        tail_power = 2.2, glow_power = 2.6,
        nframes = nframes, fps = fps, keyframes_only = keyframes_only)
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
    decorate_orbit! = ax_pol -> begin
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
    end

    format_time = t_now -> "t = $(lpad(string(round(t_now; digits = 1)), 6))"

    return render_comparison(decorate_orbit!, Returns(nothing), format_time, th, outdir;
        stem = "guiding_center",
        title = "Tokamak Guiding-Centre Banana Orbit",
        subtitle = "Non-canonical degenerate Lagrangian  •  Δt = 1.5  (4th-order methods)",
        geo_label = "VPRKpSymmetric(Gauss(2))",
        rk4_label = "RK4",
        init_time_str = "t =    0.0",
        orbit_title = "Poloidal Cross-Section  (R, Z)",
        orbit_xlabel = L"R", orbit_ylabel = L"Z",
        orbit_limits = ((0.90, 1.68), (-0.46, 0.46)),
        orbit_xticks = [1.0, 1.2, 1.4, 1.6],
        orbit_yticks = [-0.4, -0.2, 0.0, 0.2, 0.4],
        err1_title = "Relative Energy Error",
        err1_ylabel = L"|\Delta H / H_0|",
        err1_limits = ((0.0, data.T), (3e-7, 0.06)),
        err1_xticks = [0, 250, 500, 750, 1000],
        err1_yticks = ([1e-6, 1e-5, 1e-4, 1e-3, 1e-2],
            [L"10^{-6}", L"10^{-5}", L"10^{-4}", L"10^{-3}", L"10^{-2}"]),
        err1_floor = 3.5e-7, err1_rk4_lw = 1.65, err1_geo_lw = 1.2,
        err2_title = "Relative Toroidal Momentum Error",
        err2_xlabel = L"t", err2_ylabel = L"|\Delta P_\zeta / P_{\zeta,0}|",
        err2_limits = ((0.0, data.T), (2e-8, 3.0)),
        err2_xticks = [0, 250, 500, 750, 1000],
        err2_yticks = ([1e-7, 1e-5, 1e-3, 1e-1, 1.0],
            [L"10^{-7}", L"10^{-5}", L"10^{-3}", L"10^{-1}", L"10^{0}"]),
        err2_floor = 2.5e-8, err2_rk4_lw = 1.65, err2_geo_lw = 1.2,
        ts = data.ts,
        rk4_hx = data.rk4.hR, rk4_hy = data.rk4.hZ, rk4_ht = data.rk4.ht,
        geo_hx = data.vprk.hR, geo_hy = data.vprk.hZ,
        rk4_e1 = data.rk4.dH, geo_e1 = data.vprk.dH,
        rk4_e2 = data.rk4.dP, geo_e2 = data.vprk.dP,
        wake_rk4_alpha = 0.22, wake_rk4_lw = 1.0,
        tail_len = round(Int, length(data.rk4.ht) * (34.0 / data.T)),
        tail_power = 2.0, glow_power = 2.4,
        nframes = nframes, fps = fps, keyframes_only = keyframes_only)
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
            val = args[i + 1]
            (isempty(val) || startswith(val, "-")) &&
                error("--results-dir requires a path argument")
            results_dir = val
            i += 2
        elseif startswith(arg, "--results-dir=")
            val = String(split(arg, "="; limit = 2)[2])
            isempty(val) && error("--results-dir requires a path argument")
            results_dir = val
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
    opts.keyframes_only || find_img2webp()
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
