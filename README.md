# GeometricIntegrators.jl

*Julia library of geometric integrators for differential equations.*

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliagni.github.io/GeometricIntegrators.jl/stable)
[![Latest](https://img.shields.io/badge/docs-latest-blue.svg)](https://juliagni.github.io/GeometricIntegrators.jl/latest)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![PkgEval Status](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/G/GeometricIntegrators.svg)](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/G/GeometricIntegrators.html)
[![CI](https://github.com/JuliaGNI/GeometricIntegrators.jl/workflows/CI/badge.svg)](https://github.com/JuliaGNI/GeometricIntegrators.jl/actions?query=workflow:CI)
[![Coverage](https://codecov.io/gh/JuliaGNI/GeometricIntegrators.jl/branch/main/graph/badge.svg?token=CBFbr4QfiD)](https://codecov.io/gh/JuliaGNI/GeometricIntegrators.jl)
[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.3648325.svg)](https://doi.org/10.5281/zenodo.3648325)

GeometricIntegrators.jl is a library of structure-preserving integrators for ordinary differential
equations (ODEs), differential algebraic equations (DAEs), and stochastic differential equations
(SDEs) in Julia. It collects symplectic, variational, energy-preserving, splitting, and classical
methods under a unified interface so you can test and compare algorithms on long-time simulations
with millions of time steps.

The package offers both a high-level interface that solves a problem in a few lines and a lean
low-level interface for embedding integrators inside application codes. Multiple dispatch lets you
extend the library with custom equation types, tableaus, quadrature rules, and nonlinear solvers.


## Installation

Install *GeometricIntegrators.jl* from the Julia REPL:

```julia
]add GeometricIntegrators
```

To run the benchmark problems and visualisations below, also install `GeometricProblems` and
`CairoMakie`:

```julia
]add GeometricProblems CairoMakie
```


## Quick Tutorial: Eccentric Kepler Orbit

Every simulation in *GeometricIntegrators.jl* starts with a **problem** (which encodes the
equations, geometric structure, initial conditions, time span, and time step) and a **method**.

Consider the planar gravitational two-body (Kepler) problem with Hamiltonian
$H(q, p) = \tfrac{1}{2}\|p\|^2 - 1 / \|q\|$ and conserved angular momentum
$L(q, p) = q_1 p_2 - q_2 p_1$, initialised at perihelion of an ellipse with eccentricity
$e = 0.6$:

```julia
using GeometricIntegrators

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

prob = HODEProblem(v!, f!, hamiltonian, (0.0, 24π), 0.14, q₀, p₀;
    invariants = (h = hamiltonian, L = angular_momentum))
```

Now integrate the same `HODEProblem` over 12 orbits with two 4th-order methods — classical explicit
`RK4()` and 2-stage symplectic Gauss–Legendre `Gauss(2)` — and compute the relative invariant
errors:

```julia
sol_rk4 = integrate(prob, RK4())
sol_gl2 = integrate(prob, Gauss(2))

_, ΔH_rk4 = compute_invariant_error(sol_rk4.t, sol_rk4.q, sol_rk4.p, parameters(prob), hamiltonian)
_, ΔH_gl2 = compute_invariant_error(sol_gl2.t, sol_gl2.q, sol_gl2.p, parameters(prob), hamiltonian)
_, ΔL_rk4 = compute_invariant_error(sol_rk4.t, sol_rk4.q, sol_rk4.p, parameters(prob), angular_momentum)
_, ΔL_gl2 = compute_invariant_error(sol_gl2.t, sol_gl2.q, sol_gl2.p, parameters(prob), angular_momentum)
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/integrators/kepler_dark.webp">
  <source media="(prefers-color-scheme: light)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/integrators/kepler_light.webp">
  <img alt="Eccentric Kepler two-body orbit comparing 4th-order symplectic Gauss(2) against classical RK4 over 12 orbits: Gauss(2) keeps energy bounded within 5e-4 and conserves angular momentum to machine precision (~1e-15), whereas RK4 spirals inward with 14% energy drift and 1.7% angular momentum drift." src="https://juliagni.github.io/GeometricFigures.jl/animations/integrators/kepler_light.webp" width="100%">
</picture>

At the same 4th order and step size ($\Delta t = 0.14$), `RK4()` loses energy at every perihelion
passage: its orbit visibly shrinks inward, energy drifts by $14\%$, and angular momentum drifts by
$1.7\%$. Symplectic `Gauss(2)` stays locked on the exact ellipse with bounded energy oscillations
($|\Delta H / H_0| \le 5 \times 10^{-4}$, zero secular drift) and conserves quadratic angular
momentum to machine precision ($|\Delta L / L_0| \approx 10^{-15}$). Note that `Gauss(2)` is
implicit and performs more work per step than explicit `RK4()`; reducing `RK4()`'s step size to
match cost delays its secular drift without eliminating it over long times.

Pre-built benchmark problems (including the Kepler problem, $N$-body systems, rigid bodies, point
vortices, and guiding-centre models) live in
[GeometricProblems.jl](https://github.com/JuliaGNI/GeometricProblems.jl).


## Beyond Canonical Systems: Tokamak Guiding-Centre Dynamics

Many systems in physics have a **non-canonical, degenerate Lagrangian** of the form
$L(q, \dot{q}) = \vartheta(q) \cdot \dot{q} - H(q)$, whose Hessian
$\partial^2 L / \partial \dot{q}^2$ vanishes identically. Standard canonical symplectic methods
(such as Störmer–Verlet or partitioned Runge–Kutta) do not apply directly to these systems.

A flagship example from fusion plasma physics is the guiding-centre motion of a charged particle
trapped in the magnetic mirror of an axisymmetric tokamak, provided by
`GeometricProblems.GuidingCenter4d`. The flow conserves both energy $H$ and canonical toroidal
momentum $P_\zeta$, tracing a closed "banana" orbit in the poloidal cross-section $(R, Z)$:

```julia
using GeometricIntegrators
using GeometricProblems.GuidingCenter4d

ode  = GuidingCenter4d.odeproblem(;  timespan = (0.0, 1000.0), timestep = 1.5)
lode = GuidingCenter4d.lodeproblem(; timespan = (0.0, 1000.0), timestep = 1.5)

sol_rk4  = integrate(ode,  RK4())
sol_vprk = integrate(lode, VPRKpSymmetric(Gauss(2)))
```

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/integrators/guiding_center_dark.webp">
  <source media="(prefers-color-scheme: light)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/integrators/guiding_center_light.webp">
  <img alt="Tokamak guiding-centre banana orbit comparing 4th-order symmetric-projected variational VPRKpSymmetric(Gauss(2)) against classical RK4: VPRKpSymmetric(Gauss(2)) stays locked on the banana drift surface with bounded energy error (~5.5e-5) and toroidal momentum error (~6.2e-6), whereas RK4 collapses radially with 1.25% energy drift and 72% toroidal momentum drift." src="https://juliagni.github.io/GeometricFigures.jl/animations/integrators/guiding_center_light.webp" width="100%">
</picture>

With `RK4()`, secular errors in $H$ ($1.25\%$) and $P_\zeta$ ($72\%$) cause spurious radial
transport that collapses the banana orbit inward. The symmetric-projected variational integrator
`VPRKpSymmetric(Gauss(2))` preserves the non-canonical structure, holding the orbit tightly on its
drift surface with bounded errors ($|\Delta H / H_0| \le 5.6 \times 10^{-5}$,
$|\Delta P_\zeta / P_{\zeta,0}| \le 6.3 \times 10^{-6}$) and zero secular drift.

Both animations above can be reproduced from the repository root (requiring `img2webp` from the
`webp` package on `PATH`, e.g. `brew install webp` or `apt install webp`):

```sh
julia --startup-file=no --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=docs scripts/readme_animations.jl --results-dir results
```

Pass `--keyframes-only` to render static keyframe PNGs without `img2webp`.


## Choosing an Integrator

| System structure | Problem type | Recommended methods | Preserved structure |
|:-----------------|:-------------|:--------------------|:--------------------|
| Canonical Hamiltonian | `HODEProblem`<br>`PODEProblem` | `Gauss(s)`<br>`LobattoIIIAIIIB(s)` | Canonical symplectic form, quadratic invariants (`Gauss`) |
| Separable Hamiltonian | `HODEProblem`<br>`PODEProblem` | `LobattoIIIAIIIB(2)` | Explicit (when separable), canonical symplectic form, time-reversible |
| Split ODE | `SODEProblem` | `Strang()`<br>`McLachlan4()` | Explicit, time-reversible; preserves structure shared by subflows |
| Regular Lagrangian | `LODEProblem` | `VPRKGauss(s)`<br>`CGVI(...)` | Discrete Euler–Lagrange / symplectic form, Noether momenta |
| Degenerate Lagrangian | `LODEProblem`<br>`IODEProblem` | `VPRKpSymmetric(Gauss(s))`<br>`DVRK(Gauss(s))`\*, `CMDVI()`\* | Non-canonical symplectic form on constraint manifold |
| Poisson / Lie–Poisson | `PoissonODEProblem`<br>`HODEProblem` | `DiscreteGradientMethod()`† | Energy conservation to solver tolerance (including state-dependent brackets) |
| Constant-bracket<br>Hamiltonian / Poisson | `HODEProblem`<br>`PoissonODEProblem`<br>(constant bracket) | `AverageVectorField()`<br>`AVF4()` | Energy conservation to quadrature / solver tolerance (constant skew-symmetric bracket only) |
| Metriplectic / GENERIC | `MetriplecticODEProblem` | `DiscreteGradientMethod()`† | Energy conservation (under discrete degeneracy $G\bar\nabla H = 0$), entropy monotonicity (for PSD $G$, $P\bar\nabla S = 0$) |
| Constrained DAE | `DAEProblem` | `SymmetricProjection(Gauss(s))` | Algebraic constraints, time-reversible |
| Partitioned /<br>Lagrangian DAE | `PDAEProblem`, `HDAEProblem`<br>`IDAEProblem`, `LDAEProblem` | `SPARK` methods | Algebraic constraints, symplectic / variational structure |

\* `DVRK(Gauss(s))` (and other `DVIMethod`s such as `CMDVI()`) guarantee symplecticity and full
order $2s$ only in a polarised gauge with $\vartheta_\mu = 0$ for $\mu > d/2$, invertible
$\partial \vartheta_\mu / \partial q^\nu$ ($\mu \le d/2 < \nu$), and consistent initial momentum
$p_0 = \vartheta(q_0)$; outside that gauge, `DVRK` drops to order $s$ and is not guaranteed
symplectic.

† `DiscreteGradientMethod()` defaults to `GonzalezGradient()`; `ItohAbeGradient()` and
`MeanValueGradient()` (alias `AVFGradient()`) are also supported (`MeanValueGradient()` uses
quadrature, so energy conservation and entropy monotonicity hold up to quadrature error unless
the segment gradient is integrated exactly).

See the [full documentation](https://juliagni.github.io/GeometricIntegrators.jl/stable) for the
complete catalogue of problem types, integrators, projections, and nonlinear solvers.


## References

If you use *GeometricIntegrators.jl* in your work, please consider citing it by

```bibtex
@misc{Kraus:2020:GeometricIntegrators,
  title={GeometricIntegrators.jl: Geometric Numerical Integration in Julia},
  author={Kraus, Michael},
  year={2020},
  howpublished={\url{https://github.com/JuliaGNI/GeometricIntegrators.jl}},
  doi={10.5281/zenodo.3648325}
}
```


## Development

### Git hooks

Two hooks live in `.githooks`. They are **not active in a fresh clone** — `core.hooksPath` is local
configuration and does not travel with a push — so enable them once per clone:

```sh
git config core.hooksPath .githooks
```

**`pre-commit`** acts on **staged `.jl` files only**, and exits immediately when a commit stages
none, so a documentation- or workflow-only commit is not slowed down by it:

- **JuliaFormatter `--check`**, honouring this repository's own `.JuliaFormatter.toml` — **blocks**
  the commit. Formatting is mechanical and always fixable.
- **`fatou lint`**, when `fatou` is installed — **advisory only**, and deliberately so: its
  `unused-import` rule does not follow `include`, so it flags the load-bearing imports of every
  module file.
- **`using <Package>`**, which catches a syntax error or a broken `include` — **blocks**.

**`pre-push`** runs the full test suite with `--check-bounds=auto`, but **only when pushing to
`main` or `master`**; a topic branch is left to CI. It prints nothing for **10–30 minutes**, which
looks exactly like a network hang and is not one. If you do interrupt it, check for an orphaned
Julia process that the killed hook left behind.

Either hook can be bypassed for a single command with `--no-verify`, for a change you know it does
not apply to:

```sh
git commit --no-verify
git push --no-verify
```

The hooks are generated from one shared copy and are byte-identical across the related
repositories, so edit them there rather than here — a local edit is silently undone by the next
install.
