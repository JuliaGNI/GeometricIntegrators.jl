# Known issues

What is known to be wrong in GeometricIntegrators.jl and is not fixed yet. Each entry gives its
location, its evidence, its kind and where it was found. An entry leaves this file when its fix
merges, and the CHANGELOG entry of the fix names its ID. IDs are never reused.

### K1 · The solver status is available but not acted on

- location: —
- evidence: 0.18.2 routes every solve through `solve_with_status!` and hands the status to
  `check_solver_status`, whose default returns it and does nothing else. This is a deliberate
  choice — SimpleSolvers stays the single reporting voice, so no run changes what it prints — but it
  means a step that does not converge is only *reported*, never *acted on*, and the trajectory
  continues past the point where it stops meaning anything with nothing in `sol` to mark it.

  The place to act is GeometricIntegratorsBase's `integrate!`, which already handles two of the three
  ways a step can go wrong (a `NonlinearSolverException`, and NaNs in the iterate) by warning with
  the time step and returning what was computed so far. This is tracked in that package's
  `## Open Issues` rather than here, since the hook and the loop both live there; it is named here
  because this package is where the consequences would show — see the `@test_broken` methods below,
  several of which reach `max_iterations` on every step.
- kind: defect
- found: 2026-08-15; one issue with GeometricIntegratorsBase `K5`

### K2 · SLRK is not symplectic (audit finding S15)

- location: —
- evidence: The manuscript's proof leaves an uncontrolled term in the multiplier block: the null-vector
  condition that kills the velocity term has no counterpart for Λ, and the proof defers to a label
  that is never defined. Measured with PoincareInvariants.jl, the first invariant drifts secularly
  at O(h^(p+1)) per step, growing linearly with the step count, while a genuinely symplectic
  variational integrator holds it to round-off.

  Within this ansatz the defect cannot be removed: exact symplecticity, the primary constraint at
  every stage, and the constraint at the solution cannot be had together. The defect is gauge
  invariant; solvability is not — the two Lobatto IIIA-IIIB pairs go singular on a gauge-equivalent
  one-form with a vanishing component.

  The family remains useful — it preserves the constraints — but it should not be described as
  symplectic.
- kind: defect
- found: 2026-08-15

### K3 · The VSPARK projection methods are not symplectic either (S17)

- location: —
- evidence: On the massless charged particle, every one of the thirty Gauss-inner methods (ten projections ×
  s = 1,2,3) shows a clean O(h^k) defect with k ∈ {3,4} and 100-step drifts up to 1.2e-05. Nothing
  is at round-off. Which tableau condition fails is per-projection, not universal.

  A sufficient criterion for a *false* pass is established: if every component of ϑ is at most
  linear in q, an unprojected variational Runge-Kutta method already lands on the constraint
  manifold, so the projection is inert and any projection built on such an inner method comes out
  symplectic whichever condition it violates. That explains `PointVorticesLinear`.

  **Still unexplained:** why `LotkaVolterra2d` and the two singular gauges nevertheless come out at
  round-off. None of them is in the linear-ϑ class — each has a nonlinear first component — and the
  projective multipliers are measured between 2.4e-03 and 2.6e+01, so the projection is
  demonstrably active. Only the negative half is established.

  What a proof would need is the two-form condition Σᵢ b₄ᵢ dΦ̃ᵢ ∧ dΛ̃ᵢ = 0 rather than the pointwise
  Φ̃ᵢ = 0; measurement shows neither factor is the mechanism.
- kind: defect
- found: 2026-08-15

### K4 · The midpoint projection is not symplectic

- location: —
- evidence: Its proof needs R(∞) = +1, while requiring the midpoint to be an internal stage forces
  R(∞) = −1, since a midpoint stage means e_mᵀA = bᵀ/2 and hence bᵀA⁻¹e = 2. With the sign that
  makes the method solvable, the defect is O(h³); dropping the R(∞) factor instead makes the step
  equations unsolvable, the irreducible residual being the midpoint/trapezoidal discrepancy. For a
  tableau without a midpoint stage the equations are solvable but the defect is O(h³) as well, so
  that sign does not rescue the method either.

  Two consequences for the code: `VPRKpSymplectic` is a post projection whose R(∞) is absorbed by
  the multiplier and is therefore **the same map as `VPRKpStandard`**; and the mixed term of the
  modified two-form as printed in the source manuscript has the wrong sign (with the sign corrected
  the form is preserved to round-off).

  Note also that both Lotka-Volterra models are unusable for testing symplecticity here: their
  multiplier has a single nonzero component whose ϑ component is affine, so every projection
  method, including the standard one, comes out exactly symplectic on them.
- kind: defect
- found: 2026-08-15

### K5 · `VPRKpInternal`, `VPRKpLegendre` and `VPRKpSecondary` do not run

- location: `src/integrators/vi/vprk_projected.jl`
- evidence: None of `InternalStageProjection`, `LegendreProjection` and `SecondaryProjection`
  has an `initial_guess!` method for its state layout. `VPRKpInternal` and `VPRKpLegendre` are
  exported, but every call throws an `ArgumentError` at construction that names this issue and
  release `v0.11.4`, before it reads its arguments. `VPRKpSecondary` is exported and builds a
  `ProjectedMethod` of `SecondaryProjection`, and `integrate` throws a `MethodError` of
  `initial_guess!`. `VPRKpSecondary` appears in `test/integrators/test_show.jl`, which never
  solves. The tests of all three are commented out in
  `test/projections/projections_vprk_tests.jl`, in the testsets "VPRK integrators with internal
  projection", "VPRK integrators with projection on secondary constraint" and "VPRK integrators
  with Legendre projection". The reference implementation is that of release `v0.11.4`, in
  `src/integrators/vprk/`.
- kind: defect
- found: 2026-08-15

### K6 · `VSPARK(SPARKLobattoIIIBIIIA(2))` has a singular stage system

- location: —
- evidence: The case stalls —
  the solve stagnates after 3 iterations at rf_a = 3.57e-5 against the `f_abstol = 5.77e-15` it
  asks for — but the stall is a symptom. The stage system is **numerically singular**: cond ≈ 5.6E16, σmin = 5.7E-17
  against σmax = 3.2, with σmin an order below the `n·eps·σmax ≈ 1.8E-14` at which a 26×26 system
  stops having a numerical rank. That is the same matrix, to within a factor of 1.5 in σmin, as the
  `SPARKLobattoIIIAIIIB(2)` and `SPARKGLRK(2)` siblings the suite asserts `SingularException` for.

  A plain `@test` on this case therefore reads one platform's luck as a property of the method.
  Whether the factorisation lands on an exact zero pivot, on one of ~1E-17 or on a usable one
  decides the outcome, and a start a few ULPs away from q₀ or another CPU changes it. From 50
  starts that differ from q₀ by up to 24 ULPs in one component, on aarch64 with Julia 1.12 and
  1.13, 68 % give an error below 1E-6, 22 % raise `SingularException` and 10 % give errors up to
  3.1E-3 (`scripts/spark_rounding_sweep.jl`); an x86 CI runner gave 5.8E-4 at q₀. The test asserts
  that at least half of these starts give one of the first two outcomes. What stays open is the
  method: `s = 2` is audit finding S8, degenerate at the
  lowest stage count, and the answer it sometimes returns is one produced by a Newton direction
  solved out of a rank-deficient matrix. It should not be treated as a supported configuration.
- kind: defect
- found: 2026-08-16; recorded as a case that "stalls" from 0.17.0, which promotes its
  `@test_broken` to `@test`; restated as a singular stage system in 0.18.2, which retracts that
  promotion

### K7 · A rank-deficient stage system is diagnosed by luck rather than by design

- location: —
- evidence: The entry above is one case of a general gap, and the `Known-broken cases remain` entry below
  already names the class — the *marginally* singular methods "which converge or zero-pivot depending
  on rounding, so that no single assertion is reliable for them". What makes them unassertable is
  that nothing on the path distinguishes rank deficiency from a hard problem. SimpleSolvers' `LU`
  linear solver raises `SingularException` only on an exact zero pivot; a pivot of 1E-17 is accepted,
  and the Newton direction that comes back out of it is arbitrary in magnitude and direction. The
  integrator sees a solve that stalls, not a matrix that has no rank, and the two call for opposite
  responses.

  A rank-revealing factorization, or simply a pivot-magnitude threshold relative to `σmax`, would
  make the outcome deterministic and let a caller distinguish "this method is degenerate here" from
  "this step is hard". Both belong in SimpleSolvers rather than here, and neither is a compat-bump
  change. Until then the SPARK suite asserts a rate over 50 perturbed starts for the cases whose
  outcome depends on rounding: `VSPARK(SPARKLobattoIIIBIIIA(2))` (the entry above),
  `VSPARK(SPARKLobABD(3))`, which raises `SingularException` from 10 % of the starts on aarch64,
  and the order of `SPARKLobattoIIIBIIIA(2)`, ≈ 2 from 1 of 50 starts there and from q₀ on an x86
  CI runner. This package cannot tell a caller which outcome it got.
- kind: upstream
- found: 2026-08-16

### K8 · DIRK's per-stage `solve_with_status!` builds a solver state per call

- location: `src/integrators/rk/integrators_dirk.jl`
  `solverstatus = solve_with_status!(nlsolution(cache(int), i)`
- evidence: DIRK's per-stage loop uses the state-*building* form of `solve_with_status!`, which
  constructs a `NonlinearSolverState` on every call — once per stage per step. This is not a
  regression: the `solve!(x, s, params)` form it replaces goes through the same
  `NonlinearSolverState(x, value(cache(s)))` convenience path, so nothing is slower. The cost is
  visible at this site, and it is the objection SimpleSolvers 0.12.1's own docstring raises against
  that form — *"a caller stepping through time should build one `NonlinearSolver` and one
  `NonlinearSolverState` and reuse both"*.

  Closing it means giving `SingleStageSolvers` one state per stage, a structural change to a type
  that this package owns.
- kind: defect
- found: 2026-08-16

### K9 · `check_solver_status` cannot tell a caller *which* solve it is being asked about

- location: —
- evidence: The hook takes `(status, int)`, which is the right signature for the fifteen methods that solve
  once per step. It is thinner than it should be for the other four. DIRK calls it once per stage
  with the same `int` every time, so an override cannot tell which of the `s` stage solves failed,
  and sees `s` calls per step where every other method produces one. The three projections pass a
  `ProjectionIntegrator`, so an override written as GeometricIntegratorsBase's documentation
  suggests — on `GeometricIntegrator{<:MyMethod}` — never sees the projection solve at all, only the
  inner integrator's.

  Neither is wrong as far as it goes, and no test here depends on the distinction. But a caller
  overriding the hook to reject a non-converged step gets a coarser instrument than the call sites
  could support, and widening the signature is a GeometricIntegratorsBase decision.
- kind: upstream
- found: 2026-08-16

### K10 · RungeKutta's barred Lobatto tableaus carry 1E-77 where the plain ones carry exact zeros

- location: —
- evidence: `TableauLobattoIIIA(s).a` and
  `TableauLobattoIIIB(s).a` have an exactly zero first row, as they should; the adjoint variants do
  not:

  ```julia
  julia> TableauLobattoIIIB̄(3).a[1,:]
  3-element Vector{Float64}:
   -2.1590421387736112e-78
    8.636168555094445e-78
   -2.1590421387736112e-78
  ```

  The magnitude is `eps(BigFloat)` at the default 256-bit precision, so these are rounding residue
  from a coefficient solve carried out in `BigFloat` and surviving the conversion to `Float64`. They
  reach this package through every SPARK tableau built on the barred pairs — `SPARKLobattoIIIBIIIA(s)`
  for `s ≥ 3` shows them in `tableau.p.a`.

  Numerically inert: 1E-77 against coefficients of order 1 changes no arithmetic here. What it does
  change is that the structural zeros are not *detectable* — `iszero`, `count(iszero, …)` and
  anything asking "is the first stage explicit?" answer wrongly on these tableaus. Nothing in this
  package asks. The fix is upstream in RungeKutta.jl, where rounding the solve back to exact
  zeros costs nothing.
- kind: upstream
- found: 2026-08-16; while measuring the stage Jacobians of K6

### K11 · The PGLRK status-hook override in the test suite is session-global

- location: `test/verification/pglrk_convergence_tests.jl`
- evidence: `test/verification/pglrk_convergence_tests.jl` adds a counting method to
  `GeometricIntegratorsBase.check_solver_status` for `GeometricIntegrator{<:PGLRK}`. A method is
  global to the session and `runtests.jl` drives its files with `@safetestset` — a fresh module in
  the same process — so it also counts every PGLRK integration in `methods_tests.jl`,
  `test_show.jl` and `spark_tableaus_tests.jl`, which run after it. It is harmless: it returns its
  argument unchanged and nothing there reads the counter. It is recorded because a second counting
  override, for another method or another hook, would silently collide with this one, and because
  there is no way to scope a method to a file.
- kind: defect
- found: 2026-08-16

### K12 · Known-broken cases remain

- location: —
- evidence: The suite contains 21 `@test_broken` statements, concentrated in SPARK: 11 in
  `test/spark/spark_integrators_tests.jl` and 5 in `test/verification/spark_convergence_tests.jl`,
  with 2 DGVI, 1 variational, 1 RK and 1 PGLRK/VPRKpTableau making up the rest
  (`git grep -c "@test_broken" -- test`). A run reports a different number of broken assertions,
  because several statements sit inside loops and others are not reached.

  Most are inherent properties of the methods rather than implementation defects: symplectic plus
  constraint-at-solution reduces order or diverges for the Lobatto IIIA-IIIB and IIIB-IIIA
  SPARK/HPARK families; coinciding tableau pairs give a singular stage system at s = 2. The SPARK
  cases left as `@test_broken`, rather than asserting a specific failure mechanism, are the
  *marginally* singular ones, which converge or zero-pivot depending on rounding, so that no single
  assertion is reliable for them.
- kind: defect
- found: 2026-08-15

### K13 · `order(VPRKGauss(s))` and `order(VPSRK3())` report wrong orders

- location: —
- evidence: Inherited from RungeKutta metadata rather than computed here.
- kind: upstream
- found: 2026-08-15

### K14 · `HSPARKsecondary` remains EXPERIMENTAL

- location: —
- evidence: With the `BoundsError` and `SingularException` fixed in 0.16.7, the family reaches the solver, but
  a deeper singularity remains in its ω secondary-constraint block.
- kind: defect
- found: 2026-08-15

### KI-1 · `test/helpers/test_functions.jl` is included by no file

- location: `test/helpers/test_functions.jl`
- evidence: `grep -rn test_functions test` finds no `include`. The gap predates the test
  migration (#254), which moves the file from `test/solutions/test_functions.jl`; no file includes
  it at that path either.
- kind: dead code
- found: #254

### KI-2 · `splitting_methods_tests.jl` checks the order of two methods only

- location: `test/integrators/splitting/splitting_methods_tests.jl`
- evidence: the mutants `order(LieA)` 1→2 and `order(McLachlan2)` 2→3 in
  `src/integrators/splitting/splitting_methods.jl` survive
  `test/integrators/splitting/splitting_methods_tests.jl`, which asserts `order` only for
  `Yoshida6` and `Yoshida8`.
- kind: missing test
- found: #254

### KI-3 · Aqua's piracy check does not see the `Integrators` submodule

- location: `src/integrators/vi/vprk_methods.jl`
- evidence: the mutant `Base.length(::Symbol) = 0` in `src/integrators/vi/vprk_methods.jl`
  survives `test/quality/aqua.jl`. `Aqua.Piracy.hunt(GeometricIntegrators)` lists the same method
  when it is defined at the top level of `GeometricIntegrators`, and not when it is defined in
  `GeometricIntegrators.Integrators`.
- kind: missing test
- found: #254

### KI-4 · `test/Simulations.jl` holds no active test

- location: `test/Simulations.jl`
- evidence: every `@test` in the file is commented out; `run-tests.jl` reports 0 tests.
- kind: missing test
- found: #254

### KI-5 · A docstring under `src/` names a moved test file by its stale path

- location: `src/integrators/rk/integrators_pglrk.jl` `test/methods/pglrk_coefficients_tests.jl`
- evidence: the docstring in `src/integrators/rk/integrators_pglrk.jl` names
  `test/methods/pglrk_coefficients_tests.jl`, whose path is
  `test/integrators/rk/pglrk_coefficients_tests.jl`. The test migration changes nothing under
  `src/`.
- kind: docs
- found: #254

### KI-6 · Integrator tests do not mirror the subdirectories of `src/integrators/`

- location: `src/integrators/`
- evidence: `rk_integrators_tests.jl`, `rk_implicit_integrators_tests.jl`,
  `splitting_integrators_tests.jl`, `variational_integrators_tests.jl`,
  `hamilton_pontryagin_integrators_tests.jl`, `dvi_integrators_tests.jl` and
  `galerkin_integrators_tests.jl` stay in `test/integrators/`, while their sources are in
  `src/integrators/rk/`, `splitting/`, `vi/`, `hpi/`, `dvi/` and `cgvi/`. `test-layout.jl --check`
  checks only that the directory exists in `src/`, so it does not report this.
- kind: docs
- found: #254

### KI-7 · The ExplicitImports guard cannot see a stale import of a re-exported name

- location: `src/GeometricIntegrators.jl`
- evidence: the mutant `import GeometricBase: timestep`, added after `using Reexport` in
  `src/GeometricIntegrators.jl`, survives `test/quality/explicit_imports.jl`. ExplicitImports
  never calls a public or exported name stale (`src/improper_explicit_imports.jl:31` of
  ExplicitImports 1.15). The blind spot covers the top module, which has four `@reexport using`
  packages (GeometricBase, GeometricEquations, GeometricIntegratorsBase, GeometricSolutions), and
  `Integrators`, which re-exports `GeometricBase` and `GeometricIntegratorsBase`.
- kind: missing test
- found: #267

### K18 · The `LU()` default is not measured against `LapackLU` at this package's sizes

- location: `src/integrators/solver_defaults.jl` `function linear_solver_defaults(::Union{Newton, DogLeg})`
- evidence: the SimpleSolvers 0.14.0 docstring at `linear/linear_solvers.jl:260–265` gives `LU()`
  2× slower than `LapackLU` at n = 64 and 32× slower at n = 768. No measurement of the stage-system
  sizes of this package exists.
- kind: not verified
- found: 2026-09-28

### K19 · The root walk of `solver_defaults.jl` does not check that the default is applied

- location: `test/integrators/solver_defaults.jl` `walk(T) = foreach(`
- evidence: the walk checks only that `which(initsolver, …)` for each method root is defined in
  GeometricIntegrators. Each of the four present overrides (the generic one, SPARK, DIRK and
  StandardProjection) has a read-back of its own, but a future override that leaves out
  `linear_solver_defaults` passes the walk.
- kind: missing test
- found: 2026-09-28

### K20 · `integrate` of a `BigFloat` problem fails in GeometricSolutions

- location: GeometricSolutions 0.6.5 `src/timeseries.jl:8`
- evidence: with GeometricIntegratorsBase 0.6.8,
  `integrate(HarmonicOscillator.odeproblem(big.([0.5, 0.0]); timespan = (big(0.0), big(1.0)), timestep = big(0.1)), Gauss(1))`
  throws `TypeError: in Type, in parameter, expected Int64, got a value of type BigInt` in
  `TimeSeries(ti::StepRangeLen{BigFloat, BigFloat, BigFloat, BigInt}, Δt)`: its
  `new{T, n, typeof(t)}(t, Δt)` takes `n = length(ti) - 1`, a `BigInt`. The call comes from
  `GeometricSolution` (`geometric_solution.jl:77`), through GeometricIntegratorsBase
  `src/integrate.jl:113`. The GeometricSolutions line numbers are those of GeometricSolutions
  0.6.5.
- kind: upstream
- found: 2026-09-28

### K21 · The `scripts/` environment is not resolved or run at its new bounds

- location: `scripts/Project.toml` `SimpleSolvers = "0.14.1"`
- evidence: the floor raise to GeometricBase 0.15 sets `SimpleSolvers = "0.14.1"` and
  `GeometricIntegratorsBase = "0.6.9"` in `scripts/Project.toml`. No script has run on
  SimpleSolvers 0.13.0–0.13.3, 0.14.0 or 0.14.1. Known risks from the skipped CHANGELOGs: 0.13.0
  makes `LapackLU`, not `LU`, the default linear solver for a dense LAPACK element type; 0.14.0
  renames 0.13.3's `PivotedQR` and `SVDSolver` to `LapackPivotedQR` and `LapackSVDSolver`. No
  script under `scripts/` names SimpleSolvers or these types
  (`grep -rln --include='*.jl' -E "SimpleSolvers|PivotedQR|SVDSolver|LapackLU|linear_solver_method"
  scripts` finds nothing), so the risks reach a script only through the solvers that
  GeometricIntegrators builds.
  The env resolves only
  after the GeometricProblems 0.9.1 release: every registered GeometricProblems from 0.8.0 to
  0.9.0 bounds GeometricBase `"0.14"`. Follow-up: after that release registers, resolve the env,
  run each script, and fix the callers in a later PR.
- kind: not verified
- found: 2026-10-02

### K22 · Two figures in the VPRK manual page have an empty alt text

- location: `docs/src/integrators/vprk.md` `omega-orthogonal-projection_light.svg`
- evidence: `grep -n '!\[\]' docs/src/integrators/vprk.md` gives the light and the dark image
  of `omega-orthogonal-projection` and of `post-projection`, each `![](https://…)`. The
  same two images are `![](../images/<name>.png)` on `7f59317`. GeometricFigures' `figures.toml`
  has a caption for both figures, and the italic line below each image holds one too.
- kind: docs
- found: 2026-10-03

### K23 · The `_light` figure shows under the dark catppuccin themes

- location: GeometricFigures `docs/src/figures.css:16`
- evidence: on GeometricFigures `0124c89`, `figures.css` switches the images only under
  `html.theme--documenter-dark`. Documenter 1.19 also has the dark themes `catppuccin-frappe`,
  `catppuccin-macchiato` and `catppuccin-mocha`, which set `html.theme--catppuccin-*`. Under these
  themes the manual shows the `_light` SVG on a dark background and hides the `_dark` SVG. The
  fix is in GeometricFigures: add the three classes to the two dark rules.
- kind: upstream
- found: 2026-10-03

### K24 · `SymplecticEulerARK` and `SymplecticEulerBRK` compute neither symplectic Euler formula on a non-separable Hamiltonian

- location: `src/integrators/rk/integrators_eprk.jl`
- evidence: `scripts/symplectic_euler_points.jl` takes one step of `H = ½p²(1+q²) + cos q` and
  compares it with a Newton solve of each formula. `IPRK` with the same tableaus is exact; the
  explicit integrator misses the nearer form by `2.7e-3` for `SymplecticEulerBRK` and `1.1e-2` for
  `SymplecticEulerARK`. The integrator passes the stale stage to the first of `f` and `v`, so that
  one is evaluated at `(q_n, p_n)`. Neither the `EPRK` docstring nor the two methods state that `H`
  must be separable, and `issymplectic` returns `true` for both.
- kind: defect
- found: 2026-11-04

### K25 · `FLRKCache.jac` is typed `Any`

- location: `src/integrators/rk/integrators_flrk.jl` `jac::Any`
- evidence: `jac::Any` holds the ForwardDiff Jacobian of `v̄`, whose type depends on the problem's
  closure. The comment above the field says that a type parameter would make `CacheType` return an
  abstract type. A census of the struct fields of the package (every field concrete up to type
  variables) reports `GeometricIntegrators.Integrators.FLRKCache.jac::Any`. The FLRK cache needs
  the same modernisation as the other caches, so that the Jacobian type is known where the cache is
  built.
- kind: defect
- found: 2026-11-09

### K26 · `MethodList.header` and `MethodList.data` are typed `Any`

- location: `src/integrators/method_list.jl` `header::Any`
- evidence: `header::Any` and `data::Any`. The constructor builds `header` as a `Vector{String}`
  and `data` as `permutedims(hcat(data...))` from rows grown by splatting an untyped `[]`. A census
  of the struct fields of the package (every field concrete up to type variables) reports
  `GeometricIntegrators.Integrators.MethodList.header::Any` and
  `GeometricIntegrators.Integrators.MethodList.data::Any`.
- kind: defect
- found: 2026-11-09

### K27 · The `Downgrade` job fails Aqua's persistent-tasks check on Julia 1.12

- location: `test/quality/aqua.jl`
- evidence: JuliaLang/julia#62917. On Julia 1.12.7, `Pkg.precompile()` can fail to precompile the
  active project's own module when most of its dependency graph is cold, and still exit 0.
  Aqua 0.8.14's persistent-tasks wrapper is such a project. In `Downgrade` the test environment
  sits at the floors and the wrapper resolves the newest versions, so its whole stack is cold. The
  wrapper module then fails to precompile, `Pkg.precompile()` exits 0, and Aqua reports `Unexpected
  error: …/done.log was not created, but precompilation exited` (job 132182835336 of PR #282).
  The diagnostic PR JuliaGNI/SimpleSolvers.jl#223 shows the hidden error on ubuntu-26.04 and
  ubuntu-24.04 alike: "The call to compilecache failed to create a usable precompiled cache file
  for ForwardDiff … Required dependency Base.PkgId(…, "DiffRules") failed to load from a cache
  file". Serial precompilation (`JULIA_NUM_PRECOMPILE_TASKS=1`) fails the same check there.
  Upstream closes the issue as likely fixed by JuliaLang/julia#60000, the reland of
  JuliaLang/julia#59765 ("Do not allow serial compile fallbacks"). That change is on `release-1.13`
  and has no 1.12 backport; no CI run here tests 1.13 at the floors. A local probe (a generated
  project with only `using ForwardDiff`, a cold depot, macOS arm64) ends `?` in 3 of 3 runs on
  1.12.7, and on 1.13.4 compiles the project after ForwardDiff and passes. The job is advisory
  (`continue-on-error: true`), so it blocks no merge. The entry leaves when 1.13 is the floor or
  1.12 gets the fix.
- kind: upstream
- found: 2026-11-14

### K28 · Audit finding 2 lists the standalone `LobattoIIIG(3)` among the VPRK methods

- location: `docs/src/audit.md` `→4). The order-2s`
- evidence: the paragraph of finding 2 reads "as VPRK methods (`VPRKLobattoIIIF̄(2)`,
  `VPRKLobattoIIIG(2)`→2; `LobattoIIIG(3)`→4)". `LobattoIIIG(3)` is the single-tableau method,
  not a VPRK method; `grep -rn "LobattoIIIG(3)" test/` finds it only in the nonlinear testset of
  `test/verification/rk_convergence_tests.jl`, and no convergence test of `VPRKLobattoIIIG(3)`.
- kind: docs
- found: #288

### K29 · A comment in `rk_convergence_tests.jl` tells the history of an order attribute

- location: `test/verification/rk_convergence_tests.jl` `KraaijevangerSpijker is a first-order method`
- evidence: the comment above the `KraaijevangerSpijker` test reads "its order attribute was
  corrected to 1 in RungeKutta.jl v0.5.22". A comment states the present; the history belongs in
  `CHANGELOG.md`.
- kind: docs
- found: #288

### K30 · The projection parameter of a tableau with a non-finite coefficient fails with an error that names neither the tableau nor the keyword `R∞`

- location: `src/projections/common.jl` `function projection_parameter(tab::Tableau)`, and
  `src/projections/common.jl` `function projection_parameter(tab::PartitionedTableau{T}) where {T}`
  for a partitioned tableau
- evidence: `projection_parameter(Tableau(:NaNMid, 2, fill(NaN, 1, 1), [1.0], [0.5]))` throws
  "ArgumentError: the tableau has a coefficient that is not finite" from
  `RungeKutta.stability_at_infinity`, before the check of the projection parameter runs. The
  parameter is the value of `stability_at_infinity`, as the projection-parameter spec decides;
  a tableau with a non-finite coefficient has no R(∞), so the code stays as it is.
- kind: found late
- found: 2026-12-01, the clause "projection_parameter returns RungeKutta.stability_at_infinity(tab)"

### K31 · `SymplecticProjection` with the keyword `R∞ = missing` throws a `TypeError`, not an `ArgumentError`

- location: `src/projections/standard_projection.jl` `abs(R∞) ≤ _projection_tolerance(T)`
- evidence: `SymplecticProjection(PRK(TableauGauss(2)); R∞ = missing)` throws "TypeError:
  non-boolean (Missing) used in boolean context" from the zero check `abs(R∞) ≤ …`. An explicit
  keyword is used as given and is checked only for zero, as the projection-parameter spec decides.
- kind: found late
- found: 2026-12-01, the decision "an explicit keyword is used as given"

### K32 · `SPARKLobatto` and `SPARKVPRK` accept the keyword `R∞` and never read it

- location: `src/spark/tableaus_spark.jl` `function SPARKLobatto(name,`, and
  `src/spark/tableaus_spark.jl` `function SPARKVPRK(` for `SPARKVPRK`
- evidence: neither function body reads `R∞`, so the values that `SPARKLobABC`
  (`src/spark/tableaus_spark.jl` `function SPARKLobABC(`) and `SPARKLobABD`
  (`src/spark/tableaus_spark.jl` `function SPARKLobABD(`) pass, `(-1)^(s+1)`, and that
  `SPARKGLVPRK` (`src/spark/tableaus_spark.jl` `function SPARKGLVPRK(`) passes, `(-1)^s`,
  change no coefficient of the tableau.
- kind: dead code
- found: #289

### K33 · The symmetric and midpoint projections do not store the multiplier λ in the solution

- location: `src/projections/symmetric_projection.jl` `function update!(`, and
  `src/projections/midpoint_projection.jl` `function update!(`
- evidence: `update!` of either projection writes no λ into `sol`, so the λ of the solution
  stays at its initial zero. For `int = GeometricIntegrator(daeproblem(),
  SymmetricProjection(RK4(); R∞ = 1))` of `GeometricProblems.HarmonicOscillator`,
  `integrate(int).λ` is zero at every step, while `cache(int).λ` after the last step is
  `[1.2503693215654518e-8]`. With `MidpointProjection(RK4(); R∞ = 1)` in place of the
  symmetric projection, `integrate(int).λ` is zero at every step, and `cache(int).λ` after the
  last step is `[1.2521874894603672e-8]`.
- kind: defect
- found: 2026-12-03

### K34 · `SymmetricProjection(RadauIIA(2))` on a `DAEProblem` throws a `DimensionMismatch`

- location: `src/projections/common.jl` `_copy_parent_nlsolution!(x̄, x::AbstractVector) = x̄ .= x`
- evidence: `integrate(daeproblem(), SymmetricProjection(RadauIIA(2)))` of
  `GeometricProblems.HarmonicOscillator` throws "DimensionMismatch: array could not be broadcast
  to match destination" from `_copy_parent_nlsolution!`, which copies the initial guess of the
  parent method into the parent part of the solution vector of the projection.
- kind: defect
- found: 2026-12-03

### K37 · The symmetric, midpoint and symplectic projections of a named method keep `Float64` weights in a `Float32` run

- location: `src/projections/common.jl` `DT = promote_type(eltype(RU), eltype(RG), typeof(R∞))`,
  with the parameter from
  `src/projections/symmetric_projection.jl` `SymmetricProjection(projection_parameter(tableau(method)), TableauParameter())`,
  `src/projections/midpoint_projection.jl` `MidpointProjection(projection_parameter(tableau(method)), TableauParameter())`
  and `src/projections/standard_projection.jl` `R∞ = projection_parameter(tableau(method)))`
- evidence: the default projection parameter is `projection_parameter(tableau(method))`, which
  builds the tableau of a named method in `Float64` at construction. So
  `projection(SymmetricProjection(VPRKGauss(2)))` is a `SymmetricProjection{Float64}` with
  `RU::Vector{Float64}` and `RG::Vector{Float64}`, and the same holds for
  `MidpointProjection(VPRKGauss(2))` and `SymplecticProjection(VPRKGauss(2))`. A `Float32` run
  returns a `Float32` solution, because the projection writes into `Float32` arrays, but each
  weight is the `Float64` value rounded at its use, not a weight built in the time type.
- kind: defect
- found: #297

### K38 · `initmethod` of an `IRK` drops `implicit_update = true`

- location: `src/integrators/rk/integrators_irk.jl` `function initmethod(method::IRKMethod,`, with
  `src/integrators/rk/methods.jl` `function IRK(method::RKMethod,`
- evidence: `initmethod(method::IRKMethod, problem)` rebuilds an `IRK` through
  `IRK(method, TT)`, which calls `IRK(tableau(method, TT))` without the keyword, so
  `GeometricIntegrator(iode, IRK(Gauss(2); implicit_update = true)).method` has
  `implicit_update == false`. The tests of `rk_implicit_integrators_tests.jl` that pass
  `implicit_update = true` therefore never run the implicit update.
- kind: defect
- found: #297

### K40 · `PGLRK` checks `λmax > 0` before it converts `λmax` to the element type of its coefficients

- location: `src/integrators/rk/integrators_pglrk.jl` `@assert λmax > 0`
- evidence: `PGLRK(3, Float32; λmax = 1e-300).λmax` is `0.0f0`. The assertion `λmax > 0`
  reads the `Float64` keyword, and the field `λmax::T` then rounds it to zero in `Float32`, so
  the bracket of the λ search collapses to a point.
- kind: defect
- found: #297

### K41 · The stage system of `VPRKpTableau` is ill-conditioned by construction, and in `Float32` it returns wrong results for s ≥ 5

- location: `src/integrators/vi/vprk_ptableau.jl` `function update_tableau!(`
- evidence: the multiplier λ enters the stage equations only through the high Legendre modes
  of `A(λ) = P W(λ) Q`, so the condition number of the stage Jacobian at the initial guess
  grows like `Δt^-3`. On `GeometricProblems.LotkaVolterra2d.iodeproblem([1, 1])` with the
  parameters `(a₁ = 1, a₂ = 1, b₁ = -1, b₂ = -2)`, the condition number for s = 3 is 1.5E3,
  1.5E6 and 1.6E9 at `Δt = 0.1`, 0.01 and 0.001, and for s = 5 it is 3.2E4, 4.1E7 and 4.2E10.
  At `Δt = 0.01` and 10 steps in `Float32`, `VPRKpTableau(s, Float32)` stays within 31
  `eps(Float32)` of the `Float64` result for s = 3 and 4. For s = 5 and 6, where the condition
  number exceeds `1 / eps(Float32)`, the relative error of `q` is 0.91 and 3.0E-3 and the
  Dirac constraint is violated by 0.66 and 3.1E-3, with `verbosity = 0` and no exception. On a
  regular Lagrangian, such as `GeometricProblems.HarmonicOscillator.iodeproblem()`, `ϑ(q, 0)`
  is zero, so the constraint reads `p = 0`: in `Float64` the solver gives up at 5 of the 10
  steps, and `p` stays up to 0.21 away from zero at steps 1 to 9; in `Float32` the LU
  factorisation throws a `SingularException` at the λ pivot. The method is
  marked EXPERIMENTAL and targets degenerate Lagrangians; a better-conditioned placement or
  scaling of λ is a design question. Tracked in issue #299.
- kind: defect
- found: 2026-12-06

### K42 · No test calls `VPRKpInternal` or `VPRKpLegendre` with an argument that `VPRK` rejects or with a keyword argument

- location: `test/projections/projections_vprk_tests.jl` `VPRK integrators that are not ported`
- evidence: the testset "VPRK integrators that are not ported" calls each wrapper with
  `VPRKGauss(1)`, `Gauss(1)` and no argument, the arguments that the change prescribes.
  No test calls a wrapper with the argument `1`, which `VPRK` has no method for, or with a
  keyword argument, so the suite does not check that such a call throws the same
  `ArgumentError`.
- kind: missing test
- found: 2026-12-08, in review of the change that makes both wrappers throw; its clause on
  the testset names these three arguments

### K43 · The variational projections fail with a `SingularException` where `∇ϑ` is singular, and no error names the cause

- location: `src/projections/standard_projection.jl` `function VariationalProjectionOnP(`
- evidence: the standard projection solves for `(q, λ)` with the residuals
  `q - q̃ - Δt RU₂ λ` and `ϑ(q) - p̃ - Δt RG₂ ∇ϑ(q)ᵀ λ`. `VariationalProjectionOnP` has
  `RU₂ = 1, RG₂ = 0`, so its Jacobian is `[I  -Δt I; ∇ϑ  0]`; `VariationalProjectionOnQ` has
  `RU₂ = 0, RG₂ = 1`, so its Jacobian is `[I  0; …  -Δt ∇ϑᵀ]`. Both are singular when `∇ϑ` is
  singular. At the initial guess `λ = 0` of the Newton step, `PostProjection` needs
  `∇ϑᵀ - ∇ϑ` invertible instead. In `GeometricProblems.GuidingCenter4d`, at GeometricProblems
  commit `0db351cb` (JuliaGNI/GeometricProblems.jl#139), `ϑ₄` is zero everywhere: at the
  initial point of `iodeproblem()` and `λ = 0`, `∇ϑ` has rank 3 of 4 and `∇ϑᵀ - ∇ϑ` rank 4,
  and the Jacobian of the projection has rank 7 of 8 for both variational projections and 8
  of 8 for `PostProjection`. `integrate(GuidingCenter4d.iodeproblem(; timespan = (0.0, 1.0)),
  VariationalProjectionOnP(VPRKGauss(2)))` throws "SingularException: matrix is singular;
  factorization failed. Zero pivot found at index 8" from the `ldiv!` of the Newton step, and
  `VariationalProjectionOnQ` throws the same. The VPRK manual page states the condition. A
  check that throws an `ArgumentError` would need a rank test of `∇ϑ` in the step.
- kind: defect
- found: 2026-12-11
