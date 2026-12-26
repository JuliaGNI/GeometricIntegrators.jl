# Known issues

What is known to be wrong in GeometricIntegrators.jl and is not fixed yet. Each entry gives its
location, its evidence, its kind and where it was found. An entry leaves this file when its fix
merges, and the CHANGELOG entry of the fix names its ID. IDs are never reused.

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

### K6 · `VSPARK(SPARKLobattoIIIBIIIA(2))` has a singular stage system

- location: —
- evidence: With SimpleSolvers 0.14, the case stalls —
  the solve stagnates after 3 iterations at rf_a = 3.57e-5 against the `f_abstol = 5.77e-15` it
  asks for — but the stall is a symptom. The stage system is **numerically singular**: cond ≈ 5.6E16, σmin = 5.7E-17
  against σmax = 3.2, with σmin an order below the `n·eps·σmax ≈ 1.8E-14` at which a 26×26 system
  stops having a numerical rank. That is the same matrix, to within a factor of 1.5 in σmin, as the
  `SPARKLobattoIIIAIIIB(2)` and `SPARKGLRK(2)` siblings, whose first step gives `SINGULAR` and
  `NONFINITE` with an LU factorisation; with the SVD solve of VSPARK's default solver it gives
  `SUCCESS` and `MAXITERS`, which the suite asserts (K45).

  A plain `@test` on this case therefore reads one platform's luck as a property of the method.
  Whether the factorisation lands on an exact zero pivot, on one of ~1E-17 or on a usable one
  decides the outcome, and a start a few ULPs away from q₀ or another CPU changes it. From 50
  starts that differ from q₀ by up to 24 ULPs in one component, with SimpleSolvers 0.14 on aarch64
  with Julia 1.12 and 1.13, 68 % give an error below 1E-6, 22 % raise `SingularException` and 10 %
  give errors up to 3.1E-3 (`scripts/spark_rounding_sweep.jl`); an x86 CI runner gave 5.8E-4 at
  q₀. With GeometricSolvers 0.1.6's `Newton()` and its LU factorisation, 29 of the 50 starts
  give 8.7E-7 to 8.9E-7 and 21 end the run with `ReturnCode.Unstable`; with VSPARK's default,
  `Newton(; linsolve = SVDFactorization())`, all 50 give 8.9E-7 (aarch64, Julia 1.13). The test
  asserts
  that at least half of these starts give one of the first two outcomes. The margin follows the
  CPU: with SimpleSolvers 0.14, 45 of the 50 starts give one of them on aarch64, 34 of 50 on an
  Ubuntu and a Windows CI runner, and at least 38 of 50 on another x86 one. What stays open is the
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
  that nothing on the path distinguishes rank deficiency from a hard problem. The
  `LUFactorization` of GeometricSolvers' `Newton()` reports `SINGULAR` only on an exact zero
  pivot; a pivot of 1E-17 is accepted, and the Newton direction that comes back out of it is
  arbitrary in magnitude and direction. The integrator sees a step that stalls or turns
  non-finite, not a matrix that has no rank, and the two call for opposite responses.

  A rank-revealing factorization would make the outcome deterministic and let a caller
  distinguish "this method is degenerate here" from "this step is hard". GeometricSolvers'
  `SVDFactorization` is one, and only `VSPARK` solves with it by default (K45). The SPARK suite
  asserts a rate over 50 perturbed starts for the cases whose outcome depends on rounding:
  `VSPARK(SPARKLobattoIIIBIIIA(2))` (the entry above), `VSPARK(SPARKLobABD(3))`, and the order of
  `SPARKLobattoIIIBIIIA(2)`, ≈ 2 from 1 of 50 starts there and from q₀ on an x86 CI runner. The
  `retcode` of a run tells a caller whether the run ended early, not whether a `Success` came out
  of a rank-deficient matrix.

  The outcomes of `VSPARK(SPARKLobABD(3))` over the 50 starts depend on the solver. With
  SimpleSolvers 0.14's Newton and its backtracking line search, 88 % give an error below 8E-6,
  10 % raise `SingularException` and 2 % give 0.127 (aarch64, Julia 1.12 and 1.13). With
  GeometricSolvers 0.1.6's `Newton()` and its LU factorisation, every start ends the run with
  `ReturnCode.Unstable`; at q₀ the first step is `NONFINITE` after 38 iterations at a residual
  norm of 4.2E8. With `Newton(; globalization = Backtracking())`, 4 of 50 give 3.9E-6 and the
  others end with `MAXITERS`, `LINESEARCH_FAILED` or `STALLED`. With VSPARK's default,
  `Newton(; linsolve = SVDFactorization())`, all 50 give 3.9E-6 (aarch64, Julia 1.13; K45). The
  suite asserts the rate of the two accepted outcomes, an answer below 8E-6 or a run that ends on
  a singular or non-finite step, and the rate of answers alone.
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

### K12 · Known-broken cases remain

- location: —
- evidence: The suite contains 26 `@test_broken` statements: 13 in
  `test/projections/projections_vprk_tests.jl`, 6 in `test/spark/spark_integrators_tests.jl` and
  2 in `test/verification/spark_convergence_tests.jl`, with 2 PGLRK/VPRKpTableau, 1 DGVI,
  1 variational and 1 RK making up the rest
  (`git grep -c -E '^[[:space:]]*@test_broken' -- test`). A run reports a different number of broken assertions,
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

### K44 · HPI has no `solversize` method, so its default `f_abstol` sits below its residual floor at small time steps

- location: `src/integrators/hpi/hpi_common.jl:6`
- evidence: `GeometricIntegratorsBase.default_options(HPImidpoint(…), problem)` returns
  `f_abstol = 1.7763568394002505e-15`, the floor 8 eps of GeometricIntegratorsBase's sized
  default. Under GeometricSolvers 0.1.6 the residual floor of an HPI step grows like 1/Δt: 2.5e-16
  at Δt = 1/10, 4.4e-15 at 1/160 and 8.8e-15 at 1/320 on the harmonic oscillator of
  `test/verification/hpi_convergence_tests.jl`, so the floor exceeds the default once Δt is below
  about 1/70. At
  `f_abstol = 4e-15`, Δt = 1/160 gives 18 `STALLED` steps for `HPImidpoint` and 15 for
  `HPItrapezoidal`; the test passes `f_abstol = 8e-15`. A `default_options(::HPIMethod, …)` with
  an `f_abstol` proportional to eps/Δt is the candidate fix.
- kind: defect
- found: 2026-12-08

### K45 · The stage Jacobian of `VSPARK` is exactly rank-deficient on the degenerate Lotka–Volterra IDAE

- location: `src/spark/integrators_vspark.jl:16`
- evidence: at the first step of `LotkaVolterra2d.idaeproblem([1.0, 1.0])` with Δt = 0.01, the
  SVD solve of VSPARK's default solver reports the numerical rank 34 of 38 unknowns for
  `VSPARK(SPARKLobattoIIIAIIIB(3))`, 32 of 36 for `VSPARK(SPARKLobABD(3))` and 44 of 50 for
  `VSPARK(SPARKLobattoIIIAIIIB(4))`; `VSPARK(SPARKGLRKLobattoIIIAIIIB(2))` has full rank 30,
  and on `HarmonicOscillator.idaeproblem()` all four have full rank (GeometricSolvers 0.1.6,
  aarch64, Julia 1.13). A diagnosis on the integrator of `SPARKLobattoIIIAIIIB(3)` found
  singular values from 2e-17 to 3e-16 below the next one, 1.5e-2, with null vectors
  V_i − Λ_i. With an LU factorisation, rounding grows along that null space until the step is
  `NONFINITE`: `VSPARK(SPARKLobattoIIIAIIIB(3))` ended `Unstable` in
  `test/verification/spark_convergence_tests.jl`, and `VSPARK(SPARKLobABD(3))` at every one of
  50 perturbed starts in `test/spark/spark_integrators_tests.jl`. `default_solver(::VSPARK)`
  therefore returns `Newton(; linsolve = SVDFactorization())`, which converges on these cases;
  the null space itself stays. On the same problem, `VSPARK(SPARKGLRK(1))` and
  `VSPARK(SPARKGLRK(2))` stop at `MAXITERS` after 100 iterations in the first step, at
  residual norms of 1.1e-7 and 3.2e-8.
- kind: defect
- found: 2026-12-09

### K46 · Continuous Galerkin steps stall at their residual floor under the default `f_abstol`

- location: `test/integrators/galerkin_integrators_tests.jl:38`
- evidence: with GeometricIntegratorsBase's `f_reltol = 0`, `f_abstol` alone ends a solve. The
  four runs of `CGVI(BGau4, QGau4)` and `CGVINodal(BLob4, QLob4)` in
  `test/integrators/galerkin_integrators_tests.jl` (on `HarmonicOscillator.iodeproblem()` and
  on the coupled oscillator) give 36 `STALLED` steps, 8 to 10 per run, and no other failure;
  the warned residual norms are 2.6e-15 to 5.0e-14 (GeometricSolvers 0.1.6, aarch64, Julia
  1.13). With `f_reltol = √eps` they give none. The
  accuracy bounds of the file hold. The residual floor of these steps lies above the sized
  default `f_abstol`, as for HPI in K44; a `default_options` for the Galerkin methods with a
  larger `f_abstol` is a candidate fix.
- kind: defect
- found: 2026-12-09

### K47 · `VPRKpTableau` loses accuracy on its design problem under GeometricSolvers' `Newton()`

- location: `src/integrators/vi/vprk_ptableau.jl:241`
- evidence: on `LotkaVolterra2d.iodeproblem([1.0, 1.0])` with the parameters
  `(a₁ = 1, a₂ = 1, b₁ = -1, b₂ = -2)`, Δt = 0.01 and 10 steps, `VPRKpTableau(3)` ends
  `Unstable` and `VPRKpTableau(6)` ends `MaxIters` at the error 1.79E-11 against `Gauss(8)`,
  where SimpleSolvers 0.14 gives 1.13E-10 and 6.66E-16 (for s = 3 it accepts a stalled iterate);
  s = 4 and 5 succeed at 8.9E-16 and 6.7E-16. On `Pendulum.iodeproblem()` with Δt = 0.1,
  `VPRKpTableau(4)` ends `InternalLinearSolveFailed` at the first step (GeometricSolvers 0.1.6,
  aarch64, Julia 1.13). No measured solver restores every case: with
  `linsolve = SVDFactorization()`, s = 6 and the pendulum succeed, s = 3 stays `Unstable` and
  the order of s = 5 is 6.12 against 9.23; `Backtracking()`, `max_iterations = 1000` and a QR
  factorisation do not restore all either. In `Float32`, with the problem's data converted,
  `VPRKpTableau(3, Float32)` succeeds and its result differs from the `Float64` result by
  8.4E6 `eps(Float32)`, against the bound `8nt * eps(Float32)` of the testset "VPRK integrators
  in single precision", and `VPRKpTableau(4, Float32)` ends `Unstable` with a Dirac constraint
  of `Inf`. The cause is the conditioning of the stage system
  (K41, issue #299). `test/integrators/step_outcome_tests.jl` asserts the converging run of
  s = 4; `test/projections/projections_vprk_tests.jl` marks the failing assertions of these
  runs `@test_broken`.
- kind: defect
- found: 2026-12-10; the same conditioning as K41

### K48 · PMVI has no `solversize` method, so its default `f_abstol` sits below its residual floor

- location: `src/integrators/vi/position_momentum_common.jl:2`
- evidence: `PMVImidpoint` and `PMVItrapezoidal` take GeometricIntegratorsBase's sized default
  `f_abstol`, whose floor is 8 eps ≈ 1.78E-15. At `f_abstol = 4e-15`, under GeometricSolvers
  0.1.6, the harmonic oscillator of `test/verification/variational_convergence_tests.jl` gives
  `STALLED` steps, the first ones at n = 26 (residual norm 4.37E-15) for the midpoint and at
  n = 14 (4.15E-15) for the trapezoidal method; at 6e-15 or 8e-15 it gives none and the order
  stays 2.0. The test passes `f_abstol = 8e-15`. A `default_options(::PMVIMethod, …)` with a
  larger `f_abstol`, as for HPI in K44, is the candidate fix.
- kind: defect
- found: 2026-12-10

### K49 · DEL's default `f_abstol` sits below its residual floor at small time steps

- location: `src/integrators/vi/deleqs.jl:52`
- evidence: the `solversize` of `DiscreteEulerLagrange` is the dimension of the problem, so on
  the harmonic oscillator its default `f_abstol` is the floor 8 eps ≈ 1.78E-15 of
  GeometricIntegratorsBase's sized default. Under GeometricSolvers 0.1.6 the residual floor of a
  DEL step grows like 1/Δt on the oscillator of
  `test/verification/variational_convergence_tests.jl`: 2.5E-16 at Δt = 1/10 and 4.4E-15 at
  1/160. At the default, Δt = 1/80 gives 15 `STALLED` steps for the midpoint and 12 for the
  trapezoidal discrete Lagrangian, and 1/160 gives 94 and 102; at `f_abstol = 8e-15` it gives
  none and the order stays 2.0 (aarch64, Julia 1.13). The test passes `f_abstol = 8e-15`. A
  `default_options(::DiscreteEulerLagrange, …)` with an `f_abstol` proportional to eps/Δt, as
  for HPI in K44, is the candidate fix.
- kind: defect
- found: 2026-12-11; DEL's step moves to GeometricSolvers in part P2b-2 of the
  GeometricIntegratorsBase 0.8 port

### K51 · A composition of DIRK sub-steps throws a `MethodError`

- location: `src/integrators/rk/integrators_dirk.jl` `cache(int).x[i][k] = 0`
- evidence: `integrate(HarmonicOscillator.sodeproblem(), Composition((Crouzeix(),
  Crouzeix()), Strang()))` of GeometricProblems throws "MethodError: no method matching
  setindex!(::Float64, ::Int64, ::Int64)" in DIRK's `initial_guess!`, called from the step of
  `src/integrators/splitting/composition_integrator.jl` on a sub-step problem. The same call
  throws the same error on the tree before part P2b-2 of the GeometricIntegratorsBase 0.8
  port.
- kind: defect
- found: 2026-12-11, in review of part P2b-2 of the GeometricIntegratorsBase 0.8 port

### K52 · `MidpointProjection` and `SymmetricProjection` of a DIRK method throw a `MethodError`

- location: `src/projections/midpoint_projection.jl`
  `components!(x̄, soltemp, params, subint(int))`, and the same line of
  `src/projections/symmetric_projection.jl`
- evidence: the residual of either projection calls `components!` of its parent without a
  stage index, and DIRK's `components!` takes one. So
  `integrate(HarmonicOscillator.daeproblem(), MidpointProjection(Crouzeix()))` of
  GeometricProblems throws "MethodError: no method matching components!(::SubArray{Float64, …},
  …)" from the residual, and `SymmetricProjection(Crouzeix())` throws the same. Before part
  P2b-2 of the GeometricIntegratorsBase 0.8 port both fail earlier, at the construction of the
  `ProjectionIntegrator`, so the comparison with that tree is blocked.
- kind: defect
- found: 2026-12-11, in review of part P2b-2 of the GeometricIntegratorsBase 0.8 port

### K53 · A composition of Gauss sub-steps on a `Float32` SODE throws a `MethodError`

- location: `src/integrators/rk/integrators_irk.jl`
  `solutionstep!(soltmp, history, problem(int), iguess(int))`
- evidence: with `sode = HarmonicOscillator.sodeproblem(Float32.(HarmonicOscillator.x₀);
  timespan = Float32.(HarmonicOscillator.DEFAULT_TIMESPAN), timestep =
  Float32(HarmonicOscillator.DEFAULT_TIMESTEP), parameters = map(Float32,
  HarmonicOscillator.default_parameters()))` of GeometricProblems,
  `integrate(sode, Composition((Gauss(1), Gauss(1)), Strang()))` throws "MethodError: no method
  matching extrapolate!(::Float32, ::StateVariableWithError{Float32, …}, …)" in IRK's
  `initial_guess!`, called from the step of the composition. The same call throws the same
  error on the tree before part P2b-2 of the GeometricIntegratorsBase 0.8 port.
- kind: defect
- found: 2026-12-11, in review of part P2b-2 of the GeometricIntegratorsBase 0.8 port

### K54 · The default solver of the projections has no line search, and the midpoint projection of Lobatto IIIC(2) with `R∞ = -1` diverges under it

- location: `src/projections/midpoint_projection.jl`
  `default_solver(::ProjectedMethod{<:MidpointProjection})`; the standard and the symmetric
  projection have the same default
- evidence: the default is GeometricSolvers' `Newton()`, whose globalization is `Static()`.
  On `HarmonicOscillator.daeproblem()` of GeometricProblems,
  `integrate(dae, MidpointProjection(IRK(TableauLobattoIIIC(2)); R∞ = -1))` ends `Unstable` at
  the first step, with no step written; the CI run 48958907555 (Julia 1) warns "GeometricSolvers
  returned NONFINITE after 10 iterations, with residual norm 3.2450651275164784e252". With
  `solver = GeometricSolvers.Newton(; globalization = GeometricSolvers.Backtracking())` the run
  ends `Success` at the relative error 0.0576 against the exact solution (GeometricSolvers
  0.1.7, Julia 1.13.5, aarch64). `test/projections/projections_tests.jl` passes that solver and
  asserts the return code. A default with a line search for the projections is the candidate
  fix.
- kind: defect
- found: PR #312, in review of part P2b-2 of the GeometricIntegratorsBase 0.8 port

### K55 · Whether the Newton solves of `VPRKpTableau` converge on x86_64 changes by runner

- location: `test/verification/pglrk_convergence_tests.jl` `x86 = Sys.ARCH === :x86_64`;
  `test/projections/projections_vprk_tests.jl` `Every assertion below on a run of`
- evidence: in CI runs 48921687015 and 48930337318 of part P2b-3 of the
  GeometricIntegratorsBase 0.8 port (ubuntu-latest, x86_64), the jobs on Julia 1.13.5
  ("Julia 1" and "Julia min") fail the order assertion in the testset "VPRKpTableau on a
  degenerate Lagrangian", with "Evaluated: NaN > 7.603550170138057" and
  "Evaluated: NaN > 10.227962257324622" for s = 4 and 5, after "GeometricSolvers returned
  NONFINITE" warnings. The jobs on Julia 1.14.0-beta2 ("Julia pre") and 1.15.0-DEV
  ("Julia nightly") fail the s = 6 Dirac bound of the testset "VPRK integrators with
  projection on Runge-Kutta tableau" with "Evaluated: 7.362999099314038e-12 < 8.0e-15",
  after `MAXITERS` warnings, and pass the s = 4 and 5 order assertions. These are the only
  failures of the four test jobs of run 48930337318. Both files pass on aarch64 with
  Julia 1.13.5 and the same pins (GeometricIntegratorsBase `7e9fe42`, GeometricSolvers
  0.1.7). The CI run of the part's base, 48894405092, reached neither file: its jobs
  "Julia 1" and "Julia pre" stop at the PGLRK convergence file with "UndefVarError:
  `check_solver_status` not defined". Part P2b-3 changes no source of `VPRKpTableau`, but it
  moves the GeometricIntegratorsBase pin from `c7ea6c6` to `7e9fe42` and drops SimpleSolvers,
  and no x86_64 run of an earlier part reached these files. So whether the dependence on the
  runner comes from this part or from an earlier one is not known. The likely cause is the
  conditioning of the stage system (K41, issue #299), under which the rounding of the
  platform decides the outcome of a run; no x86_64 run here confirms it.

  In CI run 48938708676 of the same part, two x86_64 jobs on the same Julia 1.13.5
  disagree. "Julia 1" errors with an Unexpected Pass of the s = 4 and 5 order assertions,
  then marked `broken`. "Julia min" keeps them broken and fails the s = 6 Dirac bound with
  "Evaluated: 7.362999099314038e-12 < 8.0e-15". So the outcome on x86_64 changes from
  runner to runner, not with the Julia version.

  | assertion | x86_64, Julia 1.13 | x86_64, Julia ≥ 1.14 | aarch64, Julia 1.13 |
  |:--|:--|:--|:--|
  | order, s = 4 and 5 | fails or passes | passes | passes |
  | Dirac bound, s = 6 | fails in "Julia min" | fails | passes |

  The advisory nightly job of run 48938708676 (Julia 1.15.0-DEV.1264, `continue-on-error`)
  also fails two s = 3 assertions of the testset "VPRK integrators in single precision":
  `sol32.retcode == ReturnCode.Success` evaluates `Unstable`, and `dirac < 8nt * eps(T)`
  evaluates `Inf32 < 9.536743f-6`. In CI run 48956165299 of the same part, both gating
  x86_64 jobs on Julia 1.13.5, "Julia 1" and "Julia min", fail the same two assertions in
  the same way, after a `NONFINITE` step, with 146 passed, 2 failed and 17 broken in
  `test/projections/projections_vprk_tests.jl`; on aarch64 both pass. So any assertion on
  a run of `VPRKpTableau` can change its outcome on x86_64, in `Float64` and in `Float32`.

  By the user's decision, every assertion on a run of `VPRKpTableau` in these two files that
  depends on its Newton solve converging, or failing, is skipped on x86_64: the order, the
  return code, the error against the reference, the difference of `Float32` to `Float64`
  and the Dirac constraint, at every s, in `Float64` and in `Float32`. Each cites issue
  #299, K47 and K55. An assertion that is a plain test on aarch64 takes `skip = x86`; one
  that is `@test_broken` on aarch64 takes `@test_skip` on x86_64 and stays `@test_broken`
  on aarch64, because a `@test_broken` that passes on a runner errors as an Unexpected
  Pass. The checks of the element types, of the `Float32` run moving from its initial
  value, of the stage-count bound, of the tableau's type rule and of the return code of
  `VPRK(Gauss(3))` run on both. On aarch64 the counts do not change: 20 passed and 2 broken
  in the convergence file, 149 passed and 16 broken in the projection file. The skipped
  assertions, from
  `grep -no '@test[^#]*[^ #]' <file> | grep 'x86\|test_skip'` in `test/`:

  ```
  verification/pglrk_convergence_tests.jl
  172:@test_skip rp.order > rv.order + 1
  177:@test rp.order > rv.order + 1 skip = x86
  197:@test_skip clean_order()
  projections/projections_vprk_tests.jl
  205:@test sol.retcode == ReturnCode.Success skip = x86
  206:@test relative_maximum_error(sol.q, ref.q) < 1E-15 skip = x86
  209:@test sol.retcode == ReturnCode.Success skip = x86
  210:@test relative_maximum_error(sol.q, ref.q) < 8E-16 skip = x86
  214:@test_skip sol.retcode == ReturnCode.Success
  215:@test_skip relative_maximum_error(sol.q, ref.q) < 8E-16
  230:@test_skip sol.retcode == ReturnCode.Success
  231:@test_skip dirac < 8E-15
  238:@test_skip sol.retcode == ReturnCode.Success
  242:@test dirac < 8E-15 skip = x86
  244:@test sol.retcode == ReturnCode.Success skip = x86
  245:@test dirac < 8E-15 skip = x86
  253:@test_skip s3.retcode == ReturnCode.Success
  259:@test e3 > ev3 skip = x86
  372:@test sol.retcode == ReturnCode.Success skip = x86
  374:@test_skip sol.retcode == ReturnCode.Success
  379:@test sol32.retcode == ReturnCode.Success skip = x86
  381:@test_skip difference(sol32, sol) < 8nt * eps(T)
  385:@test dirac < 8nt * eps(T) skip = x86
  388:@test_skip sol32.retcode == ReturnCode.Success
  389:@test_skip difference(sol32, sol) < 8nt * eps(T)
  390:@test_skip dirac < 8nt * eps(T)
  397:@test sol32.retcode == ReturnCode.Unstable skip = x86
  399:@test_skip difference(sol32, sol) < 8nt * eps(T)
  400:@test_skip dirac < 8nt * eps(T)
  ```

  With `Sys.ARCH === :x86_64` replaced by `true`, the convergence file gives 18 passed and 4
  skipped, the projection file 133 passed and 32 skipped, and neither a broken result.
- kind: defect
- found: 2026-12-12, CI of part P2b-3 of the GeometricIntegratorsBase 0.8 port; the same
  conditioning as K41 and K47

### K57 · The variational projections fail at their first step, or end wrong with `Success`, where `∇ϑ` is singular, and no message names the cause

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
  VariationalProjectionOnP(VPRKGauss(2)))` warns "GeometricSolvers returned SINGULAR after 3
  iterations, with residual norm 1.844832492615409e-5" at the first step and returns a solution
  with `retcode` `InternalLinearSolveFailed`, and `VariationalProjectionOnQ` does the same
  (GeometricIntegratorsBase 0.8.0, GeometricSolvers 0.1.8, Julia 1.13.5, aarch64). On
  GeometricIntegrators 0.20.0 with SimpleSolvers, both threw "SingularException: matrix is
  singular; factorization failed. Zero pivot found at index 8". On
  `HarmonicOscillator.iodeproblem()`, whose `ϑ` does not depend on `q`, so that `∇ϑ` is zero,
  `VariationalProjectionOnP(VPRKGauss(2))` ends with `retcode` `InternalLinearSolveFailed`,
  and `VariationalProjectionOnQ(VPRKGauss(2))` ends with `Success` and a wrong solution: `q` at
  `t = 1` is 0.7570, where `VPRKGauss(2)` gives 0.3801, and the largest relative difference to
  `VPRKGauss(2)` in `q` over the run is 0.99 (a new integrator for each run;
  GeometricIntegratorsBase 0.8.2, GeometricSolvers 0.1.9, GeometricProblems 0.10.4, Julia
  1.13.5, aarch64). The VPRK manual page states the condition. A message that names it would
  need a rank test of `∇ϑ` in the step.
- kind: defect
- found: 2026-12-11, as K43 on `main` (#310); renumbered at the merge of the
  GeometricIntegratorsBase 0.8 port, whose branch had used K43 to K56

### K58 · The residual of `MidpointProjection` and `SymmetricProjection` of FLRK advances `p` with an adjoint force that it does not compute

- location: `src/projections/symmetric_projection.jl`
  `update!(soltemp, params, subint(int), ST)`, and the same line of
  `src/projections/midpoint_projection.jl`
- evidence: the residual of either projection calls `components!` and then
  `update!(soltemp, params, subint(int), ST)` of its parent. For an FLRK parent, `components!`
  computes the position stages only, and `update!` advances `p` with `cache(int, ST).Ṗ`, which
  only `adjoint_components!` writes. So the residual reads the `Ṗ` of the last update in the
  `Float64` cache, and zeros in the cache of ForwardDiff's dual numbers, whose `Ṗ` nothing
  writes. Read from the code; no run measures the effect on `p`, and no test checks it: the
  converging runs of `test/integrators/step_outcome_tests.jl` check that both projections of
  `FLRK(Gauss(2))` end with `Success` and move `q`.
  `integrate(LotkaVolterra2d.lodeproblem(; timestep = 0.1, timespan = (0.0, 1.0)),
  SymmetricProjection(FLRK(Gauss(2))))` runs to `Success`.
- kind: defect
- found: 2026-12-12, in the verification of the FLRK step fix for a failed solve

### K59 · On Julia nightly, `SymmetricProjection` and `MidpointProjection` allocate about 640 bytes per step, where the test allows fewer than 16

- location: `test/projections/allocation_tests.jl` `@test result.bytes < 16`
- evidence: the job "Julia nightly - ubuntu-latest - default" (Julia 1.15-DEV) fails 2 of the
  20 tests of "Bytes per step of the projection integrators":
  ```
  Expression: result.bytes < 16
   Evaluated: 642.1333333333333 < 16
  Expression: result.bytes < 16
   Evaluated: 634.6666666666666 < 16
  ```
  It fails the same way on `main`'s run of the 0.21.0 release commit (CI run 49007072866) and on
  PR #316's head (CI run 49024534776). Julia 1 on Ubuntu, macOS and Windows, and Julia min and
  pre on Ubuntu, pass the same test. The test's own measurement, run on Julia 1.15.0-DEV.1264
  (aarch64) for the five methods of the test, in its order, gives the same figures:
  ```
  SymmetricProjection(VPRKGauss(2))       642.1333333333333
  MidpointProjection(VPRKGauss(2))        634.6666666666666
  PostProjection(VPRKGauss(2))            0.0
  SymplecticProjection(VPRKGauss(2))      0.0
  VariationalProjectionOnP(VPRKGauss(2))  0.0
  ```
  Which allocation Julia nightly adds in the two projections is not measured.
- kind: defect
- found: 2026-12-12, CI run 49007072866

### K61 · An `EnsembleProblem` through a `Composition` method throws a `MethodError`

- location: `src/integrators/splitting/composition_integrator.jl` `struct CompositionIntegrator{`
- evidence: `CompositionIntegrator` has no method of GeometricIntegratorsBase's
  `memberintegrator`, which the ensemble's `integrate` calls for each member. With
  `sode = sodeproblem()` of `GeometricProblems.HarmonicOscillator`, an `EnsembleProblem` of its
  equation with the members `(q = [0.5, 0.0],)` and `(q = [0.3, 0.1],)` and `ens` that ensemble,
  `integrate(ens, Composition(Strang()))` throws a `MethodError` whose message begins
  "no method matching memberintegrator(::GeometricIntegrators.Integrators.CompositionIntegrator"
  (GeometricIntegratorsBase 0.8.2, Julia 1.13.5). A method needs a member view of each
  sub-integrator.
- kind: defect
- found: 2026-12-14, beside the method of `memberintegrator` for `ProjectionIntegrator`

### K62 · `Solution` is exported and not defined, so a use of it after `using GeometricIntegrators` throws an `UndefVarError`

- location: `src/Integrators.jl` `export DataSeries, TimeSeries, Solution,`
- evidence: `Integrators` exports `Solution` beside the names that it takes from
  GeometricSolutions with `using GeometricSolutions`, but neither `Integrators` nor
  GeometricSolutions 0.7.4 defines it. After `using GeometricIntegrators`,
  `:Solution in names(GeometricIntegrators)` is `true`,
  `isdefined(GeometricIntegrators, :Solution)` is `false`,
  `:Solution in names(GeometricIntegrators.GeometricSolutions; all = true)` is `false`, and
  `Solution` throws "UndefVarError: `Solution` not defined in `Main`" (Julia 1.13.5).
- kind: defect
- found: 2026-12-17, in the reset of the projection at the start of a run

### K63 · `VSPARKsecondary` accepts an `IDAEProblem` and fails in the first step with a `FieldError`

- location: `src/spark/integrators_vspark_secondary.jl`
  `<:VSPARKsecondary, <:LDAEProblem{DT, TT}}`
- evidence: The residual calls the function `ψ` of the problem, which an `IDAEProblem` does not
  have, but `initial_guess!`, `components!` and `residual!` admit one, and nothing rejects it at
  construction. With `idae = idaeproblem([1.0, 1.0])` of `GeometricProblems.LotkaVolterra2d`,
  `GeometricIntegrator(idae, TableauVSPARKLobattoIIIAB(2))` returns an integrator, and `integrate`
  of the two throws "FieldError: type NamedTuple has no field `ψ`, available fields: `ϑ`, `f`,
  `u`, `g`, `ϕ`" (Julia 1.13.5). An `LODEProblem` is rejected with an `ArgumentError`.
- kind: defect
- found: 2026-12-23

### K64 · The inner stages of `VSPARKsecondary` evaluate `f` with a velocity that is never computed

- location: `src/spark/integrators_vspark_secondary.jl`
  `equations(int).f(C.Fi[i], t, C.Qi[i], C.Vi[i], params)`
- evidence: No line of the file writes `C.Vi`, so `f` gets the zeros of the cache's allocation.
  After `integrate` of the `ldaeproblem` of `GeometricProblems.LotkaVolterra2d` with
  `TableauVSPARKLobattoIIIAB(2)`, `Vi` holds zeros only, while `Vp`, the velocity of the
  projective stages, does not (Julia 1.13.5). The documented convention is f = −∇H, which does
  not read the velocity, so the result is right there. For an `f` that depends on the velocity,
  the inner stages use `f` at zero velocity, and no message says so.
- kind: defect
- found: 2026-12-23

### K65 · A comment in `tableaus_vspark_secondary.jl` tells history and names an integrator that does not exist

- location: `src/spark/tableaus_vspark_secondary.jl` `a_p_1, a_p_2 and a_p_3 are free`
- evidence: The comment reads "they are not used in VSPARKpSecondary integrators anymore". The
  method is `VSPARKsecondary`, and a comment states the present.
- kind: docs
- found: 2026-12-23

### K67 · The error message for a missing projection parameter does not name `VPRKpInternal`

- location: `src/projections/common.jl`
  `"MidpointProjection, SymplecticProjection, VPRKpSymmetric, VPRKpMidpoint or " *`
- evidence: `VPRKpInternal(VPRK(PartitionedTableau(TableauGauss(3), TableauRadauIIA(3))))` throws the
  `ArgumentError` of `projection_parameter`, which asks for the keyword `R∞` of
  `SymmetricProjection`, `MidpointProjection`, `SymplecticProjection`, `VPRKpSymmetric`,
  `VPRKpMidpoint` or `VPRKpSymplectic`. `VPRKpInternal` takes the same keyword, and neither
  message of `projection_parameter` lists it.
- kind: docs
- found: 2026-12-24, the clause "a change to `projection_parameter`" that the change which makes
  `VPRKpInternal` a method leaves out of scope

### K70 · `VPRKpInternal` repeats the null-vector elimination of `VPRK`

- location: `src/integrators/vi/vprk_internal.jl`
  `function residual_correction!(b::AbstractVector{ST}, sol, params,`
- evidence: The method does the same elimination as `residual_correction!` of
  `src/integrators/vi/vprk_integrator.jl`, which takes a `GeometricIntegrator{<:VPRK}` and keeps
  the multiplier in the field `μ` of its cache. A `μ` in the cache of `VPRKpInternal` and a wider
  signature there would serve both methods.
- kind: defect
- found: 2026-12-24, in review of the change that makes `VPRKpInternal` a method

### K71 · `VPRKpInternal` and `VPRKpLegendre` are not symplectic

- location: —
- evidence: One step from (q, p = ϑ(q)) is a map q ↦ q̂, and on the massless charged particle,
  d = 2, it preserves dϑ exactly when det(∂q̂/∂q) Ω(q̂) = Ω(q).
  `julia --startup-file=no --project=. scripts/package_projection_symplecticity.jl` measures the
  defect of this equation relative to Ω(q), with Gauss tableaus of s stages:

  | method | s | h = 0.4 | h = 0.2 | h = 0.1 | observed orders |
  |:--|:--|:--|:--|:--|:--|
  | `VPRKpInternal` | 1 | 6.4e-05 | 7.3e-06 | 8.7e-07 | 3.1, 3.1 |
  | `VPRKpInternal` | 2 | 5.9e-08 | 1.6e-09 | 4.5e-11 | 5.2, 5.1 |
  | `VPRKpLegendre` | 1 | 1.3e-05 | 1.2e-06 | 1.2e-07 | 3.5, 3.3 |
  | `VPRKpLegendre` | 2 | 8.3e-08 | 2.1e-09 | 6.1e-11 | 5.3, 5.1 |

  A symplectic map has a defect at round-off for every h. The measurement is on one problem, which
  is enough to refute the general claim. The two-stage defects are far above the round-off of the
  difference quotient, about 2e-13.
- kind: defect
- found: 2026-12-24

### K72 · The section "Construction" of the SPARK manual page does not describe the VSPARK code

- location: `docs/src/integrators/spark.md` `## Construction`
- evidence: Compared with `src/spark/integrators_vspark_primary.jl`:
  - The page has one pair (a, α) for Q and P. The code has one for each, `tableau(int).q` and
    `tableau(int).p`.
  - The page has r rows of ω. The code has R − P rows of ω, and P rows
    δ Λ = 0 that the page does not name.
  - The page says that the last row of ω selects the constraint at the solution. The code
    multiplies the constraint at the solution by the last column, `tableau(int).ω[i, R + 1]`.
  - The page gives the projective pair weights b̃. The code has no such weights: the update takes
    the weights β of the projective stages.
- kind: docs
- found: 2026-12-24

### K73 · Docstrings of `VSPARKprimary` and its internal-stage tableau state equations that the code does not solve

- location: `src/spark/integrators_vspark_primary.jl`
  `0 &= \sum \limits_{j=1}^{r} \omega_{ij} \tilde{\Phi}_{n,j} , & i &= 1, ..., r-1`
- evidence: The docstring of `IntegratorVSPARKprimary` has r − 1 rows of ω without the constraint
  at the solution, and one row Σᵢ d̃ᵢ Λᵢ = 0. The residual has R − P rows of ω, each with the term
  `tableau(int).ω[i, R + 1]` times the constraint at the solution, and P rows of δ. In
  `src/spark/tableaus_vspark_primary.jl`, the docstring of `TableauVSPARKInternalProjection` says
  that the method satisfies the constraint on the projective stages, while its
  `ω_λ[1, s + 1] = 1` is the only entry of ω and imposes the constraint at the solution alone; and
  the docstring of `TableauVSPARKGLRKpInternal` says "symplectic projection" for the
  internal-stage projection, whose docstring lists symplecticity conditions that it violates.
- kind: docs
- found: 2026-12-24

### K74 · The docstring of `VPRK` has a wrong stage equation for the momentum

- location: `src/integrators/vi/vprk_methods.jl`
  `P_{n,i} &= p_{n} + h \sum \limits_{i=1}^{s} \bar{a}_{ij} \, F_{n,j} - d_i \lambda`
- evidence: The sum runs over j, not i. The term of the null vector is −(dᵢ / b̄ᵢ) λ:
  `residual_correction!` in `src/integrators/vi/vprk_integrator.jl` divides by the weight b̄ᵢ.
- kind: docs
- found: 2026-12-24

### K75 · The discrete action for Lobatto methods in the VPRK manual page does not give the equations below it

- location: `docs/src/integrators/vprk.md` `\label{eq:vprk-action-lobatto}`
- evidence: The variation with respect to Q_{n,i} gives F_{n,i} = −∂L/∂q, and the variation with
  respect to V_{n,i} gives P_{n,i} the term −p_{n+1}, where the equations have F_{n,i} = ∂L/∂q
  and, by the update, +p_{n+1}. The terms of F_{n,i} and of p_{n+1} need the opposite signs. The
  term of μ_n also needs a factor h to give μ_n dᵢ / bᵢ in the equation of P_{n,i}.
- kind: docs
- found: 2026-12-24

### K76 · The symmetric and the midpoint projection evaluate ϑ at the end of every step with the velocity of the initial conditions

- location: `src/projections/symmetric_projection.jl`
  `equations(int).ϑ(C.ϑ, sol.t, sol.q, sol.v, params)`
- evidence: No step of a projected VPRK method updates `sol.v`, and
  `src/projections/midpoint_projection.jl` has the same line. With a ϑ that records its arguments,
  on the massless charged particle with h = 0.2, `VPRKpSymmetric(VPRKGauss(1))` and
  `VPRKpMidpoint(VPRKGauss(1))` pass v = [-0.10806, -0.16829] at the end of each of three steps,
  while `v̄` gives [-0.11909, -0.17358] at t₁ and [-0.13143, -0.17924] at t₂. The velocity has no
  effect for ϑ = ϑ(q); for a ϑ that depends on v, the constraint takes a stale velocity.
- kind: defect
- found: 2026-12-24

### K77 · `VPRKLobattoIIICIIIC̄` and `VPRKLobattoIIIC̄IIIC` fail in the first step on some degenerate Lagrangians, and their docstrings do not say so

- location: `src/integrators/vi/vprk_methods.jl` `struct VPRKLobattoIIICIIIC̄ <: VPRKMethod`
- evidence: `integrate(GeometricProblems.Pendulum.iodeproblem(), VPRKLobattoIIICIIIC̄(s))` ends with
  `retcode` `InternalLinearSolveFailed` and no accepted step for s = 2, 3, 4, and so does
  `VPRKLobattoIIIC̄IIIC(s)`. `VPRKLobattoIIIC(s)`, `VPRKLobattoIIIAIIIB(s)` and `VPRKGauss(s)`
  complete the 10 steps with `Success`. The two pairs carry no null vector. On the Lotka-Volterra
  2d problem, also with a degenerate Lagrangian, both complete 10 steps with Δt = 0.01.
- kind: docs
- found: 2026-12-25

### K78 · `MidpointExtrapolation` underflows `σ²` at tiny `Float32` timesteps and loops indefinitely at large timesteps

- location: GeometricIntegratorsBase 0.8.4 `src/extrapolation/midpoint.jl:103` and
  `src/extrapolation/midpoint.jl:315`
- evidence: `default_extrapolation(::GeometricMethod)` returns `MidpointExtrapolation` with
  `Δt = 1.0`. At `h = 1.0f-26` (`Float32`), `σ² = σ .^ 2` at line 103 underflows to `0.0f0`, so
  `aitken_neville!` produces `NaN` in the initial history and `integrate` with `AVF4(3, Float32)`
  and default `HermiteExtrapolation()` returns `ReturnCode.Unstable` (`NONFINITE` after 0
  iterations, residual norm `NaN`). At `h = 1.0f25`, the sub-stepping loop
  `while abs(t + Δt - oldsol.t) < abs(newsol.t - oldsol.t)` at line 315 steps by `1.0` across
  `1.0f25`, hanging `integrate` before the first step (while `AVF4`'s own `residual!` returns
  finite `Float32[-5.471251f-28, -2.0933395f-28]`).
- kind: upstream
- found: 2026-12-26

### K79 · Calling `integrate` directly on a `SubstepProblem` throws a `MethodError` in `GeometricSolutions`

- location: GeometricSolutions 0.7.4 `src/geometric_solution.jl:57`, reached from
  GeometricIntegratorsBase 0.8.4 `src/integrator.jl:196`
- evidence: With `sode = GeometricProblems.HarmonicOscillator.sodeproblem(; timespan = (0.0, 0.5),
  timestep = 0.1)` and `sub = SubstepProblem(sode, 1.0, 1)`, `integrate(sub, AverageVectorField())`
  throws `MethodError: no method matching initialstate(::SubstepProblem{...})` when constructing
  the `GeometricSolution`. Running the same method through
  `integrate(sode, Composition((AverageVectorField(), AverageVectorField()), Strang()))` succeeds
  with `ReturnCode.Success`.
- kind: upstream
- found: 2026-12-26

### K80 · `GonzalezGradient(M)` accepts a `Matrix{ForwardDiff.Dual}` metric that fails in primal `discrete_gradient!`

- location: `src/integrators/dg/gonzalez_gradient.jl` `function _validate_gonzalez_metric(M::AbstractMatrix)`
- evidence: `_validate_gonzalez_metric` checks `eltype(M) <: Real && isconcretetype(eltype(M))`,
  which admits `ForwardDiff.Dual` because `ForwardDiff.Dual <: Real`. Calling
  `discrete_gradient!(zeros(2), [0.5, 0.3], [1.5, 0.3], H2, ∇H2!, GonzalezGradient(M_dual))` with
  `M_dual = [ForwardDiff.Dual(2.0, 1.0) ForwardDiff.Dual(0.0, 0.0); ForwardDiff.Dual(0.0, 0.0) ForwardDiff.Dual(3.0, 0.0)]`
  and `H2(z) = (z[1]^2 + z[2]^2) / 2` throws
  `MethodError: no method matching Float64(::ForwardDiff.Dual{Nothing, Float64, 1})` when `mul!`
  writes into the `Vector{Float64}` scratch buffer. Kept as-is under the concrete-`Real` metric
  contract decided for discrete-gradient rules.
- kind: found late
- found: 2026-12-26

### K81 · `_dg_midpoint` overflows a near-`floatmax` `ForwardDiff.Dual` partial when the primal sum is finite

- location: `src/integrators/dg/dg_common.jl` `@inline function _dg_midpoint(a, b)`
- evidence: `_dg_midpoint(a, b)` branches on `isfinite(_dg_primal_value(a + b))` so subnormal
  primal values are not halved to zero. For `d = ForwardDiff.Dual(nextfloat(0.0), 1.0e308)`,
  `a + b` has finite primal `1.0e-323` and overflowing partial `Inf`, so
  `_dg_midpoint(d, d)` returns `Dual(5.0e-324, Inf)` whereas `d / 2 + d / 2` returns
  `Dual(0.0, 1.0e308)`. Kept as-is under the midpoint subnormal-preservation contract.
- kind: found late
- found: 2026-12-26
