# Release Notes

All notable changes to GeometricIntegrators.jl.

This package is pre-1.0, so *every* minor release is potentially breaking in the sense of
[SemVer](https://semver.org) for `0.x` versions. The sections below name what actually changed,
so that a compat-only bump can be told apart from a rename or a change in results.

Entries for 0.15.0 and later were written from the git history; the 0.4.0 – 0.11.0 entries below
are the original release notes, kept verbatim. Versions 0.12 – 0.14 were never written up and
remain a gap.


## [0.23.0] — 2027-01-01

### Breaking Changes

* **The splitting and composition infrastructure comes from GeometricIntegratorsBase, whose
  `[compat]` bound moves to `"0.9"`.** `AbstractSplittingMethod`, `AbstractCompositionMethod`,
  `Splitting`, `SplittingCache`, `Composition`, `CompositionIntegrator`, `ExactSolution`, `LieA`,
  `LieB`, `Strang` and `Marchuk` are defined there, and `using GeometricIntegrators` exports them all.
  `StrangA`, `StrangB`, `McLachlan2`, `McLachlan4`, `TripleJump`, `SuzukiFractal`, `Yoshida6`,
  `Yoshida8` and the `SplittingCoefficients*` tableaus stay in this package. GeometricIntegrators
  re-exports GeometricIntegratorsBase whole, so its breaking changes reach the users of this package.
  The export of `AbstractTableauSplitting`, a name without a definition, goes away.
* **A `Splitting` that is built from a splitting method and a problem merges adjacent stages of one
  piece.** So does a `Composition` whose methods are all the `ExactSolution`. `Splitting(f, c)` keeps
  its stages as they are. With two pieces, `Strang` solves three flows per step instead of four,
  `TripleJump` seven instead of twelve and `Yoshida8` 31 instead of 60. The result changes by
  round-off where each piece is autonomous and its solution is exact. Where a piece depends on time,
  or where the solutions of a problem are approximations, the merged splitting is another map and
  gives other results, which can be more or less accurate.
* **`coefficients(splitting, r, T)` replaces `coefficients(splitting, T)` for the higher-order
  splittings, and extends `GeometricBase.coefficients`.** It returns the stages `(f, c)` for `r`
  pieces, with no zero weight. The `SplittingCoefficients*` object of a method is
  `tableau(splitting, T)`. A splitting method outside this package that defined
  `GeometricIntegrators.Integrators.coefficients(::M, ::Type)`, which was not public, defines
  `GeometricBase.coefficients(::M, r::Int, ::Type)` instead.
* **The weights of a splitting have the number type of the problem.** They were `Float64` for every
  problem, so a `BigFloat` problem had weights with the accuracy of `Float64`, and a `Float32` problem
  was integrated with `Float64` weights. In `BigFloat`, the weights of `Yoshida6` and `Yoshida8` have
  the 26 and 20 decimals of their publication.
* **One piece gives the symmetric compositions one stage per weight.** `TripleJump`, `SuzukiFractal`,
  `Yoshida6` and `Yoshida8` then have 3, 5, 7 and 15 stages, and no longer two halves for each weight.
  A composition such as `Composition(ImplicitMidpoint(), TripleJump())` takes them as its steps on an
  `ODEProblem`, and has order 4.
* **Invalid stages raise an `ArgumentError`.** `Splitting` refuses invalid indices and weights, and
  `StrangA` and `StrangB` refuse a problem with a number of pieces other than two, where they raised
  an `AssertionError`.
* **`method` of the integrator of a composition is the `Composition`**, and no longer its splitting
  method. `SplittingCache` has other type parameters and no field `t`.
* **`issymmetric` is `true` for the eight higher-order splittings**, where it was `missing`.

### Changed

* **Replace the README exponential-growth snippet with a tutorial and theme-adaptive animations.**
  `README.md` now opens with a self-contained eccentric Kepler `HODEProblem` comparing `Gauss(2)`
  against `RK4()`, follows with a tokamak guiding-centre `GuidingCenter4d` degenerate Lagrangian
  example comparing `VPRKpSymmetric(Gauss(2))` against `RK4()`, embeds dark/light animated WebP
  visualisations served from `GeometricFigures.jl`, adds an integrator routing table, and ships the
  reproducible generator script at `scripts/readme_animations.jl`.

## [0.22.1] — 2026-12-28

### New Features

* **Add `AverageVectorField` and `AVF4` integrators.** `AverageVectorField` (second order) and
  `AVF4` (third order with `evalpoint = :initial` and fourth order with `evalpoint = :midpoint`,
  following Quispel & McLaren 2008) integrate unconstrained `ODEProblem`, `PODEProblem`,
  `HODEProblem`, and `PoissonODEProblem` (with `hasvectorfield(prob) == true`, refusing
  `!hasvectorfield` problems upfront and `MetriplecticODEProblem`), as well as `SubstepProblem`
  via `Composition` (direct `integrate` on a `SubstepProblem` fails upstream in
  `GeometricSolutions`, K79), in `Float32`, `Float64`, and `BigFloat`. Both preserve energy on
  Hamiltonian and constant-bracket Poisson systems; `AverageVectorField` wires an analytic step
  Jacobian via `initsolver` when `jacobian` is supplied on `PoissonODEProblem`, and 2-argument
  `isenergypreserving(::AVFMethod, ::PoissonODEProblem)` returns `isconstantbracket(prob)`.
* **Add concrete discrete-gradient rules (`GonzalezGradient`, `MeanValueGradient`, `AVFGradient`,
  `ItohAbeGradient`) and `DiscreteGradientCache`.** All rules subtype
  `GeometricIntegratorsBase.AbstractDiscreteGradient` and extend `discrete_gradient!` with a
  uniform 6-argument signature (plus 5-argument `∇H!`-only for `MeanValueGradient` and 5-argument
  `H`-only `ForwardDiff` fallback for all rules), supporting `Float32`, `Float64`, `BigFloat`,
  `ForwardDiff.Dual` composability including at coincident points `z₁ = z₀`,
  overflow/underflow-safe Gonzalez scaling, and zero-allocation cached evaluation.
* **Add `DGMethod` and `DiscreteGradientMethod` for canonical Hamiltonian, non-canonical Poisson,
  and metriplectic ODEs.** `DiscreteGradientMethod(dg)` (defaulting to `GonzalezGradient()`)
  integrates `HODEProblem`, `PoissonODEProblem`, and both coupled and purely dissipative
  `MetriplecticODEProblem` systems with any `AbstractDiscreteGradient` rule (`GonzalezGradient`,
  `MeanValueGradient` / `AVFGradient`, `ItohAbeGradient`, or custom rules) in `Float32`,
  `Float64`, and `BigFloat`. It conserves autonomous and frozen-midpoint Hamiltonians on canonical
  and state-dependent Poisson systems (up to quadrature error for `MeanValueGradient` unless the
  quadrature integrates the segment gradient exactly) and produces discrete entropy monotonically
  on metriplectic systems, with per-step `H0`/`S0` reuse, gradient-free and `!hasinitialguess`
  support, zero-allocation warm `residual!` evaluation, and analytic step Jacobians via
  `initsolver` for `GonzalezGradient` and `MeanValueGradient` with automatic `ForwardDiff`
  fallback.
* **Extend `ispoissonmethod`, `ismetriplecticmethod`, and 2-argument `isenergypreserving` on
  `DGMethod` and `AVFMethod`.** `ispoissonmethod` returns `true` for both families,
  `ismetriplecticmethod` returns `true` for `DGMethod` and `false` for `AVFMethod`, and
  `isenergypreserving(::DGMethod, prob::MetriplecticODEProblem)` returns
  `hashamiltonian(prob) ? missing : false`.

### Compatibility

* **Raise `[compat]` bounds to `GeometricEquations = "0.21.11"` and
  `GeometricIntegratorsBase = "0.8.7"`.** This provides `PoissonODEProblem`,
  `MetriplecticODEProblem`, `isconstantbracket`, `isconstantmetric`, `AbstractDiscreteGradient`,
  `discrete_gradient!`, `ispoissonmethod`, `ismetriplecticmethod`, and `!hasinitialguess`
  extrapolation support. Test and docs environments also allow `GeometricProblems` `0.11`.

### Fixes

* **Remove undefined `Solution` from `Integrators` exports.** `using GeometricIntegrators` no
  longer exports an undefined `Solution` binding that threw an `UndefVarError` on access.
* **Type `MethodList.header` and `MethodList.data` concretely.** `MethodList` stores
  `header::Vector{String}` and `data::Matrix{Union{String, Missing}}` instead of `Any`, and
  constructs cleanly for empty method tuples.
* **Name `VPRKpInternal` in `projection_parameter` error messages.** Errors raised for non-finite
  or mismatched `R(∞)` now list `VPRKpInternal` among the methods accepting the `R∞` keyword.
* **Correct VPRK, PGLRK, splitting and audit documentation.** Fix the sum index and null-vector
  factor in the `VPRK` docstring, the signs and step-size factor `h` in the Lobatto discrete
  action of the VPRK manual, the degenerate-Lagrangian caveat on `VPRKLobattoIIICIIIC̄` and
  `VPRKLobattoIIIC̄IIIC`, the standalone `LobattoIIIG(3)` listing in `docs/src/audit.md`, the test
  path in the `PGLRK` docstring, and the listed order of `McLachlan4` (order 4) on the splitting
  and tutorial pages.

### Documentation

* **Equation, problem and solution references link to the upstream manuals via `@extref`.** The
  `Equations`, `Problems` and `Solutions` pages replace local `@docs` and `@autodocs` blocks
  for `GeometricEquations` and `GeometricSolutions` with prose and `@extref` links to their
  published manuals, leaving the pre-existing `Solution Steps` `@autodocs` block on `Solutions`
  untouched. Manual pages and integrator docstrings convert plain `@ref` links for
  `GeometricEquations` types to `@extref`.
* **`docs/make.jl` stops rendering `GeometricEquations` and `GeometricSolutions` as local
  `modules`.** It adds `GeometricSolutions` to `InterLinks` and registers `ExternalFallbacks` for
  the `GeometricEquations` types (`EquationProblem`, `IODE`, `ODEProblem`, `PODEProblem`,
  `HODEProblem`, `IODEProblem`, `LODEProblem`) referenced via plain `@ref` in
  `GeometricIntegratorsBase` docstrings rendered on the `Base` page, so cross-references resolve
  without duplicating upstream documentation. No API, signature or runtime behaviour changes.


## [0.22.0] — 2026-12-25

### Breaking Changes

* **Breaking for a minor release: `VPRKpSecondary` is deprecated and throws an `ArgumentError` at
  construction.** On 0.21.2, `VPRKpSecondary(VPRKGauss(1))` and `VPRKpSecondary(Gauss(1))` returned
  a `ProjectedMethod`, and `integrate` threw a `MethodError` of `initial_guess!` in the first step
  (known issue K5). Now every call throws before it reads its arguments, and the message names the
  replacement, `GeometricIntegrators.SPARK.VSPARKsecondary`: build it by a tableau such as
  `GeometricIntegrators.SPARK.TableauVSPARKLobattoIIIAB(2)`, with 2 the number of stages, and
  apply it to an `LDAEProblem` whose `f` is −∇H. The replacement rejects an `LODEProblem`. The
  name `VPRKpSecondary` stays exported and documented. The unexported struct `SecondaryProjection`
  and its constructor are removed. K5 no longer names `VPRKpSecondary`.
* **`VPRKpInternal` and `VPRKpLegendre` are types, and no longer functions that throw an
  `ArgumentError` on every call.** They need at least one argument: `VPRKpInternal()` and
  `VPRKpLegendre()` throw a `MethodError`. Both methods integrate again; see Fixes.
* **A run that passes a solver option to a projected method can give another result**, because the
  solver of the projection keeps the defaults that the caller does not set; see Fixes.

### Compatibility

* GeometricSolutions compat widens from `"0.7.4"` to `"0.7.4, 0.8"`. The one breaking change of
  GeometricSolutions 0.8 is that `TimeSeries` loses the type parameter `N`, its number of steps.
  This package names no parameter of `TimeSeries`, so its own code, signatures and results do not
  change. GeometricIntegrators re-exports `TimeSeries`, however, so the change reaches its users when
  they resolve GeometricSolutions 0.8. A method on `TimeSeries{T, N}` still matches there, without an
  error, but `N` is the type of the stored times. Read the number of steps with `ntime` instead.

### Fixes

* **`VPRKpInternal` integrates again**, for an `IODEProblem` and an `LODEProblem`. Every call threw
  an `ArgumentError` (known issue K5). It is a method of its own, not a projection of a `VPRK`
  step: one nonlinear system per step holds the stage velocities and one multiplier λ, which
  perturbs every stage and the end of the step such that p = ϑ(q) holds there.
  `VPRKpInternal(method::VPRKMethod; R∞)` builds it, and any other positional arguments go through
  `VPRK`; a call with no argument is a `MethodError`. The projection parameter `R∞` defaults to
  R(∞) of the tableau. A tableau with R(∞) = 0, such as that of `VPRKRadauIIA(2)`, gives a singular
  step and no `Success` unless the keyword gives another value. On the Lotka–Volterra 2d problem of
  `test/projections/projections_vprk_tests.jl`, the method gives the trajectories of release
  v0.11.4 to within 32 eps at every step, and those of `TableauVSPARKInternalProjection` on the
  `IDAEProblem` to within 64 eps, for Gauss tableaus with one to four stages and for the two-stage
  Lobatto IIIA–IIIB, Lobatto IIIB–IIIA and Radau IIB tableaus. `VPRKpInternal(VPRKGauss(s))` has
  the order 2s, tested for s = 1 and 2. The method is meant for a ϑ that does not depend on the
  velocity. The unexported struct `InternalStageProjection`, which had no implementation, and its
  constructor are removed. K5 and K42 are closed.

* **`VPRKpLegendre` integrates again**, for an `IODEProblem` and an `LODEProblem`. Every call threw
  an `ArgumentError` (known issue K5). It is a method of its own, not a projection of a `VPRK`
  step: one nonlinear system per step holds the stages, the first s−1 moments of the constraint
  p = ϑ(q) and the constraint at the end of the step. `VPRKpLegendre(method::VPRKMethod)` builds
  it, and any other arguments go through `VPRK`; a call with no argument is a `MethodError`. On
  the Lotka–Volterra 2d problem of `test/projections/projections_vprk_tests.jl`, it gives the
  trajectories of release v0.11.4 to within 32 eps at every step, for Gauss tableaus with one to
  three stages and for the two-stage Lobatto IIIA–IIIB, Lobatto IIIB–IIIA, Radau IIA and Radau IIB
  tableaus, and `VPRKpLegendre(VPRKGauss(s))` has the order 2s, tested for s = 1 and 2. The method
  is meant for a ϑ that does not depend on the velocity. The unexported struct
  `LegendreProjection`, which had no implementation, is removed. K5 and K42 no longer name
  `VPRKpLegendre`.

* **The `hasnullvector` and `components!` methods of `SPARK` extend the generic functions of
  GeometricIntegratorsBase.** `SPARK` did not import the two names, so its methods made two
  functions of its own, and `GeometricIntegratorsBase.hasnullvector(int)` had no method for
  the integrator of a SPARK method. `SPARK` imports both names, as `Integrators` does. The
  integrated solution does not change.

* **A projected method keeps the solver defaults that the caller does not set.** One solver option
  passed to `integrate` or `GeometricIntegrator` with a projection, such as `max_iterations = 50`,
  replaced all of `default_options` for the solver of the projection. That solver then ran with
  `f_reltol = √eps` in place of 0, with `min_iterations = 0` in place of 1, and with `f_abstol = 0`
  where the caller gave none, so it could stop early. The options are now merged into the defaults,
  as GeometricIntegratorsBase does for a `GeometricIntegrator`. A run that passes a solver option to
  a projected method can therefore change: on the Lotka–Volterra 2d problem with a time step of 0.5,
  `max_iterations = 100`, the default, moved the solution by up to 4e-9, relative to its norm, and
  it no longer moves it. A run without solver options keeps the same options for the projection
  solver. To get the old relative tolerance, pass `f_reltol = sqrt(eps(T))`, with `T` the element
  type of the problem. As before, the options reach the solver of the projection only. The midpoint
  and the symmetric projection solve the stages of the projected method in that solver too; the
  other projections solve them first, with the default options.

* **The sub-integrator of a projected method computes its own default solver options.**
  `ProjectionIntegrator` previously built the sub-integrator with `default_options` evaluated on the
  un-initialised parent method. For parent methods that fall back to `solversize == 0` before
  `initmethod` (such as `RadauIIA(2)`), that gave `f_abstol = 8 * eps(T)` and overrode
  `GeometricIntegrator`'s own `max(8, solversize) * eps(T)` on larger systems (such as `10 * eps()`
  for `PostProjection(RadauIIA(2))` on a 5-dof `DAEProblem`), whereas parents whose un-initialised
  type already defines `solversize` (such as `IRK` and `VPRK` methods) kept their computed size.
  The unconditional call also evaluated `eps(datatype(problem))` even when the parent solver was not
  a `GeometricSolvers.NonlinearMethod`, throwing a `MethodError` on exact element types such as
  `Rational{BigInt}` (for example with `PostProjection(RK4())`). `ProjectionIntegrator` now lets
  `GeometricIntegrator` compute the sub-integrator's defaults after initialising the parent method
  and only when the parent solver is a `NonlinearMethod`.

### Documentation

* **The VPRK manual page states what each projection computes.** `docs/src/integrators/vprk.md` has
  a section for the variational and the Legendre projection and a text for the internal-stage
  projection. The sections of `VPRK` and of each projection, and the section of `DVRK` in
  `docs/src/integrators/dvi.md`, end with a paragraph "As implemented". It gives the equations of
  one step, the unknowns and the size of the nonlinear system, the residual, the update, the
  initial guess, what the tableau must provide, the order where a test measures it, and whether
  the method is symplectic.
* **Corrections on the VPRK manual page.** The mixed term of the symplecticity conditions and of
  the modified two-form of the symmetric and the symplectic projection has the sign +. The page
  no longer says that the midpoint projection is symplectic, also not for `SRK3` (known issue K4),
  and it says that `VPRKpSymplectic` is the same map as `VPRKpStandard`, not the scheme of the
  literature. Indices and symbols in the equations of the stages, of the discrete action and of
  the midpoint projection are corrected.
* **The manual and the docstrings of `VPRKLobattoIII`, `VPRKLobattoIIIA` and `VPRKLobattoIIIB` say
  that these methods need a regular Lagrangian.** For any degenerate Lagrangian (where `∂ϑ/∂v` is
  singular, including velocity-independent `ϑ`), the first row or the last column of zeros in
  their tableau makes the stage system singular, and the run ends with `retcode`
  `InternalLinearSolveFailed` in the first step. `VPRKLobattoIIIAIIIB` and `VPRKLobattoIIIBIIIA`
  carry a null vector and do not have this singularity.
* The method tables of the page have a row for `VPRKpLegendre` (known issue K66 is closed), its
  figures have an alternative text (known issue K22 is closed), and the tutorial says that
  `VPRKpVariational` projects on P.
* `scripts/package_projection_symplecticity.jl` measures the symplecticity defect of one step of
  the projected VPRK methods on the massless charged particle. Its numbers for `VPRKpInternal` and
  `VPRKpLegendre`, which are not symplectic, are in the new known issue K71. The new known issues
  K72 to K75 record docstrings, a section of the SPARK page and an equation of the VPRK page that
  differ from the code or from the equations that follow from them. The new known issue K76
  records the velocity that the symmetric and the midpoint projection pass to ϑ.
* **The docs build passes with GeometricIntegratorsBase 0.8.5.** The page "Base" named the state
  variables and the states as `GeometricIntegratorsBase.AbstractVariable` and so on, but
  GeometricBase defines them. GeometricIntegratorsBase 0.8.5 no longer imports `AbstractVariable`
  and `AbstractScalarVariable`, so `makedocs` stopped on two undefined bindings. The page names
  them, and the other five, by their owner GeometricBase.

### Tests

* `test/quality/explicit_imports.jl` enables `all_explicit_imports_are_public` and
  `all_qualified_accesses_are_public` in `test_explicit_imports(GeometricIntegrators; ...)` with
  explicit `ignore` lists naming the owner of each non-public symbol.
* Allocation checks in `test/integrators/rk/runge_kutta_methods_tests.jl` and
  `test/projections/allocation_tests.jl` read through `min_allocated` in
  `test/helpers/allocations.jl` (minimum of 5 warm readings after one warm-up call) with
  positive controls so a stray runtime allocation in one reading does not fail the test. In
  `test/projections/allocation_tests.jl`, `run_steps!` restores the solution step and resets
  the projection caches before each reading so all readings integrate from the same initial
  condition with zero reset allocations, and a unit testset covers `min_allocated`. No change
  to `src/`.


## [0.21.2] — 2026-12-20

### Fixes

* **A step of a SPARK method on an `IDAEProblem`, an `HDAEProblem` or an `LDAEProblem` writes
  its internal stages into the internal variables of the solution step** (relates to #319).
  The `copy_internal_variables!` method of `SPARK` took only a solution step of a `PDAE`, so on
  the other problem types the step loop of GeometricIntegratorsBase called its no-op, and `Qi`,
  `Pi`, `Vi`, `Φi`, `Qp`, `Pp`, `Λp` and `Φp` stayed zero. The method takes the solution step
  of every problem type that a SPARK method accepts. The integrated solution does not change.
* **A second `integrate` on one integrator through `VariationalProjectionOnP` or
  `VariationalProjectionOnQ` gives the solution of the first** (K60). Each step of these
  projections starts with the projection of the step before, which the cache of the projection
  holds, and nothing reset it, so a second run started with the last projection step of the
  first and ended wrong with `Success`. On the Lotka–Volterra 2d IODE of
  `test/projections/projections_vprk_tests.jl`, the second run differed from the first by up to
  0.12 relative in `q` through `VariationalProjectionOnQ(VPRKGauss(2))`, and by 7.6e-8 through
  `VariationalProjectionOnP(VPRKGauss(2))`.
  `ProjectionCache` and `ProjectionIntegrator` have a method of `reset!` with one argument,
  which GeometricIntegratorsBase 0.8.3 calls once at the start of every run from the first step:
  it sets the projection that a step hands to the next to zero, and resets the caches of the
  sub-integrator. A run that continues a solution from a later step keeps the projection of the
  step before it. The bound on GeometricIntegratorsBase is `"0.8.3"`.
* **`integrate(ensemble, method)` runs an `EnsembleProblem` through every projection method**,
  `SymmetricProjection`, `MidpointProjection`, `PostProjection`, `SymplecticProjection`,
  `VariationalProjectionOnP` and `VariationalProjectionOnQ`, such as
  `SymmetricProjection(VPRKGauss(2))`, and gives each member the solution of its own run: the
  run of each member resets the caches that the members share. An ensemble through a
  `Composition` method still throws a `MethodError` (K61). The ensemble of
  GeometricIntegratorsBase 0.8.0 and 0.8.1 built each member's integrator with the
  five-argument `GeometricIntegrator` constructor, which drops the sub-integrator of a
  `ProjectionIntegrator`, and called GeometricIntegratorsBase's `caches`, of
  which `caches(::ProjectionIntegrator)` was no method; the ensemble of 0.8.2 calls the hook
  `memberintegrator`, which had no method for `ProjectionIntegrator`. Either way the ensemble of
  every projection method threw a `MethodError`. `ProjectionIntegrator` now has a method of the
  hook `memberintegrator(int, member)`: each member's integrator carries the member's problem,
  the projection's method, caches, solver and initial guess, and the member's view of the
  sub-integrator. `caches` is imported from GeometricIntegratorsBase. GeometricIntegratorsBase
  0.8.2 adds the hook, and 0.8.3, the bound of the entry above, the reset at the start of a
  run.

### Tests

* `test/spark/spark_integrators_tests.jl` steps `SPARKGLRK(1)` and
  `TableauVSPARKGLRKpSymmetric(1)` once on an `IDAEProblem`, `HSPARK(SPARKGLRK(1))` on an
  `HDAEProblem` and `VSPARK(SPARKGLRKLobattoIIIAIIIB(1))` on an `LDAEProblem`, and compares each
  internal variable with its cache field. The testset fails before the fix.
* `test/integrators/ensemble_integrators_tests.jl` integrates a two-member DAE ensemble of the
  harmonic oscillator through `SymmetricProjection(Gauss(2))`, in `Float64` and in `Float32`,
  and through `MidpointProjection(Gauss(2))` and `PostProjection(Gauss(2))`, in `Float64`, and a
  two-member IODE ensemble through `SymmetricProjection(VPRKGauss(2))`,
  `PostProjection(VPRKGauss(2))` and `SymplecticProjection(VPRKGauss(2))`, in `Float64`, and
  compares each member with its own run. For each of these methods it checks that a member's
  integrator carries the member's problem at both levels and shares the method, caches, solver
  and initial guess of the ensemble's integrator, and it checks that this package's `caches` is
  GeometricIntegratorsBase's. These testsets fail before the fix. It also integrates a
  two-member ensemble of the Lotka–Volterra 2d IODE, whose members differ in the initial
  condition and in a parameter, through `VariationalProjectionOnP(VPRKGauss(2))` and
  `VariationalProjectionOnQ(VPRKGauss(2))`, and compares each member with its own run in `q`
  and `p`; that testset fails before the reset of the projection.
* `test/projections/projections_tests.jl` integrates the Lotka–Volterra 2d IODE twice on one
  integrator through `VariationalProjectionOnP(VPRKGauss(2))` and
  `VariationalProjectionOnQ(VPRKGauss(2))` in `Float64`, and through
  `VariationalProjectionOnQ(VPRKGauss(2))` in `Float32`, and compares the two solutions in `q`
  and `p`, and it compares a run over the steps `1:5` and `6:ntime` with one run over all steps
  on the same integrator. The testset fails before the reset of the projection.


## [0.21.1] — 2026-12-13

### Changes

* `ProjectionIntegrator` and `CompositionIntegrator` subtype GeometricIntegratorsBase's
  `AbstractGeometricIntegrator`, and take `init(solution, integrator)` and `init(integrator)`
  from there. This package no longer defines `init` methods of its own on these types. The
  results of `integrate`, `init`, `step!` and `solve!` do not change.

### Fixes

* **An FLRK step ends after a failed position solve, and reports a singular adjoint matrix.** A
  step whose position solve returned `NONFINITE` or `SINGULAR` went on to the adjoint solve, at
  stages that could hold a `NaN`. Where the matrix `I + h (a ⊗ Jᵀ)` of the adjoint solve is
  singular, for example for a constant `J` with an eigenvalue `-1/(h μ)` for an eigenvalue `μ`
  of `a`, `lu!` threw a `SingularException` out of `integrate`. The step now returns the status
  of a failed position solve before the adjoint solve, and returns the code `SINGULAR` for a
  singular adjoint matrix, so the run ends with `InternalLinearSolveFailed` and a warning. Under
  `MidpointProjection` and `SymmetricProjection`, whose update of the FLRK step has no status to
  return, a singular adjoint matrix still throws a `SingularException` out of `integrate`.
* **A step of a SPARK method on a `PDAEProblem` writes its internal stages into the internal
  variables of the solution step.** `SPARK` defined `copy_internal_variables!` without importing
  it from GeometricIntegratorsBase, so its method was a function of its own, and the step loop
  of GeometricIntegratorsBase called its own no-op: the internal variables `Qi`, `Pi`, `Vi`,
  `Φi`, `Qp`, `Pp`, `Λp` and `Φp` stayed zero. The copy of `Λp` also checked for the key `Vp`,
  which the internal variables of a SPARK method do not have, so `Λp` was not copied even when
  the method ran. The integrated solution does not change.

### Compatibility

* GeometricIntegratorsBase 0.8.1 or later, the first release with `AbstractGeometricIntegrator`.

### Tests

* `test/spark/spark_integrators_tests.jl` steps HPARK and HSPARK once on a `PDAEProblem` and
  compares each internal variable with its cache field, `Λp` in a testset of its own. Both
  testsets fail before the fix.


## [0.21.0] — 2026-12-12

### Breaking Changes

* **Breaking: the implicit Runge-Kutta, partitioned Runge-Kutta, FLRK, VPRK, VPRKpTableau,
  position-momentum, Galerkin, degenerate variational, Hamilton-Pontryagin and SPARK methods
  solve with GeometricSolvers through GeometricIntegratorsBase 0.8.** Their step calls
  `solve_step!(int, sol, params)` and returns its `GeometricSolvers.SolverStatus`, and the
  loop of GeometricIntegratorsBase writes `retcode`, warns at a failed step and ends the run
  at a `SINGULAR` or `NONFINITE` step; the step no longer warns itself. Under an LU
  factorisation a singular stage system gives the status `SINGULAR` or `NONFINITE` in place of
  a `SingularException`. Every `default_solver` of this package returns a
  `GeometricSolvers.Newton`: `Newton()`, whose linear solver is `LUFactorization()`, and for
  `VSPARK` `Newton(; linsolve = SVDFactorization())`, because its stage Jacobian can be
  rank-deficient (K45). The SimpleSolvers options `verbosity`, `warn_iterations`,
  `linear_solver_method` and the others of GeometricIntegratorsBase's list raise its
  `ArgumentError`, which names the replacement, and so does a SimpleSolvers solver passed as
  `solver`. This package does not re-export GeometricSolvers: write
  `GeometricSolvers.Newton(…)` or `using GeometricSolvers`.
* **Breaking: DIRK, `DiscreteEulerLagrange`, the standard, midpoint and symmetric projections
  and the composition solve with GeometricSolvers too, and a step with several solves returns
  one merged status.** DIRK holds one solver for all its stages and solves stage `i` with the
  parameters `(sol, params, withoutsolver(int), i)`; `SingleStageSolvers` goes. The Jacobian of
  a stage treats the earlier stages as constants, so a linear problem converges in one
  iteration per stage. `DiscreteEulerLagrange` solves with `(sol, history, params,
  withoutsolver(int))`. `ProjectionIntegrator` has methods of `withoutsolver`, which drops its
  solver and that of its sub-integrator, and of `solve_step!`, which returns the status of the
  projection's solve; its solver is a `GeometricSolvers.NonlinearSolver`. The step of DIRK
  over its stages, of the standard projection over its parent's step and its projection, and
  of the composition over its sub-steps returns the merged status of its solves: the summed
  iterations, residual evaluations, Jacobian–vector products and step-rule failures, the larger
  residual norm, and the code of the first failure, unless a later solve ends the step with
  `NONFINITE` or `SINGULAR`, which also ends the step at once. The loop of
  GeometricIntegratorsBase so counts the solves of a composition in `stats`, and ends its run
  at a sub-step that returns `NONFINITE` or `SINGULAR`.
  Known issue K8 (the state-building solves of DIRK and the projections) is closed.
* **Removed: the linear solver default of SimpleSolvers.** `linear_solver_defaults`, which
  gave `Newton` and `DogLeg` SimpleSolvers' `LU()`, and the two `initsolver` overrides that
  applied it go; GeometricSolvers' `Newton()` defaults to `LUFactorization()`.
* **Breaking: PGLRK finds λ with GeometricSolvers' `ITP` in place of SimpleSolvers'
  `bisection`, and its step returns the merged status of all its stage solves.** The root that
  `ITP` returns in `[-λmax, +λmax]` is accepted, also at `±λmax`, which the bisection's test
  `abs(λ) ≥ λmax` rejected. Where the energy residual does not change sign across the bracket,
  `ITP` returns `NOBRACKET` and the step falls back to the plain Gauss step at `λ = 0`, counted
  in `nfallback`, as before. A residual that is `NaN` or `Inf` at a trial `λ`, `λ = 0` and a
  non-finite reference energy included, now fails the step with the status `NONFINITE`, so that
  the run ends with `retcode` `Unstable`; it is no fall-back. `PGLRK` refuses with an
  `AssertionError` a `λmax` whose double is not finite in its element type, such as `Inf` or
  `floatmax()`, and a `λmax` that is not positive in that type, such as `1e-50` for `Float32`,
  which it accepted before and rounded to zero; known issue K40 is closed. The status of a
  step sums the iterations, residual evaluations, Jacobian–vector products and step-rule
  failures of every stage solve of the step, the one at `λ = 0`, one per trial `λ` of `ITP`,
  and the final one at the accepted `λ`, so `stats` counts them all; its code is that of the
  final solve, unless an earlier solve ended with `NONFINITE` or `SINGULAR`.
* **Removed: the dependency on SimpleSolvers.** No file of the package or of its tests loads it.
  Known issues K11 (the test suite's override of the `check_solver_status` hook, which
  GeometricIntegratorsBase 0.8 does not have) and K43 (PGLRK fails on GeometricIntegratorsBase
  0.8) are closed.
* **Bounds:** GeometricSolvers 0.1.5 and ForwardDiff 1.4 are dependencies, and
  GeometricIntegratorsBase is `"0.8"`, from the registry. The floor is Julia 1.13. The
  documentation no longer uses Weave: `docs/make.jl` writes the Methods page itself, and `docs`
  is a project of the workspace again.
* **Breaking for a minor release: a method that holds a tableau keeps the element type of that
  tableau, and `integrate` throws an `ArgumentError` when the problem has another time type**
  (#297). A named method (`Gauss(2)`, `RK4()`, `VPRKGauss(2)`, `VPRKLobattoIIIAIIIĀ(3)`,
  `VPSRK3()`, ...) builds its tableau in the time type of the problem at `initmethod`. `ERK`,
  `IRK`, `DIRK`, `EPRK`, `IPRK`, `FLRK`, `VPRK` and `DVRK` built from a tableau, and `PGLRK`
  built from its coefficients, keep their element type, and nothing converts a tableau; a
  mismatch throws "the tableau of <name> has the element type S and the problem has the time
  type T; build the method from a tableau of element type T, or from a named method and the
  type T". On a `Float32` problem, `ERK(TableauRK4())` and
  `PRK(RK4())` ran before with their `Float64` coefficients and returned a `Float32` solution;
  they now throw the `ArgumentError`. `IRK(Gauss(2))`, `DIRK(TableauCrankNicolson())` and
  `PRK(Gauss(2))` threw a `MethodError` from `extrapolate!` and now throw the `ArgumentError`,
  and so does `PGLRK(3)`; `PGLRK(3, Float32)` runs. The other way round, `PGLRK(3, Float32)`
  ran on a `Float64` problem and now throws the `ArgumentError`.
  Pass the type, as in `IRK(Gauss(2), Float32)`, or use the named method. A `VPRK` that holds
  a null vector of another element type than the problem's time type throws an `ArgumentError`
  too. `FLRK`, `DVRK` and `VPRK` of a Runge-Kutta method accepted further arguments, a type
  among them, and ignored them, so `VPRK(LobattoIIIA(2), LobattoIIIB(2))` built a Lobatto IIIA
  method in both parts; the second method is now a `MethodError`, and the manual builds the
  pair from the two tableaus. The type argument builds the tableau in that type:
  `FLRK(method::RKMethod, T = Float64)`,
  `DVRK(method::RKMethod, T = Float64; check_conditions = true)` and
  `VPRK(method::Union{RKMethod, PRKMethod, VPRKMethod}, T = Float64)`. Every named `VPRK` method
  builds its tableau and null vector in `T`. `PRK(tableau::Tableau, T)` accepted a type and
  ignored it; it takes none now, so `PRK(TableauGauss(2), Float32)` is a `MethodError`, as
  `ERK(TableauRK4(), Float32)` already was. Results for `Float64` problems are unchanged. The
  Runge-Kutta and `VPRK` manual pages state the rule.

* **Breaking in the sense of #297: a SPARK method keeps the element type of its tableau, and every
  SPARK factory that takes a number of stages takes the element type of its coefficients as its last
  argument.** The rule of the entry above holds for `SPARKMethod`, `VSPARK`, `HSPARK`, `VPARK`,
  `HPARK`, `VSPARKprimary`, `HSPARKprimary`, `VSPARKsecondary`, `HSPARKsecondary` and `SLRK`. A
  problem of another time type throws an `ArgumentError` from `initmethod`: "the tableau of <Method>
  has the element type S and the problem has the time type T; build the method from a tableau of
  element type T, or from a factory and the type T". A null vector of another element type throws
  its own `ArgumentError`. Nothing converts. A `Float32` problem with a method from a default
  (`Float64`) factory threw a `MethodError` from `extrapolate!` before and throws the
  `ArgumentError` now; the reverse, a `Float32` method on a `Float64` problem, throws it too. All 79
  factories that take a number of stages (`SPARKGLRK`, `SPARKLobABC`, `SPARKLobABD`,
  `SPARKLobattoIII…`, `SPARKGLRKLobattoIII…`, `SPARKGLVPRK`, `TableauGausspSymplectic`,
  `TableauVSPARK…`, `TableauHSPARK…`, `TableauHPARK…`, `SLRKLobattoIII…`) take the type as the last
  positional argument, default `Float64`, as in `SPARKGLRK(2, Float32)`; the σ factories take
  `(s, σ, T)` and `(s, T)`. The builders that take tableaus, `SPARKLobatto(A, B)`,
  `SPARKVPRK(name, q, p)` and the `TableauVSPARK…Projection` builders, take no type: their element
  type is that of their input tableaus. `gauss_ω_matrix(s, T)` and `lobatto_ω_matrix(s, T)` compute
  in `T`, and literals such as `0.5 * ones(T, s, 1)` that promoted to `Float64` stay in `T`. Results
  for `Float64` problems are unchanged: the coefficients of the factories, built in 82 argument
  sets, are bit-identical to those of `main`.

  Two defects of the factories go with it. `TableauVSPARKLob*(s, T)` (`ABCCD`, `ABCCE`, `ABDE`,
  `ABED`, `ABD`, `ABE`, `DE`, `ED`) accepted `T` and then threw a constructor `MethodError` for
  every `T` other than `Float64`; they build in `T`. `SPARKLobatto(A, B)` without the `name`
  keyword threw `UndefVarError: s not defined`; its default name is `Lobatto(<stages>)`.

  Measured on `LotkaVolterra2d`, Δt = 0.01, 10 steps. On `main`, a method of every family from a
  factory threw a `MethodError` from `extrapolate!` on a `Float32` problem; on a `Float64`
  problem all ran, except `HSPARKsecondary`, which is singular on its hdae problem in every type
  (already documented). A tableau built by hand in `Float32`, such as an `HPARK` tableau, ran on a
  `Float32` problem and also on a `Float64` problem; the second now throws the `ArgumentError`.
  On the branch, a method built in `Float32` runs on a `Float32` problem for
  every family except `HSPARKsecondary` (still singular), and its solution stays within
  6.9 `eps(Float32)` of the `Float64` run (largest |q32 − q64| per family, in `eps(Float32)`:
  SPARK 1.7, VSPARK 2.3, VPARK 3.7, VSPARKprimary 3.0 (LobABD 3.6), VSPARKsecondary 4.5,
  HPARK 6.9, HSPARK 2.9, HSPARKprimary 3.9, SLRK 2.4). The `Float32` builds of all factories
  agree with the `Float64` builds within 3.3 `eps(Float32)`, relative to the largest entry of
  each array or to one. The SPARK manual page states the rule.

* **Breaking for a minor release: `VPRKpTableau(s, Float32)` on a `Float64` problem throws an
  `ArgumentError`** (#301). It ran before and returned a `Float64` solution; it now throws the
  `ArgumentError`, "the tableau of VPRKpTableau has the element type Float32 and the problem has
  the time type Float64; ...", as `PGLRK(3, Float32)` does (see the entry above). Pass `Float64`
  coefficients, as in `VPRKpTableau(s)`. `Float64` coefficients on a `Float32` problem are an
  `ArgumentError` too, which is a fix and is listed under Fixes.

* **Breaking for a minor release: `VariationalProjection` is a function, no longer a type, and
  `VariationalProjection()` is a `MethodError`** (#303). On 0.20.0, `VariationalProjection` was the
  struct `VariationalProjection <: ProjectionMethod` without fields: `VariationalProjection()` built
  it, and `VariationalProjection(method)` built a `ProjectedMethod` of it, which `integrate` could
  not run (see the entry under Fixes). Now `VariationalProjection(method::GeometricMethod)` returns
  `VariationalProjectionOnP(method)`, and the struct is gone, so code that dispatches on
  `VariationalProjection` or names it in a type breaks. The name stays exported. Use
  `VariationalProjectionOnP(method)`, or `VPRKpVariational` or `VPRKpVariationalP` for a `VPRK`
  method.

* **Breaking for a minor release: `VPRKpInternal` and `VPRKpLegendre` throw an `ArgumentError`
  at construction.** On 0.20.0 both returned a `ProjectedMethod`, and `integrate` threw a
  `MethodError` of `initial_guess!` in the first step (known issue K5); a call with no argument
  threw a `MethodError` of `VPRK`. Now every call throws an `ArgumentError` before it reads its
  arguments, and its message names the wrapper, known issue K5 and release `v0.11.4`, the last
  release that runs these integrators. Both names stay exported and documented. The
  `(method::VPRKMethod)` methods of both are gone, so each has one method, `(args...; kwargs...)`.

* **Breaking for a minor release: the empty module `GeometricIntegrators.Simulations` and the
  dependency ProgressMeter are removed.** The module defined and exported no name, so
  `using GeometricIntegrators` still brings every name it brought before except `Simulations`
  itself; code that names `GeometricIntegrators.Simulations` or `Simulations` breaks.
  ProgressMeter leaves `[deps]` and `[compat]` of `Project.toml`: no code of the package used it,
  and the module's `using ProgressMeter` line was the only thing that loaded it. The test file
  of the module, `test/simulations/simulations_tests.jl` in 0.20.0, and its testset go too, since
  it held no active test, which closes known issue KI-4;
  `test/integrators/ensemble_integrators_tests.jl` tests the ensemble path. The docs page of the
  module, which no page list included, goes with it.

### Changes

* **Known issues closed by the move to GeometricSolvers:** K1 (the status of a step is now
  acted on by the loop of GeometricIntegratorsBase), K9 (GeometricIntegratorsBase 0.8 has no
  `check_solver_status` hook), K18 (no `LU()` default of SimpleSolvers remains) and K19
  (`linear_solver_defaults` and the test that walked its `initsolver` overrides are gone).
* **FLRK takes the Jacobian of `v̄` with ForwardDiff, and every field of its cache is
  concrete.** The type-erased SimpleSolvers `Jacobian` goes; the cache holds `v̄` as a function
  of `q` whose type `CacheType` names. The ForwardDiff configuration, whose chunk size follows
  from the dimension, is built once per step and is no field of the cache. Known issue K25 is
  closed.
* **`init` of GeometricIntegratorsBase 0.8 takes a projection and a composition.**
  GeometricIntegratorsBase 0.8 runs `integrate` as `solve!(init(…))` and defines `init` for a
  `GeometricIntegrator` only; this package adds the `init` methods for `ProjectionIntegrator`
  and `CompositionIntegrator`, so that `integrate` runs both as before.
* **Four groups of source files that no `include` reached are removed:** the legacy module
  `src/integrators/VPRK.jl`, the older VPRK implementation in `src/integrators/vprk/` (8 files),
  `src/spark/integrators_spark_parameters.jl`, and the simulation types `Simulation` and
  `ParallelSimulation` in `src/simulations/` (2 files). None of them was loaded, so no name of the
  package and no result changes. The VPRK integrators of the package are those of
  `src/integrators/vi/`, which stay. The commented-out includes of the module `Simulations` and
  its commented-out exports of `SerialSimulation`, `ParallelSimulation` and `run!` go. The removal
  of `src/spark/integrators_spark_parameters.jl` closes known issue K16.

### Fixes

* **`integrate` of a `Float32` IODE or LODE returns a `Float32` solution with the `VPRK`
  methods, the projected `VPRK` methods, `DVRK` and `FLRK`** (#297). Before, `VPRKGauss(2)`,
  `VPRKLobattoIIIAIIIĀ(3)`, `VPRK(Gauss(2), Float32)`, `PostProjection`, `SymmetricProjection`,
  `MidpointProjection`, `SymplecticProjection`, `VPRKpStandard`, `VPRKpVariationalQ` and
  `VPRKpVariationalP` of a named `VPRK` method, `DVRK(Gauss(2), Float32)` and
  `FLRK(Gauss(2), Float32)` threw a `MethodError` from `extrapolate!`, because their stage times
  were `Float64` and the solution time was `Float32`. A projection of a named `VPRK` method no longer builds
  the `VPRK` method at construction, so it builds it in the time type of the problem. Results for
  `Float64` problems are unchanged. New single-precision testsets cover the Runge-Kutta family,
  `FLRK`, `PGLRK`, `VPRK`, the projected `VPRK` methods and `DVRK`, including the
  `ArgumentError` cases of the #297 entry under Breaking Changes.

  Not fixed, recorded in `KNOWN_ISSUES.md`: K37 (the symmetric, midpoint and symplectic
  projections of a named method keep `Float64` weights in a `Float32` run). K38 records that
  `initmethod` of an `IRK` drops `implicit_update = true`, as on `main`, and K40 that `PGLRK`
  checks `λmax > 0` before it rounds `λmax` to the element type of its coefficients. `VPRKpTableau`
  is covered by the next entry.

* **`VPRKpTableau` follows the type rule of `PGLRK`: `Float64` coefficients on a `Float32`
  problem are an `ArgumentError`** (closes K36). `integrate(iode32, VPRKpTableau(4))`, with
  `Float64` coefficients on a `Float32` problem, threw a `MethodError` from `extrapolate!`; it
  throws the `ArgumentError` of the #297 entry under Breaking Changes, "the tableau of
  VPRKpTableau has the element type Float64 and the problem has the time type Float32; ...".
  `VPRKpTableau(s, Float32)` on a `Float32` problem keeps running as before: the method has
  always passed its coefficients through unchanged. The other direction, `Float32` coefficients
  on a `Float64` problem, is a break and is listed under Breaking Changes.

  The accessor `tableau(method)` returns the coefficients; the former `tableau(method, args...;
  kwargs...)`, which ignored its arguments, is gone. Results of a `VPRKpTableau` with `Float64`
  coefficients on a `Float64` problem are unchanged.

  A `Float32` run is only as good as the stage system allows, and that system is ill-conditioned
  by construction (condition number about Δt⁻³). On the degenerate Lotka–Volterra 2d problem at
  Δt = 0.01, `s = 3` and `s = 4` agree with the `Float64` result to within 31 `eps(Float32)`;
  `s = 5` and `s = 6` return wrong results. This is known issue K41, not fixed. The
  `SingularException` that K36 reported on the `HarmonicOscillator` IODE is no defect of the type
  handling: that IODE is a regular Lagrangian, for which the Dirac constraint of the method reads
  p = 0, and the `Float64` run does not converge there either.

* **`VPRKpVariational` integrates: it is the variational projection on P and builds the same
  method as `VPRKpVariationalP`.** On 0.20.0, `integrate` with `VPRKpVariational` threw a
  `MethodError` of `initial_guess!`, because it built a `ProjectedMethod` of the field-less
  `VariationalProjection`, for which no `initial_guess!` method exists. Release v0.11.4 tested
  `VPRKpVariational` against `VPRKpVariationalP` with an error of zero, so both names now map
  to `VariationalProjectionOnP`. The removal of the struct `VariationalProjection` and of its
  zero-argument constructor is a break and is listed under Breaking Changes.
  The variational testset of `test/projections/projections_vprk_tests.jl` runs
  `VPRKpVariational` again, with the bounds of `VPRKpVariationalP`, and compares the two step
  by step. Known issue K5 now lists `VPRKpInternal`, `VPRKpLegendre` and `VPRKpSecondary`.

* **The type parameter `CT` of `ProjectionIntegrator` is bounded by `CacheDict` in place of
  `CacheDict{PT, MT}`**, the bound that JuliaGNI/GeometricIntegratorsBase.jl#77 proposes for
  `GeometricIntegrator`. With the dependent bound, inference of
  `integrate(::AbstractProblem, method)` for a projected method on Julia 1.14.0-beta2 took
  about 70 s in type intersection, against below 1 s with `CacheDict`, when a second
  constructor method of `ProjectionIntegrator` with a parametric problem type matched the call.
  No such method exists in this package, so the slowdown needs one from another package, and
  the query with the methods of this package alone finishes in about 1 s on both bounds; Julia
  1.13 is not affected. The constructors build `CT` as `CacheDict{PT, MT}` as before, so the
  concrete type of an integrator does not change, and no method dispatches on `CT`. Only a
  `ProjectionIntegrator{MT, PT, CT}` written with a `CacheDict` type `CT` other than
  `CacheDict{PT, MT}` is accepted where it was refused. The test
  `test/projections/inference_tests.jl` checks the bound. It does not time the query, because
  no test here passes or fails on wall-clock time.

* **A step of a projected method over a Runge-Kutta or `VPRK` parent no longer allocates
  megabytes.** `ProjectionIntegrator` initialised the parent of its projected method only when
  the parent was built, not with the problem, so the parent stayed the named method
  (`VPRKGauss(2)`, `Gauss(2)`), whose `tableau` builds the Gauss tableau on every call.
  `solversize` and `CacheType` call it in every residual evaluation, so on the `LotkaVolterra2d`
  IODE with `VPRKGauss(2)` one step allocated 14.6 MB for `SymmetricProjection` and
  `MidpointProjection` and 5.3 MB for the standard projections (`PostProjection`,
  `SymplecticProjection`, `VariationalProjectionOnP`), and 4.8 kB after the fix; the remainder
  lies outside the projection step, which allocates nothing. The new method
  `initmethod(::ProjectedMethod, ::GeometricProblem)` calls `initmethod(parent, problem)`, as
  `GeometricIntegrator` does for a method, so the parent holds its tableau. For a `VPRK` parent
  the cost came with #297 (unreleased: the named `VPRK` methods lost their one-argument
  `initmethod`); for a Runge-Kutta parent, as in `SymmetricProjection(Gauss(2))`, it is in 0.20.0
  too.

  The figures were measured with the SimpleSolvers solver of 0.20.0. On
  `HarmonicOscillator.daeproblem()` with the GeometricSolvers solver, a step with the initial
  guess allocates 49696 bytes with `PostProjection(Gauss(1))` and 422416 bytes (453376 in the
  first step) with `MidpointProjection(Gauss(1))` and `SymmetricProjection(Gauss(1))` before the
  fix, and 0 bytes after it (GeometricSolvers 0.1.8, Julia 1.13.5); known issue K50 is
  closed. The projections build no solver state in a step either: their GeometricSolvers
  solver holds its workspace (see Breaking Changes). No call changes. The new
  `test/projections/allocation_tests.jl` asserts, for all five projections over
  `VPRKGauss(2)`, that a step allocates under 16 bytes (the difference of a 100-step and a
  10-step run) and that the parent method is a `VPRK`.

### Compatibility

* **Compat only, no change in behaviour or results:** GeometricSolutions 0.7.4 is required, where
  the bound was `"0.6.6, 0.7"`. GeometricSolutions 0.6.6 to 0.7.3 can no longer be installed with
  this package. Nothing in `src/` uses `ReturnCode`; the floor is the first version that has it,
  which the manual renders. The bound sits in the root `Project.toml`, and `docs/Project.toml`
  carries none, because the test-layout check forbids a docs-only `[compat]` entry for a
  dependency of the package. GeometricSolutions 0.7.3 and later require GeometricEquations
  0.21.9, so the GeometricEquations floor rises from 0.21.5 to 0.21.9 with it.

### Documentation

* **The manual renders the docstring of `GeometricSolutions.ReturnCode`, and the docs build
  requires GeometricSolutions 0.7.4.** The docstring of `GeometricSolution` links to the
  submodule `ReturnCode`, which the block `Modules = [GeometricSolutions]` on the solutions page
  does not include, so `makedocs` stopped on the unresolved reference. A second `@autodocs` block
  for `GeometricSolutions.ReturnCode` renders it. The submodule first appears in
  GeometricSolutions 0.7.4, which the package now requires (see Compatibility). GeometricProblems
  0.9.1 to 0.10.0 allow only GeometricSolutions 0.6, so the docs and test environments require
  GeometricProblems 0.10.1; no bound of the package changes with it.
* **The VPRK manual page states when the variational projections can be solved.**
  `VPRKpVariational`, `VPRKpVariationalP` and `VPRKpVariationalQ` need an invertible Jacobian
  `∇ϑ` of the one-form. On a degenerate Lagrangian with a component of `ϑ` that is zero
  everywhere, such as the guiding-centre problem of GeometricProblems, the first step fails with
  the solver status `SINGULAR`, and the run ends with `retcode` `InternalLinearSolveFailed`.
  Known issue K57 records that no message names this cause.

### Tests

* **The comment on the two disabled VPRK equality tests states their present cause.**
  `test/integrators/vi/vprk_methods_tests.jl` keeps `VPRK(SRK3()) == VPRK(VPSRK3())` and
  `VPRK(Gauss(1)) == VPRK(VPRKGauss(1))` disabled, because both still evaluate to `false` with
  RungeKutta 0.7.1. The cause is not the reported order, as the comment said: `order(VPRKGauss(1))`
  is 2 and `order(VPSRK3())` is 4, the same as `Gauss(1)` and `SRK3()`. The plain method gives the
  `PartitionedTableau` and its `p` tableau the value `R∞ = -1` and the alias leaves both `missing`;
  for `SRK3`, one entry of the `p` tableau also differs by 2 ULP. The "Additional findings" entry
  of the verification report (`docs/src/audit.md`) on these tests named the order and the tableau
  name as the cause; it now states the same cause as the comment. No change to `src/`.


## [0.20.0] — 2026-12-04

### Breaking Changes

* **The projections compute their parameter R(∞) from the tableau, and take it as the keyword
  `R∞`.** `SymmetricProjection` and `MidpointProjection` of a Runge-Kutta, partitioned
  Runge-Kutta or VPRK method, and `SymplecticProjection` of a partitioned Runge-Kutta or VPRK
  method, read the field `R∞` of the tableau no more. The default of the new keyword `R∞` is
  R(∞), the limit of the stability function, which `RungeKutta.stability_at_infinity` computes
  from the coefficients, except on a `DAEProblem` (see the next entry); for a partitioned
  tableau the two tableaus must give the same value within `32 * eps(T)`. The keyword is the
  factor of the second projection weight, as the positional argument of `SymmetricProjection(R∞)`
  is. A method without a tableau keeps the parameter 1.

  Three kinds of method now throw an `ArgumentError` at construction, which asks for the keyword
  `R∞`: a tableau whose R(∞) is infinite, such as Lobatto III, Lobatto IIIC̄ and the explicit
  tableaus (`SymmetricProjection(LobattoIII(2))`); a pair whose two tableaus give different
  values, such as Lobatto IIIC–IIIC̄; and `SymplecticProjection` with a parameter of zero,
  computed or passed, as for a partitioned Lobatto IIIC method, because the symplectic projection
  cannot be solved for it. The first two errors name the tableau. `SymmetricProjection` and
  `MidpointProjection` accept a parameter of zero.

  The wrappers `VPRKpMidpoint`, `VPRKpSymmetric` and `VPRKpSymplectic` take the keyword `R∞` and
  pass it to the projection, with the same default, the computed R(∞), and the same errors. The
  keyword goes to the projection and none goes to `VPRK`, which takes no keyword, so
  `VPRKpSymmetric(TableauGauss(2); R∞ = 3)` and `VPRKpSymmetric(VPRKLobattoIII(2); R∞ = 1)` both
  build the projection.

  Two results change on purpose, because the stored field and R(∞) differ for these tableaus in
  RungeKutta 0.6: the symmetric and midpoint projections of the Lobatto IIIC methods use 0 where
  they used (−1)^(s+1), and the projected Radau IB and IIB methods use (−1)^s where they used 0.
  The parameter of Gauss, SRK3 and the Lobatto IIIA–IIIB pairs is the same value as before,
  computed in the element type of the tableau, so a projected Gauss result can move at round-off
  level.

  The SPARK constructors `TableauHSPARKLobattoIIIAIIIBpSymmetric(s)`,
  `TableauHSPARKLobattoIIIBIIIApSymmetric(s)` and `TableauHSPARKGLRKpSymmetric(s)` are a separate
  code path. They do not read the projection parameter of the RungeKutta tableau, and they keep
  `R∞ = 1`, as before, although R(∞) of their tableau is -1 for even s (the two Lobatto pairs) and
  for odd s (Gauss). The reason is that the projection sets its second multiplier stage to the first
  divided by `R∞`. For a constraint `ϕ = p - ϑ(q)`, the projection's share of the update of q is
  then `h (1 + 1/R∞) Λ₁ / 2`, which is zero for `R∞ = -1`. On a degenerate system whose dynamics the
  projection carries, such as `LotkaVolterra2d.pdaeproblem`, whose internal stages have no velocity,
  `R∞ = -1` leaves q constant: it stays exactly at its initial value over 10 steps. On the
  harmonic-oscillator PDAE, R(∞) and 1 give the same order. No result changes; the three docstrings
  now state the parameter and the reason.

* **On a `DAEProblem`, `SymmetricProjection` and `MidpointProjection` of a Runge-Kutta method
  with a finite R(∞) use the parameter 1 unless `R∞` is given** (#293, K35). A tableau with an
  infinite R(∞), such as RK4 or Lobatto III, still throws when the method is built and needs
  `R∞` on every problem. The Runge-Kutta step on a `DAEProblem` evaluates only the vector field
  `v`, not the multiplier, so the projection is Hairer's for an ODE on a manifold, with the same
  multiplier at both ends (BIT 40, 2000, Eqs. (2.1)–(2.3)). The weight R(∞) of Chan, Chartier
  and Murua (Numer. Math. 97, 2004, Eq. (28)) belongs to a step whose stages carry the
  multiplier. With R(∞) = −1 and a term `u` that does not depend on the state, the two
  corrections cancel: on `LotkaVolterra2d.daeproblem`, whose projection alone moves the
  velocity, Gauss(1) and Gauss(3) left the state at its initial value, with a relative error of
  0.742 at every step size of `scripts/projection_weight_dae.jl`. With 1 they converge with
  order 2 (errors 5.8e-3 at Δt = 0.1 and 9.2e-5 at Δt = 0.0125).

  The integrator decides the parameter when it is built, also from a method passed as the
  keyword `method`: the method keeps R(∞) and records that it was not given, so `show` and the
  weights of the method give R(∞) until then. An explicit `R∞` is used as given on every
  problem. On an `IODEProblem` and an `LODEProblem` the default stays R(∞). Results change on a
  `DAEProblem` for every tableau with R(∞) ≠ 1, such as Gauss with odd s. On the harmonic
  oscillator, whose quadratic energy constraint the Gauss methods conserve, both parameters give
  the same errors to round-off (at Δt = 0.1, Gauss(1) 2.515e-4 with both; Gauss(3) 7.5e-13,
  except 7.8e-13 for `MidpointProjection` with R(∞)), and the existing projection tests pass
  unchanged. `SymmetricProjection` and
  `MidpointProjection` have docstrings that state the default.

### Fixes

* **`order` gives `"2s-2"` for the Lobatto IIIF, IIIF̄ and IIIG methods.** It gave `"2s"` for
  `LobattoIIIF`, `LobattoIIIF̄`, `LobattoIIIG`, the partitioned pairs `LobattoIIIFIIIF̄`,
  `LobattoIIIF̄IIIF` and `LobattoIIIGIIIḠ`, and the six VPRK methods of the same names. The
  classical order of these tableaus is 2s − 2, as RungeKutta.jl 0.6.8 states in its tableau
  docstrings. `order` of an instance, such as `order(LobattoIIIF(2))`, reads the order of the
  RungeKutta tableau and gives 2s − 2 with RungeKutta 0.6.8, where it gave 2s. The order tables
  of `rk.md` and of the tutorial give 2s − 2 for them too, and the tutorial lists `LobattoIIIF̄`
  where it listed `LobattoIIIF` twice. The four convergence tests of `LobattoIIIFIIIF̄(2)`,
  `LobattoIIIGIIIḠ(2)`, `VPRKLobattoIIIF̄(2)` and `VPRKLobattoIIIG(2)` assert order 2, where they
  were `@test_broken` at order 4, and audit finding 2 is resolved. No change to the coefficients
  or to the results.

* **`MidpointProjection` and `SymmetricProjection` of an explicit Runge-Kutta method integrate
  with an explicit projection parameter.** `MidpointProjection(RK4(); R∞ = 1)` and
  `SymmetricProjection(RK4(); R∞ = 1)` build and integrate, where they failed in the first step:
  in `initial_guess!`, which copied the `nlsolution` of the parent method, `missing` for an
  explicit method; then for want of the `residual!` and `update!` methods of `ERK` as the parent
  of a projection; then on the `Float64` stage cache of `ERK`, which the dual numbers of the
  projection's Jacobian cannot be stored in. The stages now use the cache of the element type of
  the solution. Without the keyword the constructors still throw the `ArgumentError` above,
  because R(∞) of an explicit method is not finite. The two RK4 tests of
  `test/projections/projections_tests.jl` run again with `R∞ = 1`, at the error bound 2E-7
  (1.238E-7 measured on Julia 1.13.4, passing on 1.12.7) and the energy drift below `2eps()`, and
  `docs/src/audit.md` no longer lists them as disabled. No change to the results of any method
  that integrated before.

### Compatibility

* RungeKutta 0.7.1 is required, where 0.6.4 was the floor: 0.7 has
  `RungeKutta.stability_at_infinity`, which the projections above call, and its `order` of a
  Lobatto IIIF, IIIF̄ or IIIG method instance agrees with `order` of its type. With 0.7.0,
  `stability_at_infinity` of a Gauss tableau in `Float16` or `Float32` can return the wrong sign:
  it counts the small leading coefficients of the stability function as zero, so the projection
  parameter of `TableauGauss(Float16, 3)` is 1.001 and that of `TableauGauss(Float32, 6)` is
  -1.0000007, where R(∞) is (-1)^s. 0.7.1 keeps these coefficients. The PrettyTables
  floor rises from 3.0.0 to 3.0.9, the floor of RungeKutta 0.7, so that the lowest versions
  resolve together.

* The floors rise to GeometricBase 0.15.5 and GeometricIntegratorsBase 0.7.2 for the
  conformance check below. GeometricIntegratorsBase 0.7.2 adds the method of
  `GeometricBase.interface_violations` for `GeometricMethod`. GeometricBase 0.15.5 accepts the
  formula strings, such as `"2s"`, that `order` answers on many method types of this package;
  0.15.4 reports each of them as a violation. No API changes.

### Documentation

* **`SPARKGLVPRK` and `TableauHPARKGLRK` have order s + 1 for odd s and s for even s on a DAE,
  and the docs and tests say so.** Both methods impose the constraint at every internal stage,
  and that is their own order on a DAE, not a defect. The tableau field `o = 2s` is kept: it is
  the order on an ODE. The docstrings of the two methods, the manual page on SPARK methods
  ("Order and stability caveats") and audit finding S5 state this, and `KNOWN_ISSUES.md` K12 no
  longer lists them. The earlier explanation, that R(∞) = (-1)^(s+1) drops the order at s = 2,
  was wrong: HPARK reads no projection parameter, `SPARKVPRK` ignores its keyword `R∞`, and R(∞)
  of Gauss(2) is +1. No change to the coefficients or to the results.

* **The manual states how the projections get their parameter R(∞), and a script measures the
  weight on two DAEs.** The section "Projection Methods" of the VPRK page states that the
  symmetric, midpoint and symplectic projections compute R(∞) of the tableau with
  `projection_parameter`, the rule for a partitioned tableau, the cases that throw an
  `ArgumentError`, and the keyword `R∞`; it no longer states |R(∞)| = 1, which fails for
  Lobatto III, IIIC and IIIC̄. `scripts/projection_weight_dae.jl` integrates two DAEs with
  `SymmetricProjection` of Gauss(1) and Gauss(3), with `R∞ = 1`, with `R∞ = -1` and with the
  default, at four step sizes each, and prints one table per DAE. Each row names the parameter
  that the integrator uses, which for the default on a DAE is 1 (see the entry on #293 above).
  The projection does not store λ in the solution, so the script reads λ from the nonlinear
  solver after each step.

  The rows of the default equal those of `R∞ = 1` in every printed digit on both DAEs. On the
  harmonic-oscillator DAE of the projection tests, both weights give the observed orders 2.00 and
  5.98–6.00 and the same errors to three digits, because the Gauss methods conserve the quadratic
  energy that this DAE constrains: the multiplier λ stays below 2e-13 with `R∞ = 1` and below
  2e-10 with `R∞ = -1`, so the weight has no effect on this problem.

  On `LotkaVolterra2d.daeproblem`, whose constraint v = v(q) is not quadratic, the script passes
  the initial multiplier `zeros(2)`: with the default of the problem in GeometricProblems 0.10.2,
  which has the four components of the state, both methods throw a `SingularException` at
  Δt = 0.1 with either weight. The reference is Gauss(4) on `LotkaVolterra2d.odeproblem` at 1/8
  of the step size; it differs from the one at 1/16 by at most 5.5e-15, relative, over the step
  sizes of the table. The vector field of this DAE is (v, 0), which every consistent Runge-Kutta
  method integrates exactly, so the rows of Gauss(1) and Gauss(3) measure the projection only.
  With `R∞ = 1`, Gauss(1) and Gauss(3) give the same q to within 3e-15, the observed orders
  1.98–2.00, and relative errors of q from 5.8e-3 at Δt = 0.1 to 9.2e-5 at Δt = 0.0125. With
  `R∞ = -1`, q stays within 2.3e-16 of its initial value in every run of either method, so
  the relative error is 0.742 at every step size, and max |λ| is 4/Δt to four digits (40 at
  Δt = 0.1, 320 at Δt = 0.0125). In six of these eight runs the Hermite extrapolation warns that
  the last two points of its history are identical, 32 to 312 times per run; the script counts
  these warnings per run and does not print them.

### Tests

* **The projection parameter of the Gauss tableaus is tested in `Float16` and `Float32`.**
  `test/projections/projections_tests.jl` asserts that `projection_parameter(TableauGauss(T, s))`
  is of type `T`, has the sign (-1)^s and lies within `sqrt(eps(T))` of (-1)^s, for `Float16` with
  s = 1 to 4 and `Float32` with s = 1 to 6. With RungeKutta 0.7.0 the cases `Float16`, s = 3, and
  `Float32`, s = 6, fail. No change to `src/`.

* **The order of `SPARKGLVPRK(s)` and `TableauHPARKGLRK(s)` is asserted for s = 2, 3, 4.**
  `test/verification/spark_convergence_tests.jl` asserts order 2 at s = 2, where the two cases
  were `@test_broken` at order 4 in the "Known deficiencies" testset, and adds the order 4 at
  s = 3 and s = 4 of both methods. Each test integrates the Lotka–Volterra IDAE (`SPARKGLVPRK`) or
  PDAE (`TableauHPARKGLRK`) with steps 1/20 to 1/160 against a Gauss(8) reference and accepts the
  order within 0.4. The measured orders are 2.000, 3.999, 3.997 for `SPARKGLVPRK` and 2.000,
  3.999, 3.999 for `TableauHPARKGLRK`, the same on Julia 1.13.4 and 1.12.7 with RungeKutta 0.7.0.
  No change to the results.

* **Three SPARK cases whose outcome depends on rounding are asserted as rates.** Each runs from
  50 starts that differ from q₀ by up to 24 ULPs in one component (`test/helpers/rounding_sweep.jl`),
  and the test counts the starts with an accepted outcome. `VSPARK(SPARKLobattoIIIBIIIA(2))`
  (K6) passes when at least 1/2 of them give an error below 1E-6 or raise `SingularException`,
  a margin for the CPU dependence of its numerically singular stage system (cond ≈ 5.6E16),
  where an Ubuntu and a Windows runner gave 34 of 50;
  `VSPARK(SPARKLobABD(3))` when at least 3/4 give an error below 8E-6; the order of
  `SPARKLobattoIIIBIIIA(2)` stays `@test_broken` as "order ≈ 2 from at least 3/4 of the starts".
  Each assertion at q₀ alone failed on some CI runners and passed on others with the same
  packages and the same Julia: the `Julia 1` jobs on Ubuntu and Windows got an error of 5.8E-4 for
  the first case, the `Julia min` jobs a `SingularException` for the second, and one `Julia min`
  job an Unexpected Pass for the third. On aarch64 with Julia 1.12 and 1.13 the rates are 90 %,
  88 % and 2 %. `scripts/spark_rounding_sweep.jl` measures them. No change to `src/`.

* **Interface conformance check.** `test/quality/interface.jl` runs in the `core` group and tests
  `isempty(GeometricBase.interface_violations(m))` for every concrete method type of this package
  with a constructor of no argument, and for an explicit list of instances of the method types
  without one: Runge-Kutta, partitioned and variational Runge-Kutta, Galerkin variational,
  Hamilton-Pontryagin, splitting, projection and SPARK methods. Each method is its own testset,
  so a failure names the method and lists its violations. A further testset walks the subtypes
  of `GeometricBase.AbstractMethod` and fails for an owned concrete method type that is in
  neither set. GeometricBase joins the test environment's `[deps]`.

* **The single-tableau Runge-Kutta methods are tested for their classical order on a nonlinear
  non-autonomous problem.** `test/verification/rk_convergence_tests.jl` integrates
  `y' = cos(t)⋅y²`, `y(0) = 1/2`, on `[0, 1]` and measures the error against the exact solution
  `y(t) = 1/(2 − sin t)`. It asserts the order of every method of its harmonic-oscillator
  testsets except `LobattoIIIB(2)`, and order 2s − 2 of `LobattoIIIF(s)`, `LobattoIIIF̄(s)` and
  `LobattoIIIG(s)` for s = 2, 3. The harmonic oscillator is linear, so it measures only the
  linear order and cannot see a stage time that ignores `c`, nor a Gauss tableau swapped for
  Lobatto IIIF, which has the same stability function. The same file asserts the linear order 4
  of `LobattoIIIF(2)` and `LobattoIIIF̄(2)` and 2 of `LobattoIIIG(2)` on the harmonic oscillator,
  `order(M) == "2s-2"` for the twelve Lobatto IIIF, IIIF̄ and IIIG method types, and
  `order(M(s)) == 2s - 2` for the six single and partitioned ones at s = 2, 3, 4. The two
  remaining `@test_broken` order tests of issue #247, `LobattoIIIB(2)` and
  `VPRKLobattoIIIAIIIB(3)`, name their audit findings 3 and 5. No change to `src/`.

* **The eight HSPARK methods with the primary symmetric projection are tested for their order on
  the harmonic-oscillator PDAE.** `test/verification/spark_convergence_tests.jl` integrates
  `TableauHSPARKGLRKpSymmetric(s)` for s = 1, 2 and `TableauHSPARKLobattoIIIAIIIBpSymmetric(s)` and
  `TableauHSPARKLobattoIIIBIIIApSymmetric(s)` for s = 2, 3, 4, measures the error against the exact
  solution, and asserts the order 2, 4 for Gauss and 2, 4, 6 for each Lobatto pair, with an error
  bound at the finest step for each method. The harmonic oscillator gives the same order for
  R(∞) and for the parameter 1 that these methods use, so the tests do not fix that choice. No
  change to the results.


## [0.19.1] — 2026-11-14

### Changed

* **`SLRK`, `VSPARKsecondary` and `HSPARKsecondary` store their four coefficient sets in concrete
  fields.** Each struct takes four more type parameters after `DT` and `DVT`, one for each of the
  fields `q`, `p`, `q̃` and `p̃`, which were the partial `UnionAll`s `Tableau{DT}` and
  `CoefficientsSPARK{DT}`. The constructors and their arguments do not change, and neither do the
  results. A method that names the type with its first two parameters, such as
  `SLRK{DT, Nothing}`, still matches.

### Fixes

* **`show` of a Runge-Kutta, partitioned Runge-Kutta or VPRK method no longer swallows every
  exception from the reference printing.** `print_reference` wrote `catch MethodError`, which binds
  a variable of that name and catches everything, so an `InterruptException` or an error of the
  `IO` was dropped silently. It now catches only the `MethodError` of `reference` for a tableau
  without a literature reference, which still prints nothing, and rethrows every other exception.

### Compatibility

* GeometricSolutions compat widens from `"0.6.6"` to `"0.6.6, 0.7"`. The one breaking change of
  GeometricSolutions 0.7 is a fifth type parameter `tsType` of `EnsembleSolution`. No file in
  `src/`, `test/` or `docs/` names `EnsembleSolution`, so this package's own code, signatures and
  results do not change. GeometricIntegrators re-exports `EnsembleSolution`, however, so the new
  parameter reaches its users when they resolve GeometricSolutions 0.7: a four-parameter spelling
  `EnsembleSolution{A, B, C, D}` becomes a `UnionAll`, so `typeof(sol) == EnsembleSolution{A, B,
  C, D}` is `false` there, while `sol isa EnsembleSolution{A, B, C, D}` still holds.


## [0.19.0] — 2026-11-04

### Breaking Changes

* **`SymplecticEulerARK` and `SymplecticEulerBRK` exchange their meaning.** The letters now follow
  Leimkuhler and Reich, *Simulating Hamiltonian Dynamics* (2004), Eqs. (4.6)-(4.9), the only source
  of these letters: A evaluates at `(q_{n+1}, p_n)` and B at `(q_n, p_{n+1})`. `IPRK` with these
  tableaus does this on any Hamiltonian; the explicit integrator that `SymplecticEulerARK()` and
  `SymplecticEulerBRK()` select does it on a separable Hamiltonian only (K24). The tableaus keep
  their names `:SymplecticEulerA` and `:SymplecticEulerB`. The names stay, so a caller's code runs
  without an error and computes a different method: exchange the two names to keep a result. On a
  separable Hamiltonian the two are adjoint. The code now agrees with the page on splitting methods,
  which already used these letters. `SymplecticEulerA` and `SymplecticEulerB` come from
  GeometricIntegratorsBase, which makes the same change in 0.7, so that is the new compat floor and
  `SymplecticEulerA` and `SymplecticEulerARK` compute the same method.

### Documentation

* `DVIA` and `DVIB` keep their meaning. Their letters follow Leimkuhler and Reich on a staggered
  state, for any Hamiltonian in the form `L = y ẋ - H(x, y)`, and the docstrings and the page on
  degenerate variational integrators now say so.

### Changed

* **Compat floors raised to versions that resolve and load together on Julia 1.12.** CI's
  downgrade job resolves `Project.toml` and `test/Project.toml` together at their lower bounds
  and runs the tests there. No API changes.
  * `PrettyTables` `"2, 3"` → `"3"`: RungeKutta 0.6.4 requires PrettyTables 3, and the method
    list uses `MarkdownTableFormat`, which PrettyTables 2 does not have.
  * `StaticArrays` `"1"` → `"1.9.13"`: SimpleSolvers 0.4 and later require StaticArrays 1.9.13.
  * `OffsetArrays` `"1"` → `"1.14"`: earlier versions redefine `Base.fill`, `zeros`, `ones`,
    `trues` and `falses` for range dimensions, which Base already defines from Julia 1.12, and
    fail to precompile there. OffsetArrays 1.14 skips these methods on Julia 1.12.
  * `Aqua` (tests) `"0.8"` → `"0.8.14"`: the piracy check of earlier versions reads
    `TypeName.mt`, which Julia 1.12 removed. Aqua 0.8.14 is the first release that reads
    `Core.methodtable` instead.

### Tests

* **The error bound of `VSPARK(SPARKLobattoIIIBIIIA(4))` is `1E-14`, from `2E-15`**, the bound of
  `VSPARK(SPARKLobABC(4))`. The error against the `Gauss(8)` reference is round-off; the order-6
  truncation error is about `4E-17` at this step. It is `7.8E-16` to `1.8E-15` on aarch64,
  depending on the manifest, and `3.1E-15` in CI's Downgrade job and both Windows jobs, which
  failed the old bound. The other Linux jobs passed it.


## [0.18.7] — 2026-10-24

### Changed

* **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no
  API changes: a caller on Julia 1.11 can no longer install this version.
  The repository records no reason for the raise, and the package contains no version-conditional
  code, so no workaround is removed.

* **CI coverage and cache.** CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of
  `Julia min`, and a test job saves the Julia cache only when it succeeds.

### Documentation

* **Manual figures published by GeometricFigures.jl.** The seven figures in the manual link the
  light and dark SVGs that GeometricFigures.jl publishes, and `docs/make.jl` loads its
  `figures.css`, which shows the SVG that matches the `documenter-light` or `documenter-dark`
  theme. The TikZ sources in `docs/src/images/`, their `Makefile` and the `images` target of
  `docs/Makefile` are removed.

## 0.18.6

### Compatibility

* The floors rise to Julia 1.11, GeometricBase 0.15.0, CompactBasisFunctions 0.4.2,
  GeometricEquations 0.21.5, GeometricIntegratorsBase 0.6.9, GeometricSolutions 0.6.6,
  QuadratureRules 0.2.2, RungeKutta 0.6.4 and SimpleSolvers 0.14.1, and to GeometricProblems 0.9.1
  in the test and docs environments, because GeometricBase 0.15 declares its stubs public and
  requires Julia 1.11.

### Tests

* **ExplicitImports guard.** `test/quality/explicit_imports.jl` runs `test_explicit_imports` on
  the package in the `core` group, with `ExplicitImports = "1.15"` in `test/Project.toml`.

* **Test groups selected by `ARGS`.** `test/runtests.jl` reads a `GROUPS` list from `ARGS`, with
  the groups `core`, `slow` and `broken`; empty `ARGS` runs `core` and `slow`.

* **Method tests follow the source tree.** `method_list_tests.jl` moved to `test/integrators/`,
  and the other method tests to `test/integrators/rk/`, `test/integrators/splitting/` and
  `test/integrators/vi/`. The integrator tests stay in `test/integrators/`. Aggregator files that held no tests (`methods_tests.jl` and
  `solutions_tests.jl`) are removed. Test helpers moved to `test/helpers/`. Code-quality checks
  moved to `test/quality/aqua.jl` and enabled in the `core` group.

* **Tests grouped by runtime.** Ten test files at or above 60 seconds (RK, variational, Galerkin, projection,
  SPARK, and convergence variants) moved to the `slow` group. Five files that cannot run against
  the current API moved to `test/integration/` and marked as `broken` (issue references: #248,
  #249, #250, #252, #253).

* **Test failure tracking improved.** Every `@test_broken` line now names its issue. `test/Project.toml`
  gains `Random` as a dependency.

### Changes

* **Imports from their owners.** `Integrators` no longer imports the unused `Callable`,
  `DAEIntegratorCache`, `IDAEIntegratorCache` and `PDAEIntegratorCache`. `Integrators` and
  `SPARK` now import `equations`, `timestep`, `initialize!`, `method` and `problem` from their
  owners (GeometricBase, SimpleSolvers, GeometricEquations) rather than from
  GeometricIntegratorsBase; the bindings are identical, so no method changes. This closes K15.
  #264 (f2a5652c) had already removed `equation` and `initialize!` from SPARK as stale imports.

* **fatou findings cleared.** The 20 `unused-binding` findings in the VPRK, projection and VSPARK
  tableau sources are resolved: 18 unused local declarations and assignments are deleted, and two
  unused destructured elements in `standard_projection.jl` become `_`.

* **SPARK module cleanup.** Removed eight stale explicit imports from `src/SPARK.jl`:
  `CacheDict`, `Extrapolation`, `caches`, `current`, `equation`, `initialize!`, `initsolver`,
  and `update_multiplier!`. These were identified by ExplicitImports' `check_no_stale_explicit_imports`
  as unused and not reached through the parent module.

* **Newton, DogLeg and QuasiNewton solvers default to SimpleSolvers' pure-Julia `LU()` as their linear solver** unless a caller passes `linear_solver_method`, whose value wins. This holds for every such solver the package builds for its own methods: through `initsolver`, the DIRK stage solvers, `StandardProjection` and SPARK. `Picard` takes no linear solver and gets no keyword. On SimpleSolvers 0.12 nothing changes, because `LU()` is its default. SimpleSolvers 0.13.0 changed its default for a LAPACK element type to `LapackLU`, under which the numerically singular HSPARKsecondary stage systems no longer raise `SingularException`: 22 of 24 returned silently wrong answers (relative errors 3.4e-5 to 1.0). The reason for this change is issue #255, the `SingularException` of `VPRKpTableau` in the PGLRK convergence test on ubuntu x86_64 with SimpleSolvers 0.14, which stays open.

  `test/Project.toml` and `docs/Project.toml` drop their `[compat]` entries for dependencies shared with root (test: CompactBasisFunctions, GeometricEquations, GeometricIntegratorsBase, LinearAlgebra, QuadratureRules, RungeKutta, SimpleSolvers; docs: GeometricBase, GeometricEquations, GeometricIntegratorsBase, GeometricSolutions, RungeKutta), so tests and docs now resolve the root's bounds instead of the old `0.12.1` and `0.3` pins. This brings SimpleSolvers 0.14 and CompactBasisFunctions 0.4 into test runs. `InteractiveUtils` is a new test-only dependency.

* **`KNOWN_ISSUES.md` follows the known-issues form.** KI-1 to KI-7 gain `location` and `found` fields, and the entries are in the present tense; no code changes.

### Documentation

* **`WienerProcess` and `GridProcess` are documented.** The *Problems* module page gains a
  *Stochastic Processes* section. The `SDEProblem`, `PSDEProblem` and `SPSDEProblem` docstrings
  of GeometricEquations 0.21.3 and later link to both types, and without their docstrings in the
  manual those links failed the docs build.

## 0.18.5

### Changes

- Every tracked source file is now Unicode NFC-normalised. Fifty-one files stored `ṽ` (73 times),
  `Ā` (40), `ṗ` (31), `Ē` (30), `Ḡ` (29), `ã` (19), `ẋ` (10), `ẏ` (6), `ḡ` (3), `ū` (3), `ā` (2),
  `â` (1) and `ĉ` (1) as a base letter plus a combining mark, inherited from macOS rather than
  chosen.

  Nothing about the compiled code changes: Julia's parser normalises identifiers to NFC, so the
  symbols were already precomposed and dispatch, field names and method resolution are untouched.
  What changes is that the source now matches what a keyboard, an editor search or a `grep` pattern
  produces — in an NFD file a pattern typed in NFC matches nothing at all, silently.

  **One thing does change at runtime.** String literals are *not* parser-normalised, so
  `Symbol("SLRKLobattoIIIAIIIĀ")` in `src/spark/tableaus_slrk.jl` now produces a precomposed symbol
  where it produced a decomposed one. That symbol is the tableau's `name`, used for display. Two
  tests in `test/spark/spark_tableaus_tests.jl` read it: `:240–244` asserts the six SLRK names are
  distinct, which holds in either normalisation, and `:245–246` compares `SLRKLobattoIIICIIIC̄` and
  `SLRKLobattoIIIC̄IIIC` — a macron over `C` has no precomposed codepoint, so those two names are
  byte-identical before and after. No result changes.

  The analogous literal in `RungeKutta/src/tableaus/prk.jl` is normalised in the same sweep. The
  names are independent — `SLRKLobattoIIIAIIIĀ` here, `LobattoIIIAIIIĀ<s>` there — and nothing
  reads one against the other.

  No changed line falls inside a `jldoctest` block; the seven in `README.md` and
  `docs/src/tutorial.md` are inside `@example` blocks, whose output Documenter does not compare.
  Every changed file is exactly the NFC normalisation of its predecessor.

## 0.18.3

### New Features

* **`CGVINodal`, a continuous Galerkin variational integrator on a nodal basis.** Where
  [`CGVI`](@ref) imposes the continuity of the trajectory across the interval boundaries
  weakly, through Lagrange multipliers added to the action, `CGVINodal` builds it into the
  basis, following [OberBloebaum:2015](@cite). The basis must be interpolatory with nodes at
  both ends of the interval — a Lagrange basis on Lobatto-Legendre nodes — so the
  coefficients *are* nodal values: the first is pinned to the known `qₙ`, the last *is*
  `qₙ₊₁`, and the momentum is computed explicitly rather than solved for. That leaves
  `D*(S-1)` unknowns against `CGVI`'s `D*(S+1)`.

  Measured convergence order is 2s-2 in the position on Lobatto(s) nodes, the same as
  `CGVI` on Gauss(s), and the two are of comparable accuracy at equal `s`.

  The constructor rejects a basis whose nodes do not include the endpoints. The formulation
  reads `q(0)` off `X[1]` and `q(1)` off `X[S]` rather than reconstructing them, so a Gauss
  basis builds fine and then integrates a wrong trajectory — the same class of silent error
  `DGVIP0` already asserts against.

  The integrator comes from NonlinearIntegrators.jl, where it was the linear reference the
  network integrators were compared against, and is removed there in favour of this one.

### Changes

* **`CGVI` and `CGVINodal` share one core**, `src/integrators/cgvi/integrators_cgvi_common.jl`,
  in the shape the DGVI family already uses: an abstract `CGVIMethod` supertype carrying the
  traits, the solver defaults, the accessors, `cgvi_coefficients`, `show`, the cache, the
  initial-guess helpers, `components_q!`/`components_v!`/`components_p!`, and the
  `residual!`/`update!`/`integrate_step!` entry points. Each variant supplies only
  `description`, `solversize`, `initial_guess!`, `components!`, `residual!` and `update!`.

  `CGVI`'s results are unchanged, bit for bit.

* `CGVICache` is now shared by both variants. It lost the `s̃` field, which was allocated and
  never read, and takes the number of degrees of freedom and the solver size as constructor
  arguments. It is not exported and no user code should name it. `CacheType` deliberately
  stays a function of the method alone: `CacheDict` type-asserts its `getindex` on it, and a
  `CacheType` that reads a value off the problem does not constant-fold, which leaves the
  cache inferred abstractly and makes the Newton hot path box on every stage access.

* Both variants now define `solversize`, as every other implicit method here does. That is
  what sizes the nonlinear solution vector and what `initsolver` scales the default
  `f_abstol` by; previously the CGVI family took the `solversize == 0` fallback.

### Documentation

* `docs/src/integrators/cgvi.md` gains a section on the nodal formulation and the
  [OberBloebaum:2015](@cite) reference.


## 0.18.2

### Breaking Changes

* Requires SimpleSolvers 0.12.1 and GeometricIntegratorsBase 0.6.3. Coupled as before:
  GeometricIntegratorsBase 0.6.3 requires SimpleSolvers 0.12.1, so neither range is satisfiable
  with the old pin on the other.

  Of the three breaks in SimpleSolvers 0.12, one reaches this package: **a `NonlinearSolver` no
  longer emits line-search warnings from inside its iteration**. `solver_step!` stopped calling
  `linesearch_warnings`, so a rejected line search now reports to its *caller* through the returned
  status and to nobody at all if the caller drops it. Every solve here dropped it, because every
  solve here called `solve!`. That is what the change below is for. The other two — a new field on
  `NonlinearSolverStatus`, and a `LinesearchMethod` implementing `solve_with_status` rather than
  `solve` — do not reach a package that constructs neither.

  `Bisection`'s two fixes in 0.12 (it no longer claims success when it cannot bracket, and it
  bisects toward a minimum rather than toward whichever root the value bracket held) reach no line
  search here: `default_linesearch` is `Backtracking` and every method solves with `Newton()`. The
  one place this package does reach for `Bisection` is not a line search at all — PGLRK bisects the
  *energy residual* over λ through `SimpleSolvers.bisection`. That call **does** take the
  no-bracket branch, on every step of every `λmax = 1E-300` run in the test suite, and it is
  unaffected all the same: the endpoint returned there is bit-for-bit the one 0.11 returned
  (`abs(y₀) ≤ abs(y₁) ? α₀ : α₁`), the warning that accompanies it is gated behind the
  `verbosity = 0` that `solve_λ!` passes and predates 0.12 anyway, and the success flag that 0.12
  corrected is the one thing `bisection` does not hand back to its caller — `solve_λ!` re-derives
  the failure itself, from `abs(λ) ≥ λmax`.

### New Features

* **Every nonlinear solve goes through `solve_with_status!`**, and the status it returns is handed
  to GeometricIntegratorsBase 0.6.3's `check_solver_status`. Nineteen call sites: fourteen
  `integrate_step!` methods across the RK, VI, CGVI, DGVI, DVI, HPI and SPARK families, PGLRK's
  `energy_residual!` — a stage solve *inside* a step rather than a step, which is why it is
  counted apart — the three projection integrators, and DIRK's per-stage loop. It replaces the
  pair of commented-out stubs
  (`# println(status(solver))` / `# println(meets_stopping_criteria(status(solver)))`, and the
  older `# print_solver_status(int.solver.status, …)` spelling) that had sat under the solve in
  most of those files.

  The fifteen that own a persistent `solverstate(int)` use the state-taking form of
  `solve_with_status!`, added in SimpleSolvers 0.12.1 at GeometricIntegratorsBase's request; the
  other four have no state to reuse and take the state-building form. DIRK's per-stage solvers get
  a `NullSolverState` from the `SingleStageSolvers` wrapper, and a `ProjectionIntegrator` has no
  `solverstate` field at all.

  `check_solver_status` is silent by default — SimpleSolvers remains the one voice that reports a
  failed solve, and warning here as well would say the same thing twice per time step. So **no run
  changes what it prints**. See GeometricIntegratorsBase's notes for what the hook is for and how
  to override it, and for why reading the status now costs nothing per solve.

* PGLRK is the one method where the status needed a decision rather than a rewrite. Its stage
  solves happen inside `energy_residual!`, which `SimpleSolvers.bisection` calls once per trial λ
  — including at the endpoints `±λmax`, where a solve that struggles is expected rather than
  exceptional. Passing every probe's status to `check_solver_status` would hand a caller who had
  overridden it a bisection probe to reject. `solve_λ!` checks the *accepted* λ once instead,
  reading its outcome off the persistent solver state that the final `energy_residual!` call
  leaves behind — which costs nothing and cannot describe a different solve than the one the step
  keeps. This is the one place here that still calls `status(s, state)` by hand, and it is sound
  because SimpleSolvers 0.12.1 states the property it relies on outright: nothing touches the state
  between the end of the solve loop and the caller, so rebuilding the status from it afterwards
  gives the same value. Its own test suite pins that.

* The seven `solve!` calls under `src/integrators/vprk/` are deliberately left alone. That whole
  directory is dead: it is reached only through `src/integrators/VPRK.jl`, whose every `include` is
  commented out and which is itself never included. Converting it would imply it is live.

### Tests

* `test/verification/pglrk_convergence_tests.jl` counts the statuses PGLRK hands to
  `check_solver_status` and requires exactly one per time step. This is the one decision in this
  release that no other assertion could catch: the hook's default returns its argument, so calling
  it once per *bisection probe* instead of once per step is invisible to every other test in the
  suite, and would only surface for a caller who had overridden it to reject a non-converged step —
  who would then find bisection probes being rejected.

  `solve_λ!` has **three** ways through it, each with its own `check_solver_status` call site, and
  the test drives all three at 5 checks over 5 steps. Which route a run took is *asserted* and not
  assumed, from the count of fallback `@debug` lines captured off a `TestLogger`, because a hook
  count of `nsteps` is what every route is supposed to produce and so cannot by itself tell them
  apart:

  | route | problem, `λmax` | fallbacks |
  |:---|:---|:---|
  | bisection locates a root | Lotka-Volterra, default | 0 |
  | bisection finds no sign change, step falls back to plain Gauss | Lotka-Volterra, `1E-300` | 5 |
  | early return, the unperturbed method already conserves the energy | harmonic oscillator, `1E-300` | 0 |

  The third row needs a problem where plain Gauss conserves `h` to the `ftol` of the early return,
  which the harmonic oscillator is and Lotka-Volterra is not: Gauss preserves the quadratic
  invariant of a linear system exactly (|h − h₀| ≈ 7E-18 against ftol ≈ 1.8E-15), whereas on
  Lotka-Volterra at Δt = 0.1 it drifts to ≈ 6E-11 against ftol ≈ 3.6E-15, four orders too far. Note
  that `λmax` does *not* reach the early return, whose condition is on the λ = 0 residual alone —
  which is why the third row keeps the `λmax` of the second: had the early return not been taken,
  the bisection would have run in [±1E-300] and fallen back on every step exactly as it does in row
  two, so `nfallback == 0` there is what says the bisection never ran at all.

* **`VSPARK(SPARKLobattoIIIBIIIA(2))` accepts either outcome, which is what CI on Julia 1.13 and
  nightly was failing on.** That case raises `SingularException: Zero pivot found at index 25` on
  1.13 and nightly under Linux and Windows, while returning a ~1E-6 answer on 1.10 and 1.12
  everywhere and on macOS throughout. The failure is older than this release — it is on `main` at
  the previous commit with the identical signature — and it is not a regression to chase: the stage
  system is **numerically singular**, cond ≈ 5.6E16 with σmin = 5.7E-17 against σmax = 3.2, which is
  the same matrix to within a factor of 1.5 as the `SPARKLobattoIIIAIIIB(2)` and `SPARKGLRK(2)`
  siblings the suite already asserts `SingularException` for. Its σmin sits an order below the
  `n·eps·σmax ≈ 1.8E-14` at which a 26×26 system stops having a numerical rank.

  Whether LAPACK's `getrf` lands on an exact zero pivot or on one of ~1E-17 is a rounding accident
  of the BLAS kernel, so the outcome is genuinely platform-dependent. The `@test` on this case was
  promoted from `@test_broken` under SimpleSolvers 0.10 on the strength of one platform where it
  survived; that promotion is retracted, and the test now asserts the answer where there is one and
  `err isa SingularException` where there is not. Audit finding S8 always covered the case — see the
  S8 retraction in `docs/src/audit.md`, which carries the singular-value measurements.

### Documentation

* **`docs/src/audit.md` carries the re-measured warning census.** This closes the item that stood
  under `## Open Issues` as *"`docs/src/audit.md` still carries the pre-0.12 warning census"*: the
  page now has its own `Update (SimpleSolvers 0.12.1 / GeometricIntegratorsBase 0.6.3)` block with
  the 14 → 8 figures recorded under *Findings* below, and with the one thing 0.12 changes about the
  reasoning already on that page — the `maxlog` caps having become a back-off, the arithmetic by
  which three saturating sites gave exactly 9 warnings no longer describes the mechanism, and
  neither does the `@test_nowarn`-goes-blind caveat that followed from it.

* The same page records the **S8 retraction** for `VSPARK(SPARKLobattoIIIBIIIA(2))` described under
  *Tests* above, with the singular values behind it, and strikes the 0.17.0 promotion where it was
  originally recorded rather than leaving two entries that disagree.

### Findings

Test outcomes are unchanged across this bump, and this was measured rather than assumed: the suite
was run at `HEAD~` against SimpleSolvers 0.11.0 and GeometricIntegratorsBase 0.6.2 in a separate
worktree, and all **28 testsets report identical pass and broken counts** — the six route
assertions added above excepted, since they do not exist there.

**The warning census moved, and this is what it moved to.** A full run emitted 14 warnings before
and emits 8 now. Unchanged: the seven `Nonlinear solver failed at timestep n=…: non-finite
direction vector` (GeometricIntegratorsBase's own, at n=5, 7, 9×3, 10×2) and the one stagnation
warning from `VSPARK(SPARKLobattoIIIBIIIA(2))` — the one entry here that is platform-dependent,
since it is emitted exactly on the runs where that solve returns rather than raising
`SingularException`, as the *Tests* entry above describes. Gone: **six `Backtracking line search:`
warnings** —
three `no step satisfied the sufficient decrease condition in 13/14 trials` and three
`φ'(0) = <tiny positive> (with φ(0) = …)`. Those are exactly the per-iteration line-search warnings
SimpleSolvers 0.12 stopped emitting from inside `solver_step!`.

**Nothing was lost with them.** The stagnation warning reports the same residual to the bit
(`rfₐ = 3.571488053775618e-5`) and the same diagnosis, and 0.12 appends the cause to it:

> The line search reported `LINESEARCH_NO_DESCENT` on 2 of the 3 step(s), i.e. φ'(0) > 0 — the
> direction was not a descent direction at all, which points at the Jacobian rather than at the
> tolerance: a stale one under `refactorize > 1`, a nonzero `regularization_factor`, or an inexact
> linear solve.

That is the same three `φ'(0) > 0` events the deleted per-iteration warnings were reporting one at
a time, now counted and named once at the end of the solve. `docs/src/audit.md`, where the census
lives, carries these numbers as its own update — together with the one thing they change about the
reasoning there: SimpleSolvers 0.12 replaced the `maxlog` caps with a back-off (occurrences 1, 2,
4, 8, …), so the "three `maxlog = 3` sites saturate at exactly 9" arithmetic of the earlier census
no longer describes the mechanism. This suite never reaches the back-off regime, the repeating
diagnosis now firing once per run, so it is inherited but not exercised from here.


## 0.18.1

### Breaking Changes

* Requires SimpleSolvers 0.11 and GeometricIntegratorsBase 0.6. The two bumps are coupled:
  GeometricIntegratorsBase 0.6 requires SimpleSolvers 0.11, so neither range is satisfiable with
  the old pin on the other. Nothing this package calls was removed by either.
* **A non-finite direction now aborts the integration.** SimpleSolvers 0.11 tests
  `all(isfinite, …)` where 0.10 tested only `isnan`, so an *overflowed* direction — which used to
  pass every guard and stall silently, `Inf * nan_factor` being `Inf` — raises
  `NonlinearSolverException`. GeometricIntegratorsBase catches it in the time-stepping loop,
  warns naming the timestep, and breaks before the `copy!`, so the solution holds valid data up
  to `n-1` and zeros after it.

  That warning is GeometricIntegratorsBase's own: the `verbosity = 0, warn_iterations = 0` pair
  the SPARK suites pass does not reach it, and it carries no `maxlog`, so its count is the true
  number of events. Seven fire per test run, all from methods already recorded `@test_broken` for
  diverging. They are left unsuppressed deliberately — each is a correct symptom, and a more
  informative one than the silent stall it replaces, since it names the step at which the
  trajectory stops meaning anything.

* `default_options` inherits `f_stall_window = 50` from GeometricIntegratorsBase, SimpleSolvers
  0.11's criterion for a solve whose residual sits on a floor above `f_abstol` while the iterate
  keeps moving — the case `max_stalls` cannot see. No measured effect on this test suite. Options
  are merged rather than replaced, so a method needing a longer window overrides it with one
  keyword.

### New Features

* DIRK calls the typed `default_linesearch(eltype(x), method)` that GeometricIntegratorsBase 0.6
  added alongside the untyped hook.

Test outcomes are unchanged across this bump: all 24 testsets report identical pass and broken
counts, and Aqua passes.


## 0.18.0

### Breaking Changes

* **Four Runge-Kutta method types are renamed**, to avoid a collision with the methods of the
  same name that GeometricIntegratorsBase 0.5.2 now exports. `Integrators.jl` reexports that
  package, and two distinct types sharing a name resolve to nothing once both are in scope. The
  Runge-Kutta side takes the suffix, following `ImplicitEulerRK`, which was renamed the same way
  and for the same reason:

  | old | new |
  |---|---|
  | `CrankNicolson` | `CrankNicolsonRK` |
  | `ImplicitMidpoint` | `ImplicitMidpointRK` |
  | `SymplecticEulerA` | `SymplecticEulerARK` |
  | `SymplecticEulerB` | `SymplecticEulerBRK` |

  Only the Julia types are renamed. The tableaus keep their names, so `TableauCrankNicolson` and
  `TableauImplicitMidpoint` are untouched, the partitioned tableaus built inline stay
  `:SymplecticEulerA` and `:SymplecticEulerB`, and the bibliography keys behind
  `reference(Val(:CrankNicolson))` and `reference(Val(:ImplicitMidpoint))` are unchanged — those
  name the methods, not the wrappers. The unsuffixed names now resolve to
  GeometricIntegratorsBase.

* **CGVI and DGVI results change.** CompactBasisFunctions 0.3 fixes the Legendre derivative,
  which had been missing the √(2j+1) normalisation of its own basis functions.
* Requires RungeKutta 0.6, which dropped the `get_` prefix from its accessors and then removed
  the node and weight ones altogether, having become one-line forwardings to QuadratureRules.
  The quadrature data is now taken from QuadratureRules directly, which is one indirection fewer
  and needs no new dependency. `lobatto_nullvector` stays and is imported explicitly, in both
  `Integrators` and `SPARK`, as it is no longer exported.
* Requires QuadratureRules 0.2, CompactBasisFunctions 0.3, GeometricBase 0.14.8 and
  GeometricIntegratorsBase 0.5.2.
* `basis` and `nnodes` are extended from GeometricBase rather than defined here. `basis(::CGVI)`,
  `basis(::DGVIMethod)` and their `nnodes` counterparts were bare definitions, so they created
  GeometricIntegrators-local functions rather than extending the ones CompactBasisFunctions and
  QuadratureRules use — and distinct functions sharing a name resolve to nothing when two of them
  are in scope together. `nbasis` stays imported from CompactBasisFunctions, which owns it.
* The `GenericLinearAlgebra` dependency is dropped. It was never called by name; the `using` in
  `src/SPARK.jl` was left over from 2020, when tableau construction still lived here and needed
  generic `eigvals` for BigFloat companion matrices. One call did rely on it, in the DVI
  integrators rather than in SPARK: `rank(Matrix(tableau.a))` routes through `svdvals`, and there
  is no stdlib `svdvals!(::Matrix{BigFloat})`, so `DVRK(TableauGauss(BigFloat, s))` only worked
  because RungeKutta happened to load GenericLinearAlgebra for its own use. The check is a
  diagnostic `@warn`, so the rank is now taken in Float64.

  Motivation: GenericLinearAlgebra 0.4.0 cannot precompile on Julia 1.13, where overwriting its
  `LinearAlgebra.eigencopy_oftype` method for `UpperHessenberg` is a hard error.

* Documenter, SharedArrays, Test and Parameters are removed as dependencies; none is used by the
  loaded sources. The inert `[extras]` block goes with them — there is no `[targets]` section, so
  it has had no effect since the move to a workspace layout. `ProgressMeter` is deliberately
  kept, as a marker for the commented-out simulation code.

### Fixes

* **`R∞` operator precedence in sixteen Lobatto-pair projection constructors.** They passed
  `R∞=-1^(s+1)`, which Julia parses as `-(1^(s+1))` and is therefore −1 at every s, where the
  intended `(-1)^(s+1)` is +1 at odd s. The Gauss siblings in the same functions already wrote
  `(-1)^s` with parentheses, so the two forms sat side by side in one file. `R∞` sets β,
  d_λ, δ_λ and β_q/β_p, and at odd s the wrong sign zeroes β. All sixteen change at odd s, none
  at even s (even-s results are bit-identical). Two methods change order:

  | method | order | error |
  |---|---|---|
  | `VSPARKLobattoIIIBIIIApSymmetric(3)` | measurement failed → 4.000 | 4.39e-07 → 1.89e-11 |
  | `VSPARKLobattoIIIAIIIBpSymmetric(3)` | 3.094 → 3.999 | 4.17e-11 → 1.21e-11 |

  `VSPARKLobattoIIIBIIIApSymmetric(3)` is promoted from broken to a real convergence assertion.
  The finding previously filed against it in the verification report as inherent divergence is
  retracted and re-filed as a fixed bug.

* The Vandermonde solve of `lobatto_gauss_coefficients` is pinned to BigFloat. The RungeKutta 0.6
  migration had to spell this out once the quadrature data started coming from QuadratureRules,
  whose accessors default to Float64 rather than BigFloat; solving in Float64 instead moves the
  coefficients by 2.0e-15 in relative norm at s = 4 and by 9.3e-13 at s = 8, and no test would
  have caught it, since the result is converted to Float64 either way.

### Tests

* Aqua's stale-dependency check is enabled, now that the dead `[compat]` entries are gone. It
  would not have caught Documenter or ProgressMeter, both of which have a live `using`.


## 0.17.0

### Breaking Changes

* Drops GeometricIntegratorsBase 0.3/0.4 and SimpleSolvers 0.9 from compat, so environments that
  resolved against those can no longer resolve GeometricIntegrators.
* **The framework `f_abstol` default changes** from a flat `8eps()` to
  `max(8, solversize(method, problem)) * eps(datatype(problem))`, which comes from
  GeometricIntegratorsBase 0.5.1. This shifts the machine-precision error floors of the
  high-dimensional SPARK methods, whose `f_abstol` now resolves to 1.8e-15 … 1.1e-14 rather than
  1.8e-15 throughout. The affected test thresholds are re-measured.
* `solversize` and `nullvectorsize` take their arguments in `(method, problem)` order, following
  GeometricIntegratorsBase 0.5.1 — 21 definitions plus every call site. The two ad-hoc `f_abstol`
  overrides this package carried (a flat `8eps()` in `src/Integrators.jl` and SPARK's `8e-15`)
  are removed in favour of the framework default.

### Fixes

* `HSPARKsecondary` warning suppression restored on the `@test_throws` loop, where it had been
  dropped rather than substituted when those cases were rewritten from `@test_broken`.

### Tests

* The `muffle` log-suppression scaffolding is removed throughout — six definitions in two
  variants across 42 call sites — in favour of `verbosity = 0, warn_iterations = 0` on the
  genuinely divergent cases. SimpleSolvers 0.10 makes this possible: a line search now shares its
  solver's `Options`, so `verbosity` finally reaches it. `verbosity = 0` silences only
  SimpleSolvers, where a `NullLogger` also swallowed unrelated failures.
* `@test_nowarn` tripwires are added around the converging variational and Hamilton-Pontryagin
  convergence calls, now that which orbit warns no longer depends on platform floating-point
  details.
* The SPARK `@test_broken` cases now assert the failure mechanism where it is unambiguous:
  structurally singular stage systems assert `@test_throws SingularException`, order-deficient
  and unstable methods assert `converged`, stalling solves assert `stalled`. Marginally singular
  cases, which converge or zero-pivot depending on rounding, stay `@test_broken`.
* `VSPARK(SPARKLobattoIIIBIIIA(2))`, formerly a singular `@test_broken`, converges under
  SimpleSolvers 0.10 and is promoted to `@test`. See Open Issues — its solve still stalls well
  above the tolerance it was asked for.
* Every magnitude and error tolerance is normalised to the tightest {1,2,4,8}×10ⁿ strictly above
  the freshly measured value; dropping the "5" mantissa makes the powers-of-two grid guarantee
  measured < TOL ≤ 2 × measured.


## 0.16.10

### Breaking Changes

* Requires GeometricProblems 0.8. Every dependency gains a compat entry, and the test and docs
  dependencies are bounded where they are resolved.

### Fixes

* **SLRK null-vector term.** The null-vector multiplier was added to both the momentum-stage row
  and the primary-constraint row. The first lives in Z-space (P = p + h·Z) so it carries an extra
  factor h, and the two combined to (1-h)·μ·d_i/b_i. The stage Jacobian was therefore exactly
  singular at Δt = 1 and ill-conditioned near it — cond(J) 1.5e2 → 2.2e3 → 2.3e4 → 1.6e11 as
  Δt → 0.9, 0.99, 0.999, 1.0, now flat at ~47. No other SPARK integrator does this. Present since
  the original implementation, and behaviour-neutral at usable step sizes: trajectories unchanged
  to ≤ 2 ulp.
* `SLRKLobattoIIICbarC` was registered under the same name symbol as `SLRKLobattoIIICCbar`.
* The SLRK docstring was a verbatim copy of the `VSPARKsecondary` one and described a different
  scheme. Rewritten from the code and the manuscript, including the requirement that the
  `LDAEProblem`'s `f` be the full dL/dq — the opposite convention to `VSPARKsecondary`, previously
  undocumented and a silent source of wrong results.
* **DVRK traits.** `order`, `issymmetric` and `issymplectic` called an undefined
  `tableaus(method)` and threw `UndefVarError` on every `DVRK` instance. This is why the method
  table reported `missing` for DVRK and why its convergence tests had to pass `expected =`
  explicitly.
* **The DVRK tableau invertibility check false-positived on well-conditioned tableaus.** `det` is
  not scale-invariant and the determinant of an RK coefficient matrix shrinks rapidly with the
  number of stages, so `abs(det(a)) ≤ eps^(3/4)` flagged `Gauss(10)` and up as singular
  (det = 1.5e-12 at cond = 1.2e2). Replaced by `rank(Matrix(a)) < s`, which separates Gauss (full
  rank) from LobattoIIIA/IIIB (rank s-1, cond ≥ 6e17) cleanly and works for Float32 and BigFloat
  tableaus too.
* **The even-dimension guard is widened.** `DVIA`, `DVIB`, `CMDVI` and `CTDVI` fail on odd D
  exactly as `DVRK` did — `div(D,2)` dropped a component silently, and for D = 1 left the
  nonlinear system underdetermined. The guard moves to `check_dvi_dimension` and is called from
  all three cache constructors, so all five methods now give the same `ArgumentError` instead of
  a `SingularException`.
* Minor fix in the initial guess for `CTDVI`; the SPARK `show` methods are fixed and the show
  tests now assert their titles.
* `solversize` becomes one function with one definition.

### Documentation

* **DVRK's order-2s claim holds only within a gauge class.** DVRK requires L = ϑ(q)·q̇ − H(q)
  with d/2 components of ϑ vanishing identically; ϑ is only defined up to an exact one-form, and
  the gauge decides whether a given problem satisfies that hypothesis. Every existing DVRK test
  used `LotkaVolterra2d`, whose gauge has ϑ₂ ≠ 0 and is therefore outside the class. In class
  `DVRK(Gauss(s))` attains the full order 2s; out of class it stays convergent at s. The same
  split shows up in symplecticity: the defect sits at the finite-difference floor in class, and
  grows with h out of class. The "order reduction on degenerate Lagrangians" previously recorded
  as a property of the method was a testing artefact.
* The hypotheses under which DVRK is symplectic are documented and checked: the tableau
  symplecticity condition and an invertible coefficient matrix, an even-dimensional configuration
  space, and p₀ = ϑ(q₀). `DVRK(RadauIIA(s))` and `DVRK(LobattoIIIA(s))` now warn rather than
  silently producing a non-symplectic method. Note that the vanishing-components condition and
  the invertibility of ∂ϑ_μ/∂q^ν are *separate* conditions; earlier prose folded one into the
  other.
* A full SLRK section in `docs/src/integrators/spark.md`: scheme, ω construction, null vector,
  constructor table, gauge caveat, and what the family does and does not preserve.
* The verification report is published as a documentation page (`docs/src/audit.md`) rather than
  living in the repository root.
* `scripts/` gains `dvrk_convergence.jl`, `dvrk_symplecticity.jl`,
  `projected_vprk_symplecticity.jl`, `slrk_verification.jl` and
  `vspark_projection_symplecticity.jl`, which reproduce every number in the report.

### Findings

Three negative results, recorded in `docs/src/audit.md` and carried into Open Issues below:

* **SLRK is not symplectic.**
* **The VSPARK projection methods are not empirically symplectic either.**
* **The midpoint projection is not symplectic**, and `VPRKpSymplectic` is the same map as
  `VPRKpStandard`.

### Continuous Integration

* Coverage is computed in a single job rather than in all twelve matrix jobs.


## 0.16.9

### New Features

* `IRK3`, a fully implicit Runge-Kutta method.


## 0.16.8

### Breaking Changes

* Requires GeometricProblems 0.7.
* The five DGVI variants share one abstract method type, one superset coefficient block, one
  pruned cache and a common integrator layer, which removes 1714 lines net while taking the
  family from zero working variants to five.

### New Features

* DGVI, FLRK and PGLRK are ported to the method-based `GeometricIntegrator` architecture,
  registered as methods, documented, and covered by the same static-plus-dynamic verification
  standard as the rest of the package. `Discontinuity` and `PathIntegral` are documented.

### Fixes

Nine defects, four of them numerical:

* `CoefficientsPGLRK` could not construct at all: `new(...)` passed 11 arguments to a 14-field
  struct, since `@CoefficientsRK` gained â/b̂/ĉ, so P landed in â and the Q matrix in
  `b̂::Vector`. `Legendre` was also never imported.
* FLRK took its stage force from the projection field g = (∇ϑ)ᵀv instead of f = (∇ϑ)ᵀv − ∇H, so
  the momentum update was missing −∇H. Reverting the fix degrades max|p − ϑ(q)| from 1E-15 to
  9.9E-2 while leaving q correct, which is why the old q-only test never caught it.
* FLRK as an `RKMethod` would have been silently replaced by a plain IRK by
  `initmethod(::RKMethod, …)`; it is now an `LODEMethod`.
* `VPRKpTableau` referenced unbound names and needed a non-dependency (NLsolve); rewritten with
  the multipliers folded into one coupled Newton system.
* `CoefficientsPGLRK(2)` is inconsistent by construction and is now rejected.
* `VPRKpTableau` needs s ≥ D+1 to fit its multipliers and s ≥ D+2 for full order.
* `DGVI`/`DGVIP0`/`DGVIP1` are capped at order 2⌊s/2⌋ by their nodal-value flux.
* The disabled DGVI tests used a regular Lagrangian, on which DGVI's closure row collapses to
  q − p and the Jacobian is singular; they now use degenerate ones.
* The PGLRK symplecticity claim is corrected.

Verified afterwards: FLRK reaches order 2s in both q and p; PGLRK conserves energy to 3.6E-15
against Gauss's 7.3E-10 on a nonlinear problem; `VPRKpTableau` enforces the Dirac constraint to
1E-15 and recovers the order plain VPRK loses on degenerate Lagrangians; DGVIPI and DGVIEXP reach
the full order 2s.


## 0.16.7

### Fixes

* **`McLachlan4` was order 2, not 4.** The coefficients were composed as φ then adjoint, where
  McLachlan 1995 eq. 1.8 requires the adjoint first. The coefficients themselves are correct.
  The existing accuracy tolerance tightens 5E-4 → 5E-8.
* **HSPARK-secondary momentum coefficients** `a_p_2`/`a_p_3` were s×s but indexed over the σ
  projective stages, giving a `BoundsError`. Rebuilt as the s×σ conjugate-symplectic partners of
  `α_q_2`/`α_q_3`.
* **HSPARK-secondary null-vector** residual and component code was commented out while the cache
  still allocated the μ unknown, leaving an unconstrained Jacobian row and a `SingularException`.
  Re-enabled, matching the working VSPARK-secondary. A deeper singularity remains in its ω
  secondary-constraint block, so the EXPERIMENTAL family stays `@test_broken`.
* **HSPARKsecondary initial guess** built its NamedTuple with `v`/`f` rather than the solution
  derivative fields `q̇`/`ṗ` that every other SPARK integrator uses, so `solutionstep!` could not
  consume it (`FieldError` on hdae problems).
* δ-constraint residual row index R-1 → i in `integrators_hspark.jl` and
  `integrators_hspark_primary.jl` — neutral for P = 1, correct for P > 1.
* The momentum (p) error checks were NaN because `relative_maximum_error(…).p` divided 0/0 at the
  harmonic oscillator's p(0) = 0. Fixed upstream in GeometricSolutions 0.6.5; the checks are
  re-enabled.
* `KraaijevangerSpijker` is order 1, not 2 (RungeKutta 0.5.22 corrects the attribute; the method
  genuinely satisfies only the order-1 conditions, Σᵢbᵢcᵢ = 2 ≠ 1/2).
* The VPRK docstring's symplecticity condition is corrected to the general barred form.

### New Features

* `Yoshida6` (6th order, SS m=7) and `Yoshida8` (8th order, SS m=15) symmetric composition
  methods, extending the splitting methods beyond 4th order. Coefficients verified to high
  precision against Yoshida 1990 and McLachlan 1995 Table 2.

### Documentation

* New pages for the degenerate variational integrators (`dvi.md`: DVIA/DVIB/CMDVI/CTDVI + DVRK)
  and the Hamilton-Pontryagin-Galerkin framework (`hpg.md`), the latter re-enabled in `make.jl`;
  the CGVI page is enabled too. `spark.md` is expanded with the construction and the
  order/stability caveats. Stage-time and summation-index typos fixed in `rk.md`.

### Tests

* `test/verification/`: a reusable convergence and energy harness plus per-family convergence
  tests (rk, prk, splitting, variational, galerkin, dvi, hpi, projection, spark), wired into
  `runtests.jl` — 64 SPARK order assertions and 11 recorded deficiencies among them.
* Roughly 30 previously-commented VSPARK/HSPARK cases are re-enabled with honest tolerances, and
  the genuinely broken ones recorded as `@test_broken` with root causes rather than tuned away.
  Most SPARK non-convergence is an inherent method property, not a bug: symplectic plus
  constraint-at-solution reduces order or diverges; R(∞) = (-1)^(s+1) ≠ 1 drops GLVPRK and
  HPARKGLRK from 2s to 2 at s = 2; coinciding tableau pairs give a singular stage system at s = 2.
* Error bounds more than an order of magnitude looser than the measured error are tightened, from
  measurement.


## 0.16.6

### Breaking Changes

* Updates for GeometricIntegratorsBase 0.4.0, whose `SolutionStep` `reset!` takes a time rather
  than a timestep.


## 0.16.5

* GeometricProblems 0.7 in the test extras.


## 0.16.4

### Breaking Changes

* Requires SimpleSolvers 0.9: `NewtonMethod` is replaced by `Newton`, following the new naming
  upstream, and the default linesearch becomes `StrongWolfe`.

### Tests

* Some problematic SPARK tests are disabled and the remainder switched to the default solver
  settings.


## 0.16.3

### Breaking Changes

* Adapts to the removal of the dimension type parameter in `Cache`
  (GeometricIntegratorsBase 0.3); requires Parameters 0.12 or 0.13.

### Fixes

* An `IntegratorCacheSPARK` type parameter mismatch in `integrators_spark_parameters.jl`.
* The `cache.t̄`/`q̄`/`p̄` assignments are removed from `GeometricBase.reset!` for
  `IntegratorCacheSPARK`.

### Tests

* Tests for the Radau and Lobatto integrators.


## 0.16.2

### Documentation

* Cleanup in the documentation.


## 0.16.1

### Documentation

* Documentation fixes.


## 0.16.0

### Breaking Changes

* Requires GeometricBase 0.14, GeometricEquations 0.21, GeometricSolutions 0.6,
  GeometricIntegratorsBase 0.2 and PrettyTables 2 or 3.
* Runge-Kutta methods account for the precision of the solution, and the tableaus become
  type-dependent.

### Documentation

* Plots in the documentation are replaced by Makie.

### Tests

* Test dependencies are reorganised into workspaces, and `test/Project.toml` is checked in.


## 0.15.5

### Breaking Changes

* Requires SimpleSolvers 0.7.5 and the corresponding GeometricIntegratorsBase release.


## 0.15.4

### Breaking Changes

* Admits PrettyTables 3 alongside 2.

### Continuous Integration

* CI updated for Julia 1.13.


## 0.15.3

### Breaking Changes

* Requires SimpleSolvers 0.7.


## 0.15.2

### Breaking Changes

* Requires SimpleSolvers 0.6.

### Fixes

* Imports and dependencies cleaned up; a compat entry added for GeometricProblems; the missing
  `base.md` added to the documentation.


## 0.15.1

### Fixes

* Adapts to the initial guess fixes in GeometricIntegratorsBase, and fixes the initial guess for
  the IRK implicit method.
* Removes the obsolete `solvers.jl`.


## 0.11.0

### Breaking Changes

* Rename `AtomicSolution` to `SolutionStep`
* Disable `Simulation` functionality until `EnsembleSolution` is added to [GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl)

### New Features


### Documentation

* Include documentation of [GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl) and [GeometricSolutions.jl](https://github.com/JuliaGNI/GeometricSolutions.jl)


## 0.10.0

### Breaking Changes

* Refactor `TimeSeries`, `DataSeries` and `Solution` and move to [GeometricSolutions.jl](https://github.com/JuliaGNI/GeometricSolutions.jl)
* Adapt Solution HDF5 interface to default Julia argument order and naming conventions
* Extract HDF5 functionality from Solutions into separate data structure
* Remove parallel Solution types


## 0.9.0

### Breaking Changes

* Move `HermiteInterpolation` to Integrators and remove `Interpolation` sub-package
* Move `Equations` submodule to GeometricEquations.jl
* Move `Common`, `Config` and `Utils` submodules to [GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl)
* Move `TimeSeries`, `DataSeries` and `Solution` from `Solutions` types to [GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl)
* Remove parallel DataSeries and Solution types

### New Features

* Implement first and second order Degenerate Variational Integrators (DVIs)
* Add tests for extrapolation methods

### Fixes

* Bugfixes in implicit equations
* Bugfixes in extrapolation methods
* Bugfixes in initial guesses
* Bugfixes in VPRK and VSPARK initialisation
* Bugfixes in `TimeSeries` `getindex` methods

### Documentation

* Add missing docstrings in various places and remove superficial docstrings


## 0.8.0

### Breaking Changes

* Use RungeKutta.jl for most tableaus and coefficients
* Move stochastic integrators to separate package
* Rewrite of most equation types
* Rename `VODE` and `VDAE` to `LODE` and `LDAE` for consistency with `HODE` and `HDAE`
* Add optional fields for the secondary constraint to all *DAE equations

### New Features

* Allow for arbitrary data structures as states (still experimental and not fully supported)
* Add `convert` methods for `PODE` and `HODE` to `ODE` and `SODE`

### Fixes

* Countless minor bugfixes

### Documentation

* Add theoretical background for variational integrators, Runge-Kutta and splitting methods
* Add references for most methods


## 0.7.0

* Use CompactBasisFunctions.jl instead of BasisFunctions submodule
* Use QuadratureRules.jl instead of Quadratures submodule
* Use SimpleSolvers.jl instead of Solvers submodule
* Use GeometricProblems.jl instead of TestProblems submodule


## 0.6.2

* Bugfix release


## 0.6.1

* Bugfix release


## 0.6.0

### Breaking Changes

* Revise tableaus: align constructor names with RungeKutta.jl

### New Features

* Add new Runge-Kutta tableaus
* Generalise Lobatto and Radau tableaus to arbitrary number of stages
* Extend documentation on integrators and tableaus


## 0.5.1

* Update documentation
* Fix HDF5 v0.14 deprecations


## 0.5.0

* Moved repository to JuliaGNI
* Moved CI from Travis to GitHub

### Breaking Changes

* Functions for initial guesses are now called v̄ and f̄ and can be prescribed separately from v and f in PDAE, HDAE, etc.
* Rename SPARK tableau constructors and unify distinct constructors for Lobatto tableaus with different number of stages

### New Features

* Implement SPARK integrator for index-two DAEs
* Implement infrastructure for storing internal variables and solver output to atomic solutions
* Store internal variables of SPARK and VPRK integrators in atomic solution
* Add various five-stage Lobatto tableaus
* Add and clean up SPARK tableaus and add docstrings
* Add functions for checking symplecticity conditions of SPARK tableaus
* Add Aqua.jl tests

### Fixes

* Fix initial guess warnings in tests by prescribing proper functions for v̄ and f̄ in example problems
* Fix update_multiplier() method for SPARK integrators


## 0.4.1

### New Features

* Atomic solutions can now store a NamedTuple of internal variables of the integrator, including nonlinear solver output
* Output of internal variables has been added to VPRK integrators
* Add Gauss-Legendre tableaus for implicit partitioned Runge-Kutta methods

### Fixes

* Revision of integrator type hierarchy


## 0.4.0

### New Integrators

* Runge-Kutta integrators for implicit ODEs (`FIRKimplicit` and `SRKimplicit`)
* Variational Partitioned Runge-Kutta integrator with projection based on internal stages

### Fixes

* Computation of initial guess in *all* implicit integrators
