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
