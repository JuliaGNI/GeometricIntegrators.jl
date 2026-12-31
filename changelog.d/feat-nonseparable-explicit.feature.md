* **Add three explicit integrators for nonseparable Hamiltonians: `Tao`, `Pihajoki` and `RidgeSplitting`.**
  `Tao(ω, splitting = Strang())` and `Pihajoki()` integrate a `HODEProblem` in an extended phase
  space with a copy of the state, from the exact flows of `H(q, p̃)` and `H(q̃, p)`, bound by Tao's
  rotation or by Pihajoki's exchange of momenta. `RidgeSplitting(W, dϕ, splitting = Strang())`
  composes the exact shear flows of a Hamiltonian written as a sum of ridge functions
  `ϕᵢ(wᵢᵀ z)`, and is symplectic in `(q, p)`. `TripleJump()` gives order four for `Tao` and
  `RidgeSplitting`.
