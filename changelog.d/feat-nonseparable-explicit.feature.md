* **Add two explicit integrators for nonseparable Hamiltonians: `Tao` and `Pihajoki`.**
  `Tao(ω, splitting = Strang())` and `Pihajoki()` integrate a `HODEProblem` in an extended phase
  space with a copy of the state, from the exact flows of `H(q, p̃)` and `H(q̃, p)`, bound by Tao's
  rotation or by Pihajoki's exchange of momenta. `TripleJump()` gives order four for `Tao`.
