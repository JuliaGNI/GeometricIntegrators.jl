using GeometricIntegrators
using GeometricProblems.HarmonicOscillator
using Test

import GeometricBase: coefficients
import GeometricIntegratorsBase

sode = sodeproblem()
ref = exact_solution(odeproblem())

sode1 = SubstepProblem(sode, one(timestep(sode)), 1)
sode2 = SubstepProblem(sode, one(timestep(sode)), 2)

@test_nowarn GeometricIntegrator(sode1, ExactSolution())
@test_nowarn GeometricIntegrator(sode2, ExactSolution())

# Each splitting method with the number of its stages on a problem with two pieces, after adjacent
# stages of one piece are merged, and a bound of its error.
for (m, nstages, bound) in (
    (LieA(), 2, 4E-2),
    (LieB(), 2, 4E-2),
    (Strang(), 3, 8E-4),
    (Marchuk(), 3, 8E-4),
    (StrangA(), 3, 8E-4),
    (StrangB(), 3, 4E-4),
    (McLachlan2(), 5, 4E-5),
    (McLachlan4(), 11, 8E-9),
    (TripleJump(), 7, 2E-6),
    (SuzukiFractal(), 11, 8E-8),
    (Yoshida6(), 15, 8E-10),
    (Yoshida8(), 31, 8E-14)
)
    @testset "$(nameof(typeof(m)))" begin
        @test length(Splitting(m, sode).c) == nstages

        ssol = integrate(sode, m)
        @test relative_maximum_error(ssol, ref).q < bound

        ssolc = integrate(sode, Composition(m))
        @test relative_maximum_error(ssol, ssolc).q < 64 * eps()
    end
end

ssol1 = integrate(sode, Strang())
ssol2 = integrate(sode, StrangA())
ssol3 = integrate(sode, StrangB())
@test ssol1.q.d ≈ ssol2.q.d atol=1e-14
@test ssol1.q.d ≈ ssol3.q.d atol=1e-3

ints_glrk1 = (Gauss(1), Gauss(1))
ints_erk4 = (RK4(), RK4())

sint = Composition(ints_erk4, LieA())
ssol = integrate(sode, sint)
@test relative_maximum_error(ssol, ref).q < 4E-2

sint = Composition(ints_glrk1, Strang())
ssol = integrate(sode, sint)
@test relative_maximum_error(ssol, ref).q < 8E-4

function nsubints(problem, method)
    length(GeometricIntegratorsBase.subints(
        GeometricIntegrator(problem, method)))
end

# the substeps of an approximate method are not merged
@test nsubints(sode, Composition(ints_glrk1, Strang())) == 4
@test nsubints(sode, Composition(ints_glrk1, TripleJump())) == 12

@testset "Composition on a problem with one vector field" begin
    ode = odeproblem()
    @test nsubints(ode, Composition(ImplicitMidpoint(), TripleJump())) == 3
    @test_throws r"^ArgumentError: the tableau StrangSplittingA is for a problem with 2 pieces, got 1$" GeometricIntegrator(
        ode, Composition(ImplicitMidpoint(), StrangA()))
end

# the oscillator q̇₁ = q₂, q̇₂ = -q₁ with data and times in `T`, split into its two equations
function oscillator(::Type{T}) where {T}
    v₁ = (v, t, q, params) -> (v[1] = q[2]; v[2] = 0)
    v₂ = (v, t, q, params) -> (v[1] = 0; v[2] = -q[1])
    q₁ = (q, t, q̄, t̄, params) -> (q[1] = q̄[1] + (t - t̄) * q̄[2]; q[2] = q̄[2])
    q₂ = (q, t, q̄, t̄, params) -> (q[1] = q̄[1]; q[2] = q̄[2] - (t - t̄) * q̄[1])
    SODEProblem((v₁, v₂), (q₁, q₂), (zero(T), one(T)), one(T) / 8, T[1, 0])
end

@testset "Number type of the problem: $(T)" for T in (Float32, Float64, BigFloat)
    problem = oscillator(T)
    splitting = GeometricIntegratorsBase.initmethod(TripleJump(), problem)
    @test eltype(coefficients(splitting).c) === T

    sol = integrate(problem, TripleJump())
    @test eltype(sol.q[end]) === T
    @test maximum(abs, sol.q[end] - [cos(one(T)), -sin(one(T))]) < 1E-4
end
