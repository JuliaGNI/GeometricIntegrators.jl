using GeometricIntegrators
using GeometricIntegratorsBase
using LinearAlgebra: norm
using Test

include("../helpers/nonseparable_oscillator.jl")

state(sol, n) = vcat(sol.q[n], sol.p[n])

# one step of `method` from z = (q, p) with the time step h
function onestep(method, z, h)
    state(
        integrate(
            nso_problem(; timespan = (0.0, h), timestep = h, q₀ = z[1:1], p₀ = z[2:2]), method), 1)
end

# Jacobian of one step by central differences
function jacobian(method, z, h; ε = 1e-6)
    reduce(hcat,
        [(onestep(method, z + ε * e, h) - onestep(method, z - ε * e, h)) / (2ε)
         for e in ([1.0, 0.0], [0.0, 1.0])])
end

const J = [0.0 1.0; -1.0 0.0]

function symplecticity_defect(method, z, h)
    Dψ = jacobian(method, z, h)
    norm(Dψ' * J * Dψ - J)
end

@testset "$(rpad("Explicit methods for nonseparable Hamiltonians", 80))" begin
    @testset "Traits" begin
        @test order(Tao(20.0)) == 2
        @test order(Tao(20.0, TripleJump())) == 4
        @test order(Pihajoki()) == 2
        for m in (Tao(20.0), Pihajoki())
            @test isexplicit(m)
            @test !isimplicit(m)
            @test ishodemethod(m)
        end
        @test !issymplectic(Tao(20.0))
        @test !issymplectic(Pihajoki())
        # the momentum exchange follows the leapfrog on one side only
        @test !GeometricIntegrators.issymmetric(Pihajoki())
    end

    # the cache that the integrator builds has the type that `CacheType` declares
    @testset "Cache type" begin
        for method in (Tao(20.0), Pihajoki())
            int = GeometricIntegrator(nso_problem(), method)
            CT = GeometricIntegratorsBase.CacheType(
                Float64, GeometricIntegratorsBase.problem(int),
                GeometricIntegratorsBase.method(int))
            @test typeof(GeometricIntegratorsBase.cache(int)) === CT
            @test all(isconcretetype, fieldtypes(CT))
        end
    end

    # agreement with an implicit reference: Gauss(6) with Δt = 10⁻³, at T = 10 and Δt = 0.0025
    @testset "Agreement with Gauss(6)" begin
        ref = integrate(nso_problem(; timestep = 1e-3), Gauss(6))
        zref = state(ref, lastindex(ref.q))
        prob = nso_problem(; timestep = 0.0025)
        for (method, tol) in ((Tao(20.0), 1e-4),
            (Tao(20.0, TripleJump()), 2e-6),
            (Pihajoki(), 1e-4))
            sol = integrate(prob, method)
            @test norm(state(sol, lastindex(sol.q)) - zref) < tol
        end
    end

    # Tao's and Pihajoki's methods are not symplectic in (q, p)
    @testset "Symplecticity of one step" begin
        for z in ([-3.0, 0.0], [0.5, 1.2], [1.0, -2.0])
            @test symplecticity_defect(Tao(20.0), z, 0.1) > 1e-4
            @test symplecticity_defect(Pihajoki(), z, 0.1) > 1e-4
        end
    end

    # the energy error of Tao's method and of Pihajoki's method stays bounded up to T = 1000,
    # with no growth from the first half of the run to the second
    @testset "Energy behaviour" begin
        prob = nso_problem(; timespan = (0.0, 1000.0), timestep = 0.05)
        H₀ = nso_hamiltonian(0.0, [-3.0], [0.0], nothing)
        for (method, tol) in ((Tao(20.0), 0.1), (Pihajoki(), 0.2))
            sol = integrate(prob, method)
            ΔH = [abs(nso_hamiltonian(0.0, sol.q[n], sol.p[n], nothing) - H₀)
                  for n in eachindex(sol.q)]
            n½ = length(ΔH) ÷ 2
            @test maximum(ΔH) < tol
            @test maximum(ΔH[(n½ + 1):end]) ≤ 1.01 * maximum(ΔH[1:n½])
        end
    end

    # a second run of the same integrator clones the state again and gives the same solution
    @testset "Repeated runs" begin
        prob = nso_problem(; timespan = (0.0, 1.0), timestep = 0.1)
        for method in (Tao(20.0), Pihajoki())
            int = GeometricIntegrator(prob, method)
            sol₁ = integrate(int)
            sol₂ = integrate(int)
            @test sol₁.q[end] == sol₂.q[end]
            @test sol₁.p[end] == sol₂.p[end]
        end
    end
end
