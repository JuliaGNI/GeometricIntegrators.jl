using GeometricIntegrators
using GeometricIntegrators.Integrators: ProjectionIntegrator, integrate_step!,
                                        initial_guess!,
                                        method as integrator_method
using GeometricIntegratorsBase: compute_vectorfields!, current, history, parameters,
                                problem,
                                reset!, solutionstep
using GeometricProblems.LotkaVolterra2d: iodeproblem
using Test

# The bytes a step of a projected integration allocates in its own code: the initial guess, the
# projection's nonlinear solve and the update, without what `integrate!` adds around them. The
# figure is the difference between runs of 100 and of 10 steps, so the allocations of the first
# call drop out. On this problem a solver state built in every step costs 672 bytes per step, and
# a tableau built in every residual costs megabytes.
function steps!(solstep, int, t, Δt, n)
    for _ in 1:n
        t += Δt
        reset!(solstep, t)
        initial_guess!(current(solstep), history(solstep), parameters(solstep), int)
        integrate_step!(current(solstep), history(solstep), parameters(solstep), int)
        compute_vectorfields!(current(solstep), problem(int))
    end
    return t
end

function bytes_per_step(method)
    prob = iodeproblem()
    int = GeometricIntegrator(prob, method)
    solstep = solutionstep(int, initialstate(prob))
    Δt = timestep(prob)
    q₀ = copy(current(solstep).q)
    t = steps!(solstep, int, 0.0, Δt, 2)
    moved = current(solstep).q != q₀
    b10 = @allocated steps!(solstep, int, t, Δt, 10)
    b100 = @allocated steps!(solstep, int, t, Δt, 100)
    (moved = moved, bytes = (b100 - b10) / 90)
end

@testset "$(rpad("Bytes per step of the projection integrators",80))" begin
    for method in (SymmetricProjection(VPRKGauss(2)), MidpointProjection(VPRKGauss(2)),
        PostProjection(VPRKGauss(2)), SymplecticProjection(VPRKGauss(2)),
        VariationalProjectionOnP(VPRKGauss(2)))
        int = GeometricIntegrator(iodeproblem(), method)
        @test int isa ProjectionIntegrator
        # the parent holds its tableau; a named `VPRKGauss` would build it in every residual
        @test parent(integrator_method(int)) isa VPRK
        result = bytes_per_step(method)
        @test result.moved
        # 16 bytes per step is the quantum of the figure on Windows, far below a solver state
        @test result.bytes < 16
    end
end
