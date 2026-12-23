using GeometricIntegrators
using GeometricIntegrators.Integrators: ProjectionIntegrator, integrate_step!,
                                        initial_guess!,
                                        method as integrator_method
using GeometricIntegratorsBase: compute_vectorfields!, current, history, parameters,
                                problem,
                                reset!, solutionstep, state
using GeometricProblems.LotkaVolterra2d: iodeproblem
using Test

include(joinpath(@__DIR__, "..", "helpers", "allocations.jl"))

struct ControlledAlloc{N}
    calls::Base.RefValue{Int}
    alloc_on::NTuple{N, Int}
    sink::Base.RefValue{Vector{Float64}}
end

function (c::ControlledAlloc)()
    k = (c.calls[] += 1)
    if k in c.alloc_on
        c.sink[] = Vector{Float64}(undef, 16)
    end
    return nothing
end

struct KwRecorder
    calls::Base.RefValue{Int}
    all_matched::Base.RefValue{Bool}
    last_args::Base.RefValue{Tuple{Int, Int, Int, Int}}
    sink::Base.RefValue{Vector{Float64}}
end

function (r::KwRecorder)(x::Int, y::Int; a::Int = 0, n::Int = 0)
    r.calls[] += 1
    r.last_args[] = (x, y, a, n)
    if !(x == 10 && y == 20 && a == 2 && n == 7)
        r.all_matched[] = false
        r.sink[] = Vector{Float64}(undef, 16)
    end
    return nothing
end

@testset "$(rpad("min_allocated",80))" begin
    @test min_allocated(collect, 1:4) > 0
    always = ControlledAlloc(Ref(0), (1, 2, 3, 4, 5, 6), Ref(Float64[]))
    @test min_allocated(always) > 0
    @test always.calls[] == 6

    guard = ControlledAlloc(Ref(0), (), Ref(Float64[]))
    @test_throws r"^ArgumentError: min_allocated requires n >= 1, got 0$" min_allocated(0, guard)
    @test guard.calls[] == 0
    @test_throws r"^ArgumentError: min_allocated requires n >= 1, got -3$" min_allocated(-3, guard)
    @test guard.calls[] == 0

    warm = ControlledAlloc(Ref(0), (1,), Ref(Float64[]))
    @test min_allocated(1, warm) == 0
    @test warm.calls[] == 2

    spike_first = ControlledAlloc(Ref(0), (2,), Ref(Float64[]))
    @test min_allocated(spike_first) == 0
    @test spike_first.calls[] == 6

    spike_mid = ControlledAlloc(Ref(0), (4,), Ref(Float64[]))
    @test min_allocated(spike_mid) == 0
    @test spike_mid.calls[] == 6

    spike_last_default = ControlledAlloc(Ref(0), (6,), Ref(Float64[]))
    @test min_allocated(spike_last_default) == 0
    @test spike_last_default.calls[] == 6

    spike_last_explicit = ControlledAlloc(Ref(0), (4,), Ref(Float64[]))
    @test min_allocated(3, spike_last_explicit) == 0
    @test spike_last_explicit.calls[] == 4

    only_sixth = ControlledAlloc(Ref(0), (1, 2, 3, 4, 5), Ref(Float64[]))
    @test min_allocated(only_sixth) == 0
    @test only_sixth.calls[] == 6

    four_readings = ControlledAlloc(Ref(0), (1, 2, 3, 4, 5), Ref(Float64[]))
    @test min_allocated(4, four_readings) > 0
    @test four_readings.calls[] == 5

    only_fourth = ControlledAlloc(Ref(0), (1, 2, 3), Ref(Float64[]))
    @test min_allocated(3, only_fourth) == 0
    @test only_fourth.calls[] == 4

    kw_default = KwRecorder(Ref(0), Ref(true), Ref((0, 0, 0, 0)), Ref(Float64[]))
    @test min_allocated(kw_default, 10, 20; a = 2, n = 7) == 0
    @test kw_default.calls[] == 6
    @test kw_default.all_matched[]
    @test kw_default.last_args[] == (10, 20, 2, 7)

    kw_explicit = KwRecorder(Ref(0), Ref(true), Ref((0, 0, 0, 0)), Ref(Float64[]))
    @test min_allocated(3, kw_explicit, 10, 20; a = 2, n = 7) == 0
    @test kw_explicit.calls[] == 4
    @test kw_explicit.all_matched[]
    @test kw_explicit.last_args[] == (10, 20, 2, 7)
end

function restore!(dst, src)
    for i in eachindex(dst.state)
        copy!(state(dst, i), state(src, i))
    end
    return dst
end

# The bytes a step of a projected integration allocates in its own code: the initial guess, the
# projection's nonlinear solve and the update, without what `integrate!` adds around them. The
# figure is the difference between runs of 100 and of 10 steps, so any fixed per-call overhead
# drops out. On this problem a tableau built in every residual costs hundreds of kilobytes to
# megabytes per step.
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

# Reset the solution step and projection caches before each reading so every measured run
# integrates from the same initial condition without adding reset allocations.
function run_steps!(solstep, solstep₀, int, t, Δt, n)
    restore!(solstep, solstep₀)
    reset!(int)
    return steps!(solstep, int, t, Δt, n)
end

function bytes_per_step(method)
    prob = iodeproblem()
    int = GeometricIntegrator(prob, method)
    solstep = solutionstep(int, initialstate(prob))
    solstep₀ = deepcopy(solstep)
    Δt = timestep(prob)
    q₀ = copy(current(solstep).q)
    run_steps!(solstep, solstep₀, int, 0.0, Δt, 2)
    q₁ = copy(current(solstep).q)
    moved = q₁ != q₀
    run_steps!(solstep, solstep₀, int, 0.0, Δt, 2)
    repeatable = current(solstep).q == q₁
    reset_bytes = min_allocated(restore!, solstep, solstep₀) + min_allocated(reset!, int)
    b10 = min_allocated(run_steps!, solstep, solstep₀, int, 0.0, Δt, 10)
    b100 = min_allocated(run_steps!, solstep, solstep₀, int, 0.0, Δt, 100)
    (moved = moved, repeatable = repeatable, reset_bytes = reset_bytes,
        bytes = (b100 - b10) / 90)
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
        @test result.repeatable
        @test result.reset_bytes == 0
        # 16 bytes per step is the quantum of the figure on Windows, far below a tableau built in
        # every residual
        @test result.bytes < 16
    end
end
