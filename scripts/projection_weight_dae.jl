# The projection weight of the symmetric projection on a DAE: R∞ = 1 and R∞ = -1 against the
# default.
#
#     julia --project=scripts scripts/projection_weight_dae.jl
#
# The symmetric projection multiplies the second of its two weights by the projection parameter
# R∞. A parameter given as the keyword `R∞` is used as given. Without the keyword the method takes
# R(∞) of the tableau, computed by `projection_parameter`, which is -1 for the Gauss methods with
# an odd number of stages s, and on a `DAEProblem` the integrator replaces this default by 1 when
# it is built (#293). This script integrates two DAEs with `SymmetricProjection(Gauss(s))` for
# s = 1 and 3, with R∞ = 1, with R∞ = -1 and with the default, over the timespan (0, 1), and
# prints one table per problem. Each row names the parameter that the integrator uses:
#
# 1. The DAE of `test/projections/projections_tests.jl`, the harmonic oscillator with its energy
#    as constraint (`GeometricProblems.HarmonicOscillator.daeproblem`). The reference is the exact
#    solution on the same time grid. Gauss(1) starts at the step size of the test, Δt = 0.1;
#    Gauss(3) starts at Δt = 1, so that its error stays above the round-off level of about 1e-14
#    down to the smallest step size.
#
# 2. The Lotka-Volterra DAE (`GeometricProblems.LotkaVolterra2d.daeproblem`), whose state is
#    (q, v) with q̇ = v, v̇ = λ and the constraint v = v(q), which is not quadratic. The vector
#    field (v, 0) without the multiplier is integrated exactly by every consistent Runge-Kutta
#    method, so the rows of Gauss(1) and Gauss(3) measure the projection only. The script
#    passes the initial multiplier λ₀ = zeros(2), one component per constraint: in
#    GeometricProblems 0.10.2 the default λ₀ of the problem has the four components of the
#    state, and the projection then throws a `SingularException`. No exact solution exists. The
#    reference is q of `LotkaVolterra2d.odeproblem` with the same initial q, integrated with
#    Gauss(4) at 1/8 of the step size of the row and sampled at every 8th point. Below the table
#    the script prints the largest relative difference between this reference and one at 1/16 of
#    the step size, over the step sizes of the table. Both methods start at Δt = 0.1.
#
# For each method and weight the tables print, per step size Δt, the relative maximum error of q
# against the reference on the same time grid (of the first two components of the state for
# Lotka-Volterra), the observed order between consecutive step sizes, the maximum constraint
# residual |ϕ| over the run, the maximum |λ| of the multiplier of the projection over the steps
# of the run, and the number of warnings "history[1] and history[2] are identical" of the Hermite
# extrapolation in the run. The script counts these warnings and does not print them; it passes
# every other log message on. The projection does not write λ into the solution, whose λ stays
# zero, so the script reads λ from the solution vector of the nonlinear solver after each
# projection step.
#
# A run in which a projection step does not converge makes its row "no convergence", with the
# status of the solver at the first such step; a run with a non-finite solution does the same.
# Every other row is a run whose solver converged at every step. The tolerances of the solver are
# the defaults.

using GeometricIntegrators
using GeometricIntegrators.Integrators: SymmetricProjectionIntegrator, cache, method,
                                        nlsolution, split_nlsolution
using GeometricIntegratorsBase
using GeometricProblems: GeometricProblems, LotkaVolterra2d
using GeometricProblems.HarmonicOscillator
using Logging
using Printf
using RungeKutta
using SimpleSolvers

# The timespan of the Lotka-Volterra runs and of their reference.
const LV_TIMESPAN = (0.0, 1.0)

# The components of the Lotka-Volterra state that hold q.
const LV_Q = 1:2

# The ratio of the step size of a row to the step size of its reference.
const LV_REFINE = 8

"""
The Lotka-Volterra DAE at step size `Δt`, with the initial multiplier `zeros(2)`, one component
per constraint.
"""
function lotka_volterra_dae(Δt)
    LotkaVolterra2d.daeproblem(vcat(LotkaVolterra2d.q₀, LotkaVolterra2d.v₀), zeros(2);
        timestep = Δt, timespan = LV_TIMESPAN)
end

"""
The reference of the Lotka-Volterra DAE at step size `Δt`: the times and the values of q of
`LotkaVolterra2d.odeproblem`, integrated with Gauss(4) at step size `Δt / refine` and sampled at
every `refine`-th point, so on the time grid of step size `Δt`.
"""
function lotka_volterra_reference(Δt; refine = LV_REFINE)
    ode = LotkaVolterra2d.odeproblem(LotkaVolterra2d.q₀; timestep = Δt / refine,
        timespan = LV_TIMESPAN)
    ref = integrate(ode, Gauss(4))
    n = collect(eachindex(ref.t))[begin:refine:end]
    (t = [ref.t[i] for i in n], q = [copy(ref.q[i]) for i in n])
end

"""
The relative maximum error of the q components `LV_Q` of the solution `sol` against
`reference`, the maximum over the time points of `relative_maximum_error` at each point. Throws
where the time grids differ.
"""
function lotka_volterra_error(sol, reference)
    n = collect(eachindex(sol.t))
    length(n) == length(reference.t) ||
        throw(DimensionMismatch("$(length(n)) time points against $(length(reference.t))"))
    all(k -> isapprox(sol.t[n[k]], reference.t[k]; atol = 1e-12), eachindex(n)) ||
        throw(ArgumentError("the time grids of the solution and the reference differ"))
    maximum(k -> relative_maximum_error(sol.q[n[k]][LV_Q], reference.q[k]), eachindex(n))
end

"""
The largest relative difference between the references of the Lotka-Volterra DAE at `refine`
and at `2refine`, over the step sizes `steps`.
"""
function reference_difference(steps; refine = LV_REFINE)
    maximum(steps) do Δt
        coarse = lotka_volterra_reference(Δt; refine = refine)
        fine = lotka_volterra_reference(Δt; refine = 2refine)
        maximum(k -> relative_maximum_error(coarse.q[k], fine.q[k]), eachindex(coarse.q))
    end
end

const OSCILLATOR = (
    title = "HarmonicOscillator.daeproblem, timespan (0, 1)",
    dae = Δt -> HarmonicOscillator.daeproblem(timestep = Δt),
    error = (sol, Δt) -> relative_maximum_error(sol.q,
        exact_solution(HarmonicOscillator.odeproblem(timestep = Δt)).q),
    methods = [
        (name = "Gauss(1)", method = Gauss(1), steps = 0.1 ./ 2 .^ (0:3)),
        (name = "Gauss(3)", method = Gauss(3), steps = 1.0 ./ 2 .^ (0:3))
    ])

const LOTKA_VOLTERRA = (
    title = "LotkaVolterra2d.daeproblem, λ₀ = zeros(2), timespan (0, 1)",
    dae = lotka_volterra_dae,
    error = (sol, Δt) -> lotka_volterra_error(sol, lotka_volterra_reference(Δt)),
    methods = [
        (name = "Gauss(1)", method = Gauss(1), steps = 0.1 ./ 2 .^ (0:3)),
        (name = "Gauss(3)", method = Gauss(3), steps = 0.1 ./ 2 .^ (0:3))
    ])

const PROBLEMS = [OSCILLATOR, LOTKA_VOLTERRA]

# The weights: `nothing` leaves the keyword out, so the projection takes its default.
const WEIGHTS = [1, -1, nothing]

# The status of the first projection step that does not converge in the current run.
const SOLVER_FAILURE = Ref{Union{Nothing, String}}(nothing)

# The maximum |λ| of the projection over the steps of the current run.
const MULTIPLIER = Ref(0.0)

function GeometricIntegratorsBase.check_solver_status(
        status, int::SymmetricProjectionIntegrator)
    if !SimpleSolvers.isconverged(status) && isnothing(SOLVER_FAILURE[])
        SOLVER_FAILURE[] = replace(sprint(show, status), "\n" => " ")
    end
    # the solution vector of the projection holds the projected q, then λ
    _, x̃ = split_nlsolution(nlsolution(int), int)
    λ = @view x̃[(ndims(cache(int)) + 1):end]
    MULTIPLIER[] = max(MULTIPLIER[], maximum(abs, λ))
    return status
end

"""
A logger that counts the messages of the Hermite extrapolation whose text contains
"history[1] and history[2] are identical" and passes every other message to `parent`.
"""
mutable struct HermiteWarningCounter{L <: AbstractLogger} <: AbstractLogger
    parent::L
    count::Int
end

HermiteWarningCounter(parent) = HermiteWarningCounter(parent, 0)

function ishermitewarning(message)
    occursin("history[1] and history[2] are identical", string(message))
end

# the counter takes every warning, also where the parent takes only errors
function Logging.min_enabled_level(logger::HermiteWarningCounter)
    min(Logging.Warn, Logging.min_enabled_level(logger.parent))
end

Logging.shouldlog(::HermiteWarningCounter, args...) = true

function Logging.catch_exceptions(logger::HermiteWarningCounter)
    Logging.catch_exceptions(logger.parent)
end

function Logging.handle_message(logger::HermiteWarningCounter, level, message, args...;
        kwargs...)
    if ishermitewarning(message)
        logger.count += 1
    elseif level >= Logging.min_enabled_level(logger.parent) &&
           Logging.shouldlog(logger.parent, level, args[1:3]...)
        Logging.handle_message(logger.parent, level, message, args...; kwargs...)
    end
    nothing
end

"""
The maximum of |ϕ(t, q)| over every time point of `sol`, with the constraint ϕ of `problem`.
"""
function constraint_residual(problem, sol)
    ϕ = functions(problem).ϕ
    r = zero(sol.λ[begin])
    maximum(eachindex(sol.t)) do n
        ϕ(r, sol.t[n], sol.q[n], parameters(problem))
        maximum(abs, r)
    end
end

"""
The observed order between each step size and the one before it; `NaN` for the first step size
and where either error is `NaN`, as for a run that does not converge.
"""
function observed_orders(steps, errors)
    [n == firstindex(errors) ? NaN :
     log(errors[n - 1] / errors[n]) / log(steps[n - 1] / steps[n])
     for n in eachindex(errors)]
end

"""
The outcome of the run `sol` of `problem`: its number of steps, whether it converged, the
message of a run that did not, and for a run that did, the error `error(sol)`, the maximum
constraint residual and `multiplier`, the maximum |λ| of the run. `failure` is the status of the
solver at the first step that did not converge, or `nothing`. `warnings` is the number of
Hermite warnings of the run.
"""
function outcome(problem, sol, error, failure, multiplier, warnings)
    message = something(failure,
        all(n -> all(isfinite, sol.q[n]), eachindex(sol.t)) ? "" : "non-finite solution")
    converged = isempty(message)
    (steps = ntime(sol), converged = converged, message = message,
        error = converged ? error(sol) : NaN,
        residual = converged ? constraint_residual(problem, sol) : NaN,
        multiplier = converged ? multiplier : NaN, warnings = warnings)
end

"""
Integrate the DAE `problem.dae(Δt)` with `SymmetricProjection(basic)` at step size `Δt`, with
the projection parameter `R∞`, or with the default where `R∞` is `nothing`, and take the error
`problem.error(sol, Δt)`. The keywords go to the integrator, as options of its solver. Return
the fields of `outcome` and the field `weight`, the factor of the second projection weight that
the integrator uses. For the default this is the parameter after the integrator has resolved it
for the problem, not R(∞) of the method.
"""
function measure(problem, basic, R∞, Δt; options...)
    dae = problem.dae(Δt)
    projected = isnothing(R∞) ? SymmetricProjection(basic) :
                SymmetricProjection(basic; R∞ = R∞)

    SOLVER_FAILURE[] = nothing
    MULTIPLIER[] = 0.0
    logger = HermiteWarningCounter(current_logger())
    integrator = GeometricIntegrator(dae, projected; options...)
    sol = with_logger(() -> integrate(integrator), logger)
    weights = projection(method(integrator)).RU

    (weight = weights[2] / weights[1],
        outcome(dae, sol, s -> problem.error(s, Δt), SOLVER_FAILURE[], MULTIPLIER[],
            logger.count)...)
end

"""
Print the table of `problem` to `io`, one row per method, weight and step size, and return the
errors of the rows that converged.
"""
function print_table(io, problem, methods = problem.methods; options...)
    @printf(io, "%-9s %-19s %-10s %6s %-11s %6s %-11s %-11s %8s\n", "method", "weight",
        "Δt", "steps", "error", "order", "max |ϕ|", "max |λ|", "warnings")
    println(io, "-"^100)
    errors = Float64[]
    for m in methods, R∞ in WEIGHTS

        runs = [measure(problem, m.method, R∞, Δt; options...) for Δt in m.steps]
        orders = observed_orders(m.steps, [r.error for r in runs])
        for (Δt, r, o) in zip(m.steps, runs, orders)
            label = @sprintf("R∞ = %g%s", r.weight, isnothing(R∞) ? " (default)" : "")
            if r.converged
                push!(errors, r.error)
                @printf(io, "%-9s %-19s %-10.4e %6d %-11.3e %6s %-11.3e %-11.3e %8d\n",
                    m.name, label, Δt, r.steps, r.error,
                    isnan(o) ? "—" : @sprintf("%.2f", o), r.residual, r.multiplier,
                    r.warnings)
            else
                @printf(io,
                    "%-9s %-19s %-10.4e %6d no convergence: %s\n", m.name, label, Δt,
                    r.steps, r.message)
            end
        end
    end
    errors
end

"""
Print to `io` the largest relative difference `d` between the two references and its ratio to
the smallest of `errors`, or a note where `errors` holds no converged error.
"""
function print_reference(io, d, errors)
    @printf(io, "\nreference at Δt/%d against Δt/%d: largest relative difference %.3e,",
        LV_REFINE, 2LV_REFINE, d)
    if isempty(errors)
        println(io, " no converged error to compare with")
    else
        @printf(io, " %.3e of the smallest error %.3e\n", d / minimum(errors),
            minimum(errors))
    end
end

function main()
    commit = readchomp(Cmd(`git rev-parse --short HEAD`; dir = @__DIR__))
    dirty = isempty(readchomp(Cmd(`git status --porcelain`; dir = @__DIR__))) ? "" :
            ", dirty"
    println("\nGeometricIntegrators $(commit)$(dirty), Julia $(VERSION), RungeKutta ",
        pkgversion(RungeKutta), ", GeometricProblems ", pkgversion(GeometricProblems))
    for problem in PROBLEMS
        println("\nSymmetricProjection on ", problem.title, "\n")
        errors = print_table(stdout, problem)
        if problem === LOTKA_VOLTERRA
            steps = unique(vcat((m.steps for m in problem.methods)...))
            print_reference(stdout, reference_difference(steps), errors)
        end
    end
    println()
end

abspath(PROGRAM_FILE) == @__FILE__() && main()
