# The projection weight of the symmetric projection on a DAE: R∞ = 1 against the default
# parameter R(∞) of the basic integrator.
#
#     julia --project=scripts scripts/projection_weight_dae.jl
#
# The symmetric projection multiplies the second of its two weights by the projection parameter
# R∞. Its default is R(∞) of the tableau, computed by `projection_parameter`, which is -1 for the
# Gauss methods with an odd number of stages s. This script integrates the DAE of
# `test/projections/projections_tests.jl`, the harmonic oscillator with its energy as constraint
# (`GeometricProblems.HarmonicOscillator.daeproblem`, timespan (0, 1)), with
# `SymmetricProjection(Gauss(s))` for s = 1 and 3, once with R∞ = 1 and once with the default.
#
# For each method and weight it prints, per step size Δt, the relative maximum error of q against
# the exact solution on the same time grid, the observed order between consecutive step sizes,
# the maximum constraint residual |ϕ| over the run, and the maximum |λ| of the multiplier of the
# projection over the steps of the run. The projection does not write λ into the solution, whose
# λ stays zero, so the script reads λ from the solution vector of the nonlinear solver after
# each projection step.
#
# The step sizes halve in turn. Gauss(1) starts at the step size of the test, Δt = 0.1; Gauss(3)
# starts at Δt = 1, so that its error stays above the round-off level of about 1e-14 down to the
# smallest step size.
#
# A run in which a projection step does not converge makes its row "no convergence", with the
# status of the solver at the first such step; a run with a non-finite solution does the same.
# The tolerances of the solver are the defaults.

using GeometricIntegrators
using GeometricIntegrators.Integrators: SymmetricProjectionIntegrator, cache, nlsolution,
                                        split_nlsolution
using GeometricIntegratorsBase
using GeometricProblems.HarmonicOscillator
using Printf
using RungeKutta
using SimpleSolvers

const METHODS = [
    (name = "Gauss(1)", method = Gauss(1), steps = 0.1 ./ 2 .^ (0:3)),
    (name = "Gauss(3)", method = Gauss(3), steps = 1.0 ./ 2 .^ (0:3))
]

# The weights: `nothing` leaves the keyword out, so the projection takes its default.
const WEIGHTS = [1, nothing]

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
message of a run that did not, and for a run that did, the relative maximum error of q against
`reference`, the maximum constraint residual and `multiplier`, the maximum |λ| of the run.
`failure` is the status of the solver at the first step that did not converge, or `nothing`.
"""
function outcome(problem, sol, reference, failure, multiplier)
    message = something(failure,
        all(n -> all(isfinite, sol.q[n]), eachindex(sol.t)) ? "" : "non-finite solution")
    converged = isempty(message)
    (steps = ntime(sol), converged = converged, message = message,
        error = converged ? relative_maximum_error(sol.q, reference.q) : NaN,
        residual = converged ? constraint_residual(problem, sol) : NaN,
        multiplier = converged ? multiplier : NaN)
end

"""
Integrate the DAE with `SymmetricProjection(basic)` at step size `Δt`, with the projection
parameter `R∞`, or with the default where `R∞` is `nothing`. The keywords go to the integrator,
as options of its solver. `weight` is the factor of the second projection weight that the method
holds.
"""
function measure(basic, R∞, Δt; options...)
    problem = daeproblem(timestep = Δt)
    reference = exact_solution(odeproblem(timestep = Δt))
    method = isnothing(R∞) ? SymmetricProjection(basic) :
             SymmetricProjection(basic; R∞ = R∞)

    SOLVER_FAILURE[] = nothing
    MULTIPLIER[] = 0.0
    sol = integrate(GeometricIntegrator(problem, method; options...))

    (weight = method.projection.RU[2] / method.projection.RU[1],
        outcome(problem, sol, reference, SOLVER_FAILURE[], MULTIPLIER[])...)
end

function print_table(io, methods = METHODS; options...)
    @printf(io, "%-9s %-19s %-10s %6s %-11s %6s %-11s %-11s\n", "method", "weight",
        "Δt", "steps", "error", "order", "max |ϕ|", "max |λ|")
    println(io, "-"^91)
    for m in methods, R∞ in WEIGHTS

        runs = [measure(m.method, R∞, Δt; options...) for Δt in m.steps]
        orders = observed_orders(m.steps, [r.error for r in runs])
        for (Δt, r, o) in zip(m.steps, runs, orders)
            label = @sprintf("R∞ = %g%s", r.weight, isnothing(R∞) ? " (default)" : "")
            if r.converged
                @printf(io, "%-9s %-19s %-10.4e %6d %-11.3e %6s %-11.3e %-11.3e\n", m.name,
                    label, Δt, r.steps, r.error, isnan(o) ? "—" : @sprintf("%.2f", o),
                    r.residual, r.multiplier)
            else
                @printf(io,
                    "%-9s %-19s %-10.4e %6d no convergence: %s\n", m.name, label, Δt,
                    r.steps, r.message)
            end
        end
    end
end

function main()
    commit = readchomp(Cmd(`git rev-parse --short HEAD`; dir = @__DIR__))
    dirty = isempty(readchomp(Cmd(`git status --porcelain`; dir = @__DIR__))) ? "" :
            ", dirty"
    println("\nSymmetricProjection on HarmonicOscillator.daeproblem, timespan (0, 1)")
    println("GeometricIntegrators $(commit)$(dirty), Julia $(VERSION), RungeKutta ",
        pkgversion(RungeKutta), "\n")
    print_table(stdout)
    println()
end

abspath(PROGRAM_FILE) == @__FILE__() && main()
