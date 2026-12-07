# Integrates the projected VPRK methods of GeometricIntegrators v0.11.4 on the Lotka-Volterra 2d
# problem and writes their trajectories as Julia source, the data file
# `test/helpers/legacy_vprk_v0114.jl` that `test/verification/legacy_vprk_reference_tests.jl`
# reads.
#
#     JULIA_PKG_OFFLINE=true julia +1.10 --project=scripts/legacy_vprk_v0114 -e 'import Pkg; Pkg.instantiate()'
#     julia +1.10 --project=scripts/legacy_vprk_v0114 scripts/legacy_vprk_v0114/generate.jl test/helpers/legacy_vprk_v0114.jl
#
# The offline instantiate uses the packages and artifacts in the depot; on a machine without
# them, run it without JULIA_PKG_OFFLINE once.
#
# v0.11.4 runs on Julia 1.10, with the pins of this directory's Project.toml; its dependencies do
# not precompile on Julia 1.13. The [compat] of v0.11.4 admits releases of mid-2023 that do not
# load together, so each JuliaGNI dependency is pinned to its last release before the tag of
# v0.11.4 (2023-01-10). With these pins DomainSets does not precompile; Julia 1.10 loads it
# without a cache and prints warnings, which are no failure.

VERSION.major == 1 && VERSION.minor == 10 ||
    error("run this generator with Julia 1.10 (julia +1.10), not $VERSION: the pinned " *
          "dependencies of GeometricIntegrators v0.11.4 are resolved for Julia 1.10 only")
length(ARGS) == 1 || error("usage: generate.jl <output file>")
const OUTPUT = only(ARGS)

import Pkg
# HDF5.jl 0.16 writes deps/deps.jl in its build step; without it, `libhdf5` is undefined.
Pkg.build("HDF5")

using GeometricIntegrators
using GeometricIntegrators.Integrators.VPRK
using GeometricProblems.LotkaVolterra2d
using SimpleSolvers

# The solver tolerances of v0.11.4's test/integrators/vprk_integrators_tests.jl.
const NLS_ATOL = 8eps()
const NLS_RTOL = 2eps()
SimpleSolvers.set_config(:nls_atol, NLS_ATOL)
SimpleSolvers.set_config(:nls_rtol, NLS_RTOL)

# The problem of test/projections/projections_vprk_tests.jl.
const q₀ = [1.0, 1.0]
const params = (a₁ = 1.0, a₂ = 1.0, b₁ = -1.0, b₂ = -2.0)
const Δt = 0.01
const nt = 10
const iode = lotka_volterra_2d_iode(q₀; tspan = (0.0, Δt * nt), tstep = Δt, parameters = params)

# The methods, by name and constructor, in the order of the data file. In v0.11.4 the argument of
# a VPRK tableau constructor is the stage count.
const TWO_STAGE = (VPRKLobattoIIIAIIIB, VPRKLobattoIIIBIIIA, VPRKRadauIIA, VPRKRadauIIB)
const METHODS = vcat(
    ["VPRKpInternal(VPRKGauss($s))" => () -> VPRKpInternal(VPRKGauss(s)) for s in 1:4],
    ["VPRKpInternal($(nameof(T))(2))" => () -> VPRKpInternal(T(2)) for T in TWO_STAGE],
    ["VPRKpLegendre(VPRKGauss($s))" => () -> VPRKpLegendre(VPRKGauss(s)) for s in 1:3],
    ["VPRKpLegendre($(nameof(T))(2))" => () -> VPRKpLegendre(T(2)) for T in TWO_STAGE],
    ["DegenerateVPRK(VPRKGauss($s))" => () -> DegenerateVPRK(VPRKGauss(s)) for s in 1:3])

# The points of a solution are indexed 0:nt; the data file stores them as a vector from 1.
points(x) = [Vector{Float64}(x[n]) for n in 0:nt]

# Runs every method; a method that throws is recorded by name, and its first line of error is
# logged.
function run_methods()
    runs = Pair{String, Any}[]
    fails = String[]
    for (name, method) in METHODS
        try
            sol = integrate(iode, method())
            push!(runs, name => (q = points(sol.q), p = points(sol.p)))
        catch e
            e isa InterruptException && rethrow()
            @warn "$name fails in v0.11.4: " * first(split(sprint(showerror, e), '\n'))
            push!(fails, name)
        end
    end
    runs, fails
end

const DEPS = [
    "GeometricIntegrators", "GeometricProblems", "GeometricBase", "GeometricEquations",
    "GeometricSolutions", "RungeKutta", "CompactBasisFunctions", "QuadratureRules", "SimpleSolvers"]

function versions()
    v = Dict(d.name => d.version for d in values(Pkg.dependencies()) if d.is_direct_dep)
    ["$name $(v[name])" for name in DEPS]
end

function write_data(io, runs, fails)
    println(io, "# Trajectories of the projected VPRK methods of GeometricIntegrators v0.11.4.")
    println(io, "# Written by scripts/legacy_vprk_v0114/generate.jl; do not edit by hand.")
    println(io, "#")
    println(io, "# Julia $VERSION, with the packages")
    for v in versions()
        println(io, "#     ", v)
    end
    println(io, "# SimpleSolvers tolerances: nls_atol = $(repr(NLS_ATOL)), ",
        "nls_rtol = $(repr(NLS_RTOL)).")
    println(io, "# Problem: lotka_volterra_2d_iode of GeometricProblems, q₀ = $(repr(q₀)),")
    println(io, "# parameters $(repr(params)),")
    println(io, "# Δt = $(repr(Δt)), $nt steps. Each trajectory holds the ",
        "$(nt + 1) points q₀ … q_$nt and p₀ … p_$nt.")
    println(io)
    # The layout is that of JuliaFormatter's SciML style, so the hook leaves the file as written.
    block(xs) = join(("            " * repr(x) for x in xs), ",\n")
    entry(name, d) = "    $(repr(name)) => (\n" *
                     "        q = [\n$(block(d.q))\n        ],\n" *
                     "        p = [\n$(block(d.p))\n        ])"
    println(io, "const LEGACY_VPRK_V0114 = Dict(")
    println(io, join((entry(name, d) for (name, d) in runs), ",\n"))
    println(io, ")")
    println(io)
    println(io, "# The methods that v0.11.4 does not run on this problem.")
    println(io, "const LEGACY_VPRK_V0114_FAILS = ", repr(fails))
end

let (runs, fails) = run_methods()
    open(io -> write_data(io, runs, fails), OUTPUT, "w")
end
