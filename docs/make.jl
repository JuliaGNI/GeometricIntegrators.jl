using Documenter
using DocumenterCitations
using DocumenterInterLinks
using GeometricIntegrators
using RungeKutta

ENV["GKSwstype"] = "100"

cp(normpath(@__FILE__, "../../AUTHORS.md"), normpath(@__FILE__, "../src/authors.md"); force = true)
cp(normpath(@__FILE__, "../../CHANGELOG.md"), normpath(@__FILE__, "../src/releasenotes.md"); force = true)

bib = CitationBibliography(joinpath(@__DIR__, "src", "GeometricIntegrators.bib"))

links = InterLinks(
    "GeometricEquations" => "https://JuliaGNI.github.io/GeometricEquations.jl/stable/",
    "GeometricSolutions" => "https://JuliaGNI.github.io/GeometricSolutions.jl/stable/",
    "RungeKutta" => "https://juliagni.github.io/RungeKutta.jl/stable/"
)

# Upstream docstrings rendered in this manual carry plain `@ref` links to symbols documented
# in their own manuals: `RungeKutta.Tableau` links `stability_at_infinity`, and
# `GeometricIntegratorsBase` docstrings link these `GeometricEquations` types.
fallbacks = ExternalFallbacks(
    "stability_at_infinity" => "@extref RungeKutta.stability_at_infinity",
    "EquationProblem" => "@extref GeometricEquations.EquationProblem",
    "IODE" => "@extref GeometricEquations.IODE",
    "ODEProblem" => "@extref GeometricEquations.ODEProblem",
    "PODEProblem" => "@extref GeometricEquations.PODEProblem",
    "HODEProblem" => "@extref GeometricEquations.HODEProblem",
    "IODEProblem" => "@extref GeometricEquations.IODEProblem",
    "LODEProblem" => "@extref GeometricEquations.LODEProblem";
    automatic = false
)

DocMeta.setdocmeta!(GeometricIntegrators, :DocTestSetup, :(using GeometricIntegrators); recursive = true)

# The Methods page: the list of all methods, then one list per problem type with more than one
# method, as `MethodList` writes them in Markdown.
open(joinpath(@__DIR__, "src", "methods.md"), "w") do io
    print(io, "# List of all Methods\n\n")
    show(io, "text/markdown", GeometricIntegrators.Integrators.MethodList(refs = true))
    for (prob, selector) in (
        ("ODE", GeometricIntegrators.Integrators.isodemethod),
        ("PODE", GeometricIntegrators.Integrators.ispodemethod),
        ("HODE", GeometricIntegrators.Integrators.ishodemethod),
        ("IODE", GeometricIntegrators.Integrators.isiodemethod),
        ("LODE", GeometricIntegrators.Integrators.islodemethod),
        ("SODE", GeometricIntegrators.Integrators.issodemethod),
        ("DAE", GeometricIntegrators.Integrators.isdaemethod),
        ("PDAE", GeometricIntegrators.Integrators.ispdaemethod),
        ("HDAE", GeometricIntegrators.Integrators.ishdaemethod),
        ("IDAE", GeometricIntegrators.Integrators.isidaemethod),
        ("LDAE", GeometricIntegrators.Integrators.isldaemethod)
    )
        methods = GeometricIntegrators.Integrators.MethodList(selector = selector, refs = true)
        if length(methods) > 1
            print(io, "\n## $(prob) Methods\n\n")
            show(io, "text/markdown", methods)
        end
    end
end

makedocs(
    sitename = "GeometricIntegrators.jl",
    plugins = [bib, links, fallbacks],
    warnonly = Documenter.except(:autodocs_block, :cross_references, :docs_block, :doctest,
        :eval_block, :example_block, :footnote, :linkcheck_remotes,
        :linkcheck, :meta_block, :parse_error, :setup_block),
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        size_threshold = 524288,
        size_threshold_warn = 262144,
        assets = [asset("https://juliagni.github.io/GeometricFigures.jl/figures.css"; islocal = false)],
        mathengine = MathJax3(
            Dict(
                :tex => Dict(
                    :macros => Dict(
                        :bigtimes => "\\mathop{\\vcenter{\\huge\\times}}",
                        :ext => "\\mathsf{d}",
                        :id => "\\mathop{id}",
                        :rank => "\\mathop{rank}",
                        :spn => "\\mathop{span}",
                        :identity => "\\mathbb{I}",
                        :abs => ["\\left \\vert #1 \\right \\vert", 1],
                        :mf => ["\\mathcal{#1}", 1],
                        :tb => ["\\mathsf{T}_{#1} #2", 2, ""],
                        :cb => ["\\mathsf{T}_{#1}^{*} #2", 2, ""]
                    ),
                    :inlineMath => [["\$", "\$"], ["\\(", "\\)"]],
                    :tags => "ams"
                ),
                :options => Dict(
                    :ignoreHtmlClass => "tex2jax_ignore",
                    :processHtmlClass => "tex2jax_process"
                )
            ),
            true)
    ),
    pages = [
        "Home" => "index.md",
        "Tutorial" => "tutorial.md",
        "Problems" => "problems.md",
        "Methods" => "methods.md",
        "Integrators" => [
            "Runge-Kutta" => "integrators/rk.md",
            "Splitting" => "integrators/splitting.md",
            "Variational" => "integrators/variational.md",
            "VPRK" => "integrators/vprk.md",
            "SPARK" => "integrators/spark.md",
            "DVI" => "integrators/dvi.md",
            "CGVI" => "integrators/cgvi.md",
            "DGVI" => "integrators/dgvi.md",
            "Hamilton-Pontryagin" => "integrators/hpi.md",
            "Hamilton-Pontryagin-Galerkin" => "integrators/hpg.md"
        ],
        "Modules" => [
            "Discontinuities" => "modules/discontinuities.md",
            "Base" => "modules/base.md",
            "Equations" => "modules/equations.md",
            "Integrators" => "modules/integrators.md",
            "Methods" => "modules/methods.md",
            "Problems" => "modules/problems.md",
            "Projections" => "modules/projections.md",
            "Runge-Kutta Tableaus" => "modules/rungekutta.md",
            "Solutions" => "modules/solutions.md",
            "SPARK Methods" => "modules/spark.md"
        ],
        "Developer Docs" => [
            "Integrators" => "developer/integrators.md",
            "Projections" => "developer/projections.md",
            "Code Integration" => "developer/code_integration.md",
            "Custom Integrators" => "developer/custom_integrators.md",
            "Adaptive Time Stepping" => "developer/adaptive_time_stepping.md"
        ],
        "Verification Report" => "audit.md",
        "Release Notes" => "releasenotes.md",
        "Bibliography" => "bibliography.md",
        "Authors" => "authors.md",
        "License" => "LICENSE.md"
    ],
    modules = [
        GeometricIntegrators,
        GeometricIntegratorsBase,
        GeometricBase,
        RungeKutta
    ]
)

deploydocs(
    repo = "github.com/JuliaGNI/GeometricIntegrators.jl",
    devurl = "latest",
    devbranch = "main",
    push_preview = true
)
