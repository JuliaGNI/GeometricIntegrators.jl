using Documenter
using DocumenterCitations
using DocumenterInterLinks
using GeometricIntegrators

ENV["GKSwstype"] = "100"

cp(normpath(@__FILE__, "../../AUTHORS.md"), normpath(@__FILE__, "../src/authors.md"); force = true)
cp(normpath(@__FILE__, "../../CHANGELOG.md"), normpath(@__FILE__, "../src/releasenotes.md"); force = true)

bib = CitationBibliography(joinpath(@__DIR__, "src", "GeometricIntegrators.bib"))

links = InterLinks(
    "GeometricBase" => "https://JuliaGNI.github.io/GeometricBase.jl/stable/",
    "GeometricEquations" => "https://JuliaGNI.github.io/GeometricEquations.jl/stable/",
    "GeometricIntegratorsBase" => "https://JuliaGNI.github.io/GeometricIntegratorsBase.jl/stable/",
    "GeometricSolutions" => "https://JuliaGNI.github.io/GeometricSolutions.jl/stable/",
    "RungeKutta" => "https://juliagni.github.io/RungeKutta.jl/stable/"
)

DocMeta.setdocmeta!(GeometricIntegrators, :DocTestSetup, :(using GeometricIntegrators); recursive = true)

function write_method_list(io, ml)
    buf = IOBuffer()
    show(buf, "text/markdown", ml)
    md = String(take!(buf))
    for m in GeometricIntegrators.Integrators.method_list
        parentmodule(m) === GeometricIntegrators.GeometricIntegratorsBase || continue
        name = nameof(m)
        md = replace(
            md, "[`$(name)`](@ref)" => "[`$(name)`](@extref GeometricIntegratorsBase.$(name))")
    end
    print(io, md)
end

# The Methods page: the list of all methods, then one list per problem type with more than one
# method, as `MethodList` writes them in Markdown.
open(joinpath(@__DIR__, "src", "methods.md"), "w") do io
    print(io, "# List of all Methods\n\n")
    write_method_list(io, GeometricIntegrators.Integrators.MethodList(refs = true))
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
            write_method_list(io, methods)
        end
    end
end

makedocs(
    sitename = "GeometricIntegrators.jl",
    plugins = [bib, links],
    warnonly = [:missing_docs],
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
        GeometricIntegrators
    ]
)

deploydocs(
    repo = "github.com/JuliaGNI/GeometricIntegrators.jl",
    devurl = "latest",
    devbranch = "main",
    push_preview = true
)
