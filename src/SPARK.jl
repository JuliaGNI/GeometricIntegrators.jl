module SPARK

using CompactBasisFunctions
using LinearAlgebra: Diagonal
using QuadratureRules
using RungeKutta
using RungeKutta.Tableaus
using SimpleSolvers

using GeometricBase
using GeometricEquations
using GeometricIntegratorsBase

import GeometricBase: equations, tableau, timestep
import GeometricEquations: problem
import SimpleSolvers: method
import GeometricBase.Utils: @define
import RungeKutta: AbstractTableau, Tableau, nstages, eachstage
import RungeKutta.Tableaus: lobatto_nullvector

# import ..Integrators

import ..Integrators: StageVector, _check_tableau_type
import ..Integrators: AbstractCoefficients, @CoefficientsRK, @HeaderCoefficientsRK
import ..Integrators: eachstage, nstages
import ..Integrators: create_internal_stage_vector
import ..Integrators: linear_solver_defaults

import GeometricIntegratorsBase: GeometricIntegrator
import GeometricIntegratorsBase: HermiteExtrapolation
import GeometricIntegratorsBase: Cache, CacheType, IDAEIntegratorCache
import GeometricIntegratorsBase: HDAEMethod, IDAEMethod, LDAEMethod, PDAEMethod
import GeometricIntegratorsBase: SolutionStep
import GeometricIntegratorsBase: cache, iguess, solver, solverstate
import GeometricIntegratorsBase: initial_guess!, initmethod, integrate_step!, residual!,
                                 solutionstep!
import GeometricIntegratorsBase: update!, internal, nlsolution, internal_variables
import GeometricIntegratorsBase: solversize

export CoefficientsARK, CoefficientsPRK, CoefficientsMRK, CoefficientsIRK,
       CoefficientsSPARK

export AbstractIntegratorSPARK
export AbstractTableauSPARK, TableauSPARK

export SPARKMethod, IntegratorSPARK, TableauSPARK

export HPARK, IntegratorHPARK, TableauHPARK
export VPARK, IntegratorVPARK, TableauVPARK

export HSPARK, IntegratorHSPARK, TableauHSPARK
export HSPARKprimary, IntegratorHSPARKprimary, TableauHSPARKprimary
export HSPARKsecondary, IntegratorHSPARKsecondary, TableauHSPARKsecondary

export VSPARK, IntegratorVSPARK, TableauVSPARK
export VSPARKprimary, IntegratorVSPARKprimary, TableauVSPARKprimary
export VSPARKsecondary, IntegratorVSPARKsecondary, TableauVSPARKsecondary

export IntegratorSLRK, SLRK

include("spark/abstract.jl")
include("spark/coefficients.jl")
include("spark/cache.jl")

include("spark/integrators_spark_common.jl")
include("spark/integrators_spark_tableau.jl")
include("spark/integrators_spark.jl")

include("spark/integrators_vpark.jl")
include("spark/integrators_hpark.jl")

include("spark/integrators_vspark_common.jl")
include("spark/integrators_vspark.jl")
include("spark/integrators_vspark_primary.jl")
include("spark/integrators_vspark_secondary.jl")

include("spark/integrators_hspark_common.jl")
include("spark/integrators_hspark.jl")
include("spark/integrators_hspark_primary.jl")
include("spark/integrators_hspark_secondary.jl")

include("spark/integrators_slrk.jl")

# A SPARK method holds its tableau and keeps its element type, so a problem of another time
# type is an error; a factory builds the tableau in the type given as its last argument.
const SPARKTableau = Union{AbstractTableauSPARK, SLRK, VSPARKsecondary, HSPARKsecondary}

_tableau_eltype(::AbstractTableauSPARK{IT, DT}) where {IT, DT} = DT
_tableau_eltype(::Union{SLRK{DT}, VSPARKsecondary{DT}, HSPARKsecondary{DT}}) where {DT} = DT

function _check_tableau_type(::Type{T}, method, tab::SPARKTableau) where {T}
    S = _tableau_eltype(tab)
    S == T ||
        throw(ArgumentError("the tableau of $(nameof(typeof(method))) has the element type $S " *
                            "and the problem has the time type $T; build the method from a " *
                            "tableau of element type $T, or from a factory and the type $T, " *
                            "as in SPARKGLRK(2, $T)"))
    tab.d === nothing || eltype(tab.d) == T ||
        throw(ArgumentError("the null vector of $(nameof(typeof(method))) has the element type " *
                            "$(eltype(tab.d)) and the problem has the time type $T; build the " *
                            "method from a null vector of element type $T, or from a factory " *
                            "and the type $T"))
    tab
end

function GeometricBase.tableau(method::AbstractSPARKMethod, ::Type{T}) where {T}
    _check_tableau_type(T, method, tableau(method))
end

function initmethod(method::AbstractSPARKMethod,
        ::GeometricProblem{ST, DT, TT}) where {ST, DT, TT}
    tableau(method, TT)
    method
end

# the linear solver default of `Integrators.initsolver`, for the method types of this module
function GeometricIntegratorsBase.initsolver(solvermethod::NonlinearSolverMethod,
        method::Union{HSPARKMethod, ISPARKMethod, LSPARKMethod, PSPARKMethod},
        caches::GeometricIntegratorsBase.CacheDict; kwargs...)
    invoke(GeometricIntegratorsBase.initsolver,
        Tuple{NonlinearSolverMethod, GeometricMethod, GeometricIntegratorsBase.CacheDict},
        solvermethod, method, caches; linear_solver_defaults(solvermethod)..., kwargs...)
end

include("spark/coefficients_glrk.jl")
include("spark/coefficients_lob.jl")

include("spark/tableaus_spark.jl")

export SPARKGLRK,
       SPARKLobattoIIIAIIIB,
       SPARKLobattoIIIBIIIA,
       SPARKGLRKLobattoIIIAIIIB,
       SPARKGLRKLobattoIIIBIIIA,
       SPARKLobatto,
       SPARKLobABC,
       SPARKLobABD,
       SPARKVPRK,
       SPARKGLVPRK

export TableauSymplecticProjection,
       TableauLobattoIIIAIIIBpSymplectic,
       TableauLobattoIIIBIIIApSymplectic,
       TableauGausspSymplectic

include("spark/tableaus_vpark.jl")

export TableauVSPARKLobattoIIIAIIIBProjection,
       TableauVSPARKLobattoIIIBIIIAProjection,
       TableauVSPARKModifiedLobattoIIIAIIIBProjection,
       TableauVSPARKModifiedLobattoIIIBIIIAProjection,
       TableauVSPARKInternalProjection,
       TableauVSPARKModifiedInternalProjection,
       TableauVSPARKMidpointProjection,
       TableauVSPARKModifiedMidpointProjection,
       TableauVSPARKSymmetricProjection,
       TableauVSPARKSymplecticProjection,
       TableauVSPARKGLRKpLobattoIIIAIIIB,
       TableauVSPARKGLRKpLobattoIIIBIIIA,
       TableauVSPARKGLRKpModifiedLobattoIIIAIIIB,
       TableauVSPARKGLRKpModifiedLobattoIIIBIIIA,
       TableauVSPARKGLRKpInternal,
       TableauVSPARKGLRKpModifiedInternal,
       TableauVSPARKGLRKpMidpoint,
       TableauVSPARKGLRKpModifiedMidpoint,
       TableauVSPARKGLRKpSymmetric,
       TableauVSPARKGLRKpSymplectic,
       TableauVSPARKLobattoIIIAIIIBpLobattoIIIAIIIB,
       TableauVSPARKLobattoIIIBIIIApLobattoIIIAIIIB,
       TableauVSPARKLobattoIIIAIIIBpLobattoIIIBIIIA,
       TableauVSPARKLobattoIIIBIIIApLobattoIIIBIIIA,
       TableauVSPARKLobattoIIIAIIIBpModifiedLobattoIIIAIIIB,
       TableauVSPARKLobattoIIIAIIIBpModifiedLobattoIIIBIIIA,
       TableauVSPARKLobattoIIIBIIIApModifiedLobattoIIIAIIIB,
       TableauVSPARKLobattoIIIBIIIApModifiedLobattoIIIBIIIA,
       TableauVSPARKLobattoIIIAIIIBpMidpoint,
       TableauVSPARKLobattoIIIBIIIApMidpoint,
       TableauVSPARKLobattoIIIAIIIBpModifiedMidpoint,
       TableauVSPARKLobattoIIIBIIIApModifiedMidpoint,
       TableauVSPARKLobattoIIIAIIIBpSymmetric,
       TableauVSPARKLobattoIIIBIIIApSymmetric,
       TableauVSPARKLobABCCD,
       TableauVSPARKLobABCCE,
       TableauVSPARKLobABDE,
       TableauVSPARKLobABED,
       TableauVSPARKLobABD,
       TableauVSPARKLobABE,
       TableauVSPARKLobDE,
       TableauVSPARKLobED

include("spark/tableaus_vspark_primary.jl")

export TableauVSPARKLobattoIIIAB,
       TableauVSPARKLobattoIIIBA,
       TableauVSPARKLobattoIIICC̄,
       TableauVSPARKLobattoIIIC̄C,
       TableauVSPARKLobattoIIID,
       TableauVSPARKLobattoIIIE,
       TableauVSPARKGLRKLobattoIIIAB,
       TableauVSPARKGLRKLobattoIIIBA,
       TableauVSPARKGLRKLobattoIIICC̄,
       TableauVSPARKGLRKLobattoIIIC̄C,
       TableauVSPARKGLRKLobattoIIID,
       TableauVSPARKGLRKLobattoIIIE

include("spark/tableaus_vspark_secondary.jl")

export getTableauHPARK,
       TableauHPARKGLRK,
       TableauHPARKLobattoIIIAIIIB,
       TableauHPARKLobattoIIIBIIIA

include("spark/tableaus_hpark.jl")

export TableauHSPARKSymmetricProjection,
       TableauHSPARKGLRKpSymmetric,
       TableauHSPARKLobattoIIIAIIIBpSymmetric,
       TableauHSPARKLobattoIIIBIIIApSymmetric

include("spark/tableaus_hspark_primary.jl")

export TableauHSPARKLobattoIIIAB,
       TableauHSPARKLobattoIIIBA,
       TableauHSPARKLobattoIIICC̄,
       TableauHSPARKLobattoIIIC̄C,
       TableauHSPARKLobattoIIID,
       TableauHSPARKLobattoIIIE,
       TableauHSPARKGLRKLobattoIIIAB,
       TableauHSPARKGLRKLobattoIIIBA,
       TableauHSPARKGLRKLobattoIIICC̄,
       TableauHSPARKGLRKLobattoIIIC̄C,
       TableauHSPARKGLRKLobattoIIID,
       TableauHSPARKGLRKLobattoIIIE

include("spark/tableaus_hspark_secondary.jl")

export SLRKLobattoIIIAB,
       SLRKLobattoIIIBA,
       SLRKLobattoIIICC̄,
       SLRKLobattoIIIC̄C,
       SLRKLobattoIIID,
       SLRKLobattoIIIE

include("spark/tableaus_slrk.jl")

end
