
abstract type VPRKMethod <: VIMethod end

GeometricBase.order(method::VPRKMethod) = RungeKutta.order(tableau(method))

default_iguess(::VPRKMethod) = HermiteExtrapolation()

@inline nstages(method::VPRKMethod) = nstages(tableau(method))
@inline eachstage(method::VPRKMethod) = eachstage(tableau(method))

isexplicit(method::VPRKMethod) = RungeKutta.isexplicit(tableau(method))
isimplicit(method::VPRKMethod) = RungeKutta.isimplicit(tableau(method))
issymmetric(method::VPRKMethod) = RungeKutta.issymmetric(tableau(method))
issymplectic(method::VPRKMethod) = RungeKutta.issymplectic(tableau(method))

function print_reference(io, method::VPRKMethod)
    try
        ismissing(reference(tableau(method))) || print(io, reference(tableau(method)))
    catch e
        # a tableau without a literature reference has no `reference` method
        e isa MethodError && e.f === reference || rethrow()
    end
    return nothing
end

function Base.show(io::IO, method::VPRKMethod)
    print(io, "\nVariational Partitioned Runge-Kutta Method with Tableau: $(description(tableau(method)))\n")
    print(io, string(tableau(method).q))
    print(io, string(tableau(method).p))
    print_reference(io, method)
end

@doc raw"""
Variational Partitioned Runge-Kutta Method

```math
\begin{aligned}
P_{n,i} &= \dfrac{\partial L}{\partial v} (Q_{n,i}, V_{n,i}) , &
Q_{n,i} &= q_{n} + h \sum \limits_{j=1}^{s} a_{ij} \, V_{n,j} , &
q_{n+1} &= q_{n} + h \sum \limits_{i=1}^{s} b_{i} \, V_{n,i} , \\
F_{n,i} &= \dfrac{\partial L}{\partial q} (Q_{n,i}, V_{n,i}) , &
P_{n,i} &= p_{n} + h \sum \limits_{j=1}^{s} \bar{a}_{ij} \, F_{n,j} - \dfrac{d_i}{\bar{b}_i} \lambda , &
p_{n+1} &= p_{n} + h \sum \limits_{i=1}^{s} \bar{b}_{i} \, F_{n,i} , \\
&&
0 &= \sum \limits_{i=1}^{s} d_i V_i , &&
\end{aligned}
```
satisfying the symplecticity conditions
```math
\begin{aligned}
b_{i} \bar{a}_{ij} + \bar{b}_{j} a_{ji} &= b_{i} \bar{b}_{j} , &
\bar{b}_i &= b_i .
\end{aligned}
```

## Constructors

```
VPRK(tableau::PartitionedTableau, d=nothing)
VPRK(tableau::Tableau, args...; kwargs...) = VPRK(PartitionedTableau(tableau), args...; kwargs...)
VPRK(tableau1::Tableau, tableau2::Tableau, args...; kwargs...) = VPRK(PartitionedTableau(tableau1, tableau2), args...; kwargs...)
VPRK(method::Union{RKMethod, PRKMethod, VPRKMethod}, T = Float64)
```
A `VPRK` integrates problems whose time type is the element type of its tableau and of its
null vector `d`, `T` for a named method; another time type is an `ArgumentError`. A named
VPRK method, such as `VPRKGauss(2)`, builds its tableau in the time type of the problem that
it integrates.
"""
struct VPRK{TT, DT} <: VPRKMethod
    tableau::TT
    d::DT

    function VPRK(tableau::TT,
            d::DT = nothing) where {
            TT <: PartitionedTableau, DT <: Union{AbstractVector, Nothing}}
        new{TT, DT}(tableau, d)
    end
end

function VPRK(tableau::Tableau, args...; kwargs...)
    VPRK(PartitionedTableau(tableau), args...; kwargs...)
end
function VPRK(tableau1::Tableau, tableau2::Tableau, args...; kwargs...)
    VPRK(PartitionedTableau(tableau1, tableau2), args...; kwargs...)
end

function VPRK(method::RKMethod, ::Type{T} = Float64) where {T}
    VPRK(PartitionedTableau(tableau(method, T)))
end
VPRK(method::PRKMethod, ::Type{T} = Float64) where {T} = VPRK(tableau(method, T))
function VPRK(method::VPRKMethod, ::Type{T} = Float64) where {T}
    VPRK(tableau(method, T), nullvector(method, T))
end

# A named method builds its tableau in the problem's time type, as the Runge-Kutta methods do.
function initmethod(method::VPRKMethod, ::GeometricProblem{ST, DT, TT}) where {ST, DT, TT}
    VPRK(method, TT)
end

Base.hash(method::VPRK, h::UInt) = hash(method.tableau, hash(method.d, hash(:VPRK, h)))

function Base.:(==)(method1::VPRK, method2::VPRK)
    (method1.tableau == method2.tableau && method1.d == method2.d)
end

GeometricBase.tableau(method::VPRK) = method.tableau
function GeometricBase.tableau(method::VPRK, ::Type{T}) where {T}
    _check_tableau_type(T, method, method.tableau)
end
nullvector(method::VPRK) = method.d
nullvector(method::VPRKMethod, ::Type) = nullvector(method)
# A held null vector is not converted either, so a problem of another time type is an error.
function nullvector(method::VPRK{TT, <:AbstractVector{S}}, ::Type{T}) where {TT, S, T}
    S == T ||
        throw(ArgumentError("the null vector of VPRK has the element type $S and the problem " *
                            "has the time type $T; build the method from a null vector of " *
                            "element type $T, or from a named method and the type $T"))
    method.d
end
GeometricBase.order(method::VPRK) = RungeKutta.order(tableau(method))

hasnullvector(method::VPRK{DT, Nothing}) where {DT} = false
hasnullvector(method::VPRK{DT, <:AbstractVector}) where {DT} = true

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
the symmetric [`TableauSRK3`](@extref RungeKutta.Tableaus.TableauSRK3) coefficients with 3 stages
for both $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPSRK3 <: VPRKMethod end

function GeometricBase.tableau(::VPSRK3, ::Type{T} = Float64) where {T}
    SymplecticPartitionedTableau(TableauSRK3(T))
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
Gauss-Legendre coefficients for both $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPRKGauss <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIII`](@extref RungeKutta.Tableaus.TableauLobattoIII) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.

It needs a regular Lagrangian. For a degenerate Lagrangian (singular $\partial \vartheta / \partial v$,
including velocity-independent $\vartheta$), the stage system is singular, because the first row and
the last column of $(a_{ij})$ are zero, and the first step fails; [`VPRKLobattoIIIAIIIB`](@ref)
does not have this singularity.
"""
struct VPRKLobattoIII <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIA`](@extref RungeKutta.Tableaus.TableauLobattoIIIA) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.

It needs a regular Lagrangian. For a degenerate Lagrangian (singular $\partial \vartheta / \partial v$,
including velocity-independent $\vartheta$), the stage system is singular, because the first row of
$(a_{ij})$ is zero, and the first step fails; [`VPRKLobattoIIIAIIIB`](@ref) does not have this
singularity.
"""
struct VPRKLobattoIIIA <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIB`](@extref RungeKutta.Tableaus.TableauLobattoIIIB) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.

It needs a regular Lagrangian. For a degenerate Lagrangian (singular $\partial \vartheta / \partial v$,
including velocity-independent $\vartheta$), the stage system is singular, because the last column of
$(a_{ij})$ is zero, and the first step fails; [`VPRKLobattoIIIBIIIA`](@ref) does not have this
singularity.
"""
struct VPRKLobattoIIIB <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIC`](@extref RungeKutta.Tableaus.TableauLobattoIIIC) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIC <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIID`](@extref RungeKutta.Tableaus.TableauLobattoIIID) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIID <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIE`](@extref RungeKutta.Tableaus.TableauLobattoIIIE) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIE <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIF`](@extref RungeKutta.Tableaus.TableauLobattoIIIF) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIF <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIF̄`](@extref RungeKutta.Tableaus.TableauLobattoIIIF̄) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIF̄ <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIG`](@extref RungeKutta.Tableaus.TableauLobattoIIIG) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIG <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauRadauIIA`](@extref RungeKutta.Tableaus.TableauRadauIIA) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPRKRadauIIA <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauRadauIIB`](@extref RungeKutta.Tableaus.TableauRadauIIB) for both coefficients $a_{ij}$ and $\bar{a}_{ij}$.
"""
struct VPRKRadauIIB <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIA`](@extref RungeKutta.Tableaus.TableauLobattoIIIA) for the coefficients $a_{ij}$ and [`TableauLobattoIIIB`](@extref RungeKutta.Tableaus.TableauLobattoIIIB) for the coefficients $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIAIIIB <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIB`](@extref RungeKutta.Tableaus.TableauLobattoIIIB) for the coefficients $a_{ij}$ and [`TableauLobattoIIIA`](@extref RungeKutta.Tableaus.TableauLobattoIIIA) for the coefficients $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIBIIIA <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIA`](@extref RungeKutta.Tableaus.TableauLobattoIIIA) for the coefficients $a_{ij}$ and its symplectic conjugate for the coefficients $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIAIIIĀ <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIB`](@extref RungeKutta.Tableaus.TableauLobattoIIIB) for the coefficients $a_{ij}$ and its symplectic conjugate for the coefficients $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIBIIIB̄ <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIC`](@extref RungeKutta.Tableaus.TableauLobattoIIIC) for the coefficients $a_{ij}$ and its symplectic conjugate for the coefficients $\bar{a}_{ij}$.

The pair carries no null vector and can fail in the first step with a singular stage system on
degenerate Lagrangians (for example, the implicit pendulum problem); [`VPRKLobattoIIIAIIIB`](@ref)
and [`VPRKGauss`](@ref) do not have this failure.
"""
struct VPRKLobattoIIICIIIC̄ <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIC̄`](@extref RungeKutta.Tableaus.TableauLobattoIIIC̄) for the coefficients $a_{ij}$ and its symplectic conjugate for the coefficients $\bar{a}_{ij}$.

The pair carries no null vector and can fail in the first step with a singular stage system on
degenerate Lagrangians (for example, the implicit pendulum problem); [`VPRKLobattoIIIAIIIB`](@ref)
and [`VPRKGauss`](@ref) do not have this failure.
"""
struct VPRKLobattoIIIC̄IIIC <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIID`](@extref RungeKutta.Tableaus.TableauLobattoIIID) for the coefficients $a_{ij}$ and its symplectic conjugate for the coefficients $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIDIIID̄ <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIE`](@extref RungeKutta.Tableaus.TableauLobattoIIIE) for the coefficients $a_{ij}$ and its symplectic conjugate for the coefficients $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIEIIIĒ <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIF`](@extref RungeKutta.Tableaus.TableauLobattoIIIF) for the coefficients $a_{ij}$ and its symplectic conjugate for the coefficients $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIFIIIF̄ <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIF̄`](@extref RungeKutta.Tableaus.TableauLobattoIIIF̄) for the coefficients $a_{ij}$ and its symplectic conjugate for the coefficients $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIF̄IIIF <: VPRKMethod
    s::Int
end

@doc raw"""
Variational Partitioned Runge-Kutta Method that uses
[`TableauLobattoIIIG`](@extref RungeKutta.Tableaus.TableauLobattoIIIG) for the coefficients $a_{ij}$ and its symplectic conjugate for the coefficients $\bar{a}_{ij}$.
"""
struct VPRKLobattoIIIGIIIḠ <: VPRKMethod
    s::Int
end

function GeometricBase.tableau(method::VPRKGauss, ::Type{T} = Float64) where {T}
    SymplecticPartitionedTableau(TableauGauss(T, method.s))
end
function GeometricBase.tableau(method::VPRKLobattoIII, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauLobattoIII(T, method.s))
end
function GeometricBase.tableau(method::VPRKLobattoIIIA, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauLobattoIIIA(T, method.s))
end
function GeometricBase.tableau(method::VPRKLobattoIIIB, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauLobattoIIIB(T, method.s))
end
function GeometricBase.tableau(method::VPRKLobattoIIIC, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauLobattoIIIC(T, method.s))
end
function GeometricBase.tableau(method::VPRKLobattoIIID, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauLobattoIIID(T, method.s))
end
function GeometricBase.tableau(method::VPRKLobattoIIIE, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauLobattoIIIE(T, method.s))
end
function GeometricBase.tableau(method::VPRKLobattoIIIF, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauLobattoIIIF(T, method.s))
end
function GeometricBase.tableau(method::VPRKLobattoIIIF̄, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauLobattoIIIF̄(T, method.s))
end
function GeometricBase.tableau(method::VPRKLobattoIIIG, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauLobattoIIIG(T, method.s))
end
function GeometricBase.tableau(method::VPRKRadauIIA, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauRadauIIA(T, method.s))
end
function GeometricBase.tableau(method::VPRKRadauIIB, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauRadauIIB(T, method.s))
end

function GeometricBase.tableau(method::VPRKLobattoIIIAIIIB, ::Type{T} = Float64) where {T}
    TableauLobattoIIIAIIIB(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIIBIIIA, ::Type{T} = Float64) where {T}
    TableauLobattoIIIBIIIA(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIIAIIIĀ, ::Type{T} = Float64) where {T}
    TableauLobattoIIIAIIIĀ(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIIBIIIB̄, ::Type{T} = Float64) where {T}
    TableauLobattoIIIBIIIB̄(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIICIIIC̄, ::Type{T} = Float64) where {T}
    TableauLobattoIIICIIIC̄(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIIC̄IIIC, ::Type{T} = Float64) where {T}
    TableauLobattoIIIC̄IIIC(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIIDIIID̄, ::Type{T} = Float64) where {T}
    TableauLobattoIIIDIIID̄(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIIEIIIĒ, ::Type{T} = Float64) where {T}
    TableauLobattoIIIEIIIĒ(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIIFIIIF̄, ::Type{T} = Float64) where {T}
    TableauLobattoIIIFIIIF̄(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIIF̄IIIF, ::Type{T} = Float64) where {T}
    TableauLobattoIIIF̄IIIF(T, method.s)
end
function GeometricBase.tableau(method::VPRKLobattoIIIGIIIḠ, ::Type{T} = Float64) where {T}
    TableauLobattoIIIGIIIḠ(T, method.s)
end

function nullvector(method::VPRKLobattoIIIAIIIB, ::Type{T} = Float64) where {T}
    lobatto_nullvector(T, method.s)
end
function nullvector(method::VPRKLobattoIIIBIIIA, ::Type{T} = Float64) where {T}
    lobatto_nullvector(T, method.s)
end
function nullvector(method::VPRKLobattoIIIAIIIĀ, ::Type{T} = Float64) where {T}
    lobatto_nullvector(T, method.s)
end
function nullvector(method::VPRKLobattoIIIBIIIB̄, ::Type{T} = Float64) where {T}
    lobatto_nullvector(T, method.s)
end

GeometricBase.order(::Type{VPRKGauss}) = "2s"
GeometricBase.order(::Type{VPRKLobattoIII}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIA}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIB}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIC}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIID}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIE}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIF}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIF̄}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIG}) = "2s-2"
GeometricBase.order(::Type{VPRKRadauIIA}) = "2s-1"
GeometricBase.order(::Type{VPRKRadauIIB}) = "2s-1"

GeometricBase.order(::Type{VPRKLobattoIIIAIIIB}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIBIIIA}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIAIIIĀ}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIBIIIB̄}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIICIIIC̄}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIC̄IIIC}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIDIIID̄}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIEIIIĒ}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIFIIIF̄}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIF̄IIIF}) = "2s-2"
GeometricBase.order(::Type{VPRKLobattoIIIGIIIḠ}) = "2s-2"

issymplectic(::Type{VPRKGauss}) = true
issymplectic(::Type{VPRKLobattoIII}) = false
issymplectic(::Type{VPRKLobattoIIIA}) = false
issymplectic(::Type{VPRKLobattoIIIB}) = false
issymplectic(::Type{VPRKLobattoIIIC}) = false
issymplectic(::Type{VPRKLobattoIIID}) = true
issymplectic(::Type{VPRKLobattoIIIE}) = true
issymplectic(::Type{VPRKLobattoIIIF}) = false
issymplectic(::Type{VPRKLobattoIIIF̄}) = false
issymplectic(::Type{VPRKLobattoIIIG}) = true
issymplectic(::Type{VPRKRadauIIA}) = false
issymplectic(::Type{VPRKRadauIIB}) = false

issymplectic(::Type{VPRKLobattoIIIAIIIB}) = true
issymplectic(::Type{VPRKLobattoIIIBIIIA}) = true
issymplectic(::Type{VPRKLobattoIIIAIIIĀ}) = true
issymplectic(::Type{VPRKLobattoIIIBIIIB̄}) = true
issymplectic(::Type{VPRKLobattoIIICIIIC̄}) = true
issymplectic(::Type{VPRKLobattoIIIC̄IIIC}) = true
issymplectic(::Type{VPRKLobattoIIIDIIID̄}) = true
issymplectic(::Type{VPRKLobattoIIIEIIIĒ}) = true
issymplectic(::Type{VPRKLobattoIIIFIIIF̄}) = true
issymplectic(::Type{VPRKLobattoIIIF̄IIIF}) = true
issymplectic(::Type{VPRKLobattoIIIGIIIḠ}) = true
