"""
Runge-Kutta Method

```
RK(tableau)
```

Returns an explicit, implicit or diagonally implicit Runge-Kutta method depending on the tableau.
"""
function RK(tableau::Tableau)
    if RungeKutta.isexplicit(tableau)
        # Create method for explicit Runge-Kutta tableau
        return ERK(tableau)
    elseif RungeKutta.isdiagonallyimplicit(tableau)
        # Create method for diagonally implicit Runge-Kutta tableau
        return DIRK(tableau)
    elseif RungeKutta.isfullyimplicit(tableau)
        # Create method for implicit Runge-Kutta tableau
        return IRK(tableau)
    end
end

function RK(method::RKMethod, ::Type{T} = Float64, args...; kwargs...) where {T}
    RK(tableau(method, T), args...; kwargs...)
end
function ERK(method::RKMethod, ::Type{T} = Float64, args...; kwargs...) where {T}
    ERK(tableau(method, T), args...; kwargs...)
end
function IRK(method::RKMethod, ::Type{T} = Float64, args...; kwargs...) where {T}
    if method isa IRK
        return IRK(tableau(method, T); implicit_update = get(kwargs, :implicit_update, implicit_update(method)))
    end
    IRK(tableau(method, T), args...; kwargs...)
end
function DIRK(method::RKMethod, ::Type{T} = Float64, args...; kwargs...) where {T}
    DIRK(tableau(method, T), args...; kwargs...)
end

@inline GeometricBase.tableau(method::Union{ERK, IRK, DIRK}) = method.tableau
@inline function GeometricBase.tableau(method::Union{ERK, IRK, DIRK}, ::Type{T}) where {T}
    _check_tableau_type(T, method, method.tableau)
end

"""
Partitioned Runge-Kutta Method

```
PRK(tableau)
```

Returns an explicit or implicit partitioned Runge-Kutta method depending on the tableau.
"""
function PRK(tableau::PartitionedTableau)
    if RungeKutta.isexplicit(tableau)
        # Create method for explicit partitioned Runge-Kutta tableau
        return EPRK(tableau)
    elseif RungeKutta.isimplicit(tableau)
        # Create method for implicit partitioned Runge-Kutta tableau
        return IPRK(tableau)
    end
end

function PRK(tableau::Tableau, args...; kwargs...)
    PRK(PartitionedTableau(tableau), args...; kwargs...)
end
function PRK(method::PRKMethod, ::Type{T} = Float64, args...; kwargs...) where {T}
    PRK(tableau(method, T), args...; kwargs...)
end
function PRK(method::RKMethod, ::Type{T} = Float64, args...; kwargs...) where {T}
    PRK(tableau(method, T), args...; kwargs...)
end
function EPRK(method::PRKMethod, ::Type{T} = Float64, args...; kwargs...) where {T}
    EPRK(tableau(method, T), args...; kwargs...)
end
function IPRK(method::PRKMethod, ::Type{T} = Float64, args...; kwargs...) where {T}
    IPRK(tableau(method, T), args...; kwargs...)
end

@inline GeometricBase.tableau(method::Union{EPRK, IPRK}) = method.tableau
@inline function GeometricBase.tableau(method::Union{EPRK, IPRK}, ::Type{T}) where {T}
    _check_tableau_type(T, method, method.tableau)
end

# Explicit Runge-Kutta Methods

"""
Explicit Runge-Kutta method with [`TableauForwardEuler`](@extref RungeKutta.Tableaus.TableauForwardEuler).

$(reference(Val(:ExplicitEuler)))
"""
struct ForwardEuler <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauExplicitEuler`](@extref RungeKutta.Tableaus.TableauExplicitEuler).

$(reference(Val(:ExplicitEuler)))
"""
struct ExplicitEulerRK <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauExplicitMidpoint`](@extref RungeKutta.Tableaus.TableauExplicitMidpoint).

$(reference(Val(:ExplicitMidpoint)))
"""
struct ExplicitMidpoint <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauHeun2`](@extref RungeKutta.Tableaus.TableauHeun2).

$(reference(Val(:Heun2)))
"""
struct Heun2 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauHeun3`](@extref RungeKutta.Tableaus.TableauHeun3).

$(reference(Val(:Heun3)))
"""
struct Heun3 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauKutta3`](@extref RungeKutta.Tableaus.TableauKutta3).

$(reference(Val(:Kutta3)))
"""
struct Kutta3 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRalston2`](@extref RungeKutta.Tableaus.TableauRalston2).

$(reference(Val(:Ralston2)))
"""
struct Ralston2 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRalston3`](@extref RungeKutta.Tableaus.TableauRalston3).

$(reference(Val(:Ralston3)))
"""
struct Ralston3 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK4`](@extref RungeKutta.Tableaus.TableauRK4).

$(reference(Val(:RK4)))
"""
struct RK4 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK21`](@extref RungeKutta.Tableaus.TableauRK21).

$(reference(Val(:RK21)))
"""
struct RK21 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK22`](@extref RungeKutta.Tableaus.TableauRK22).

$(reference(Val(:RK22)))
"""
struct RK22 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK31`](@extref RungeKutta.Tableaus.TableauRK31).

$(reference(Val(:RK31)))
"""
struct RK31 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK32`](@extref RungeKutta.Tableaus.TableauRK32).

$(reference(Val(:RK32)))
"""
struct RK32 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK41`](@extref RungeKutta.Tableaus.TableauRK41).

$(reference(Val(:RK41)))
"""
struct RK41 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK42`](@extref RungeKutta.Tableaus.TableauRK42).

$(reference(Val(:RK42)))
"""
struct RK42 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK416`](@extref RungeKutta.Tableaus.TableauRK416).

$(reference(Val(:RK416)))
"""
struct RK416 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK438`](@extref RungeKutta.Tableaus.TableauRK438).

$(reference(Val(:RK438)))
"""
struct RK438 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRK5`](@extref RungeKutta.Tableaus.TableauRK5).

$(reference(Val(:RK5)))
"""
struct RK5 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauRunge2`](@extref RungeKutta.Tableaus.TableauRunge2).

$(reference(Val(:Runge2)))
"""
struct Runge2 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauSSPRK2`](@extref RungeKutta.Tableaus.TableauSSPRK2).

$(reference(Val(:SSPRK2)))
"""
struct SSPRK2 <: ERKMethod end

"""
Explicit Runge-Kutta method with [`TableauSSPRK3`](@extref RungeKutta.Tableaus.TableauSSPRK3).

$(reference(Val(:SSPRK3)))
"""
struct SSPRK3 <: ERKMethod end

function GeometricBase.tableau(::ForwardEuler, ::Type{T} = Float64) where {T}
    TableauForwardEuler(T)
end
function GeometricBase.tableau(::ExplicitEulerRK, ::Type{T} = Float64) where {T}
    TableauExplicitEuler(T)
end
function GeometricBase.tableau(::ExplicitMidpoint, ::Type{T} = Float64) where {T}
    TableauExplicitMidpoint(T)
end
GeometricBase.tableau(::Heun2, ::Type{T} = Float64) where {T} = TableauHeun2(T)
GeometricBase.tableau(::Heun3, ::Type{T} = Float64) where {T} = TableauHeun3(T)
GeometricBase.tableau(::Kutta3, ::Type{T} = Float64) where {T} = TableauKutta3(T)
GeometricBase.tableau(::Ralston2, ::Type{T} = Float64) where {T} = TableauRalston2(T)
GeometricBase.tableau(::Ralston3, ::Type{T} = Float64) where {T} = TableauRalston3(T)
GeometricBase.tableau(::RK21, ::Type{T} = Float64) where {T} = TableauRK21(T)
GeometricBase.tableau(::RK22, ::Type{T} = Float64) where {T} = TableauRK22(T)
GeometricBase.tableau(::RK31, ::Type{T} = Float64) where {T} = TableauRK31(T)
GeometricBase.tableau(::RK32, ::Type{T} = Float64) where {T} = TableauRK32(T)
GeometricBase.tableau(::RK4, ::Type{T} = Float64) where {T} = TableauRK4(T)
GeometricBase.tableau(::RK41, ::Type{T} = Float64) where {T} = TableauRK41(T)
GeometricBase.tableau(::RK42, ::Type{T} = Float64) where {T} = TableauRK42(T)
GeometricBase.tableau(::RK416, ::Type{T} = Float64) where {T} = TableauRK416(T)
GeometricBase.tableau(::RK438, ::Type{T} = Float64) where {T} = TableauRK438(T)
GeometricBase.tableau(::RK5, ::Type{T} = Float64) where {T} = TableauRK5(T)
GeometricBase.tableau(::Runge2, ::Type{T} = Float64) where {T} = TableauRunge2(T)
GeometricBase.tableau(::SSPRK2, ::Type{T} = Float64) where {T} = TableauSSPRK2(T)
GeometricBase.tableau(::SSPRK3, ::Type{T} = Float64) where {T} = TableauSSPRK3(T)

# Diagonally Implicit Runge-Kutta Methods

"""
Diagonally implicit Runge-Kutta method with [`TableauCrankNicolson`](@extref RungeKutta.Tableaus.TableauCrankNicolson).

$(reference(Val(:CrankNicolson)))
"""
struct CrankNicolsonRK <: DIRKMethod end

"""
Diagonally implicit Runge-Kutta method with [`TableauCrouzeix`](@extref RungeKutta.Tableaus.TableauCrouzeix).

$(reference(Val(:Crouzeix)))
"""
struct Crouzeix <: DIRKMethod end

"""
Diagonally implicit Runge-Kutta method with [`TableauKraaijevangerSpijker`](@extref RungeKutta.Tableaus.TableauKraaijevangerSpijker).

$(reference(Val(:KraaijevangerSpijker)))
"""
struct KraaijevangerSpijker <: DIRKMethod end

"""
Diagonally implicit Runge-Kutta method with [`TableauQinZhang`](@extref RungeKutta.Tableaus.TableauQinZhang).

$(reference(Val(:QinZhang)))
"""
struct QinZhang <: DIRKMethod end

function GeometricBase.tableau(::CrankNicolsonRK, ::Type{T} = Float64) where {T}
    TableauCrankNicolson(T)
end
GeometricBase.tableau(::Crouzeix, ::Type{T} = Float64) where {T} = TableauCrouzeix(T)
function GeometricBase.tableau(::KraaijevangerSpijker, ::Type{T} = Float64) where {T}
    TableauKraaijevangerSpijker(T)
end
GeometricBase.tableau(::QinZhang, ::Type{T} = Float64) where {T} = TableauQinZhang(T)

# Fully Implicit Runge-Kutta Methods

"""
Fully implicit Runge-Kutta method with [`TableauBackwardEuler`](@extref RungeKutta.Tableaus.TableauBackwardEuler).

$(reference(Val(:BackwardEuler)))
"""
struct BackwardEuler <: IRKMethod end

"""
Fully implicit Runge-Kutta method with [`TableauImplicitEuler`](@extref RungeKutta.Tableaus.TableauImplicitEuler).

$(reference(Val(:ImplicitEuler)))
"""
struct ImplicitEulerRK <: IRKMethod end

"""
Fully implicit Runge-Kutta method with [`TableauImplicitMidpoint`](@extref RungeKutta.Tableaus.TableauImplicitMidpoint).

$(reference(Val(:ImplicitMidpoint)))
"""
struct ImplicitMidpointRK <: IRKMethod end

"""
Fully implicit Runge-Kutta method with [`TableauIRK3`](@extref RungeKutta.Tableaus.TableauIRK3).

$(reference(Val(:IRK3)))
"""
struct IRK3 <: IRKMethod end

"""
Fully implicit Runge-Kutta method with [`TableauSRK3`](@extref RungeKutta.Tableaus.TableauSRK3).

$(reference(Val(:SRK3)))
"""
struct SRK3 <: IRKMethod end

function GeometricBase.tableau(::BackwardEuler, ::Type{T} = Float64) where {T}
    TableauBackwardEuler(T)
end
function GeometricBase.tableau(::ImplicitEulerRK, ::Type{T} = Float64) where {T}
    TableauImplicitEuler(T)
end
function GeometricBase.tableau(::ImplicitMidpointRK, ::Type{T} = Float64) where {T}
    TableauImplicitMidpoint(T)
end
GeometricBase.tableau(::IRK3, ::Type{T} = Float64) where {T} = TableauIRK3(T)
GeometricBase.tableau(::SRK3, ::Type{T} = Float64) where {T} = TableauSRK3(T)

"""
Fully implicit Runge-Kutta method with [`TableauGauss`](@extref RungeKutta.Tableaus.TableauGauss).

$(reference(Val(:Gauss)))
"""
struct Gauss <: IRKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauLobattoIII`](@extref RungeKutta.Tableaus.TableauLobattoIII).

$(reference(Val(:LobattoIII)))
"""
struct LobattoIII <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauLobattoIIIA`](@extref RungeKutta.Tableaus.TableauLobattoIIIA).

$(reference(Val(:LobattoIIIA)))
"""
struct LobattoIIIA <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauLobattoIIIB`](@extref RungeKutta.Tableaus.TableauLobattoIIIB).

$(reference(Val(:LobattoIIIB)))
"""
struct LobattoIIIB <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauLobattoIIIC`](@extref RungeKutta.Tableaus.TableauLobattoIIIC).

$(reference(Val(:LobattoIIIC)))
"""
struct LobattoIIIC <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauLobattoIIID`](@extref RungeKutta.Tableaus.TableauLobattoIIID).

$(reference(Val(:LobattoIIID)))
"""
struct LobattoIIID <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauLobattoIIIE`](@extref RungeKutta.Tableaus.TableauLobattoIIIE).

$(reference(Val(:LobattoIIIE)))
"""
struct LobattoIIIE <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauLobattoIIIF`](@extref RungeKutta.Tableaus.TableauLobattoIIIF).

$(reference(Val(:LobattoIIIF)))
"""
struct LobattoIIIF <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauLobattoIIIF̄`](@extref RungeKutta.Tableaus.TableauLobattoIIIF̄).
"""
struct LobattoIIIF̄ <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauLobattoIIIG`](@extref RungeKutta.Tableaus.TableauLobattoIIIG).
"""
struct LobattoIIIG <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauRadauIA`](@extref RungeKutta.Tableaus.TableauRadauIA).

$(reference(Val(:RadauIA)))
"""
struct RadauIA <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauRadauIB`](@extref RungeKutta.Tableaus.TableauRadauIB).

$(reference(Val(:RadauIB)))
"""
struct RadauIB <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauRadauIIA`](@extref RungeKutta.Tableaus.TableauRadauIIA).

$(reference(Val(:RadauIIA)))
"""
struct RadauIIA <: RKMethod
    s::Int
end

"""
Runge-Kutta method with [`TableauRadauIIB`](@extref RungeKutta.Tableaus.TableauRadauIIB).

$(reference(Val(:RadauIIB)))
"""
struct RadauIIB <: RKMethod
    s::Int
end

function GeometricBase.tableau(method::Gauss, ::Type{T} = Float64) where {T}
    TableauGauss(T, method.s)
end
function GeometricBase.tableau(method::LobattoIII, ::Type{T} = Float64) where {T}
    TableauLobattoIII(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIA, ::Type{T} = Float64) where {T}
    TableauLobattoIIIA(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIB, ::Type{T} = Float64) where {T}
    TableauLobattoIIIB(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIC, ::Type{T} = Float64) where {T}
    TableauLobattoIIIC(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIID, ::Type{T} = Float64) where {T}
    TableauLobattoIIID(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIE, ::Type{T} = Float64) where {T}
    TableauLobattoIIIE(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIF, ::Type{T} = Float64) where {T}
    TableauLobattoIIIF(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIF̄, ::Type{T} = Float64) where {T}
    TableauLobattoIIIF̄(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIG, ::Type{T} = Float64) where {T}
    TableauLobattoIIIG(T, method.s)
end
function GeometricBase.tableau(method::RadauIA, ::Type{T} = Float64) where {T}
    TableauRadauIA(T, method.s)
end
function GeometricBase.tableau(method::RadauIB, ::Type{T} = Float64) where {T}
    TableauRadauIB(T, method.s)
end
function GeometricBase.tableau(method::RadauIIA, ::Type{T} = Float64) where {T}
    TableauRadauIIA(T, method.s)
end
function GeometricBase.tableau(method::RadauIIB, ::Type{T} = Float64) where {T}
    TableauRadauIIB(T, method.s)
end

GeometricBase.order(::Type{Gauss}) = "2s"
GeometricBase.order(::Type{LobattoIII}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIA}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIB}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIC}) = "2s-2"
GeometricBase.order(::Type{LobattoIIID}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIE}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIF}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIF̄}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIG}) = "2s-2"
GeometricBase.order(::Type{RadauIA}) = "2s-1"
GeometricBase.order(::Type{RadauIB}) = "2s-1"
GeometricBase.order(::Type{RadauIIA}) = "2s-1"
GeometricBase.order(::Type{RadauIIB}) = "2s-1"

isexplicit(::Type{Gauss}) = false
isexplicit(::Type{LobattoIII}) = false
isexplicit(::Type{LobattoIIIA}) = false
isexplicit(::Type{LobattoIIIB}) = false
isexplicit(::Type{LobattoIIIC}) = false
isexplicit(::Type{LobattoIIID}) = false
isexplicit(::Type{LobattoIIIE}) = false
isexplicit(::Type{LobattoIIIF}) = false
isexplicit(::Type{LobattoIIIF̄}) = false
isexplicit(::Type{LobattoIIIG}) = false
isexplicit(::Type{RadauIA}) = false
isexplicit(::Type{RadauIB}) = false
isexplicit(::Type{RadauIIA}) = false
isexplicit(::Type{RadauIIB}) = false

isimplicit(::Type{Gauss}) = true
isimplicit(::Type{LobattoIII}) = true
isimplicit(::Type{LobattoIIIA}) = true
isimplicit(::Type{LobattoIIIB}) = true
isimplicit(::Type{LobattoIIIC}) = true
isimplicit(::Type{LobattoIIID}) = true
isimplicit(::Type{LobattoIIIE}) = true
isimplicit(::Type{LobattoIIIF}) = true
isimplicit(::Type{LobattoIIIF̄}) = true
isimplicit(::Type{LobattoIIIG}) = true
isimplicit(::Type{RadauIA}) = true
isimplicit(::Type{RadauIB}) = true
isimplicit(::Type{RadauIIA}) = true
isimplicit(::Type{RadauIIB}) = true

issymmetric(::Type{Gauss}) = true
issymmetric(::Type{LobattoIII}) = false
issymmetric(::Type{LobattoIIIA}) = true
issymmetric(::Type{LobattoIIIB}) = true
issymmetric(::Type{LobattoIIIC}) = false
issymmetric(::Type{LobattoIIID}) = true
issymmetric(::Type{LobattoIIIE}) = true
issymmetric(::Type{LobattoIIIF}) = true
issymmetric(::Type{LobattoIIIF̄}) = true
issymmetric(::Type{LobattoIIIG}) = true
issymmetric(::Type{RadauIA}) = false
issymmetric(::Type{RadauIB}) = false
issymmetric(::Type{RadauIIA}) = false
issymmetric(::Type{RadauIIB}) = false

issymplectic(::Type{Gauss}) = true
issymplectic(::Type{LobattoIII}) = false
issymplectic(::Type{LobattoIIIA}) = false
issymplectic(::Type{LobattoIIIB}) = false
issymplectic(::Type{LobattoIIIC}) = false
issymplectic(::Type{LobattoIIID}) = true
issymplectic(::Type{LobattoIIIE}) = true
issymplectic(::Type{LobattoIIIF}) = false
issymplectic(::Type{LobattoIIIF̄}) = false
issymplectic(::Type{LobattoIIIG}) = true
issymplectic(::Type{RadauIA}) = false
issymplectic(::Type{RadauIB}) = false
issymplectic(::Type{RadauIIA}) = false
issymplectic(::Type{RadauIIB}) = false

# Partitioned Runge-Kutta Methods

"""
    SymplecticEulerARK

Symplectic Euler method using implicit Euler for q and explicit Euler for p.

The tableau evaluates at ``(q_{n+1}, p_{n})``, which is Euler-A of Leimkuhler and Reich, *Simulating
Hamiltonian Dynamics* (2004), Eqs. (4.8)-(4.9).
"""
struct SymplecticEulerARK <: EPRKMethod end

"""
    SymplecticEulerBRK

Symplectic Euler method using explicit Euler for q and implicit Euler for p.

The tableau evaluates at ``(q_{n}, p_{n+1})``, which is Euler-B of Leimkuhler and Reich, *Simulating
Hamiltonian Dynamics* (2004), Eqs. (4.6)-(4.7).
"""
struct SymplecticEulerBRK <: EPRKMethod end

function GeometricBase.tableau(::SymplecticEulerARK, ::Type{T} = Float64) where {T}
    PartitionedTableau(:SymplecticEulerA, TableauImplicitEuler(T), TableauExplicitEuler(T))
end
function GeometricBase.tableau(::SymplecticEulerBRK, ::Type{T} = Float64) where {T}
    PartitionedTableau(:SymplecticEulerB, TableauExplicitEuler(T), TableauImplicitEuler(T))
end

GeometricBase.order(::Type{SymplecticEulerARK}) = 1
GeometricBase.order(::Type{SymplecticEulerBRK}) = 1

issymplectic(::Type{SymplecticEulerARK}) = true
issymplectic(::Type{SymplecticEulerBRK}) = true

"""
Partitioned Runge-Kutta method [`TableauGauss`](@extref RungeKutta.Tableaus.TableauGauss) for both ``q`` and ``p``.

$(reference(Val(:Gauss)))
"""
struct PartitionedGauss <: IPRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIA`](@extref RungeKutta.Tableaus.TableauLobattoIIIA) for ``q`` and [`TableauLobattoIIIB`](@extref RungeKutta.Tableaus.TableauLobattoIIIB) for ``p``."
struct LobattoIIIAIIIB <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIB`](@extref RungeKutta.Tableaus.TableauLobattoIIIB) for ``q`` and [`TableauLobattoIIIA`](@extref RungeKutta.Tableaus.TableauLobattoIIIA) for ``p``."
struct LobattoIIIBIIIA <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIA`](@extref RungeKutta.Tableaus.TableauLobattoIIIA) for ``q`` and [`TableauLobattoIIIĀ`](@extref RungeKutta.Tableaus.TableauLobattoIIIĀ) for ``p``."
struct LobattoIIIAIIIĀ <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIB`](@extref RungeKutta.Tableaus.TableauLobattoIIIB) for ``q`` and [`TableauLobattoIIIB̄`](@extref RungeKutta.Tableaus.TableauLobattoIIIB̄) for ``p``."
struct LobattoIIIBIIIB̄ <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIC`](@extref RungeKutta.Tableaus.TableauLobattoIIIC) for ``q`` and [`TableauLobattoIIIC̄`](@extref RungeKutta.Tableaus.TableauLobattoIIIC̄) for ``p``."
struct LobattoIIICIIIC̄ <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIC̄`](@extref RungeKutta.Tableaus.TableauLobattoIIIC̄) for ``q`` and [`TableauLobattoIIIC`](@extref RungeKutta.Tableaus.TableauLobattoIIIC) for ``p``."
struct LobattoIIIC̄IIIC <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIID`](@extref RungeKutta.Tableaus.TableauLobattoIIID) for ``q`` and [`TableauLobattoIIID̄`](@extref RungeKutta.Tableaus.TableauLobattoIIID̄) for ``p``."
struct LobattoIIIDIIID̄ <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIE`](@extref RungeKutta.Tableaus.TableauLobattoIIIE) for ``q`` and [`TableauLobattoIIIĒ`](@extref RungeKutta.Tableaus.TableauLobattoIIIĒ) for ``p``."
struct LobattoIIIEIIIĒ <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIF`](@extref RungeKutta.Tableaus.TableauLobattoIIIF) for ``q`` and [`TableauLobattoIIIF̄`](@extref RungeKutta.Tableaus.TableauLobattoIIIF̄) for ``p``."
struct LobattoIIIFIIIF̄ <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIF̄`](@extref RungeKutta.Tableaus.TableauLobattoIIIF̄) for ``q`` and [`TableauLobattoIIIF`](@extref RungeKutta.Tableaus.TableauLobattoIIIF) for ``p``."
struct LobattoIIIF̄IIIF <: PRKMethod
    s::Int
end

"Partitioned Runge-Kutta method with [`TableauLobattoIIIG`](@extref RungeKutta.Tableaus.TableauLobattoIIIG) for ``q`` and [`TableauLobattoIIIḠ`](@extref RungeKutta.Tableaus.TableauLobattoIIIḠ) for ``p``."
struct LobattoIIIGIIIḠ <: PRKMethod
    s::Int
end

function GeometricBase.tableau(method::PartitionedGauss, ::Type{T} = Float64) where {T}
    PartitionedTableau(TableauGauss(T, method.s))
end
function GeometricBase.tableau(method::LobattoIIIAIIIB, ::Type{T} = Float64) where {T}
    TableauLobattoIIIAIIIB(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIBIIIA, ::Type{T} = Float64) where {T}
    TableauLobattoIIIBIIIA(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIAIIIĀ, ::Type{T} = Float64) where {T}
    TableauLobattoIIIAIIIĀ(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIBIIIB̄, ::Type{T} = Float64) where {T}
    TableauLobattoIIIBIIIB̄(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIICIIIC̄, ::Type{T} = Float64) where {T}
    TableauLobattoIIICIIIC̄(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIC̄IIIC, ::Type{T} = Float64) where {T}
    TableauLobattoIIIC̄IIIC(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIDIIID̄, ::Type{T} = Float64) where {T}
    TableauLobattoIIIDIIID̄(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIEIIIĒ, ::Type{T} = Float64) where {T}
    TableauLobattoIIIEIIIĒ(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIFIIIF̄, ::Type{T} = Float64) where {T}
    TableauLobattoIIIFIIIF̄(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIF̄IIIF, ::Type{T} = Float64) where {T}
    TableauLobattoIIIF̄IIIF(T, method.s)
end
function GeometricBase.tableau(method::LobattoIIIGIIIḠ, ::Type{T} = Float64) where {T}
    TableauLobattoIIIGIIIḠ(T, method.s)
end

GeometricBase.order(::Type{PartitionedGauss}) = "2s"
GeometricBase.order(::Type{LobattoIIIAIIIB}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIBIIIA}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIAIIIĀ}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIBIIIB̄}) = "2s-2"
GeometricBase.order(::Type{LobattoIIICIIIC̄}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIC̄IIIC}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIDIIID̄}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIEIIIĒ}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIFIIIF̄}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIF̄IIIF}) = "2s-2"
GeometricBase.order(::Type{LobattoIIIGIIIḠ}) = "2s-2"

issymplectic(::Type{PartitionedGauss}) = true
issymplectic(::Type{LobattoIIIAIIIB}) = true
issymplectic(::Type{LobattoIIIBIIIA}) = true
issymplectic(::Type{LobattoIIIAIIIĀ}) = true
issymplectic(::Type{LobattoIIIBIIIB̄}) = true
issymplectic(::Type{LobattoIIICIIIC̄}) = true
issymplectic(::Type{LobattoIIIC̄IIIC}) = true
issymplectic(::Type{LobattoIIIDIIID̄}) = true
issymplectic(::Type{LobattoIIIEIIIĒ}) = true
issymplectic(::Type{LobattoIIIFIIIF̄}) = true
issymplectic(::Type{LobattoIIIF̄IIIF}) = true
issymplectic(::Type{LobattoIIIGIIIḠ}) = true
