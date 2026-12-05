
abstract type RKMethod <: ODEMethod end
abstract type PRKMethod <: PODEMethod end

const RungeKuttaMethod = Union{RKMethod, PRKMethod}

function GeometricBase.tableau(method::RKMethod, args...; kwargs...)
    error("No tableau for Runge-Kutta method $(typeof(method)) provided")
end
function GeometricBase.tableau(method::PRKMethod, args...; kwargs...)
    error("No tableau for partitioned Runge-Kutta method $(typeof(method)) provided")
end

# The tableau `tab` with coefficients of type `T`, for a method that stores its tableau and so
# cannot build it again in `T`. Each coefficient and its compensation term are added in the
# wider of the two types, and `Tableau{T}` splits the sum into a part of type `T` and a
# remainder, so the conversion keeps the precision that `tab` carries, as far as a part and a
# remainder of type `T` hold it. The constructors take the number of stages as a value, so the
# type of the result is asserted.
_convert_tableau(::Type{T}, tab::Tableau{T}) where {T} = tab
function _convert_tableau(::Type{T}, tab::Tableau{S, N, RT, L}) where {T, S, N, RT, L}
    P = promote_type(T, S)
    Tableau{T}(tab.name, tab.o, tab.s, P.(tab.a) .+ P.(tab.â), P.(tab.b) .+ P.(tab.b̂),
        P.(tab.c) .+ P.(tab.ĉ); R∞ = tab.R∞)::Tableau{T, N, RT, L}
end
_convert_tableau(::Type{T}, tab::PartitionedTableau{T}) where {T} = tab
function _convert_tableau(::Type{T},
        tab::PartitionedTableau{S, N, RT, RTq, RTp, L}) where {T, S, N, RT, RTq, RTp, L}
    PartitionedTableau{T}(tab.name, tab.o, _convert_tableau(T, tab.q),
        _convert_tableau(T, tab.p); R∞ = tab.R∞)::PartitionedTableau{T, N, RT, RTq, RTp, L}
end

GeometricBase.order(method::RungeKuttaMethod) = order(tableau(method))

nstages(method::RungeKuttaMethod) = RungeKutta.nstages(tableau(method))
eachstage(method::RungeKuttaMethod) = RungeKutta.eachstage(tableau(method))
coefficients(method::RungeKuttaMethod) = RungeKutta.coefficients(tableau(method))
weights(method::RungeKuttaMethod) = RungeKutta.weights(tableau(method))
nodes(method::RungeKuttaMethod) = RungeKutta.nodes(tableau(method))

function print_reference(io, method::RungeKuttaMethod)
    try
        ismissing(reference(tableau(method))) || print(io, reference(tableau(method)))
    catch e
        # a tableau without a literature reference has no `reference` method
        e isa MethodError && e.f === reference || rethrow()
    end
    return nothing
end

ispodemethod(::Union{RKMethod, Type{<:RKMethod}}) = true
ishodemethod(::Union{RKMethod, Type{<:RKMethod}}) = true
isiodemethod(::Union{RKMethod, Type{<:RKMethod}}) = true
islodemethod(::Union{RKMethod, Type{<:RKMethod}}) = true
ishodemethod(::Union{PRKMethod, Type{<:PRKMethod}}) = true
isiodemethod(::Union{PRKMethod, Type{<:PRKMethod}}) = true
islodemethod(::Union{PRKMethod, Type{<:PRKMethod}}) = true

isexplicit(method::RungeKuttaMethod) = RungeKutta.isexplicit(tableau(method))
isimplicit(method::RungeKuttaMethod) = RungeKutta.isimplicit(tableau(method))
issymmetric(method::RungeKuttaMethod) = RungeKutta.issymmetric(tableau(method))
issymplectic(method::RungeKuttaMethod) = RungeKutta.issymplectic(tableau(method))
# isenergypreserving(method::RungeKuttaMethod) = RungeKutta.order(tableau(method))
# isstifflyaccurate(method::RungeKuttaMethod) = RungeKutta.order(tableau(method))

function Base.show(io::IO, method::RKMethod)
    print(io, "\nRunge-Kutta Method with Tableau: $(description(tableau(method)))\n")
    print(io, string(tableau(method)))
    print_reference(io, method)
end

function Base.show(io::IO, method::PRKMethod)
    print(io, "\nPartitioned Runge-Kutta Method with Tableau: $(description(tableau(method)))\n")
    print(io, string(tableau(method).q))
    print(io, string(tableau(method).p))
    print_reference(io, method)
end

const StageVector{T} = Vector{<:AbstractVector{T}}

function GeometricBase.tableau(
        int::GeometricIntegrator{<:EquationProblem{ST, DT, TT}, <:RKMethod},
        args...; kwargs...) where {ST, DT, TT}
    tableau(method(int), TT)
end

function initmethod(method::RKMethod, ::GeometricProblem{ST, DT, TT}) where {ST, DT, TT}
    RK(method, TT)
end
function initmethod(method::PRKMethod, ::GeometricProblem{ST, DT, TT}) where {ST, DT, TT}
    PRK(method, TT)
end

function GeometricIntegrator(problem::AbstractProblemPODE{DT, TT},
        method::RKMethod, args...; kwargs...) where {DT, TT}
    GeometricIntegrator(problem, PRK(method, TT), args...; kwargs...)
end
