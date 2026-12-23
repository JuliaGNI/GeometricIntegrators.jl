# Take `n` warm `@allocated` readings of `f(args...; kw...)` after one warm-up call and return
# their minimum, so a stray runtime or cross-thread allocation in one reading does not fail an
# allocation assertion. Passing `f` and its arguments through this barrier keeps concrete types
# and avoids closure-capture boxing. Positional `n` keeps `n` from colliding with a keyword of
# `f`.
function min_allocated(n::Int, f::F, args...; kw...) where {F}
    n >= 1 || throw(ArgumentError("min_allocated requires n >= 1, got $n"))
    f(args...; kw...)
    bytes = typemax(Int)
    for _ in 1:n
        bytes = min(bytes, @allocated f(args...; kw...))
    end
    return bytes
end

min_allocated(f::F, args...; kw...) where {F} = min_allocated(5, f, args...; kw...)
