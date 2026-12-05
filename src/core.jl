"""
    AbstractApprox

Supertype of types specifying how equality or approximate equality should
be computed. See `Equal`, `Approx`, and `EachApprox`.
"""
abstract type AbstractApprox end

if VERSION < v"1.7"
    const Pairs = Base.Iterators.Pairs
else
    const Pairs = Base.Pairs
end

"""
    Equal <: AbstractApprox

Approximate equality test that actually demands strict equality.
"""
struct Equal <: AbstractApprox
end

"""
    EachApprox <: AbstractApprox

Demands that each pair of elements are approximately equal.
`kw` are keyword pairs that are forwarded to `isapprox`.
"""
struct EachApprox{T} <: AbstractApprox
    kw::T
    function EachApprox(kw::Pairs)
        return new{typeof(kw)}(kw)
    end
end
EachApprox(; kws...) = EachApprox(kws)

"""
   Approx(; kws...) <: AbstractApprox

Specifies using the legacy `isapprox` interface. For example, for
`AbstractMatrix`, vector norms are used to test closeness.  `kw` are keyword
pairs that are forwarded to `isapprox`.  For example, `Approx(atol=1e-9)`.
"""
struct Approx{T} <: AbstractApprox
    kw::T
    function Approx(kw::Pairs)
        return new{typeof(kw)}(kw)
    end
end

Approx(; kws...) = Approx(kws)

"""
    isapprox(x, y, ::Equal)

Return `true` if `x == y`.
"""
Base.isapprox(x, y, ::Equal) = (x == y)

# Square in the sense of `LinearAlgebra.checksquare`, but returning a `Bool`.
_issquare(A::AbstractMatrix) = axes(A, 1) == axes(A, 2)

"""
    isapprox(x, y, a::Union{EachApprox, Approx})

Use the definition of approximate equality specified by `a` to determine
if `x` is approximately `y`.
"""
Base.isapprox(x, y, a::Union{EachApprox, Approx}) = isapprox(x, y; a.kw...)

"""
    isapprox(A::AbstractArray, B::AbstractArray, a::EachApprox)

Compute element-wise approximate equality.
"""
function Base.isapprox(A::AbstractArray, B::AbstractArray, approx::EachApprox)
    # Like `==`, arrays of different shapes are never equal.
    axes(A) == axes(B) || return false
    for (x, y) in zip(A, B)
        if ! isapprox(x, y, approx)
            return false
        end
    end
    return true
end

"""
    UpToPhase(; kws...) <: AbstractApprox

Approximate equality up to a single global phase, that is, a number whose absolute value is one.
`isapprox(A, B, UpToPhase())` is true if `A ≈ e^{iθ} B` for some θ, the same θ for every element.
For a predicate `P`, such as `ishermitian` or `isone`, `P(A, UpToPhase())` is true if
`P(e^{iθ} A)` holds for some θ. Elements are compared with `isapprox(x, y; kws...)`.
"""
struct UpToPhase{T} <: AbstractApprox
    kw::T
    function UpToPhase(kw::Pairs)
        return new{typeof(kw)}(kw)
    end
end
UpToPhase(; kws...) = UpToPhase(kws)

function Base.isapprox(x::Number, y::Number, a::UpToPhase)
    aa = Approx(; a.kw...)
    if isapprox(x, zero(x), aa)
        return isapprox(y, zero(y), aa)
    elseif isapprox(y, zero(y), aa)
        return isapprox(x, zero(x), aa)
    end
    return isunitary(x / y, aa)
end

function Base.isapprox(A::AbstractArray, B::AbstractArray, _app::UpToPhase)
    axes(A) == axes(B) || return false
    app = Approx(; _app.kw...)
    seen_non_zero_flag = false
    z = zero(eltype(A)) # TODO use promotion
    for (a, b) in zip(A, B)
        if iszero(a, app)
            !iszero(b, app) && return false
        elseif iszero(b, app)
            !iszero(a, app) && return false
        else
            if !seen_non_zero_flag
                z = a / b
                isunitary(z, app) || return false
                seen_non_zero_flag = true
            else
                isapprox(a, z * b, app) || return false
            end
        end
    end
    return true
end
