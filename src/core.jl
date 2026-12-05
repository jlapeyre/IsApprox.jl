"""
    AbstractApprox

Supertype of types specifying how equality or approximate equality should
be computed. See `Equal`, `Approx`, `EachApprox`, and `UpToPhase`.
"""
abstract type AbstractApprox end

if VERSION < v"1.7"
    const Pairs = Base.Iterators.Pairs
else
    const Pairs = Base.Pairs
end

"""
    Equal() <: AbstractApprox

Approximate equality test that actually demands exact equality, `x == y`.
"""
struct Equal <: AbstractApprox
end

"""
    EachApprox(; kws...) <: AbstractApprox

Demands that each pair of elements is approximately equal, according to
`isapprox(x, y; kws...)`. For example, `EachApprox(atol=1e-9)`.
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

Specifies closeness as defined by `isapprox(x, y; kws...)`. For arrays, this compares in
norm. For example, `Approx(atol=1e-9)`.
"""
struct Approx{T} <: AbstractApprox
    kw::T
    function Approx(kw::Pairs)
        return new{typeof(kw)}(kw)
    end
end

Approx(; kws...) = Approx(kws)

"""
    UpToPhase(; kws...) <: AbstractApprox

Approximate equality up to a single global phase, that is, a number whose absolute value is one.
`isapprox(A, B, UpToPhase())` is true if `A ≈ e^{iθ} B` for some θ, the same θ for every element.
For a predicate `P`, such as `ishermitian` or `isone`, `P(A, UpToPhase())` is true if
`P(e^{iθ} A)` holds for some θ.

Arrays are compared in norm, as with `Approx`, after multiplying `B` by the phase `z` that
minimizes the Frobenius norm `norm(A - z * B)`, namely the phase of `dot(B, A)`. That is,
`isapprox(A, B, UpToPhase(; kws...))` is `isapprox(A, z * B; kws...)`. The keywords are those of
`isapprox`, including `norm`; for example, `UpToPhase(norm = x -> maximum(abs, x))` requires every
pair of elements to agree to within the tolerance. The phase is optimal for the Frobenius norm,
and close to optimal for others when `A` and `B` agree up to a phase.
"""
struct UpToPhase{T} <: AbstractApprox
    kw::T
    function UpToPhase(kw::Pairs)
        return new{typeof(kw)}(kw)
    end
end
UpToPhase(; kws...) = UpToPhase(kws)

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

## How `EachApprox` compares arrays
##
## `EachApprox` compares arrays element by element, so that a test can return as soon as one
## pair of elements fails (an "early exit"). This is its purpose: when `A` is far from having a
## property, the answer may come after looking at a few elements, and no temporary array is
## allocated, unlike `Approx`, which computes e.g. `norm(A - B)`.
##
## The tolerance is the same for every pair, `max(atol, rtol * S)`, where `S` is the largest
## absolute value of the (finite) elements of the arrays compared. Equivalently,
## `isapprox(A, B, EachApprox(; kws...))` is `isapprox(A, B; norm = x -> maximum(abs, x), kws...)`:
## `Approx` with the max-norm instead of the Frobenius norm.
##
## Before v3, each pair was compared with its own tolerance, `rtol * max(abs(x), abs(y))`.
## That demands an exact zero whenever one element is zero, so a rounding error such as 5e-16,
## compared with the 0 of an identity matrix, failed unless `atol` was given; for example
## `isone(Q' * Q, EachApprox())` was false for an orthogonal `Q`.
##
## Finding `S` requires one pass over the elements before comparing them, so the early exit
## saves the comparisons, but not reading the arrays. An alternative (not implemented) would
## take the scale from a reference whose scale is known without a pass, e.g. `S = 1` when a
## matrix is compared with the identity in `isone`, `isunitary` and `isinvolution`. That keeps
## a true early exit in those cases, at the cost of a scale that depends on the predicate, and
## still needs a pass where there is no such reference, e.g. `ishermitian` compares `A` with `A'`.

# The absolute tolerance `max(atol, rtol * scale)` that `isapprox(x, y; atol, rtol)` uses
# when `scale` is `max(norm(x), norm(y))`, with the defaults of `isapprox`.
function _abstol(approx_test, scale, ::Type{T}) where {T}
    atol = get(approx_test.kw, :atol, 0)
    rtol = get(approx_test.kw, :rtol, iszero(atol) ? sqrt(eps(T)) : zero(T))
    return max(atol, rtol * scale)
end

_floattype(A::AbstractArray...) = float(real(promote_type(map(eltype, A)...)))

# Largest absolute value of the finite elements of the arrays, or zero
function _maxabs_finite(A::AbstractArray...)
    T = _floattype(A...)
    s = zero(T)
    for X in A, x in X
        a = abs(x)
        isfinite(a) && a > s && (s = a)
    end
    return s
end

# For element-wise loops: an `Approx` with the absolute tolerance that `approx_test`
# implies for these arrays. Other approx types are returned unchanged.
_scaled(approx_test::AbstractApprox, A...) = approx_test
_scaled(approx_test::EachApprox, A::AbstractArray{<:Number}...) =
    Approx(
    atol = _abstol(approx_test, _maxabs_finite(A...), _floattype(A...)), rtol = 0,
    nans = get(approx_test.kw, :nans, false)
)

"""
    isapprox(A::AbstractArray, B::AbstractArray, a::EachApprox)

Compare `A` and `B` element by element, with the same tolerance `max(atol, rtol * S)` for each
pair, where `S` is the largest absolute value of the elements. Return `false` as soon as one
pair differs by more.
"""
function Base.isapprox(A::AbstractArray{<:Number}, B::AbstractArray{<:Number}, approx::EachApprox)
    axes(A) == axes(B) || return false
    tol = _scaled(approx, A, B)
    for (x, y) in zip(A, B)
        isapprox(x, y, tol) || return false
    end
    return true
end

# Arrays whose elements are not numbers, e.g. arrays of arrays: compare each pair of elements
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


# The phase `z` that minimizes `abs(x - z * y)` makes `abs(x - z * y) == abs(abs(x) - abs(y))`.
Base.isapprox(x::Number, y::Number, a::UpToPhase) = isapprox(abs(x), abs(y); a.kw...)

# The phase `z` that minimizes the Frobenius norm `norm(A - z * B)` is the phase of `dot(B, A)`:
# `norm(A - z * B)^2 == norm(A)^2 + norm(B)^2 - 2 * real(conj(z) * dot(B, A))`. Non-finite terms
# are skipped, so that one `Inf` or `NaN` does not make the phase undefined. If the sum is zero,
# every phase is equally good, and `z = 1`.
#
# The test computes `norm(A - z * B)` directly rather than from the expression above, which
# cancels catastrophically when `A ≈ z * B`: at the default `rtol`, `norm(A - z * B)^2` is about
# `eps() * norm(A)^2`.
function _optimal_phase(A, B)
    s = zero(LinearAlgebra.dot(first(B), first(A)))
    for (x, y) in zip(A, B)
        p = LinearAlgebra.dot(y, x)
        isfinite(p) && (s += p)
    end
    return iszero(s) ? one(s) : sign(s)
end

function Base.isapprox(A::AbstractArray, B::AbstractArray, a::UpToPhase)
    axes(A) == axes(B) || return false
    isempty(A) && return true
    return isapprox(A, _optimal_phase(A, B) .* B; a.kw...)
end
