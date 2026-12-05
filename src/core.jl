import LinearAlgebra

"""
    AbstractApprox

Supertype of types specifying how equality or approximate equality should
be computed. See `Equal`, `Approx`, and `UpToPhase`.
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
    isapprox(x, y, a::Approx)

Use the definition of approximate equality specified by `a` to determine
if `x` is approximately `y`.
"""
Base.isapprox(x, y, a::Approx) = _isapprox(x, y; a.kw...)

# `isapprox(x, y; kws...)`, but with the keyword `norm` applied to `x - y` on every Julia version.
# Julia 1.13's LinearAlgebra measures `x - y` with the default norm even when `norm` is given,
# and uses `norm` only for `norm(x)` and `norm(y)`. For numbers, `norm` is dropped: it can only
# be `abs`, and Julia before 1.6 does not accept it.
_isapprox(x, y; kws...) = isapprox(x, y; kws...)
_isapprox(x::Number, y::Number; norm = abs, kws...) = isapprox(x, y; kws...)
function _isapprox(
        x::AbstractArray, y::AbstractArray;
        atol::Real = 0,
        rtol::Real = Base.rtoldefault(
            LinearAlgebra.promote_leaf_eltypes(x), LinearAlgebra.promote_leaf_eltypes(y), atol
        ),
        nans::Bool = false, norm::Function = LinearAlgebra.norm
    )
    norm === LinearAlgebra.norm && return isapprox(x, y; atol = atol, rtol = rtol, nans = nans)
    d = norm(x - y)
    if isfinite(d)
        return iszero(rtol) ? d <= atol : d <= max(atol, rtol * max(norm(x), norm(y)))
    end
    # As `isapprox` does, fall back to comparing elements
    return all(((a, b),) -> _isapprox(a, b; atol = atol, rtol = rtol, nans = nans), zip(x, y))
end

# The absolute tolerance `max(atol, rtol * scale)` that `isapprox(x, y; atol, rtol)` uses
# when `scale` is `max(norm(x), norm(y))`, with the defaults of `isapprox`.
function _abstol(approx_test, scale, ::Type{T}) where {T}
    atol = get(approx_test.kw, :atol, 0)
    rtol = get(approx_test.kw, :rtol, iszero(atol) ? sqrt(eps(T)) : zero(T))
    return max(atol, rtol * scale)
end


# The phase `z` that minimizes `abs(x - z * y)` makes `abs(x - z * y) == abs(abs(x) - abs(y))`.
Base.isapprox(x::Number, y::Number, a::UpToPhase) = _isapprox(abs(x), abs(y); a.kw...)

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
    return _isapprox(A, _optimal_phase(A, B) .* B; a.kw...)
end

# `LinearAlgebra.I` and other `UniformScaling`s, which are not arrays (issue #11). As `isapprox`
# does, a non-square matrix throws a `DimensionMismatch`.
Base.isapprox(A::AbstractMatrix, J::LinearAlgebra.UniformScaling, a::UpToPhase) =
    isapprox(A, Matrix(J, LinearAlgebra.checksquare(A), size(A, 1)), a)
Base.isapprox(J::LinearAlgebra.UniformScaling, A::AbstractMatrix, a::UpToPhase) =
    isapprox(Matrix(J, LinearAlgebra.checksquare(A), size(A, 1)), A, a)
