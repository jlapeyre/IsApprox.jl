### Predicates with `UpToPhase`
###
### `P(A, UpToPhase(; kw...))` is true if `P(e^{iθ} A)` holds for some single phase θ, the
### same θ for every element of `A`. Elements are compared with `isapprox(x, y; kw...)`.
### (Before v3, the matrix predicates compared element by element, each pair with its own
### phase, so for example `ishermitian([1 1im; 1 1], UpToPhase())` was `true`.)
###
### How this works out for each predicate:
###
### - Predicates unchanged by a phase: `iszero`, `isdiag`, `istriu`, `istril`, `isbanded`,
###   `issymmetric` (`e^{iθ}S` is symmetric iff `S` is), `isunitary`, `isnormal`,
###   `commutes`, `anticommutes`. Phases on `X` and `Y` are scalars, which factor out of
###   `X * Y` and `Y * X`, so `commutes(X, Y, UpToPhase())` is ordinary commutation. (Note that
###   "`X * Y ≈ ω Y * X` for some phase ω" is a different relation; it holds, for example, for
###   anticommuting matrices. Test it with `isapprox(X * Y, Y * X, UpToPhase())`.)
###   These compare element-wise, like `EachApprox(; kw...)`.
### - `isone(A)`: `A ≈ e^{iθ} I`.
### - `ishermitian(A)`: `A ≈ e^{iφ} A'`. (If `A = e^{iθ} H` with `H` Hermitian, then
###   `A = e^{2iθ} A'`; conversely, if `A = e^{iφ} A'`, then `e^{-iφ/2} A` is Hermitian.)
### - `isinvolution(m)`: `m * m ≈ e^{iφ} I`. `isidempotent(m)`: `m * m ≈ e^{iθ} m`.
### - `isreal(A)`: `e^{-iθ} A` is real, where θ is the phase of the element of `A` with the
###   largest modulus. Every scalar is real up to a phase.
### - `isinteger(z)`: `abs(z)` is an integer (see base_applications.jl).
### - `isposdef(A)`, `ispossemidef(A)`: the trace of a positive semidefinite matrix is real and
###   non-negative, so θ is minus the phase of `tr(A)`. Every nonzero scalar is positive up to
###   a phase, and every scalar is non-negative up to a phase.
### - `isprobdist(v)`: θ is minus the phase of `sum(v)`.

_eachapprox(a::UpToPhase) = EachApprox(; a.kw...)
_approx(a::UpToPhase) = Approx(; a.kw...)

## isone

isone(A::AbstractMatrix, a::UpToPhase) =
    _require_one_based_indexing(A) && _issquare(A) && isapprox(A, one(A), a)
isone(A::StridedMatrix, a::UpToPhase) =
    _require_one_based_indexing(A) && _issquare(A) && isapprox(A, one(A), a)

## ishermitian

ishermitian(A::AbstractMatrix, a::UpToPhase) = _issquare(A) && isapprox(A, adjoint(A), a)
ishermitian(::Hermitian, ::UpToPhase) = true
ishermitian(::Symmetric{<:Real}, ::UpToPhase) = true
# e^{iθ} S is Hermitian iff S is real up to a phase
ishermitian(A::Symmetric{<:Complex}, a::UpToPhase) = isreal(A, a)

## issymmetric: unchanged by a phase

issymmetric(A::AbstractMatrix, a::UpToPhase) = issymmetric(A, _eachapprox(a))
issymmetric(A::AbstractMatrix{<:Real}, a::UpToPhase) = issymmetric(A, _eachapprox(a))
issymmetric(::Symmetric, ::UpToPhase) = true
issymmetric(::Hermitian{<:Real}, ::UpToPhase) = true
# A Hermitian matrix is symmetric iff it is real (not just real up to a phase)
issymmetric(A::Hermitian{<:Complex}, a::UpToPhase) = isreal(A, _eachapprox(a))

## isreal

isreal(::Complex, ::UpToPhase) = true
isreal(::AbstractArray{<:Real}, ::UpToPhase) = true
isreal(::HermOrSym{<:Real}, ::UpToPhase) = true
isreal(A::AbstractArray, a::UpToPhase) = _isreal_uptophase(A, a)
isreal(A::HermOrSym, a::UpToPhase) = _isreal_uptophase(A, a)

function _isreal_uptophase(A, a::UpToPhase)
    isempty(A) && return true
    # Use the largest element to fix the phase, for numerical stability
    p = first(A)
    for x in A
        abs(x) > abs(p) && (p = x)
    end
    r = cis(-angle(p))
    ap = _approx(a)
    return all(x -> isreal(r * x, ap), A)
end

## isunitary: unchanged by a phase

isunitary(m::AbstractMatrix, a::UpToPhase) = isunitary(m, _eachapprox(a))

## commutes, anticommutes: unchanged by a phase

commutes(X, Y, a::UpToPhase) = commutes(X, Y, _eachapprox(a))
anticommutes(X, Y, a::UpToPhase) = anticommutes(X, Y, _eachapprox(a))

## isinvolution

isinvolution(m::AbstractMatrix, a::UpToPhase) =
    _require_one_based_indexing(m) && _issquare(m) && isone(m * m, a)

## isposdef, ispossemidef

ispossemidef(::Real, ::UpToPhase) = true
ispossemidef(::Complex, ::UpToPhase) = true
isposdef(x::Real, a::UpToPhase) = !iszero(x, a)
isposdef(z::Complex, a::UpToPhase) = !iszero(z, a)

function _isposdef(m::AbstractMatrix, a::UpToPhase, posdeffunc)
    _require_one_based_indexing(m)
    _issquare(m) || return false
    r = cis(-angle(LinearAlgebra.tr(m)))
    return _isposdef(r .* m, _eachapprox(a), posdeffunc)
end

## isprobdist

function isprobdist(itr, a::UpToPhase)
    vals = itr isa AbstractDict ? collect(values(itr)) : collect(itr)
    isempty(vals) && return false
    r = cis(-angle(sum(vals)))
    return isprobdist(r .* vals, _eachapprox(a))
end
