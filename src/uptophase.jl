### Predicates with `UpToPhase`
###
### `P(A, UpToPhase(; kw...))` is true if `P(e^{iθ} A)` holds for some single phase θ, the
### same θ for every element of `A`. Arrays are compared in norm, as with `Approx(; kw...)`,
### after choosing the best phase (see `isapprox(A, B, ::UpToPhase)` in core.jl).
### (Before v3, the matrix predicates compared element by element, each pair with its own
### phase, so for example `ishermitian([1 1im; 1 1], UpToPhase())` was `true`.)
###
### How this works out for each predicate:
###
### - Predicates unchanged by a phase: `iszero`, `isdiag`, `istriu`, `istril`, `isbanded`,
###   `issymmetric` (`e^{iθ}S` is symmetric iff `S` is), `isunitary`, `isnormal`,
###   `commutes`, `anticommutes`. These are the same as with `Approx(; kw...)`. Phases on `X`
###   and `Y` are scalars, which factor out of `X * Y` and `Y * X`, so
###   `commutes(X, Y, UpToPhase())` is ordinary commutation. (Note that "`X * Y ≈ ω Y * X` for
###   some phase ω" is a different relation; it holds, for example, for anticommuting matrices.
###   Test it with `isapprox(X * Y, Y * X, UpToPhase())`.)
### - `isone(A)`: `A ≈ e^{iθ} I`.
### - `ishermitian(A)`: `A ≈ e^{iφ} A'`. (If `A = e^{iθ} H` with `H` Hermitian, then
###   `A = e^{2iθ} A'`; conversely, if `A = e^{iφ} A'`, then `e^{-iφ/2} A` is Hermitian.)
### - `isinvolution(m)`: `m * m ≈ e^{iφ} I`. `isidempotent(m)`: `m * m ≈ e^{iθ} m`.
### - `isreal(A)`: `e^{-iθ} A` is real, where θ minimizes the Frobenius norm of the imaginary
###   part of `e^{-iθ} A` (see `_real_phase`). Every scalar is real up to a phase.
### - `isinteger(z)`: `abs(z)` is an integer (see base_applications.jl).
### - `isposdef(A)`, `ispossemidef(A)`: the trace of a positive semidefinite matrix is real and
###   non-negative, so θ is minus the phase of `tr(A)`. Every nonzero scalar is positive up to
###   a phase, and every scalar is non-negative up to a phase.
### - `isprobdist(v)`: θ is minus the phase of `sum(v)`.

_approx(a::UpToPhase) = Approx(; a.kw...)

## Predicates unchanged by a phase

iszero(A::AbstractArray, a::UpToPhase) = iszero(A, _approx(a))
istriu(A::AbstractMatrix, k::Integer, a::UpToPhase) = istriu(A, k, _approx(a))
istril(A::AbstractMatrix, k::Integer, a::UpToPhase) = istril(A, k, _approx(a))
isbanded(A::AbstractMatrix, kl::Integer, ku::Integer, a::UpToPhase) = isbanded(A, kl, ku, _approx(a))
isdiag(A::AbstractMatrix, a::UpToPhase) = isdiag(A, _approx(a))
isdiag(A::HermOrSym, a::UpToPhase) = isdiag(A, _approx(a))
isunitary(m::AbstractMatrix, a::UpToPhase) = isunitary(m, _approx(a))
isnormal(m::AbstractMatrix, a::UpToPhase) = isnormal(m, _approx(a))
commutes(X, Y, a::UpToPhase) = commutes(X, Y, _approx(a))
anticommutes(X, Y, a::UpToPhase) = anticommutes(X, Y, _approx(a))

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

issymmetric(A::AbstractMatrix, a::UpToPhase) = issymmetric(A, _approx(a))
issymmetric(A::AbstractMatrix{<:Real}, a::UpToPhase) = issymmetric(A, _approx(a))
issymmetric(::Symmetric, ::UpToPhase) = true
issymmetric(::Hermitian{<:Real}, ::UpToPhase) = true
# A Hermitian matrix is symmetric iff it is real (not just real up to a phase)
issymmetric(A::Hermitian{<:Complex}, a::UpToPhase) = isreal(A, _approx(a))

## isreal

isreal(::Complex, ::UpToPhase) = true
isreal(::AbstractArray{<:Real}, ::UpToPhase) = true
isreal(::HermOrSym{<:Real}, ::UpToPhase) = true
isreal(A::AbstractArray, a::UpToPhase) = isreal(_real_phase(A) .* A, _approx(a))
isreal(A::HermOrSym, a::UpToPhase) = isreal(_real_phase(A) .* A, _approx(a))

# The phase `r` that minimizes the Frobenius norm of `imag(r * A)`. With `s = sum(x^2 for x in A)`,
# `norm(imag(r * A))^2 == (norm(A)^2 - real(r^2 * s)) / 2`, which is least when `r^2 * s` is
# real and positive, that is, when `r^2` is the phase of `conj(s)`. Either square root will do,
# since `imag(-r * A) == -imag(r * A)`. Non-finite terms are skipped, as in `_optimal_phase`.
function _real_phase(A)
    s = zero(float(eltype(A)))
    for x in A
        p = x * x
        isfinite(p) && (s += p)
    end
    return iszero(s) ? one(s) : sqrt(conj(sign(s)))
end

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
    return _isposdef(r .* m, _approx(a), posdeffunc)
end

## isprobdist

function isprobdist(itr, a::UpToPhase)
    vals = _values_vector(itr)
    isempty(vals) && return false
    r = cis(-angle(sum(vals)))
    return isprobdist(r .* vals, _approx(a))
end
