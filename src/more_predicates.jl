### Predicates added in v3.1: skew-Hermitian and skew-symmetric matrices, isometries,
### projectors, stochastic matrices, density matrices, pure states, and trace-preserving and
### unital quantum channels given by Kraus operators.

## isskewhermitian, isskewsymmetric

"""
    isskewhermitian(A, approx_test::AbstractApprox = Equal())

Return `true` if `A` is skew-Hermitian, `A == -A'`. With `Approx`, compare in norm, as
`isapprox(A, -A'; kws...)`. `A` is skew-Hermitian exactly when `im * A` is Hermitian, so with
`UpToPhase` this is the same as `ishermitian`.
"""
isskewhermitian(A) = isskewhermitian(A, Equal())

function isskewhermitian(A::AbstractMatrix, approx_test::AbstractApprox)
    indsm, indsn = axes(A)
    indsm == indsn || return false
    @inbounds for i in indsn, j in i:last(indsn)
        isapprox(A[i, j], -adjoint(A[j, i]), approx_test) || return false
    end
    return true
end
isskewhermitian(A::AbstractMatrix, approx_test::Approx) = _issquare(A) && isapprox(A, -adjoint(A), approx_test)
isskewhermitian(x::Number, approx_test::AbstractApprox) = isapprox(x, -conj(x), approx_test)
isskewhermitian(A::AbstractMatrix, a::UpToPhase) = ishermitian(A, a)
isskewhermitian(x::Number, a::UpToPhase) = ishermitian(x, a)

"""
    isskewsymmetric(A, approx_test::AbstractApprox = Equal())

Return `true` if `A` is skew-symmetric, `A == -transpose(A)`. With `Approx`, compare in norm,
as `isapprox(A, -transpose(A); kws...)`. A phase does not change whether `A` is skew-symmetric,
so `UpToPhase` is the same as `Approx`.
"""
isskewsymmetric(A) = isskewsymmetric(A, Equal())

function isskewsymmetric(A::AbstractMatrix, approx_test::AbstractApprox)
    indsm, indsn = axes(A)
    indsm == indsn || return false
    @inbounds for i in indsn, j in i:last(indsn)
        isapprox(A[i, j], -transpose(A[j, i]), approx_test) || return false
    end
    return true
end
isskewsymmetric(A::AbstractMatrix, approx_test::Approx) =
    _issquare(A) && isapprox(A, -transpose(A), approx_test)
isskewsymmetric(x::Number, approx_test::AbstractApprox) = iszero(x, approx_test)
isskewsymmetric(A::AbstractMatrix, a::UpToPhase) = isskewsymmetric(A, _approx(a))

## isisometry

"""
    isisometry(V, approx_test::AbstractApprox = Equal())

Return `true` if `V' * V == I`, that is, if the columns of `V` are orthonormal. `V` may have
more rows than columns; a matrix with more columns than rows is not an isometry. A square
isometry is unitary, so for square `V` this is the same as `isunitary`, which is `false` for
non-square matrices.

With `Approx`, `V' * V` is computed with BLAS `herk` (or `syrk`), which uses the symmetry of the
product, and compared with `I` in norm. With `Equal`, the columns are compared one pair at a
time, without computing `V' * V`. A phase does not change whether `V` is an isometry, so
`UpToPhase` is the same as `Approx`.
"""
isisometry(V) = isisometry(V, Equal())

function isisometry(V::AbstractMatrix, approx_test::AbstractApprox)
    size(V, 1) >= size(V, 2) || return false
    return _isunitary(V, approx_test)
end
function isisometry(V::AbstractMatrix, approx_test::Approx)
    _require_one_based_indexing(V)
    size(V, 1) >= size(V, 2) || return false
    return isapprox(V' * V, LinearAlgebra.I, approx_test)
end
isisometry(V::AbstractMatrix, a::UpToPhase) = isisometry(V, _approx(a))
isisometry(x::Number, approx_test::AbstractApprox) = isunitary(x, approx_test)

## isprojector

"""
    isprojector(P, approx_test::AbstractApprox = Equal())

Return `true` if `P` is an orthogonal projector, that is, Hermitian and idempotent:
`P == P'` and `P * P == P`. (A projector that need not be orthogonal is any idempotent matrix;
test it with `isidempotent`.)

Once `P` is known to be Hermitian, `P * P == P' * P`, which BLAS computes with half the work.
So this is faster than `ishermitian(P, a) && isidempotent(P, a)`: about 1.5 times as fast for a
dense 2000×2000 matrix, approaching twice as fast for larger ones, where the product dominates.
With `UpToPhase`, `P` is a phase times an orthogonal projector.
"""
isprojector(P) = isprojector(P, Equal())

function isprojector(P::AbstractMatrix, approx_test::AbstractApprox)
    _require_one_based_indexing(P)
    return ishermitian(P, approx_test) && isapprox(P' * P, P, approx_test)
end
isprojector(x::Number, approx_test::AbstractApprox) =
    ishermitian(x, approx_test) && isidempotent(x, approx_test)

## isstochastic, isdoublystochastic

"""
    isstochastic(A, approx_test::AbstractApprox = Equal(); dims = 1)

Return `true` if `A` is a stochastic matrix: its entries are non-negative and each slice along
`dims` sums to one, as with `sum(A; dims)`. By default (`dims = 1`) each column is a
probability distribution, so `A * p` is a probability vector for every probability vector `p`;
this is the convention for linear maps, and in quantum information. With `dims = 2` each row is
a probability distribution, the common convention for Markov chains, where `p' * A` is a
probability vector. `A` need not be square.

With `Approx`, the comparison is in norm, as for `isprobdist`: the sums must be close to a vector
of ones, and the negative part of `A` small relative to the norm of `A`. With `UpToPhase`, `A`
is a phase times a stochastic matrix.

See also `isdoublystochastic`.
"""
isstochastic(A; dims::Integer = 1) = isstochastic(A, Equal(); dims = dims)

function isstochastic(A::AbstractMatrix, approx_test::AbstractApprox; dims::Integer = 1)
    _check_dims(dims)
    return _sums_to_one(A, approx_test, dims) && _isnonnegative(A, approx_test)
end
function isstochastic(A::AbstractMatrix, a::UpToPhase; dims::Integer = 1)
    _check_dims(dims)
    r = cis(-angle(sum(A)))
    return isstochastic(r .* A, _approx(a); dims = dims)
end

"""
    isdoublystochastic(A, approx_test::AbstractApprox = Equal())

Return `true` if `A` is square, its entries are non-negative, and each row and each column
sums to one. See `isstochastic`.
"""
isdoublystochastic(A) = isdoublystochastic(A, Equal())

function isdoublystochastic(A::AbstractMatrix, approx_test::AbstractApprox)
    _issquare(A) || return false
    return _sums_to_one(A, approx_test, 1) && _sums_to_one(A, approx_test, 2) &&
        _isnonnegative(A, approx_test)
end
function isdoublystochastic(A::AbstractMatrix, a::UpToPhase)
    _issquare(A) || return false
    r = cis(-angle(sum(A)))
    return isdoublystochastic(r .* A, _approx(a))
end

_check_dims(dims) = dims in (1, 2) || throw(ArgumentError("dims must be 1 or 2, got $dims"))

function _sums_to_one(A, approx_test, dims)
    _require_one_based_indexing(A)
    s = vec(sum(A; dims = dims))
    return isapprox(s, ones(eltype(s), length(s)), approx_test)
end

_isnonnegative(A, approx_test::AbstractApprox) = all(x -> ispossemidef(x, approx_test), A)
# As in `isprobdist`: a small negative entry, such as a rounding error, relative to the norm
function _isnonnegative(A, approx_test::Approx)
    isreal(A, approx_test) || return false
    r = real.(A)
    T = float(eltype(r))
    negpart = LinearAlgebra.norm(min.(r, zero(eltype(r))))
    return negpart <= _abstol(approx_test, LinearAlgebra.norm(r), T)
end

## isdensitymatrix, ispure

"""
    isdensitymatrix(ρ, approx_test::AbstractApprox = Equal())

Return `true` if `ρ` is a density matrix: positive semidefinite (and so Hermitian) with trace
one. With `Approx`, positivity is as for `ispossemidef`, which compares eigenvalues with zero
relative to the largest eigenvalue. With `UpToPhase`, `ρ` is a phase times a density matrix.

See also `ispure`.
"""
isdensitymatrix(ρ) = isdensitymatrix(ρ, Equal())

function isdensitymatrix(ρ::AbstractMatrix, approx_test::AbstractApprox)
    _issquare(ρ) || return false
    return _istrace_one(ρ, approx_test) && ispossemidef(ρ, approx_test)
end
isdensitymatrix(x::Number, approx_test::AbstractApprox) =
    ispossemidef(x, approx_test) && isone(x, approx_test)

_istrace_one(ρ, approx_test) = isone(LinearAlgebra.tr(ρ), approx_test)

"""
    ispure(ρ, approx_test::AbstractApprox = Equal())

Return `true` if `ρ` is the density matrix of a pure state, `ρ == ψ * ψ'` for a unit vector `ψ`.

No eigenvalues are computed, so this is faster than `isdensitymatrix`, for example 5 times as
fast for a 1500×1500 matrix. With `Approx`, the test takes `O(n^2)` operations for an `n×n`
matrix: a column of `ρ` with the largest diagonal entry
gives `ψ` up to a phase, and `ρ` is compared in norm with `ψ * ψ'` (and its trace with one).
With `Equal`, `ρ` must be an orthogonal projector (see `isprojector`) with trace one, which
holds exactly for exact arithmetic, for example with rational entries. With `UpToPhase`, `ρ` is
a phase times a pure state.
"""
ispure(ρ) = ispure(ρ, Equal())

function ispure(ρ::AbstractMatrix, approx_test::AbstractApprox)
    _issquare(ρ) || return false
    return _istrace_one(ρ, approx_test) && isprojector(ρ, approx_test)
end
function ispure(ρ::AbstractMatrix, approx_test::Approx)
    _require_one_based_indexing(ρ)
    _issquare(ρ) || return false
    isempty(ρ) && return false
    _istrace_one(ρ, approx_test) || return false
    # For ρ = ψ * ψ', column j is ψ * conj(ψ[j]) and ρ[j, j] = abs2(ψ[j]), so ρ[:, j] / sqrt(ρ[j, j])
    # is ψ times a phase. The largest diagonal entry gives the most accurate ψ.
    j = argmax([real(ρ[i, i]) for i in axes(ρ, 1)])
    d = real(ρ[j, j])
    d > 0 || return false
    ψ = ρ[:, j] / sqrt(d)
    return isapprox(ρ, ψ * ψ', approx_test)
end
function ispure(ρ::AbstractMatrix, a::UpToPhase)
    _issquare(ρ) || return false
    r = cis(-angle(LinearAlgebra.tr(ρ)))
    return ispure(r .* ρ, _approx(a))
end
ispure(x::Number, approx_test::AbstractApprox) = isdensitymatrix(x, approx_test)

## istp, isunital: quantum channels given by Kraus operators

"""
    istp(kraus::AbstractVector{<:AbstractMatrix}, approx_test::AbstractApprox = Equal())

Return `true` if the quantum channel with Kraus operators `kraus` is trace preserving, that is,
`sum(K' * K for K in kraus) == I`. Each `K' * K` is computed with BLAS `herk` (or `syrk`).
With `Approx`, the sum is compared with `I` in norm. A phase on any Kraus operator does not
change the channel, so `UpToPhase` is the same as `Approx`.

See also `isunital`.
"""
istp(kraus) = istp(kraus, Equal())

istp(kraus::AbstractVector{<:AbstractMatrix}, approx_test::AbstractApprox) =
    _kraus_sum_isone(K -> K' * K, kraus, approx_test)
istp(kraus::AbstractVector{<:AbstractMatrix}, a::UpToPhase) = istp(kraus, _approx(a))

"""
    isunital(kraus::AbstractVector{<:AbstractMatrix}, approx_test::AbstractApprox = Equal())

Return `true` if the quantum channel with Kraus operators `kraus` is unital, that is, maps the
identity to the identity: `sum(K * K' for K in kraus) == I`. As for `istp`, `UpToPhase` is the
same as `Approx`.
"""
isunital(kraus) = isunital(kraus, Equal())

isunital(kraus::AbstractVector{<:AbstractMatrix}, approx_test::AbstractApprox) =
    _kraus_sum_isone(K -> K * K', kraus, approx_test)
isunital(kraus::AbstractVector{<:AbstractMatrix}, a::UpToPhase) = isunital(kraus, _approx(a))

function _kraus_sum_isone(f, kraus, approx_test)
    isempty(kraus) && return false
    _require_one_based_indexing(kraus...)
    sz = size(first(kraus))
    all(K -> size(K) == sz, kraus) || return false
    S = sum(f, kraus)
    return isone(S, approx_test)
end
