import LinearAlgebra

## We use ispossemidef for numbers as well as matrices.
## This follows `ishermitian`, etc.

import LinearAlgebra: isposdef

ispossemidef(x) = ispossemidef(x, Equal())

"""
    ispossemidef(x::Real, approx_test::AbstractApprox)

Return `true` if `x` is positive or approximately zero according to `approx_test`.
See the comments above `isposdef` for how the two differ.
"""
function ispossemidef(x::Real, approx_test::AbstractApprox)
    return x > zero(x) || iszero(x, approx_test)
end

## Used for both pos def and pos semidef
## `isreal` compares the imaginary part relative to `abs(z)` (and to `atol`, if given).
## `iszero(imag(z), approx_test)` would require an exactly zero imaginary part unless
## `atol` is given, so rounding errors, e.g. 0.25 + 1e-17im, would fail.
function _isposdef(z::Complex, approx_test::AbstractApprox, posdeffunc)
    return posdeffunc(real(z), approx_test) && isreal(z, approx_test)
end

function ispossemidef(z::Complex, approx_test::AbstractApprox)
    return _isposdef(z, approx_test, ispossemidef)
end

function isposdef(z::Complex, approx_test::AbstractApprox)
    return _isposdef(z, approx_test, isposdef)
end

## Why `isposdef` with a tolerance means "clearly positive"
##
## Elsewhere in this package, "approximately P" means "within tolerance of something with
## property P". Read that way, "approximately positive definite" collapses to "approximately
## positive semidefinite": positive definite matrices form an open set whose closure is the
## positive semidefinite matrices, so every PSD matrix, even zero, is arbitrarily close to a PD
## one (e.g. `0 + ε*I`). Before v3, `isposdef` was defined like that and was identical to
## `ispossemidef` for every approx type except `Equal`. Then `isposdef(zeros(2, 2), EachApprox())`
## was `true`, while `isposdef(0.0, Equal())` was `false`.
##
## That reading makes `isposdef` redundant and answers a question nobody asks. In numerical
## work the question is whether `x` is positive beyond doubt: an eigenvalue indistinguishable
## from zero (within tolerance) means the matrix may be singular, so it is not reported as
## positive definite. So `isposdef` requires `x > 0` and `x` not approximately zero, while
## `ispossemidef` requires `x > 0` or `x` approximately zero. The two are complementary: a
## value that is positive but within tolerance of zero is semidefinite, not definite.
## With `Equal`, this is the ordinary `x > 0`.

"""
    isposdef(x::Real, approx_test::AbstractApprox)

Return `true` if `x` is positive and not approximately zero according to `approx_test`.
Compare `ispossemidef`, which is `true` if `x` is positive or approximately zero.
"""
isposdef(x::Real, approx_test::AbstractApprox) = x > zero(x) && !iszero(x, approx_test)

## For both positive definite and positive semidefinite
function _isposdef(m::AbstractMatrix, approx_test::AbstractApprox, posdeffunc)
    _require_one_based_indexing(m)  # as LinearAlgebra.isposdef
    ! ishermitian(m, approx_test) && return false
    # `eigvals` of a `Hermitian` wrapping e.g. a sparse matrix is not defined, so make it dense.
    # Element types without a LAPACK `eigvals`, such as `BigFloat`, still throw a MethodError
    # (unless a package such as GenericLinearAlgebra provides one).
    dense = m isa StridedMatrix ? m : Matrix(m)
    evs = LinearAlgebra.eigvals(LinearAlgebra.Hermitian(dense))
    eig_approx = _eigval_approx(approx_test, evs)
    return all(x -> posdeffunc(x, eig_approx), evs)
end

## How eigenvalues are compared with zero
##
## An eigenvalue is not an element of the matrix, and comparing it with zero using a tolerance
## relative to itself (the default, `rtol` only) would demand that it be exactly zero. But a
## computed eigenvalue that is zero in exact arithmetic is typically of order `eps() * opnorm(m)`,
## e.g. -1e-16, so `ispossemidef` would fail for ordinary singular positive semidefinite
## matrices. Instead, an eigenvalue `λ` is approximately zero if
## `abs(λ) <= max(atol, rtol * maximum(abs, evs))`, that is, relative to the largest
## eigenvalue, which is the operator norm of the Hermitian matrix. `atol` and `rtol` are those of
## `approx_test`, with the defaults of `isapprox`. This applies to `Approx` and `EachApprox`.
## `Equal` compares the computed eigenvalues with zero exactly.
_eigval_approx(approx_test::AbstractApprox, evs) = approx_test
function _eigval_approx(approx_test::Union{Approx, EachApprox}, evs)
    T = float(real(eltype(evs)))
    scale = isempty(evs) ? zero(T) : maximum(abs, evs)
    return Approx(atol = _abstol(approx_test, scale, T), rtol = 0)
end

# Values of a collection, as a vector with a concrete element type if possible
_values_vector(itr) = [x for x in itr]
_values_vector(d::AbstractDict) = [x for x in values(d)]

"""
    ispossemidef(m::AbstractMatrix, approx_test::AbstractApprox)

Return `true` if `m` is (approximately) Hermitian and each of its eigenvalues is positive or
approximately zero. With `Approx` and `EachApprox`, "approximately zero" is relative to the
largest eigenvalue: `abs(λ) <= max(atol, rtol * maximum(abs, eigenvalues))`.

!!! warning
    With `Equal()`, which is also the default of `ispossemidef(m)`, `m` must be exactly
    Hermitian and the *computed* eigenvalues must be non-negative, compared with zero exactly.
    Eigenvalues are computed with rounding errors, so for a singular positive semidefinite
    matrix an eigenvalue that is zero in exact arithmetic is typically computed as a small
    number of either sign, e.g. `-1e-16`, and the result can be `false`. For example,
    `ispossemidef(v * v')` is `false` for `v = [1.0, 2, 3]`. For computed matrices use
    `Approx()` or `EachApprox()`.

    `Equal()` is kept exact on purpose, so that it stays distinct from the approximate types:
    giving it a small tolerance for rounding errors would make it a variant of `Approx()`
    with a different default tolerance.
"""
function ispossemidef(m::AbstractMatrix, approx_test::AbstractApprox)
    return _isposdef(m, approx_test, ispossemidef)
end

"""
    isposdef(m::AbstractMatrix, approx_test::AbstractApprox)

Return `true` if `m` is (approximately) Hermitian and each of its eigenvalues is positive and
not approximately zero. So with a tolerance, a matrix with an eigenvalue within tolerance of
zero, such as the zero matrix, is not positive definite; it is positive semidefinite.
With `Approx` and `EachApprox`, "approximately zero" is relative to the largest eigenvalue, as
for `ispossemidef`.
"""
function isposdef(m::AbstractMatrix, approx_test::AbstractApprox)
    return _isposdef(m, approx_test, isposdef)
end

# TODO: I think I no longer need this, after changing arg order,
# and importing all predicate functions
#isposdef(A::AbstractMatrix) = isposdef(A, Equal())
# copied from dense.jl
isposdef(A::AbstractMatrix, ::Equal) =
    _require_one_based_indexing(A) && ishermitian(A, Equal()) &&
    LinearAlgebra.isposdef(LinearAlgebra.cholesky(LinearAlgebra.Hermitian(A); check = false))

## Offset arrays: functions that multiply matrices (`m' * m`, `m * m`, `X * Y`) reject arrays
## with indices other than 1, as `LinearAlgebra.isone` and `isposdef` do. On Julia 1.12,
## multiplying `OffsetArray`s can corrupt memory and crash Julia (1.13 throws a
## DimensionMismatch). Functions that only index elements, like `isunitary` with `Equal` or
## `EachApprox`, work with offset arrays.

## Compared two methods:
## a) Allocate, ie m' * m. b) iterate over columns
## Found:
## 1. iterating order, ie rows vs cols is correct
## 2. Avoiding allocation improves efficiency even for 2x2 matrices, but...
## 3. Doing the allocation, eg m' * m can be slightly faster. Eg for 100x100 dense identity matrix.
## 4. For rand(100, 100), iterating over columns is 1000 times faster. Fails on first column.
## `approx_test` is `Equal` or `EachApprox`.


## Compare the entries of `m' * m`, the dot products of the columns of `m`, with those of the
## identity, one at a time, without computing `m' * m`.
@views function _isunitary(m::AbstractMatrix, approx_test::AbstractApprox)
    approx_test = _unitary_tol(approx_test, m)
    _one = one(eltype(m))
    _zero = zero(eltype(m))
    cols = axes(m, 2)
    for i in cols
        vi = view(m, :, i)
        isapprox(LinearAlgebra.dot(vi, vi), _one, approx_test) || return false
        for j in (i + 1):last(cols)
            isapprox(LinearAlgebra.dot(vi, view(m, :, j)), _zero, approx_test) || return false
        end
    end
    return true
end

## The tolerance for `EachApprox` is relative to the largest entry of `m' * m` and of the
## identity. By the Cauchy-Schwarz inequality, the largest entry of `m' * m` is on its diagonal,
## the largest squared norm of a column, so it is found without computing `m' * m`.
_unitary_tol(approx_test::AbstractApprox, m) = approx_test
function _unitary_tol(approx_test::EachApprox, m::AbstractMatrix{<:Number})
    T = _floattype(m)
    scale = one(T)
    for j in axes(m, 2)
        scale = max(scale, sum(abs2, view(m, :, j)))
    end
    return Approx(atol = _abstol(approx_test, scale, T), rtol = 0)
end

"""
    isunitary(x::Number, approx::AbstractApprox)

Return true if |x| ≈ 1 under approx.
"""
isunitary(x) = isunitary(x, Equal())

## Use vector norm.
## Slower, but more generally useful.
function isunitary(m::AbstractMatrix, approx_test::Approx)
    _require_one_based_indexing(m)
    axes(m, 1) == axes(m, 2) || return false
    return isapprox(m' * m, LinearAlgebra.I, approx_test)
end

"""
    isunitary(m::AbstractMatrix, approx_test::AbstractApprox)

Return `true` if `m` is unitary. If `m` is real, this tests orthogonality.
"""
function isunitary(m::AbstractMatrix, approx_test::AbstractApprox)
    axes(m, 1) == axes(m, 2) || return false
    return _isunitary(m, approx_test)
end

# abs2 is much faster, but we would need to use sqrt to adjust the tolerance, thus losing any advantage.
isunitary(x::Number, approx_test::AbstractApprox) = isone(abs(x), approx_test)
isunitary(J::LinearAlgebra.UniformScaling, approx_test::AbstractApprox) = isunitary(J.λ, approx_test)

isinvolution(x) = isinvolution(x, Equal())

## Scalars are treated as 1x1 matrices, as for `ishermitian` and `isunitary`.
isinvolution(x::Number, approx_test::AbstractApprox) = isone(x * x, approx_test)

"""
    isinvolution(m::AbstractMatrix, approx_test::AbstractApprox)

Return `true` if `m * m == I`
"""
function isinvolution(m::AbstractMatrix, approx::AbstractApprox)
    indsm, indsn = axes(m)
    indsm == indsn || return false
    T = eltype(m)
    oneT = oneunit(T)
    @inbounds for i in indsn
        for j in indsn
            s = zero(T)
            for k in indsn
                s += m[i, k] * m[k, j]
            end
            if i == j
                isapprox(s, oneT, approx) || return false
            else
                iszero(s, approx) || return false
            end
        end
    end
    return true
end

## With `EachApprox`, the tolerance depends on the largest entry of `m * m`, so compute it.
isinvolution(m::AbstractMatrix, approx_test::EachApprox) =
    _require_one_based_indexing(m) && _issquare(m) && isone(m * m, approx_test)

function isinvolution(m::AbstractMatrix, approx_test::Approx)
    _require_one_based_indexing(m)
    return _issquare(m) && isapprox(m * m, LinearAlgebra.I, approx_test)
end

"""
    isidempotent(m::AbstractMatrix, approx::AbstractApprox)

Return true if m is idempotent under approx, i.e., m * m ≈ m.
- Equal: exact idempotency.
- Approx: norm-based closeness via isapprox.
- EachApprox: element-wise closeness.
"""
isidempotent(x) = isidempotent(x, Equal())

isidempotent(x::Number, approx_test::AbstractApprox) = isapprox(x * x, x, approx_test)

function isidempotent(m::AbstractMatrix, approx_test::AbstractApprox)
    _require_one_based_indexing(m)
    return _issquare(m) && isapprox(m * m, m, approx_test)
end

"""
    isnormal(m::AbstractMatrix, approx::AbstractApprox)

Return true if m is normal under approx, i.e., m * m' ≈ m' * m.
- Equal: exact normality.
- Approx: norm-based closeness via isapprox.
- EachApprox: element-wise closeness.
"""
isnormal(x) = isnormal(x, Equal())

## Every scalar is normal: x * x' == x' * x
isnormal(x::Number, ::AbstractApprox) = true

function isnormal(m::AbstractMatrix, approx_test::AbstractApprox)
    _require_one_based_indexing(m)
    return _issquare(m) && isapprox(m * m', m' * m, approx_test)
end

"""
    commutes(X, Y, approx_test::AbstractApprox)

Return `true` if `X` and `Y` commute.
"""
function commutes(X, Y, approx_test::AbstractApprox)
    _require_one_based_indexing(X, Y)
    return isapprox(X * Y, Y * X, approx_test)
end

commutes(X, Y) = commutes(X, Y, Equal())

"""
    anticommutes(X, Y, approx_test::AbstractApprox)

Return `true` if `X` and `Y` anticommute.
"""
function anticommutes(X, Y, approx_test::AbstractApprox)
    _require_one_based_indexing(X, Y)
    return isapprox(X * Y, -(Y * X), approx_test)
end

anticommutes(X, Y) = anticommutes(X, Y, Equal())

"""
    isnormalized(itr, approx_test::AbstractApprox)

Return `true` if `itr` is normalized, that is, if the items sum to one.
If `itr` is a dictionary, the items are the values.
"""
isnormalized(itr, approx_test::AbstractApprox) = _isone_sum(sum(itr), approx_test)
isnormalized(d::_AbstractDict, approx_test::AbstractApprox) = _isone_sum(sum(values(d)), approx_test)
# Use `one` of the sum rather than of the element type, which may be abstract (e.g. `Any`)
_isone_sum(s, approx_test) = isapprox(s, one(s), approx_test)
isnormalized(x) = isnormalized(x, Equal())

# A Vector has no algebraic interpretation wrt isposdef, ispossemidef. So we don't define
# a method. To help isprobdist, we do the following.
_all_possemidef(itr, approx_test) = all(x -> ispossemidef(x, approx_test), itr)
_all_possemidef(d::AbstractDict, approx_test) = _all_possemidef(values(d), approx_test)

"""
    isprobdist(itr, approx_test=Equal())

Return `true` if the items in `itr` form a probability distribution, that is
sum to one and are non-negative. With `Approx`, the comparison is in norm: the negative part of
the items must be small relative to their norm.
If `itr` is a dictionary, `values(itr)` is tested.
"""
isprobdist(itr, approx_test = Equal()) = isnormalized(itr, approx_test) && _all_possemidef(itr, approx_test)

## With `Approx`, compare in norm: the values must be close to real, sum to approximately one,
## and their negative part must be small relative to the norm of the values. Testing each
## value with `ispossemidef(x, Approx())` would demand that a small negative value, such as a
## rounding error of -1e-17, be exactly zero.
## With `EachApprox`, a negative value must be within `max(atol, rtol * S)` of zero, where `S` is
## the largest absolute value, as for `EachApprox` generally.
function isprobdist(itr, approx_test::EachApprox)
    vals = _values_vector(itr)
    isempty(vals) && return false
    isnormalized(vals, approx_test) || return false
    tol = _scaled(approx_test, vals)
    return all(x -> ispossemidef(x, tol), vals)
end

function isprobdist(itr, approx_test::Approx)
    vals = _values_vector(itr)
    isempty(vals) && return false
    isnormalized(vals, approx_test) && isreal(vals, approx_test) || return false
    rvals = real.(vals)
    T = float(eltype(rvals))
    negpart = LinearAlgebra.norm(min.(rvals, zero(eltype(rvals))))
    return negpart <= _abstol(approx_test, LinearAlgebra.norm(rvals), T)
end

# Some of the following from QuantumInfo.jl
# might be implemented here:
# ischannel
# iscp
# isliouvillian
# istp
# isunital

# Yao.jl
#
# iscommute
# [done] isnormalized
# isreflexive  <-- isinvolution is a better name, See above

# From other libraries
# isidempotent
# isnormal
