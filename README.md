[![Build Status](https://github.com/jlapeyre/IsApprox.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/jlapeyre/IsApprox.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/jlapeyre/IsApprox.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/jlapeyre/IsApprox.jl)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

# IsApprox

## Introduction

`IsApprox` implements an interface for applying different definitions of "approximate" in
tests for approximate (or exact) equality. It is also fun and hip.

Design requirements of `IsApprox` are:

* It extends `Base.isapprox` as well as several application functions, such as `isone` and
  `issymmetric`. In particular, many functions that currently check for a property exactly
  (to machine precision) will instead use `IsApprox` to implement both exact and approximate
  comparison.

* It should incur no run-time performance penalty for existing calls of `isapprox` and other
  predicate functions, such as `isone`.

### New in v3.1

New predicates, each with `Equal`, `Approx` and `UpToPhase`. See their docstrings.

* `isskewhermitian(A)`, `isskewsymmetric(A)`: `A == -A'`, `A == -transpose(A)`.
* `isisometry(V)`: `V' * V == I`, for `V` with at least as many rows as columns. A square
  isometry is unitary.
* `isprojector(P)`: an orthogonal projector, Hermitian and idempotent. Faster than testing the
  two separately (for oblique projectors, use `isidempotent`).
* `isstochastic(A; dims = 1)`, `isdoublystochastic(A)`: non-negative entries, and each column
  (`dims = 1`, the default) or row (`dims = 2`) sums to one.
* `isdensitymatrix(ρ)`: positive semidefinite with trace one. `ispure(ρ)`: `ρ == ψ * ψ'` for a
  unit vector `ψ`; with `Approx` it takes `O(n^2)` operations and computes no eigenvalues.
* `istp(kraus)`, `isunital(kraus)`: a quantum channel given by a vector of Kraus operators is
  trace preserving, `sum(K' * K) == I`, or unital, `sum(K * K') == I`.

### Note: behavior changes in v3

`EachApprox` is removed, and some predicates give different results than in v2:

* `EachApprox` is removed. Its element-wise comparison, with each pair of elements given its own
  relative tolerance, demanded an exact zero wherever one element is zero, so, for example,
  `isone(Q' * Q, EachApprox())` was `false` for an orthogonal `Q`. With a tolerance relative to
  the largest element instead, it is comparison in the max-norm, which `Approx` already offers:
  use `Approx(norm = x -> maximum(abs, x))`. To compare each pair of elements with its own
  tolerance, as `EachApprox` did, use `all(isapprox.(A, B))`.

* `istriu(A, k, approx)` and `isbanded(A, kl, ku, approx)` now use the same sign convention
  for `k` and `kl` as `LinearAlgebra.istriu` and `LinearAlgebra.isbanded`. In v2 the sign in
  `istriu` was reversed, so for example `isbanded(A, -1, 1, approx)` was `false` for a
  tridiagonal matrix. (`istril` already agreed with `LinearAlgebra`.)

* `isposdef(x, approx)` for `approx` other than `Equal()` now requires `x` (or each eigenvalue
  of a matrix) to be positive and not approximately zero. In v2 it was the same as
  `ispossemidef`, so, for example, `isposdef(zeros(2, 2), Approx())` was `true`.
  The reasoning is given in comments in `src/other_applications.jl`.

* With `Approx`, `isposdef` and `ispossemidef` of a matrix compare each
  eigenvalue with zero relative to the largest eigenvalue. In v2 the comparison was relative to
  the eigenvalue itself, which demands an exact zero, so `ispossemidef` was `false` for ordinary
  singular positive semidefinite matrices, such as the outer product `v * v'`.

* With `Approx`, `istriu`, `istril`, `isbanded`, `isdiag`, `isreal` (of arrays) and
  `isprobdist` compare in norm, as `ishermitian`, `isone` and `iszero` do. For example,
  `isdiag(A, Approx())` is `isapprox(A, Diagonal(A), Approx())`. In v2 they compared each
  element with zero, which with the default tolerance demands exact zeros.

* With `UpToPhase()`, predicates use one global phase: `P(A, UpToPhase())` is true if `P` holds
  for `e^{iθ} A` for some θ. In v2, matrix predicates compared element by element, each pair with
  its own phase, so for example `ishermitian([1 1im; 1 1], UpToPhase())` was `true`. See
  `src/uptophase.jl`.

* `UpToPhase` compares arrays in norm, as `Approx` does, after multiplying by the phase that
  minimizes the Frobenius norm of the difference, the phase of `dot(B, A)`. In v2,
  `isapprox(A, B, UpToPhase())` took the phase from the first pair of nonzero elements and then
  compared element by element, so a small element could fix an inaccurate phase.

Several bugs were also fixed; see the commit history.

### Note: API changes in v2

Methods in this package extend predicate functions defined in `Base` and `LinearAlgebra`.
In addition, a few predicate functions that do not have an analogue in `Base` or
`LinearAlgebra` are exported. All predicate methods defined here take an argument of type
`AbstractApprox` in the final position.

Previously, `Base.isapprox` was extended by taking an `AbstractApprox` in the first position.
All other predicate functions were duplicated or new in this package and could conflict with
names in `Base` and `LinearAlgebra`. With the new API, `using IsApprox` causes no conflicts
or piracy and does not interfere with any existing code using predicates, `isapprox`,
`issymmetric`, `ishermitian`, etc.

## Examples

See the [test suite](https://github.com/jlapeyre/IsApprox.jl/blob/main/test/runtests.jl).

## Motivation

For some applications, `LinearAlgebra` wants to know if a matrix is exactly Hermitian.
Quantum information packages, on the other hand, might want to know if a matrix is
approximately (or exactly) Hermitian. Furthermore, many functions that check whether a
property (approximately) holds are interdependent. For example, `isdiag` calls functions
that eventually call `iszero`, and `isposdef` calls `ishermitian`. One might also want to
check approximate equality in one norm or another, and to specify a tolerance and have it
propagate. In practice, packages tend to reimplement tests in ways that do not satisfy all
these criteria and fail to be composable.

Such packages include
[`QuantumInformation`](https://github.com/iitis/QuantumInformation.jl)
([code example](https://github.com/iitis/QuantumInformation.jl/blob/b47400ebb09d10cc1eba5f7bf06badeb6cfe5429/src/utils.jl#L93-L113)),
[`QuantumInfo`](https://github.com/BBN-Q/QuantumInfo.jl)
([code example](https://github.com/BBN-Q/QuantumInfo.jl/blob/cbafdc7f295e7d56e41116c5ef4eca9500d45909/src/basics.jl#L248-L255)),
and [`Yao`](https://github.com/QuantumBFS/Yao.jl)
([code example](https://github.com/QuantumBFS/YaoBase.jl/blob/master/src/inspect.jl)).
Clearly, a general interface for approximate equality is needed.

## Description

`IsApprox` allows users to specify different definitions of closeness via a zero-cost
abstraction. That is, specifying the definition of closeness need not incur a run-time
cost. The code that implements tests for properties such as symmetry or positivity may
then be somewhat decoupled from the specification of closeness. Furthermore, a small,
simple collection of closeness measures should be adequate for the vast majority of use
cases.

Three subtypes of `AbstractApprox` are included:

* `Equal()`: exact equality.
* `Approx(; kws...)`: closeness as defined by `isapprox(x, y; kws...)`. For arrays, this
  compares in norm, by default the Frobenius norm. Pass `norm` to use another, for example
  `Approx(norm = x -> maximum(abs, x))` to require every element to be within the tolerance.
  (`norm` applies to the difference `x - y` on every Julia version, although `isapprox` in
  Julia 1.13 applies it only to `x` and `y`.)
* `UpToPhase(; kws...)`: closeness up to a single global phase, a number whose absolute value
  is one. `P(A, UpToPhase())` is true if `P` holds for `e^{iθ} A` for some θ.
  `isapprox(A, B, UpToPhase(; kws...))` is `isapprox(A, z * B; kws...)`, where `z` is the phase
  that minimizes the Frobenius norm of `A - z * B`, namely the phase of `dot(B, A)`. Pass `norm`
  to compare in another norm, for example `UpToPhase(norm = x -> maximum(abs, x))`.

`IsApprox` implements the interface at least partially for each of: `isone`, `iszero`,
`ishermitian`, `issymmetric`, `isreal`, `isinteger`, `istriu`, `istril`, `isbanded`, `isdiag`,
`isposdef`, `ispossemidef`, `isunitary`, `isinvolution`, `isidempotent`, `isnormal`,
`commutes`, `anticommutes`, `isnormalized`, `isprobdist`, `isskewhermitian`, `isskewsymmetric`,
`isisometry`, `isprojector`, `isstochastic`, `isdoublystochastic`, `isdensitymatrix`, `ispure`,
`istp`, `isunital`. Each also accepts `LinearAlgebra.I` and other `UniformScaling`s, where it
makes sense.

Consider `ishermitian`.

* `ishermitian(A)` or, equivalently, `ishermitian(A, Equal())` demands exact equality.
  It gives the same result as `LinearAlgebra.ishermitian(A)`.

* `ishermitian(A, Approx(; kws...))` has the same semantics as `Base.isapprox`. Namely, for a
  square matrix,

  ```julia
  ishermitian(A, Approx(; kws...)) == isapprox(A, adjoint(A); kws...)
  ```

* `ishermitian(A, UpToPhase(; kws...))` is true if `e^{iθ} A` is Hermitian, in the sense of
  `Approx(; kws...)`, for some θ.

## API

### `AbstractApprox`

`AbstractApprox`, `Equal`, `Approx`, and `UpToPhase` are exported.

### `isapprox`

This package extends `Base.isapprox` with methods that take a final positional argument of
type `AbstractApprox`. The application functions listed above take an optional argument of
type `AbstractApprox`, also in the final position, and may forward this argument to
`isapprox`.

## Style

Source code is formatted with [Runic](https://github.com/fredrikekre/Runic.jl) (`just fmt`).
Naming departs from common style guides such as [Blue](https://github.com/invenia/BlueStyle):
predicates are written `isprop` rather than `is_prop`, and `ispropmod1mod2` rather than
`is_prop_mod1_mod2`. The main reason is that some of these functions exist under the same
names in `Base`, and some are closely related to those.

<!--  LocalWords:  IsApprox isapprox isone issymmetric LinearAlgebra isdiag iszero hoc
 -->
<!--  LocalWords:  isposdef ishermitian reimplement QuantumInfo
 -->
<!--  LocalWords:  QuantumInformation Yao positivity subtypes AbstractApprox
 -->
<!--  LocalWords:  kws julia adjoint isunitary
 -->
