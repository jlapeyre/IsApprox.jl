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

### Note: behavior changes in v3

Some predicates give different results than in v2:

* `istriu(A, k, approx)` and `isbanded(A, kl, ku, approx)` now use the same sign convention
  for `k` and `kl` as `LinearAlgebra.istriu` and `LinearAlgebra.isbanded`. In v2 the sign in
  `istriu` was reversed, so for example `isbanded(A, -1, 1, approx)` was `false` for a
  tridiagonal matrix. (`istril` already agreed with `LinearAlgebra`.)

* `isposdef(x, approx)` for `approx` other than `Equal()` now requires `x` (or each eigenvalue
  of a matrix) to be positive and not approximately zero. In v2 it was the same as
  `ispossemidef`, so, for example, `isposdef(zeros(2, 2), EachApprox())` was `true`.
  The reasoning is given in comments in `src/other_applications.jl`.

* With `Approx` and `EachApprox`, `isposdef` and `ispossemidef` of a matrix compare each
  eigenvalue with zero relative to the largest eigenvalue. In v2 the comparison was relative to
  the eigenvalue itself, which demands an exact zero, so `ispossemidef` was `false` for ordinary
  singular positive semidefinite matrices, such as the outer product `v * v'`.

* `EachApprox` compares every pair of elements with the same tolerance, `max(atol, rtol * S)`,
  where `S` is the largest absolute value of the elements. In v2 each pair had its own
  tolerance, `rtol * max(abs(x), abs(y))`, which demands an exact zero where one element is
  zero. So, for example, `isone(Q' * Q, EachApprox())` was `false` for an orthogonal `Q`, while
  `isunitary(Q, EachApprox())` was `true`.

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

See this [Jupyter notebook](https://github.com/jlapeyre/IsApprox.jl/blob/main/Notebooks/IsApprox.ipynb)
for examples. Note that the notebook predates the v2 API and is out of date.

See also the [test suite](https://github.com/jlapeyre/IsApprox.jl/blob/main/test/runtests.jl).

## Motivation

For some applications, `LinearAlgebra` wants to know if a matrix is exactly Hermitian.
Quantum information packages, on the other hand, might want to know if a matrix is
approximately (or exactly) Hermitian. Furthermore, many functions that check whether a
property (approximately) holds are interdependent. For example, `isdiag` calls functions
that eventually call `iszero`, and `isposdef` calls `ishermitian`. One might also want to
check approximate equality in norm, or element-wise, and to specify a tolerance and have it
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

Four subtypes of `AbstractApprox` are included:

* `Equal()`: exact equality.
* `Approx(; kws...)`: closeness as defined by `isapprox(x, y; kws...)`. For arrays, this
  compares in norm.
* `EachApprox(; kws...)`: element-wise closeness. Each pair of elements must agree within
  `max(atol, rtol * S)`, where `S` is the largest absolute value of the elements; that is,
  `isapprox` with the max-norm. Comparison stops at the first pair that fails.
* `UpToPhase(; kws...)`: closeness up to a single global phase, a number whose absolute value
  is one. `P(A, UpToPhase())` is true if `P` holds for `e^{iθ} A` for some θ.
  `isapprox(A, B, UpToPhase(; kws...))` is `isapprox(A, z * B; kws...)`, where `z` is the phase
  that minimizes the Frobenius norm of `A - z * B`, namely the phase of `dot(B, A)`. Pass `norm`
  to compare in another norm, for example `UpToPhase(norm = x -> maximum(abs, x))`.

`IsApprox` implements the interface at least partially for each of: `isone`, `iszero`,
`ishermitian`, `issymmetric`, `isreal`, `isinteger`, `istriu`, `istril`, `isbanded`, `isdiag`,
`isposdef`, `ispossemidef`, `isunitary`, `isinvolution`, `isidempotent`, `isnormal`,
`commutes`, `anticommutes`, `isnormalized`, `isprobdist`.

Consider `ishermitian`.

* `ishermitian(A)` or, equivalently, `ishermitian(A, Equal())` demands exact equality.
  It gives the same result as `LinearAlgebra.ishermitian(A)`.

* `ishermitian(A, Approx(; kws...))` has the same semantics as `Base.isapprox`. Namely, for a
  square matrix,

  ```julia
  ishermitian(A, Approx(; kws...)) == isapprox(A, adjoint(A); kws...)
  ```

* `ishermitian(A, EachApprox(; kws...))` tests each pair of elements. If `A` is not close to
  Hermitian, this test can be faster than `Approx`, because it may return after testing only a
  few pairs, and it allocates no temporary array. (It does read every element once, to find the
  scale for the tolerance.)

## API

### `AbstractApprox`

`AbstractApprox`, `Equal`, `Approx`, `EachApprox`, and `UpToPhase` are exported.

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
<!--  LocalWords:  QuantumInformation Yao positivity subtypes AbstractApprox EachApprox
 -->
<!--  LocalWords:  kws julia adjoint isunitary
 -->
