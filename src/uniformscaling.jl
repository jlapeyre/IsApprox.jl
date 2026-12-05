### `UniformScaling`, such as `LinearAlgebra.I`
###
### `J = λ * I` stands for a square matrix of any size, so a predicate of `J` is the same
### predicate of the number `λ`, which this package treats as a 1x1 matrix. This agrees with
### `LinearAlgebra`, where for example `isposdef(J) == isposdef(J.λ)`. Structural predicates,
### such as `isdiag`, are always true.

const _UniformScaling = LinearAlgebra.UniformScaling

isone(J::_UniformScaling, a::AbstractApprox) = isone(J.λ, a)
iszero(J::_UniformScaling, a::AbstractApprox) = iszero(J.λ, a)
isreal(J::_UniformScaling, a::AbstractApprox) = isreal(J.λ, a)
ishermitian(J::_UniformScaling, a::AbstractApprox) = ishermitian(J.λ, a)
issymmetric(::_UniformScaling, ::AbstractApprox) = true
isdiag(::_UniformScaling, ::AbstractApprox) = true
istriu(::_UniformScaling, ::AbstractApprox) = true
istril(::_UniformScaling, ::AbstractApprox) = true
isposdef(J::_UniformScaling, a::AbstractApprox) = isposdef(J.λ, a)
ispossemidef(J::_UniformScaling, a::AbstractApprox) = ispossemidef(J.λ, a)
isinvolution(J::_UniformScaling, a::AbstractApprox) = isinvolution(J.λ, a)
isidempotent(J::_UniformScaling, a::AbstractApprox) = isidempotent(J.λ, a)
isnormal(::_UniformScaling, ::AbstractApprox) = true
isskewhermitian(J::_UniformScaling, a::AbstractApprox) = isskewhermitian(J.λ, a)
isskewsymmetric(J::_UniformScaling, a::AbstractApprox) = isskewsymmetric(J.λ, a)
isisometry(J::_UniformScaling, a::AbstractApprox) = isisometry(J.λ, a)
isprojector(J::_UniformScaling, a::AbstractApprox) = isprojector(J.λ, a)

Base.isapprox(J1::_UniformScaling, J2::_UniformScaling, a::UpToPhase) = isapprox(J1.λ, J2.λ, a)
