# Regression tests for bugs fixed after v2.0.2
using SparseArrays: sparse
using LinearAlgebra: I

@testset "UpToPhase respects array shape" begin
    A = [1 2; 3 4]
    v = vec(A)
    for a in (UpToPhase(),)
        @test !isapprox(A, v, a)
        @test !isapprox(reshape(1:6, 2, 3), reshape(1:6, 3, 2), a)
        @test isapprox(A, copy(A), a)
    end
end

@testset "Non-square matrices are false, not an error" begin
    N = rand(2, 3)
    for a in (Equal(), Approx())
        @test !ishermitian(N, a)
        @test !issymmetric(N, a)
        @test !isone(N, a)
        @test !isunitary(N, a)
        @test !isinvolution(N, a)
        @test !isidempotent(N, a)
        @test !IsApprox.isnormal(N, a)
        @test !isposdef(N, a)
        @test !ispossemidef(N, a)
    end
    # Non-strided matrix
    T = transpose(rand(3, 2))
    @test !isone(T, Approx())
    @test isone(transpose([1.0 0.0; 0.0 1.0]), Approx())
end

@testset "isinteger of non-finite values is false" begin
    for a in (Equal(), Approx(), UpToPhase())
        for x in (Inf, -Inf, NaN, Inf32, BigFloat(Inf))
            @test !isinteger(x, a)
        end
        @test !isinteger(complex(Inf, 0.0), a)
        @test !isinteger(1 // 0, a)
        @test isinteger(3.0, a)
    end
end

@testset "iszero with Approx is norm-based for all numeric arrays" begin
    # Each element is within atol, but the norm is not.
    a = Approx(atol = 1e-6)
    @test !iszero([8e-7, 8e-7], a)
    @test !iszero([8e-7 8e-7], a)
    @test !iszero(view([8e-7, 8e-7, 1.0], 1:2), a)
    # The keyword `norm` applies to the difference too, on every Julia version (not on 1.13's
    # `isapprox`)
    maxnorm(x) = maximum(abs, x)
    @test iszero([8e-7, 8e-7], Approx(atol = 1e-6, norm = maxnorm))
    @test isapprox([1.0, 1.0], [1.0, 1.0 + 1e-7], Approx(atol = 2e-7, norm = maxnorm))
    @test !isapprox([1.0, 1.0], [1.0, 1.0 + 3e-7], Approx(atol = 2e-7, norm = maxnorm))
    @test isapprox(1.0, 1.0 + 1e-12, Approx(norm = maxnorm))
    @test iszero([1e-7, 1e-7], a)
    @test iszero(zeros(3), Approx())
    @test !iszero([1e-7, 0.0], Approx())
    # Arrays of arrays are compared element-wise
    @test iszero([[0.0, 1e-9], [0.0]], Approx(atol = 1e-8))
end

@testset "Approx is norm-based for complex issymmetric and wrapped matrices" begin
    # One element pair differs by 1e-9; relative to the norm (~1e6) that is tiny.
    R = [1e6 1e-9; 0 1.0]
    C = ComplexF64.(R)
    @test issymmetric(R, Approx())
    @test issymmetric(C, Approx())
    @test ishermitian(C, Approx())
    @test issymmetric(C, Approx())    # tolerance relative to the largest element (v3)
    @test !issymmetric(C, Equal())

    S = Symmetric(ComplexF64[1e6 1e-9im; 1e-9im 1.0])
    @test ishermitian(S, Approx())
    @test ishermitian(S, Approx())
    @test !ishermitian(S, Equal())
    @test !ishermitian(Symmetric(ComplexF64[1 1im; 1im 1]), Approx())

    H = Hermitian(ComplexF64[1e6 1e-9im; -1e-9im 1.0])
    @test issymmetric(H, Approx())
    @test issymmetric(H, Approx())
    @test !issymmetric(H, Equal())
    @test !issymmetric(Hermitian(ComplexF64[1 1im; -1im 1]), Approx())

    @test issymmetric(Symmetric(rand(3, 3)), Approx())
    @test issymmetric(Symmetric(rand(ComplexF64, 3, 3)), Approx())
    @test issymmetric(Hermitian(rand(3, 3)), Approx())
end

@testset "istriu with large k stays in bounds" begin
    # istriu(A, k, approx) requires A[i, j] ≈ 0 for j - i < k. For k >= size(A, 2)
    # every element is constrained. Indices below 1 must not be read.
    @test !IsApprox.istriu(ones(2, 2), 5, Equal())
    @test IsApprox.istriu(zeros(2, 2), 5, Equal())
    A = [0.0 0.0; 0.0 1.0]
    @test !IsApprox.istriu(A, 3, Equal())
    @test IsApprox.istriu(A, 0, Equal())
end

@testset "istriu, istril, isbanded agree with LinearAlgebra" begin
    for A in (rand(4, 4), rand(3, 5), rand(5, 3), LinearAlgebra.triu(rand(4, 4), -1),
              LinearAlgebra.tril(rand(4, 4), 1), LinearAlgebra.triu(LinearAlgebra.tril(rand(5, 5), 1), -1),
              LinearAlgebra.triu(rand(4, 4), 2), LinearAlgebra.tril(rand(4, 4), -2))
        for k in -6:6
            @test IsApprox.istriu(A, k, Equal()) == LinearAlgebra.istriu(A, k)
            @test IsApprox.istril(A, k, Equal()) == LinearAlgebra.istril(A, k)
            @test IsApprox.istriu(A, k, Approx()) == LinearAlgebra.istriu(A, k)
            @test IsApprox.istril(A, k, Approx()) == LinearAlgebra.istril(A, k)
        end
        for kl in -4:2, ku in -2:4
            @test IsApprox.isbanded(A, kl, ku, Equal()) == LinearAlgebra.isbanded(A, kl, ku)
        end
    end
    T = [1 2 0; 3 4 5; 0 6 7]
    @test IsApprox.isbanded(T, -1, 1, Equal())
    @test !IsApprox.isbanded(T, 0, 1, Equal())
end

@testset "isposdef with tolerance means clearly positive (v3)" begin
    for a in (Equal(), Approx(), Approx(atol = 1e-8))
        @test !isposdef(zeros(2, 2), a)
        @test ispossemidef(zeros(2, 2), a)
        @test !isposdef(0.0, a)
        @test ispossemidef(0.0, a)
        @test isposdef(1.0, a)
        @test isposdef([2.0 1.0; 1.0 2.0], a)
        @test !isposdef(-1.0, a)
        @test !ispossemidef(-1.0, a)
    end
    # Positive, but within tolerance of zero: semidefinite, not definite
    @test !isposdef(1e-10, Approx(atol = 1e-8))
    @test ispossemidef(1e-10, Approx(atol = 1e-8))
    @test isposdef(1e-10, Equal())
    @test !isposdef([1.0 0.0; 0.0 1e-12], Approx(atol = 1e-8))
    @test ispossemidef([1.0 0.0; 0.0 1e-12], Approx(atol = 1e-8))
    # Complex scalars: imaginary part must be approximately zero
    @test isposdef(1 + 1e-12im, Approx(atol = 1e-10))
    @test !isposdef(1e-12 + 0im, Approx(atol = 1e-10))
    @test !isposdef(1 + 1e-3im, Approx(atol = 1e-10))
end

@testset "isinteger compares with the nearest integer" begin
    # Used trunc, so values just below an integer compared with the wrong integer.
    for a in (Approx(),)
        @test isinteger(1 - 1e-12, a)
        @test isinteger(1 + 1e-12, a)
        @test isinteger(-1 + 1e-12, a)
        @test isinteger(-1 - 1e-12, a)
        @test isinteger(3 - 1e-9, a)
        @test isinteger(complex(3 - 1e-9, 0.0), a)
        @test !isinteger(2.5, a)
        @test !isinteger(-2.5, a)
        @test !isinteger(0.4999, a)
    end
    @test isinteger(-1e-12, Approx(atol = 1e-8))
    @test !isinteger(1 - 1e-12, Equal())
    @test isinteger(-3.0, Equal())
    @test !isinteger(1 - 1e-5, Approx())
end

@testset "isnormalized, isprobdist with abstract element types" begin
    @test isnormalized(Any[0.5, 0.5])
    @test !isnormalized(Any[0.5, 0.6])
    @test isnormalized(Real[1 // 2, 0.5])
    @test isnormalized((1, 0.0))
    @test isnormalized(Dict{Int, Any}(1 => 0.5, 2 => 0.5))
    @test isnormalized(Dict{Int, Real}(1 => 1 // 4, 2 => 0.75))
    @test isprobdist(Any[0.5, 0.5])
    @test !isprobdist(Any[1.5, -0.5])
    @test isnormalized(x / 10 for x in 1:4)
    @test isnormalized(Any[0.5, 0.5 + 1e-12], Approx())
    @test !isnormalized(Float64[])
    @test isprobdist([1 + 1e-10, -1e-10], Approx(atol = 1e-8))
    @test !isprobdist([1 + 1e-10, -1e-10], Equal())
    @test isprobdist(Dictionary([:a, :b], [0.25, 0.75]))
    @test !isprobdist(Dictionary([:a, :b], [1.25, -0.25]))
end

@testset "Offset arrays" begin
    O = OffsetArray([2.0 1; 1 2], 0:1, 0:1)
    OI = OffsetArray([1.0 0; 0 1], 0:1, 0:1)
    # Functions that multiply matrices reject offset arrays (on Julia 1.12 the
    # product can crash Julia).
    @test_throws ArgumentError isunitary(OI, Approx())
    @test_throws ArgumentError isinvolution(OI, Approx())
    for a in (Equal(), Approx())
        @test_throws ArgumentError isidempotent(OI, a)
        @test_throws ArgumentError IsApprox.isnormal(OI, a)
        @test_throws ArgumentError commutes(OI, OI, a)
        @test_throws ArgumentError anticommutes(OI, OI, a)
        # As in LinearAlgebra
        @test_throws ArgumentError isone(OI, a)
        @test_throws ArgumentError isposdef(O, a)
        @test_throws ArgumentError isdiag(O, a)
        @test_throws ArgumentError IsApprox.istril(O, 0, a)
        # Element-wise functions work
        @test ishermitian(O, a)
        @test issymmetric(O, a)
        @test !ishermitian(OffsetArray([2.0 1; 0 2], 0:1, 0:1), a)
    end
    @test isunitary(OI, Equal())
    @test !isunitary(O, Equal())
    @test isinvolution(OI, Equal())
    @test commutes(2, 3)
    @test anticommutes([0 1; 1 0], [1 0; 0 -1])
end

@testset "isposdef, ispossemidef for non-strided matrices" begin
    S = sparse([2.0 1; 1 2])
    for a in (Approx(),)
        @test isposdef(S, a)
        @test ispossemidef(S, a)
        @test !isposdef(sparse([1.0 0; 0 0]), a)
        @test ispossemidef(sparse([1.0 0; 0 0]), a)
        @test isposdef(LinearAlgebra.Diagonal([1.0, 2.0]), a)
        @test !isposdef(LinearAlgebra.Diagonal([1.0, -2.0]), a)
        @test isposdef(view([2.0 1 0; 1 2 0; 0 0 1], 1:2, 1:2), a)
        @test isposdef(Hermitian([2.0 1; 1 2]), a)
        @test isposdef([2 1; 1 2], a)  # Int
    end
    @test isposdef(S, Equal())
end

@testset "Scalar methods for isinvolution, isidempotent, isnormal" begin
    # Scalars behave like 1x1 matrices
    for a in (Equal(), Approx())
        @test IsApprox.isnormal(2.0, a)
        @test IsApprox.isnormal(1 + 2im, a)
        @test isinvolution(1.0, a)
        @test isinvolution(-1, a)
        @test !isinvolution(2.0, a)
        @test !isinvolution(1im, a)    # (im)^2 == -1
        @test isidempotent(0.0, a)
        @test isidempotent(1, a)
        @test !isidempotent(0.5, a)
        @test !isidempotent(-1.0, a)
        for f in (isinvolution, isidempotent, IsApprox.isnormal)
            @test f(3.0, a) == f(fill(3.0, 1, 1), a)
            @test f(-1.0, a) == f(fill(-1.0, 1, 1), a)
        end
    end
    @test isinvolution(-1.0)
    @test isidempotent(1.0)
    @test IsApprox.isnormal(1.0)
    @test isinvolution(1 + 1e-12, Approx())
    @test !isinvolution(1 + 1e-12, Equal())
    @test isidempotent(1 + 1e-12, Approx())
    @test isinvolution(1im, UpToPhase())   # -1 is one up to a phase
end

@testset "UpToPhase: matrix predicates use one global phase (v3)" begin
    U = UpToPhase()
    c = cis(0.3)
    H = ComplexF64[2 1im; -1im 3]           # Hermitian, positive definite
    S = ComplexF64[1 2im; 2im 1]            # complex symmetric
    X = [0.0 1; 1 0]                        # involution
    P = [1.0 0; 0 0]                        # idempotent
    I2 = [1.0 0; 0 1]

    # Phase times a matrix with the property
    @test ishermitian(c * H, U)
    @test issymmetric(c * S, U)
    @test isone(c * I2, U)
    @test isinvolution(c * X, U)
    @test isidempotent(c * P, U)
    @test isunitary(c * I2, U)
    @test isreal(c * [1.0, -2.0], U)
    @test isreal([1im, 2im], U)
    @test isposdef(c * H, U)
    @test isposdef(-H, U)                   # -H = e^{iπ} H
    @test ispossemidef(c * P, U)

    # Each element pair has its own phase, but no single phase works
    @test !ishermitian(ComplexF64[1 1im; 1 1], U)
    @test !isone([1.0 0; 0 -1], U)
    @test !isinvolution(ComplexF64[1 0; 0 1im], U)   # m^2 = diag(1, -1)
    @test !isreal(ComplexF64[1, 1im], U)
    @test !isposdef(ComplexF64[1 0; 0 1im], U)
    @test !isposdef([1.0 0; 0 -1], U)                # indefinite
    @test !ispossemidef([1.0 0; 0 -1], U)

    # Phase cannot make a matrix symmetric or unitary
    @test !issymmetric([0.0 1; -1 0], U)             # antisymmetric
    @test !issymmetric(Hermitian(ComplexF64[1 1im; -1im 1]), U)
    @test !isunitary([1 cis(2pi / 3); 0 0], U)       # rank 1; was true
    @test !isunitary([1.0 1; 0 1], U)

    # Wrappers
    @test ishermitian(Hermitian(H), U)
    @test ishermitian(Symmetric(c * [1.0 2; 2 3]), U)    # real up to a phase
    @test !ishermitian(Symmetric(S), U)
    @test issymmetric(Symmetric(S), U)
    @test issymmetric(Hermitian([1.0 2; 2 3]), U)
    @test isreal(Hermitian(ComplexF64[1 2; 2 3]), U)
    @test !isreal(Hermitian(ComplexF64[1 2im; -2im 3]), U)   # real diagonal, imaginary off-diagonal

    # Scalars: every nonzero scalar is positive up to a phase
    @test isposdef(1im, U)
    @test isposdef(-1.0, U)
    @test !isposdef(0.0, U)
    @test ispossemidef(-1.0, U)
    @test ispossemidef(0im, U)
    @test isreal(1im, U)

    # isprobdist: one phase for all elements
    @test isprobdist(c .* [0.25, 0.75], U)
    @test !isprobdist([0.6, 0.8im], U)    # |sum| == 1 but the elements have different phases
    @test !isprobdist(c .* [1.5, -0.5], U)
    @test isprobdist(Dict(:a => 0.5im, :b => 0.5im), U)

    # Tolerance applies element-wise
    @test ishermitian(c * (H + [0 1e-12; 0 0]), UpToPhase(atol = 1e-9))
    @test !ishermitian(c * (H + [0 1e-12; 0 0]), Equal())
    @test isone(c * (I2 + [1e-12 0; 0 0]), UpToPhase(atol = 1e-9))
end

@testset "UpToPhase: results do not depend on a global phase" begin
    U = UpToPhase(atol = 1e-12)
    mats = Any[
        ComplexF64[2 1im; -1im 3], ComplexF64[1 2im; 2im 1], [0.0 1; 1 0], [1.0 0; 0 0],
        [1.0 0; 0 1], [1.0 0; 0 -1], [1.0 2; 3 4], ComplexF64[1 1im; 1 1], zeros(2, 2),
        [0.0 1; -1 0], [1.0 1; 0 1] / sqrt(2), [1.0 1; 1 -1] / sqrt(2),
    ]
    preds = (ishermitian, issymmetric, isone, iszero, isinvolution, isidempotent, isunitary,
             isreal, isposdef, ispossemidef, isdiag, IsApprox.isnormal)
    for A in mats, f in preds, θ in (0.0, 0.7, pi / 2, pi, -2.1)
        @test f(cis(θ) * A, U) == f(A, U)
    end
    # If A has the property, then so does e^{iθ} A up to phase
    for A in mats, f in preds
        if f(A, Approx(atol = 1e-12))
            @test f(cis(1.1) * A, U)
        end
    end
end

@testset "ispossemidef of complex scalars: imaginary part relative to modulus" begin
    @test ispossemidef(0.25 + 1e-17im, Approx())
    @test isposdef(0.25 + 1e-17im, Approx())
    @test !ispossemidef(0.25 + 1e-3im, Approx())
    @test !ispossemidef(0.25 + 1e-17im, Equal())
    @test ispossemidef(1 + 1e-12im, Approx(atol = 1e-10))
    @test !ispossemidef(1 + 1e-3im, Approx(atol = 1e-10))
end

@testset "commutes, anticommutes with UpToPhase are ordinary (anti)commutation" begin
    U = UpToPhase()
    X = [0 1; 1 0]
    Z = [1 0; 0 -1]
    # X and Z anticommute and do not commute. Both used to be true with UpToPhase,
    # since -1 is a phase.
    @test !commutes(X, Z, U)
    @test anticommutes(X, Z, U)
    @test commutes(X, X, U)
    @test !anticommutes(X, X, U)
    for θ in (0.4, pi / 2), φ in (0.0, -1.3)
        @test commutes(cis(θ) * X, cis(φ) * X, U)
        @test anticommutes(cis(θ) * X, cis(φ) * Z, U)
        @test !commutes(cis(θ) * X, cis(φ) * Z, U)
    end
    # The other relation, X * Y ≈ ω Y * X, is available through isapprox
    @test isapprox(X * Z, Z * X, U)
    @test commutes(2, 3, U)
end

@testset "isposdef, ispossemidef: eigenvalue tolerance relative to the largest eigenvalue" begin
    v = [1.0, 2, 3]
    L = [2.0 -1 -1; -1 2 -1; -1 -1 2]       # graph Laplacian, eigenvalues 0, 3, 3
    Q = Matrix(LinearAlgebra.qr([1.0 2 0 1; 0 1 3 1; 2 0 1 0; 1 1 1 3]).Q)
    D = Q * LinearAlgebra.Diagonal([3.0, 2, 1, 0]) * Q'
    D = (D + D') / 2
    for M in (v * v', L, D, [1.0 1; 1 1]), a in (Approx(), UpToPhase())
        # Computed zero eigenvalues are about -1e-16; they used to fail
        @test ispossemidef(M, a)
        @test !isposdef(M, a)
    end
    for a in (Approx(),)
        @test isposdef(L + 1e-3 * I, a)
        @test !isposdef(L + 1e-12 * I, a)         # smallest eigenvalue tiny relative to 3
        @test ispossemidef(L - 1e-12 * I, a)      # slightly negative, within tolerance
        @test !ispossemidef(L - 1e-3 * I, a)
        @test isposdef(1e-20 * [2.0 1; 1 2], a)   # scale invariant
        @test ispossemidef(zeros(3, 3), a)
        @test !isposdef(zeros(3, 3), a)
    end
    # atol and rtol are respected
    @test !isposdef(L + 1e-5 * I, Approx(atol = 1e-3))
    @test isposdef(L + 1e-5 * I, Approx(rtol = 1e-8))
    @test ispossemidef(L - 1e-5 * I, Approx(atol = 1e-3))
    @test !ispossemidef(L - 1e-5 * I, Approx(rtol = 1e-8))
end

@testset "Approx is norm-based for istriu, istril, isbanded, isdiag, isreal" begin
    a = Approx()
    # Tiny entries relative to the norm; these used to require exact zeros with Approx()
    @test isdiag([1.0 1e-17; 0 1], a)
    @test IsApprox.istriu([1.0 0; 1e-17 1], 0, a)
    @test IsApprox.istril([1.0 1e-17; 0 1], 0, a)
    @test IsApprox.isbanded([1.0 2 1e-17; 3 4 5; 0 6 7], -1, 1, a)
    @test isreal([1, 1e-17im], a)
    @test isdiag(Hermitian(ComplexF64[1 1e-17im; -1e-17im 2]), a)
    @test isdiag(sparse([1.0 1e-17; 0 1]), a)
    # Not small relative to the norm
    @test !isdiag([1.0 1e-3; 0 1], a)
    @test !IsApprox.istriu([1.0 0; 1e-3 1], 0, a)
    @test !IsApprox.isbanded([1.0 2 1e-3; 3 4 5; 0 6 7], -1, 1, a)
    @test !isreal([1, 1e-3im], a)
    @test !isdiag(Hermitian(ComplexF64[1 1e-3im; -1e-3im 2]), a)
    # Consistent with ishermitian and isone, which were already norm-based
    A = [1.0 1e-17; 0 1]
    @test isdiag(A, a) == isone(A, a) == ishermitian(A, a) == true
    # atol
    @test isdiag([1.0 1e-7; 0 1], Approx(atol = 1e-6))
    @test !isdiag([1.0 1e-5; 0 1], Approx(atol = 1e-6))
    # Approx: tolerance relative to the largest element (v3); Equal is exact
    @test isdiag([1.0 1e-17; 0 1], Approx())
    @test !isdiag([1.0 1e-3; 0 1], Approx())
    @test !isdiag([1.0 1e-17; 0 1], Equal())
    @test isreal([1, 1e-17im], Approx())
    @test !isreal([1, 1e-17im], Equal())
    # Offset arrays are rejected, as for the other approx types
    O = OffsetArray([1.0 0; 0 1], 0:1, 0:1)
    @test_throws ArgumentError IsApprox.istriu(O, 0, a)
    @test_throws ArgumentError isdiag(O, a)
end

@testset "isprobdist with Approx compares in norm" begin
    a = Approx()
    # Rounding errors: tiny negative entries used to fail
    @test isprobdist([0.5, 0.5, -1e-17], a)
    @test isprobdist(Any[0.5, 0.5, -1e-17], a)
    @test isprobdist(Dict(:a => 0.5, :b => 0.5, :c => -1e-17), a)
    @test isprobdist([0.5 + 1e-17im, 0.5], a)
    @test !isprobdist([0.5, 0.5, -1e-17], Equal())
    @test isprobdist([0.5, 0.5, -1e-17], Approx())   # relative to the largest value (v3)
    @test !isprobdist([0.5, 0.5 + 1e-3, -1e-3], Approx())
    # Not small relative to the norm
    @test !isprobdist([0.5, 0.5 + 1e-3, -1e-3], a)
    @test !isprobdist([1.5, -0.5], a)
    @test !isprobdist([0.5 + 1e-3im, 0.5], a)
    @test !isprobdist(Float64[], a)
    # atol
    @test isprobdist([0.5, 0.5 + 1e-7, -1e-7], Approx(atol = 1e-6))
    @test !isprobdist([0.5, 0.5 + 1e-5, -1e-5], Approx(atol = 1e-6))
    @test isprobdist([0.25, 0.75], a)
    @test isprobdist(Dictionary([:a, :b], [0.25, 0.75]), a)
end

@testset "Predicates agree on computed orthogonal matrices and projectors" begin
    Q = Matrix(LinearAlgebra.qr([1.0 2 0; 0 1 3; 2 0 1]).Q)
    v = LinearAlgebra.normalize([1.0, 2, 3])
    H = I - 2 * v * v'     # Householder reflection: orthogonal, symmetric, involution
    P = v * v'             # projector
    a = Approx()
    @test isunitary(Q, a)
    @test isone(Q' * Q, a)
    @test isinvolution(H, a)
    @test isunitary(H, a)
    @test IsApprox.isnormal(Q, a)
    @test isidempotent(P, a)
    @test ishermitian(H, a)
    @test isdiag(Q' * Q, a)
    # Real differences are still detected
    @test !isunitary(Q + [0 0 0; 0 0 1e-3; 0 0 0], a)
    @test !isinvolution(H + [0 1e-3 0; 0 0 0; 0 0 0], a)
    @test !isone([1.0 1e-3; 0 1], a)
    # Equal is exact
    @test !isunitary([1.0 1e-17; 0 1], Equal())
    @test isunitary([1.0 0; 0 1], Equal())
    @test !isone(Q' * Q, Equal())

    # Non-finite elements
    @test isapprox([Inf, 1.0], [Inf, 1.0], a)
    @test !isapprox([Inf, 1.0], [1.0, 1.0], a)
    @test !isapprox([NaN, 1.0], [NaN, 1.0], a)
    @test isapprox([NaN, 1.0], [NaN, 1.0], Approx(nans = true))
    @test isapprox([[1.0, 2.0], [3.0]], [[1.0, 2.0 + 1e-12], [3.0]], a)
    @test !isapprox([[1.0, 2.0], [3.0]], [[1.0, 2.1], [3.0]], a)

    # UpToPhase compares in norm, so tiny elements need not be exact zeros
    @test isapprox([1.0, 5e-16], [-1.0, 0.0], UpToPhase())
    @test !isapprox([1.0, 1e-3], [-1.0, 0.0], UpToPhase())
    @test isreal(cis(0.3) .* [1.0, 2.0 + 1e-17im], UpToPhase())
end

@testset "UpToPhase compares in norm with the optimal phase" begin
    a = UpToPhase()
    A = [1.0+2im 3; -1im 0.5]
    B = [0.3 -1im; 2 1+1im]
    for θ in (0.0, 0.7, pi, -2.0)
        @test isapprox(cis(θ) * A, A, a)
        @test !isapprox(cis(θ) * A + [1e-3 0; 0 0], A, a)
    end
    @test isapprox(-[1.0, 2], [1.0, 2], a)
    @test !isapprox(A, B, a)

    # The phase of dot(B, A) minimizes the Frobenius norm of A - z * B
    C = cis(1.1) * B + [1e-3 0; 2e-3im 0]
    z = sign(LinearAlgebra.dot(B, C))
    d = LinearAlgebra.norm(C - z * B)
    @test all(δ -> LinearAlgebra.norm(C - cis(δ) * z * B) >= d, (-1e-3, 1e-3, -0.1, 0.1, 1.0))

    # Same as isapprox after multiplying by that phase, with any keywords, including the norm
    maxnorm(v) = maximum(abs, v)
    x = ones(1000)
    y = copy(x)
    y[1] += 20 * sqrt(eps())
    @test isapprox(x, y, a)                  # Frobenius: one error hides among many
    @test !isapprox(x, y, UpToPhase(norm = maxnorm))
    @test isapprox(cis(0.2) * x, x, UpToPhase(norm = maxnorm))
    @test !isapprox(cis(0.2) * [1.0, 1e-3], [1.0, 1e-3 + 1e-6], UpToPhase(norm = maxnorm, rtol = 1e-8))

    # A small element with a wrong phase does not spoil the phase taken from all elements
    B = [1e-12 + 0im, 1.0]
    A = cis(0.5) .* B
    A[1] = 1e-12 * cis(2.0)
    @test isapprox(A, B, a)

    # Scalars: equal up to a phase iff the absolute values agree
    @test isapprox(1im, 1, a)
    @test isapprox(cis(0.3) * 2.0, 2.0 + 1e-12, a)
    @test !isapprox(2, 1, a)
    @test !isapprox(0.0, 1e-20, a)
    @test isapprox(0.0, 1e-20, UpToPhase(atol = 1e-15))

    # Empty, non-finite and nested arrays
    @test isapprox(Float64[], Float64[], a)
    @test isapprox([Inf, 1.0], [Inf, 1.0], a)
    @test !isapprox([NaN, 1.0], [NaN, 1.0], a)
    @test isapprox([NaN, 1.0], [NaN, 1.0], UpToPhase(nans = true))
    @test isapprox([[1.0, 2im], [3.0]], cis(0.2) .* [[1.0, 2im], [3.0]], a)

    # isreal: the phase that minimizes the imaginary part
    @test isreal(cis(0.3) * [1.0 2; -3 4], a)
    @test isreal(cis(0.3) * [1.0 0; 0 1e-12], a)
    @test isreal(cis(-1.2) * [1e-3 0; 0 5.0] + [0 1e-12im; 0 0], a)
    @test !isreal([1.0 1im; 1 1], a)
    @test !isreal(cis(0.3) * [1.0 0; 0 1.0 + 1e-3im], a)

    # Predicates
    @test isone(cis(1.0) * [1.0 1e-12; 0 1], a)
    @test !isone([1 0; 0 -1], a)
    @test !ishermitian([1 1im; 1 1], a)
    @test ishermitian(cis(0.4) * [2.0 1-1im; 1+1im 3], a)
    @test isdiag(cis(0.4) * [2.0 1e-12; 0 3], a)
    @test !isdiag(cis(0.4) * [2.0 1e-3; 0 3], a)
end

@testset "UpToPhase with UniformScaling (issue #11)" begin
    I = LinearAlgebra.I
    a = UpToPhase()
    @test isapprox(cis(0.7) * [1.0 0; 0 1 + 1e-12], I, a)
    @test isapprox(I, cis(0.7) * [1.0 0; 0 1], a)
    @test isapprox(-[1.0 0; 0 1], I, a)
    @test isapprox(cis(0.3) * [2.0 0; 0 2], 2im * I, a)
    @test !isapprox([1.0 0; 0 -1], I, a)
    @test !isapprox([2.0 0; 0 2], I, a)
    @test isapprox(zeros(2, 2), 0 * I, a)
    @test isapprox([1.0 1e-7; 0 1], I, UpToPhase(atol = 1e-6))
    @test !isapprox([1.0 1e-7; 0 1], I, a)
    @test_throws DimensionMismatch isapprox(ones(2, 3), I, a)
    @test_throws DimensionMismatch isapprox(I, ones(2, 3), a)
end

@testset "Predicates of UniformScaling are those of the scalar" begin
    I = LinearAlgebra.I
    preds = (
        isone, iszero, isreal, isdiag, IsApprox.istriu, IsApprox.istril, ishermitian, issymmetric,
        isposdef, ispossemidef, isunitary, isinvolution, isidempotent, IsApprox.isnormal,
    )
    for f in preds, a in (Equal(), Approx(), UpToPhase()), λ in (1, 2.0, 1im, -1, 0, 1 + 1e-12, 0.5 + 0.5im)
        @test f(λ * I, a) == f(λ, a)
    end
    # Agrees with LinearAlgebra, where it defines the predicate (Julia 1.0 lacks some)
    for f in (isone, iszero, isdiag, ishermitian, issymmetric, isposdef), λ in (1, 2.0, 1im, -1, 0)
        applicable(f, λ * I) && @test f(λ * I, Equal()) == f(λ * I)
    end
    @test isone((1 + 1e-12) * I, Approx())
    @test !isone((1 + 1e-12) * I, Equal())
    @test isone(1im * I, UpToPhase())
    @test isapprox(I, 1im * I, UpToPhase())
    @test !isapprox(I, 2I, UpToPhase())
end
