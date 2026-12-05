# Edge cases and code paths that the other tests do not reach. These pin current behavior.
using SparseArrays: sparse

@testset "isone on small matrices, Equal and EachApprox" begin
    # Matrices smaller than ISONE_CUTOFF take the _isone_triacheck path
    for a in (Equal(), EachApprox(), EachApprox(atol = 1e-9))
        @test isone([1.0 0; 0 1], a)
        @test isone([1 0; 0 1], a)
        @test isone(zeros(0, 0), a)
        @test !isone([1.0 0; 0 2], a)
        @test !isone([1.0 1e-3; 0 1], a)   # upper off-diagonal
        @test !isone([1.0 0; 1e-3 1], a)   # lower off-diagonal
        @test !isone(zeros(2, 2), a)
    end
    @test isone([1.0 1e-12; 0 1], EachApprox(atol = 1e-9))
    @test isone([1.0 0; 1e-12 1], EachApprox(atol = 1e-9))
    @test !isone([1.0 1e-12; 0 1], Equal())
    @test isone(sparse([1.0 0; 0 1]), Approx())
    @test isone(sparse([1.0 0; 0 1]), EachApprox())
    @test isone([1 0; 0 1], Approx())
end

@testset "issymmetric on complex matrices, Equal and EachApprox" begin
    C = ComplexF64[1 2im; 2im 1]   # symmetric, not Hermitian
    for a in (Equal(), EachApprox())
        @test issymmetric(C, a)
        @test !ishermitian(C, a)
        @test !issymmetric(ComplexF64[1 2im; -2im 1], a)
    end
    @test issymmetric(C + ComplexF64[0 1e-12; 0 0], EachApprox(atol = 1e-9))
    @test !issymmetric(C + ComplexF64[0 1e-12; 0 0], Equal())
end

@testset "isreal of Hermitian and Symmetric with uplo = :L" begin
    a = EachApprox(atol = 1e-10)
    # Only the stored (lower) triangle is read
    @test isreal(Hermitian(ComplexF64[1 99im; 1e-14im 2], :L), a)
    @test !isreal(Hermitian(ComplexF64[1 0; 1im 2], :L), a)
    @test isreal(Hermitian(ComplexF64[1 1im; 0 2], :L), Equal())
    @test isreal(Symmetric(ComplexF64[1 99im; 1e-14 2], :L), a)
    @test !isreal(Symmetric(ComplexF64[1 0; 1im 2], :L), Equal())
    @test !isreal(Symmetric(ComplexF64[1im 0; 0 2], :L), Equal())  # diagonal
    @test isreal(Symmetric([1.0 2; 2 1], :L), Equal())
end

@testset "EachApprox: element mismatch" begin
    @test !isapprox([1.0, 2.0], [1.0, 2.1], EachApprox())
    @test isapprox([1.0, 2.0], [1.0, 2.0 + 1e-12], EachApprox())
    @test !isapprox([1.0, 2.0], [1.0, 2.0 + 1e-12], Equal())
    @test isapprox(Float64[], Float64[], EachApprox())
end

@testset "NaN and Inf" begin
    A = [NaN 0; 0 1]
    @test !ishermitian(A, Equal())   # as LinearAlgebra.ishermitian
    @test !ishermitian(A, EachApprox())
    @test ishermitian(A, EachApprox(nans = true))
    @test ishermitian(A, Approx(nans = true))
    for a in (Equal(), Approx(), EachApprox())
        @test !isposdef(NaN, a)
        @test !ispossemidef(NaN, a)
        @test !iszero(NaN, a)
        @test !isone(Inf, a)
        @test isposdef(Inf, a)
    end
end

@testset "UpToPhase" begin
    @test isone(-1.0, UpToPhase())
    @test isone(1im, UpToPhase())
    @test !isone(2.0, UpToPhase())
    @test isapprox([1, 2], [-1, -2], UpToPhase())
    @test isapprox([1, 2], im .* [1, 2], UpToPhase())
    @test !isapprox([1, 2], [-1, 2], UpToPhase())   # one phase for all elements
    @test !isapprox([0, 1], [1, 0], UpToPhase())
    @test !isapprox(1, 2, UpToPhase())
    @test isapprox(0, 0, UpToPhase())
    @test isapprox(Int[], Int[], UpToPhase())
    @test isapprox([1.0, 2.0], [1.0, 2.0 + 1e-12], UpToPhase())
    @test !isapprox([1.0, 2.0], [1.0, 2.1], UpToPhase())
end

@testset "isreal uses a relative tolerance unless atol is given" begin
    @test isreal(1e10 + 1im, Approx())   # imaginary part tiny relative to the modulus
    @test !isreal(1 + 1im, Approx())
    @test !isreal(1e-20im, Approx())     # zero real part: only atol helps
    @test isreal(1e-20im, Approx(atol = 1e-12))
    @test isreal(1.0 + 0im, Equal())
    @test !isreal(1.0 + 1e-300im, Equal())
end

@testset "Integer, Bool, Diagonal and empty matrices" begin
    for a in (Equal(), Approx(), EachApprox())
        @test isinvolution([0 1; 1 0], a)
        @test isinvolution(-[1 0; 0 1], a)
        @test isunitary(LinearAlgebra.Diagonal([1.0, -1.0]), a)
        @test !isunitary(LinearAlgebra.Diagonal([1.0, 2.0]), a)
        @test isunitary(zeros(0, 0), a)
        @test ishermitian(zeros(0, 0), a)
        @test isposdef(zeros(0, 0), a) == LinearAlgebra.isposdef(zeros(0, 0))
        @test isidempotent([1 0; 0 0], a)
        @test !isidempotent([1 1; 0 0] * 2, a)
    end
    @test isinvolution(Bool[0 1; 1 0], Equal())
    @test isunitary([0 1; 1 0], EachApprox())
end
