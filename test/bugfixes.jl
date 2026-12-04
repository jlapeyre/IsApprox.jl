# Regression tests for bugs fixed after v2.0.2

@testset "EachApprox, UpToPhase respect array shape" begin
    A = [1 2; 3 4]
    v = vec(A)
    for a in (EachApprox(), UpToPhase())
        @test !isapprox(A, v, a)
        @test !isapprox(reshape(1:6, 2, 3), reshape(1:6, 3, 2), a)
        @test isapprox(A, copy(A), a)
    end
end

@testset "Non-square matrices are false, not an error" begin
    N = rand(2, 3)
    for a in (Equal(), Approx(), EachApprox())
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
    for a in (Equal(), Approx(), EachApprox(), UpToPhase())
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
    @test iszero([8e-7, 8e-7], EachApprox(atol = 1e-6))
    @test iszero([1e-7, 1e-7], a)
    @test iszero(zeros(3), Approx())
    @test !iszero([1e-7, 0.0], Approx())
    # Arrays of arrays are compared element-wise
    @test iszero([[0.0, 1e-9], [0.0]], Approx(atol = 1e-8))
end
