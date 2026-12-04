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
