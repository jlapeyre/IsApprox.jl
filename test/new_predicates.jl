# Predicates added in v3.1
using IsApprox: isskewhermitian, isskewsymmetric, isisometry, isprojector, isstochastic,
    isdoublystochastic, isdensitymatrix, ispure, istp, isunital

@testset "isskewhermitian, isskewsymmetric" begin
    H = randn(ComplexF64, 4, 4)
    H = H + H'
    S = randn(4, 4)
    K = S - transpose(S)
    for a in (Equal(), Approx())
        @test isskewhermitian(1im * H, a)
        @test !isskewhermitian(H, a)
        @test isskewsymmetric(K, a)
        @test !isskewsymmetric(S, a)
        @test isskewsymmetric(1im * K, a)
        @test !isskewhermitian(ones(2, 3), a)
        @test !isskewsymmetric(ones(2, 3), a)
        @test isskewhermitian(2im, a) && !isskewhermitian(2.0, a)
        @test isskewsymmetric(0.0, a) && !isskewsymmetric(2.0, a)
    end
    @test isskewhermitian(1im * H + 1e-12 * H, Approx())
    @test !isskewhermitian(1im * H + 1e-12 * H, Equal())
    @test isskewsymmetric(K + 1e-12 * S, Approx())
    @test isskewhermitian(1im * H)    # default is Equal
    # Up to a phase: skew-Hermitian is Hermitian; skew-symmetric is unchanged by a phase
    @test isskewhermitian(cis(0.3) * H, UpToPhase())
    @test isskewsymmetric(cis(0.3) * K, UpToPhase())
    @test !isskewsymmetric(cis(0.3) * S, UpToPhase())
    @test isskewhermitian(1im * LinearAlgebra.I, Approx())
    @test !isskewsymmetric(LinearAlgebra.I)
end

@testset "isisometry" begin
    Q = Matrix(LinearAlgebra.qr(randn(6, 6)).Q)
    V = Q[:, 1:3]
    for a in (Approx(), UpToPhase())
        @test isisometry(V, a)
        @test isisometry(Q, a)
        @test !isisometry(V', a)                       # wide
        @test !isisometry(V + 1e-3 * randn(6, 3), a)
        @test !isisometry(2V, a)
    end
    @test isisometry(cis(1.0) * V, UpToPhase())
    @test isisometry([1.0 0; 0 1; 0 0])               # Equal
    @test !isisometry([1.0 0; 0 1; 0 1e-3])
    @test !isisometry([1.0 0 0; 0 1 0])
    @test isisometry(Q, Approx()) == isunitary(Q, Approx())
    @test isisometry(1im) && !isisometry(2.0)
    @test isisometry(1im * LinearAlgebra.I) && !isisometry(2 * LinearAlgebra.I)
    @test_throws ArgumentError isisometry(OffsetArray(V, 0:5, 0:2), Approx())
end

@testset "isprojector" begin
    V = Matrix(LinearAlgebra.qr(randn(ComplexF64, 5, 5)).Q)[:, 1:2]
    P = V * V'
    Pobl = [1.0 1; 0 0]                    # oblique projector: idempotent, not Hermitian
    @test isprojector(P, Approx())
    @test !isprojector(Pobl, Approx()) && isidempotent(Pobl, Approx())
    @test !isprojector(2P, Approx())
    @test !isprojector(P + 1e-3 * LinearAlgebra.I, Approx())
    @test isprojector(Rational{Int}[1//2 1//2; 1//2 1//2])   # exact
    @test isprojector(zeros(3, 3)) && isprojector([1 0; 0 1])
    @test !isprojector(ones(2, 3), Approx())
    @test isprojector(cis(0.4) * P, UpToPhase())
    @test !isprojector(cis(0.4) * P, Approx())
    @test isprojector(1.0) && isprojector(0) && !isprojector(0.5) && !isprojector(1im)
    @test isprojector(LinearAlgebra.I) && !isprojector(2 * LinearAlgebra.I)
end

@testset "isstochastic, isdoublystochastic" begin
    T = [0.9 0.2; 0.1 0.8]                 # columns sum to one
    @test isstochastic(T)
    @test !isstochastic(T; dims = 2)
    @test isstochastic(T', Equal(); dims = 2)
    @test isstochastic([0.2 0.5 1.0; 0.8 0.5 0.0])       # not square
    @test !isstochastic([1.5 0; -0.5 1])                  # negative entry
    @test !isstochastic([1.1 0; -0.1 1], Approx())
    @test isstochastic([0.5 -1e-17; 0.5 1.0 + 1e-17], Approx())
    @test !isstochastic([0.5 -1e-17; 0.5 1.0 + 1e-17], Equal())
    @test !isstochastic([0.5 0.5; 0.5 0.6], Approx())
    @test isstochastic([0.5 0.5; 0.5 0.5 + 1e-7], Approx(atol = 1e-6))
    A = rand(3, 5)
    @test isstochastic(A ./ sum(A; dims = 1), Approx())
    @test isstochastic(A ./ sum(A; dims = 2), Approx(); dims = 2)
    @test isstochastic(cis(0.2) * T, UpToPhase())
    @test !isstochastic(cis(0.2) * T, Approx())
    @test isstochastic(ComplexF64.(T), Approx())
    @test !isstochastic(T + [0 1e-3im; 0 0], Approx())
    @test_throws ArgumentError isstochastic(T; dims = 3)
    @test isdoublystochastic([0.5 0.5; 0.5 0.5])
    @test !isdoublystochastic(T)
    @test !isdoublystochastic([0.5 0.5 0.0; 0.5 0.5 1.0])
    @test isdoublystochastic([0.25 0.75; 0.75 0.25] .+ [1e-17 -1e-17; -1e-17 1e-17], Approx())
    @test isdoublystochastic(cis(1.0) * [0.0 1; 1 0], UpToPhase())
end

@testset "isdensitymatrix, ispure" begin
    ψ = LinearAlgebra.normalize(randn(ComplexF64, 5))
    ρpure = ψ * ψ'
    ρmix = Matrix(LinearAlgebra.Diagonal([0.5, 0.3, 0.2, 0.0, 0.0]))
    for a in (Approx(), UpToPhase())
        @test isdensitymatrix(ρpure, a)
        @test isdensitymatrix(ρmix, a)
        @test !isdensitymatrix(2ρmix, a)
        @test ispure(ρpure, a)
        @test !ispure(ρmix, a)
        @test !ispure(2ρpure, a)
    end
    @test isdensitymatrix(ρmix)                # Equal
    @test !isdensitymatrix([1.5 0; 0 -0.5], Approx())     # trace one, not positive
    @test !isdensitymatrix([0.5 0.5; 0 0.5], Approx())    # not Hermitian
    @test !isdensitymatrix(ones(2, 3), Approx())
    # Hermitian with trace one and tr(B^2) == 1, but with a negative eigenvalue
    U = Matrix(LinearAlgebra.qr(randn(3, 3)).Q)
    B = U * LinearAlgebra.Diagonal([2 / 3, 2 / 3, -1 / 3]) * U'
    @test isapprox(sum(abs2, B), 1)
    @test !ispure(B, Approx()) && !isdensitymatrix(B, Approx())
    @test !ispure(B, Equal())
    # Near a pure state
    @test ispure(ρpure + 1e-12 * ρmix, Approx())
    @test !ispure(0.999 * ρpure + 0.001 * ρmix, Approx())
    # Exact arithmetic with Equal
    @test ispure(Rational{Int}[1//2 1//2; 1//2 1//2])
    @test !ispure(Rational{Int}[1//2 0; 0 1//2])
    @test ispure([1 0; 0 0])
    # Up to a phase
    @test ispure(cis(0.5) * ρpure, UpToPhase()) && !ispure(cis(0.5) * ρpure, Approx())
    @test isdensitymatrix(cis(0.5) * ρmix, UpToPhase())
    # Scalars and empty
    @test isdensitymatrix(1.0) && ispure(1) && !ispure(0.5)
    @test !ispure(zeros(0, 0), Approx())
    @test !isdensitymatrix(zeros(0, 0), Approx())
    @test !ispure(zeros(2, 2), Approx())
    @test_throws ArgumentError ispure(OffsetArray(ρpure, 0:4, 0:4), Approx())
end

@testset "istp, isunital" begin
    γ = 0.3                                   # amplitude damping: trace preserving, not unital
    K0 = [1 0; 0 sqrt(1 - γ)]
    K1 = [0 sqrt(γ); 0 0]
    X = [0.0 1; 1 0]
    for a in (Approx(), UpToPhase())
        @test istp([K0, K1], a)
        @test !isunital([K0, K1], a)
        @test istp([sqrt(0.5) * one(X), sqrt(0.5) * X], a)      # bit flip: unital
        @test isunital([sqrt(0.5) * one(X), sqrt(0.5) * X], a)
        @test !istp([K0], a)
        @test !istp([2 * K0, K1], a)
    end
    @test istp([cis(0.3) * K0, cis(-1.0) * K1], UpToPhase())    # phases on Kraus operators
    @test istp([cis(0.3) * K0, K1], Approx())
    # Isometric Kraus operator from 2 to 3 dimensions: trace preserving, not unital
    V = [1.0 0; 0 1; 0 0]
    @test istp([V]) && !isunital([V])
    @test istp([[1 0; 0 1]]) && isunital([[1 0; 0 1]])      # Equal
    @test !istp(Matrix{Float64}[])
    @test !istp([K0, ones(3, 3)], Approx())                   # sizes differ
end
