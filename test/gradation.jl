# Tests of the metric intersection (Alauzet Sect. 2.3.1): containment, nesting, symmetry and known answers.

# the eigenvalues of B⁻¹A: the squared length ratios of B to A in the common principal directions (A ≥ B as quadratic
# forms iff all are at least 1)
relativeeigvals(A, B) = eigvals(Symmetric(Matrix(A)), Symmetric(Matrix(B)))

@testset "metric intersection, d = $d" for d in 2:4
    rng = Xoshiro(10 + d)
    for _ in 1:50
        A, B = randspd(rng, d) * exp(2randn(rng)), randspd(rng, d) * exp(2randn(rng))
        M = intersect_metric(A, B)
        @test isposdef(Symmetric(Matrix(M))) && M == M'
        @test minimum(relativeeigvals(M, A)) >= 1 - 1e-10           # at least as fine as both
        @test minimum(relativeeigvals(M, B)) >= 1 - 1e-10
        # in the common principal directions of A and B, the larger eigenvalue: relative to A, max(1, μ)
        @test relativeeigvals(M, A) ≈ sort(max.(1, relativeeigvals(B, A))) rtol = 1e-8
        @test intersect_metric(B, A) ≈ M rtol = 1e-10                  # commutes up to round-off
        # nested metrics give the finer one, equal and nearly equal ones the first
        F = A + randspd(rng, d)
        @test intersect_metric(A, F) == F && intersect_metric(F, A) == F
        @test intersect_metric(A, A) == A
        @test intersect_metric(A, A * (1 + 1e-12)) == A
    end
    # diagonal and rotated: the larger of the eigenvalues per axis
    a, b = SVector(ntuple(i -> Float64(i), d)), SVector(ntuple(i -> Float64(d + 1 - i), d))
    @test intersect_metric(SMatrix{d,d}(Diagonal(a)), SMatrix{d,d}(Diagonal(b))) ≈ Diagonal(max.(a, b))
    Q = SMatrix{d,d}(qr(@SMatrix(randn(rng, d, d))).Q)
    @test intersect_metric(Q * Diagonal(a) * Q', Q * Diagonal(b) * Q') ≈ Q * Diagonal(max.(a, b)) * Q'
    # in 2D, a circle and an ellipse that sticks out of it: the ellipse, cut to the circle along its long axis
    d == 2 && @test intersect_metric(SMatrix{2,2}(1.0I), SMatrix{2,2}(4.0, 0, 0, 0.25)) ≈ SMatrix{2,2}(4.0, 0, 0, 1)
    A, B = randspd(rng, d), randspd(rng, d)
    @test (@allocated intersect_metric(A, B)) == 0
    @test @inferred(intersect_metric(A, B)) isa SMatrix{d,d,Float64}
    @test intersect_metric(SMatrix{d,d}(Diagonal(ones(Int, d))), A) ≈ intersect_metric(SMatrix{d,d}(1.0I), A)
    @test_throws "not positive definite" intersect_metric(A, -B)
    @test_throws "not positive definite" intersect_metric(-A, B)
end
