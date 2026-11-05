# Tests of the metric field on the background mesh.

@testset "background metric, d = $d" for d in 2:4
    rng = Xoshiro(10 + d)
    x, cells, facets, facet_tags = kuhn(3, d)
    # a metric whose logarithm is affine in x is interpolated exactly
    L0, Ls = randspd(rng, d) / 4, [randspd(rng, d) / 4 for _ in 1:d]
    logmetric(y) = L0 + sum(y[i] * Ls[i] for i in 1:d)
    metric = [spdexp(logmetric(y)) for y in x]
    a = Adaptation(x, cells, metric; facets, facet_tags)
    far = argmax(v -> norm(x[v]), eachindex(x))            # walks start at the far corner
    for v in eachindex(x)
        M, k = interpolatemetric(a, x[v], far, far)
        @test M ≈ metric[v]
        @test v in a.bcells[k]
    end
    for _ in 1:50
        y = @SVector(rand(rng, d))
        k, λ, inside = locate(a, y, a.bcell[far])
        @test inside
        @test all(>=(-1e-10), λ) && sum(λ) ≈ 1
        @test sum(λ[i] * x[a.bcells[k][i]] for i in 1:d+1) ≈ y
        M, _ = interpolatemetric(a, y, far, far)
        @test M ≈ spdexp(logmetric(y))
    end
    # outside the background mesh: the log-Euclidean mean of the edge end points
    v, w = 1, 2
    k, _, inside = locate(a, fill(-0.5, SVector{d}), a.bcell[far])
    @test !inside && k > 0
    M, _ = interpolatemetric(a, fill(-0.5, SVector{d}), v, w)
    @test M ≈ spdexp((spdlog(metric[v]) + spdlog(metric[w])) / 2)
end
