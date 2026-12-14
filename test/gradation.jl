# Tests of the metric intersection (Alauzet Sect. 2.3.1) and the size gradation (Alauzet Sect. 4–5, metric-space law):
# containment, nesting, symmetry and known answers of the intersection; the gradation condition, idempotence,
# invariance under renumbering, the growth law along a line of edges, and the effect on an adaptation.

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

# the reduced metrics after `gradate_metric` by the same iteration, serially: on several threads, `gradate_metric` must
# give the same result
function serialgradation(x, cells, M, β)
    start, adj = SimplexAdapt.vertexneighbors(SimplexAdapt.edgelist(cells), length(x))
    M, active = copy(M), collect(1:length(x))
    while !isempty(active)
        reduced = [SimplexAdapt.gradevertex(M, x, start, adj, q, log(β)) for q in active]
        changed = [q for (q, (_, c)) in zip(active, reduced) if c]
        foreach(((q, (Mq, c)),) -> c && (M[q] = Mq), zip(active, reduced))
        active = sort!(unique!([Int(p) for q in changed for p in adj[start[q]:start[q+1]-1]]))
    end
    return M
end

@testset "gradation, d = $d" for d in 2:4
    n = (8, 6, 4)[d - 1]
    x, cells = kuhn(n, d)
    rng = Xoshiro(20 + d)
    β = 1.5
    η(M, e) = 1 / (1 + sqrt(e' * M * e) * log(β))
    edges = unique([minmax(c[i], c[j]) for c in cells for j in 2:d+1 for i in 1:j-1])
    # a uniform field is unchanged
    U = fill(randspd(rng, d) * 100, length(x))
    @test gradate_metric(x, cells, U) == U
    # a field with jumps of up to a factor 100 in the sizes, anisotropic and rotated at random
    M = [randspd(rng, d) * exp(2randn(rng)) * n^2 for _ in x]
    G = @inferred gradate_metric(x, cells, M)
    @test all(v -> minimum(relativeeigvals(G[v], M[v])) >= 1 - 1e-12, eachindex(x))    # never coarser
    @test count(G .!= M) > length(x) / 4
    # the gradation condition on every edge, both ways (Alauzet eq. 9): the grown metric is not finer than the reduced
    # one in any direction, up to the tolerance
    @test all(edges) do (p, q)
        all(((p, q), (q, p))) do (p, q)
            maximum(relativeeigvals(η(G[p], x[q] - x[p])^2 * G[p], G[q])) <= 1 + SimplexAdapt.GRADETOL + 1e-9
        end
    end
    @test gradate_metric(x, cells, G) == G                                               # idempotent
    # independent of the numbering of the vertices, and of the order of the vertices of the simplices
    perm = randperm(rng, length(x))
    iperm = invperm(perm)
    Gp = gradate_metric(x[perm], [SVector{d + 1}(iperm[c][randperm(rng, d + 1)]) for c in cells], M[perm])
    @test Gp == G[perm]
    # the same on any number of threads (here, `Threads.nthreads()`) as serially
    @test serialgradation(x, cells, M, β) == G
    # input forms: matrices
    @test gradate_metric(reduce(hcat, x), reduce(hcat, cells), Matrix.(M)) == G
    # allocation-free vertex kernel
    start, adj = SimplexAdapt.vertexneighbors(SimplexAdapt.edgelist(cells), length(x))
    SimplexAdapt.gradevertex(M, x, start, adj, 1, log(β))
    @test (@allocated SimplexAdapt.gradevertex(M, x, start, adj, 1, log(β))) == 0

    # one fine vertex at the origin with the anisotropic, rotated metric M0, and M0 / s² elsewhere: along the x₁ axis,
    # the size grows linearly with the distance in M0, by c = ℓ_M0(edge) ln β per edge (Alauzet eqs. 8, 9), until it
    # meets the size s of the field; the shape of M0 is kept. The straight path is the shortest one in M0, and all
    # metrics are multiples of M0, so that the intersections are exact
    A = randspd(rng, d)
    e1 = SVector(ntuple(i -> i == 1 ? 1.0 / n : 0.0, d))
    M0 = A * 4 / (e1' * A * e1)                                    # the axis edges have length 2 in M0
    s = 4.0
    F = [v == 1 ? M0 : M0 / s^2 for v in eachindex(x)]
    G = gradate_metric(x, cells, F)
    c = 2log(β)
    for k in 0:n
        v = findfirst(p -> p ≈ k * e1, x)
        @test G[v] ≈ M0 / min(s, 1 + k * c)^2 rtol = 1e-9
    end

    @test_throws "β = 1 must be greater than 1" gradate_metric(x, cells, M; β = 1)
    @test_throws "one metric per vertex" gradate_metric(x, cells, M[2:end])
end

@testset "adaptation to a graded layer, d = $d" for d in 2:3
    # a layer with a jump in the size across an oblique plane, a factor 20 (2D) or 10 (3D); without gradation, the size
    # jumps within one edge
    hmax, hmin = (0.05, 0.2)[d - 1], (0.0025, 0.02)[d - 1]
    nrm = normalize(SVector(ntuple(i -> 1.0 / i, d)))
    function layer(p)
        h = abs(dot(nrm, p) - sum(nrm) / 2) < 2hmin ? hmin : hmax
        return SMatrix{d,d}(I / hmax^2 + (1 / h^2 - 1 / hmax^2) * nrm * nrm')
    end
    results = map((false, true)) do graded
        mesh = kuhnmesh(4, d)
        target(mesh) = graded ? gradate_metric(mesh.x, mesh.cells, layer.(mesh.x)) : layer.(mesh.x)
        for _ in 1:8
            M = limit_metric(target(mesh), implied_metric(mesh.x, mesh.cells))
            mesh = adapt(mesh.x, mesh.cells, M; mesh.cell_tags, mesh.facets, mesh.facet_tags, debug = :passes)
            @test mesh.stats.inconsistent == 0
        end
        M = target(mesh)
        ℓ, q = edgelengths(mesh.x, mesh.cells, M), qualities(mesh.x, mesh.cells, M)
        (; unit = quasiunit(ℓ), qmin = minimum(q), cells = length(mesh.cells))
    end
    @info "layer with a jump, d = $d: without gradation $(results[1]), with gradation (β = 1.5) $(results[2])"
    @test results[2].unit > results[1].unit
    @test results[2].qmin >= results[1].qmin
end
