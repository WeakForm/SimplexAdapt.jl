# Tests of the swap operators: edge and facet swaps (Caplan Alg. 3.3, Table 3.1) and the swap pass (Alg. 3.2).

qualities(a) = [cellquality(a, c) for c in a.cells if !isfree(c) && !isghost(c)]

# worst quality of the shell of the edge (v, w), which is left in ws.cavity
shellquality(ws, a, v, w) = worstquality(a, (a.cells[k] for k in shell!(ws.cavity, ws, a, v, w)))

# worst quality of the simplices inserted by the last swap
newquality(ws, a) = worstquality(a, (a.cells[k] for k in ws.slots))

# a constant metric with edge length h along all axes but one random axis, along which it is `ratio` times finer
function rotatedmetric(d, h, ratio, seed)
    Q = SMatrix{d,d}(qr(@SMatrix(randn(Xoshiro(seed), d, d))).Q)
    M = Q * Diagonal(SVector(ntuple(i -> (i == 1 ? ratio : 1.0)^2 / h^2, d))) * Q'
    return x -> (M + M') / 2
end

# a Kuhn mesh with poor simplices in an isotropic metric: random midpoint splits and random visible moves of interior
# vertices by about h, with a check after each
function perturbedstate(d, seed; n = d == 4 ? 2 : 4, nsplit = d == 4 ? 60 : 100, nmove = 2nsplit, h = 0.3 / n)
    rng = Xoshiro(seed)
    a, ws = kuhnstate(n, d, x -> 4n^2 * I)
    for _ in 1:nsplit
        c = a.cells[rand(rng, filter(k -> !isghost(a.cells[k]), livecells(a)))]
        i, j = randperm(rng, d + 1)[1:2]
        @test splitedge!(ws, a, c[i], c[j]) && check(a)
    end
    for _ in 1:nmove
        p = rand(rng, filter(v -> isempty(surfaceset(a, v)), livevertices(a)))
        x = a.x[p] + h * @SVector(randn(rng, d))
        M, bk = interpolatemetric(a, x, p, p)
        ball!(ws.cavity, ws, a, p)
        cavity!(ws, a)
        evaluate(ws, a, p, x, M).valid || continue
        relocate!(ws, a, p, x, M, bk)
        @test check(a)
    end
    return a, ws
end

# a Kuhn mesh with poor simplices in a constant metric that is anisotropic and rotated against it
poorstate(d, n = d == 4 ? 2 : 4) = kuhnstate(n, d, rotatedmetric(d, 1 / n, 5, 6))

# the first edge of a, and the first facet of a real simplex, whose swap is accepted; searched for on copies of a
function firstswaps(ws, a::Adaptation{d,N}, ℓmin, ℓmax) where {d,N}
    b = deepcopy(a)
    edge = first(e for e in alledges(b) if swapedge!(ws, b, e..., shellquality(ws, b, e...), ℓmin, ℓmax))
    b = deepcopy(a)
    real(k, i) = !isghost(b.cells[k]) && !isghost(b.cells[b.nbr[k][i]])
    facet = first((k, i) for k in livecells(b) for i in 1:N
                  if real(k, i) && swapfacet!(ws, b, k, i, worstquality(b, b.cells[[k, b.nbr[k][i]]]), ℓmin, ℓmax))
    return edge, facet
end

# bytes allocated by an accepted and two rejected edge swaps and an accepted facet swap of the state a (which they
# modify), and whether the accepted ones are. The search for them warms up the workspace; the mesh arrays get room for
# the new simplices and free slots, since their growth is not scratch.
function swapallocations(ws, a::Adaptation{d,N}) where {d,N}
    (; ℓmin, ℓmax) = extremes(a)
    (v, w), (k, i) = firstswaps(ws, a, ℓmin, ℓmax)
    b = deepcopy(a)                                          # for the facet swap
    for m in (a, b)
        foreach(x -> sizehint!(x, length(x) + 100), (m.cells, m.nbr, m.tag, m.freecells))
    end
    q0 = shellquality(ws, a, v, w)
    n = @allocated swapedge!(ws, a, v, w, q0, ℓmin, ℓmax)
    swapped = isempty(shell!(ws.cavity, ws, a, v, w))
    q0 = worstquality(b, b.cells[[k, b.nbr[k][i]]])
    f = StaticArrays.deleteat(b.cells[k], i)
    n += @allocated swapfacet!(ws, b, k, i, q0, ℓmin, ℓmax)
    swapped &= !any(c -> !isfree(c) && all(in(c), f), b.cells)
    # an interior edge rejected by the quality test, an edge on a surface rejected by the length test after complete
    # evaluations (in 2D, by the geometry hierarchy)
    onsurface((v, w)) = !isempty(intersect(surfaceset(a, v), surfaceset(a, w)))
    for (surface, q0, ℓmin, ℓmax) in ((false, 1.0, ℓmin, ℓmax), (true, -Inf, Inf, 0.0))
        (v, w) = first(e for e in alledges(a) if onsurface(e) == surface)
        swapedge!(ws, a, v, w, q0, ℓmin, ℓmax)
        n += @allocated swapedge!(ws, a, v, w, q0, ℓmin, ℓmax)
    end
    return n, swapped
end

@testset "edge swap of two triangles: the diagonal flip" begin
    # a rhombus with diagonals 1.6 (an edge) and 1.2 in the Euclidean metric
    x = SVector{2,Float64}[(-0.8, 0), (0, -0.6), (0.8, 0), (0, 0.6)]
    cells = SVector{3,Int32}[(1, 2, 3), (1, 3, 4)]
    facets = SVector{2,Int32}[(1, 2), (2, 3), (3, 4), (4, 1)]
    metric = fill(SMatrix{2,2}(1.0I), 4)
    a = Adaptation(x, cells, metric; facets, facet_tags = 1:4)
    ws = Workspace(a)
    (; ℓmin, ℓmax) = extremes(a)
    @test (ℓmin, ℓmax) == (1.0, 1.6)
    q0 = minimum(qualities(a))
    @test @inferred swapedge!(ws, a, 1, 3, q0, ℓmin, ℓmax)
    @test check(a)
    @test alledges(a) == [(1, 2), (1, 4), (2, 3), (2, 4), (3, 4)]          # the short diagonal (2, 4)
    @test minimum(qualities(a)) > q0
    @test !swapedge!(ws, a, 2, 4, minimum(qualities(a)), 0, Inf)            # flipping back is worse
    @test extremes(a).ℓmax ≈ 1.2
    a = Adaptation(x, cells, metric; facets, facet_tags = 1:4)
    @test swapedges!(ws, a, 1; debug = true) == 1                           # the boundary edges are never swapped
    @test alledges(a) == [(1, 2), (1, 4), (2, 3), (2, 4), (3, 4)]
    @test ws.inconsistent[] == 0
end

@testset "swap kernels, d = $d" for d in 2:4
    @testset "swapedge!, $name" for (name, state) in (("rotated metric", () -> poorstate(d)),
                                                       ("perturbed mesh", () -> perturbedstate(d, 1)))
        a, ws = state()
        (; ℓmin, ℓmax) = extremes(a)
        nswap = 0
        for (v, w) in alledges(a)
            q0 = shellquality(ws, a, v, w)
            isempty(ws.cavity) && continue                   # removed by a swap of another edge
            # nothing is better than the regular simplex
            @test !swapedge!(ws, a, v, w, 1.0, ℓmin, ℓmax)
            swapedge!(ws, a, v, w, q0, ℓmin, ℓmax) || continue
            nswap += 1
            @test check(a)
            @test newquality(ws, a) > q0                     # the worst quality of the cavity improves
            @test isempty(shell!(ws.cavity, ws, a, v, w))
        end
        @test nswap > 0
        @test ws.inconsistent[] == 0
    end

    @testset "swapfacet!" begin
        a, ws = perturbedstate(d, 2)
        (; ℓmin, ℓmax) = extremes(a)
        nswap, nsurface = 0, 0
        for k in livecells(a), i in 1:d+1
            c, l = a.cells[k], a.nbr[k][i]
            (isfree(c) || isghost(c)) && continue            # removed by an earlier swap, or a ghost
            if isghost(a.cells[l]) || a.tag[k] != a.tag[l]
                @test !swapfacet!(ws, a, k, i, -Inf, 0, Inf) # facets on a surface stay
                nsurface += 1
                continue
            end
            q0 = worstquality(a, a.cells[[k, l]])
            swapfacet!(ws, a, k, i, q0, ℓmin, ℓmax) || continue
            nswap += 1
            @test check(a)
            @test newquality(ws, a) > q0
            @test count(!isghost, a.cells[ws.slots]) == d
        end
        @test nswap > 0 && nsurface > 0
        @test ws.inconsistent[] == 0
    end

    @testset "boundary, interface and ridge edges" begin
        # boundary faces (d ≥ 3), the interface x₁ = 1/2 and, in 4D, 2-faces (two surfaces) can be swapped within;
        # an edge on d - 1 surfaces never, nor in 2D one on a boundary or interface; corners stay
        a, ws = kuhnstate(d == 4 ? 2 : 4, d, rotatedmetric(d, 0.5, 4, 3))
        corners = [(v, a.x[v]) for v in eachindex(a.x) if length(surfaceset(a, v)) >= d]
        nswap = zeros(Int, d, 2)                             # by number of surfaces, interface or boundary only
        for (v, w) in alledges(a)
            s = intersect(surfaceset(a, v), surfaceset(a, w))
            isempty(s) && continue
            q0 = shellquality(ws, a, v, w)
            isempty(ws.cavity) && continue
            if length(s) >= d - 1
                @test !swapedge!(ws, a, v, w, -Inf, 0, Inf)
            elseif swapedge!(ws, a, v, w, q0, 0, Inf)
                @test check(a)                               # volumes, surface measures and classification kept
                nswap[length(s), all(j -> a.surfaces[j][1] == SimplexAdapt.BOUNDARY, s) ? 2 : 1] += 1
            end
        end
        @test all(>(0), nswap[1:d-2, :])
        @test all(((v, x),) -> a.vcell[v] > 0 && a.x[v] == x, corners)
        @test ws.inconsistent[] == 0
    end

    @testset "allocations" begin
        a, ws = perturbedstate(d, 3)
        @test swapallocations(ws, a) == (0, true)
        @test check(a)
    end
end

@testset "swapedges!, $name, d = $d" for d in 2:4, (name, state) in (("rotated metric", () -> poorstate(d)),
                                                                    ("perturbed mesh", () -> perturbedstate(d, 4)))
    a, ws = state()
    for (qt, maxiter) in ((0.4, typemax(Int)), (0.8, 5))    # the schedule of Caplan p. 53
        q, ℓ = qualities(a), extrema(edgelengths(a))
        n = swapedges!(ws, a, qt; maxiter, debug = true)
        q1, ℓ1 = qualities(a), extrema(edgelengths(a))
        # in 2D, no flip of the Kuhn lattice in a constant metric improves after the 0.4 pass
        @test n > 0 || (d == 2 && qt == 0.8 && name == "rotated metric")
        @test minimum(q1) >= minimum(q)
        # up to the round-off of the length of the same edge from either end point
        @test ℓ1[1] >= ℓ[1] * (1 - 1e-12) && ℓ1[2] <= ℓ[2] * (1 + 1e-12)
    end
    @test (@inferred swapedges!(ws, a, 0.4; debug = true)) isa Int
    @test ws.inconsistent[] == 0
end
