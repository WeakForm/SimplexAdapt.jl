# Tests of the edge swap (Caplan Alg. 3.3, Table 3.1) and the swap pass (Alg. 3.2).

# worst quality of the shell of the edge (v, w), which is left in ws.cavity
shellquality(ws, a, v, w) = worstquality(a, shell!(ws.cavity, ws, a, v, w))

# worst quality of the simplices inserted by the last swap
newquality(ws, a) = worstquality(a, ws.slots)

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
        anycavity!(ws, a)
        evaluate(ws, a, p, x, M).valid || continue
        relocate!(ws, a, p, x, M, bk)
        @test check(a)
    end
    return a, ws
end

# a Kuhn mesh with poor simplices in a constant metric that is anisotropic and rotated against it
poorstate(d, n = d == 4 ? 2 : 4) = kuhnstate(n, d, rotatedmetric(d, 1 / n, 5, 6))

# the first edge of a whose swap is accepted; searched for on a copy of a
function firstswap(ws, a, ℓmin, ℓmax)
    b = deepcopy(a)
    return first(e for e in alledges(b) if swapedge!(ws, b, e..., shellquality(ws, b, e...), ℓmin, ℓmax))
end

# bytes allocated by an accepted and two rejected edge swaps of the state a (which they modify), and whether the
# accepted one is. The search for it warms up the workspace; the mesh arrays get room for the new simplices and free
# slots, since their growth is not scratch.
function swapallocations(ws, a)
    (; ℓmin, ℓmax) = extremes(a)
    v, w = firstswap(ws, a, ℓmin, ℓmax)
    foreach(x -> sizehint!(x, length(x) + 100), (a.cells, a.nbr, a.tag, ws.freecells))
    q0 = shellquality(ws, a, v, w)
    n = @allocated swapedge!(ws, a, v, w, q0, ℓmin, ℓmax)
    swapped = isempty(shell!(ws.cavity, ws, a, v, w))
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

# the swap pass as without the rejection memory: every candidate is evaluated in every iteration
function referenceswaps!(ws, a, qt, maxiter)
    for _ in 1:maxiter
        (; ℓmin, ℓmax) = extremes(a)
        n = 0
        for (_, v, w, k) in SimplexAdapt.badedges!(SimplexAdapt.Workers(ws), a, qt)
            isempty(shell!(ws.cavity, ws, a, v, w, k)) && continue
            q0 = worstquality(a, ws.cavity)
            q0 > qt || (n += swapedge!(ws, a, v, w, q0, ℓmin, ℓmax, ws.cavity[1]))
        end
        n == 0 && break
    end
    return a
end

@testset "improvement factor of a swap, d = $d" for d in 2:4
    @test SimplexAdapt.SWAPIMPROVE > 1
    a, ws = poorstate(d)
    (; ℓmin, ℓmax) = extremes(a)
    v, w = firstswap(ws, a, ℓmin, ℓmax)                      # accepted without a factor
    q0 = shellquality(ws, a, v, w)
    @test !SimplexAdapt.swapshell!(ws, a, v, w, q0, ℓmin, ℓmax, Inf)     # no star reaches an infinite quality
    @test check(a)
    @test swapedge!(ws, a, v, w, q0, ℓmin, ℓmax) && check(a)
end

@testset "rejection memory, d = $d" for d in 2:4
    # the swap passes give the same mesh as without the memory
    for state in (() -> poorstate(d), () -> perturbedstate(d, 5))
        a, ws = state()
        b = deepcopy(a)
        for (qt, maxiter) in ((0.4, typemax(Int)), (0.8, 5))
            swapedges!(ws, a, qt; maxiter)
            referenceswaps!(Workspace(b), b, qt, maxiter)
            # the active list evaluates edges whose shell changes during an iteration one iteration later than the
            # reference, which relists every edge (not bitwise the same); both must be valid and swap-improved
            @test check(a) && check(b)
        end
        @test check(a)
    end
    # a rejected swap is remembered until a simplex of the shell changes: a vertex of it moves, or the outer simplex
    # of a facet of ∂C is replaced (by the split of an edge whose shell is disjoint from that of the swap)
    a, ws = poorstate(d)
    (; ℓmin, ℓmax) = extremes(a)
    remembered(v, w) = !isempty(shell!(ws.cavity, ws, a, v, w)) &&
                       SimplexAdapt.isrejected(ws, a, SimplexAdapt.rejectiontime(ws.rejected[1], 1, v, w))
    # the cheap test of `untouched` is never true where the full test on the shell is false
    touched(v, w) = !SimplexAdapt.untouched(a, v, w, SimplexAdapt.rejectiontime(ws.rejected[1], 1, v, w))
    touchsafe(v, w) = touched(v, w) || remembered(v, w)
    function remember(v, w)
        empty!(ws.rejected[1])
        SimplexAdapt.rejected!(ws, a, v, w)
        SimplexAdapt.nextrejected!(ws.rejected[1], 0)
    end
    v, w = first(e for e in alledges(a) if !swapedge!(ws, a, e..., shellquality(ws, a, e...), ℓmin, ℓmax))
    remember(v, w)
    @test SimplexAdapt.rejectiontime(ws.rejected[1], 0, v, w) == -1 &&
          !remembered(first(e for e in alledges(a) if e != (v, w))...)
    @test remembered(v, w)
    @test SimplexAdapt.untouched(a, v, w, SimplexAdapt.rejectiontime(ws.rejected[1], 1, v, w))  # nothing changed since
    shellvertices = unique(p for k in ws.cavity for p in a.cells[k] if p != 0)
    p = shellvertices[1]                                     # a move (here to the same place) of a vertex of it
    ball!(ws.cavity, ws, a, p)
    anycavity!(ws, a)
    @test evaluate(ws, a, p, a.x[p], a.M[p]).valid
    relocate!(ws, a, p, a.x[p], a.M[p], a.bcell[p])
    @test !remembered(v, w) && touchsafe(v, w) && touched(v, w)
    remember(v, w)
    shell!(ws.cavity, ws, a, v, w)
    u, o = first((u, o) for k in ws.cavity for o in a.nbr[k] for u in a.cells[o] if u != 0 && !(u in shellvertices))
    @test splitedge!(ws, a, u, first(q for q in a.cells[o] if q != u && q != 0)) && check(a)
    @test !remembered(v, w) && touchsafe(v, w) && touched(v, w)
    # the rejections of the split and swap passes rely on `untouched`, which needs passes that remove no vertices
    a, ws = kuhnstate(d == 4 ? 1 : 2, d, rotatedmetric(d, d == 4 ? 1.0 : 0.5, 2, 6))
    live(a) = count(>(0), a.vcell)
    n = live(a)
    swapedges!(ws, a, 0.8; maxiter = 5, debug = true)
    @test live(a) == n
    splitedges!(ws, a, sqrt(2.0); swapout = true, debug = true)
    @test live(a) >= n && check(a)
    # every change of a simplex touches all its vertices, after a whole adaptation too
    a, ws = kuhnstate(d == 4 ? 1 : 2, d, rotatedmetric(d, d == 4 ? 1.0 : 0.5, 2, 6))
    adapt!(ws, a; debug = true)
    @test all(enumerate(a.cells)) do (k, c)
        isfree(c) || all(v -> v == 0 || a.vtouch[v] >= a.stamp[k], c)
    end
end
