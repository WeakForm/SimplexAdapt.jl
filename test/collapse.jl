# Tests of edge collapse (Caplan Table 3.1, Alg. 3.4): collapses of every kind of vertex, the hierarchy rule,
# refinement followed by coarsening, random sequences of splits and collapses, Proposition 1 and allocations.

# the vertices sharing an edge with p
adjacent(ws, a, p) = setdiff(unique!(reduce(vcat, collect.(a.cells[ball!(Int32[], ws, a, p)]))), (0, p))

# sorted vertex sets of the live simplices: the mesh up to slot numbers
cellsets(a) = sort!([sort(c) for c in a.cells if !isfree(c)])

# the kind of the edge (v, w) by the surfaces it lies on, those common to v and w (the domain is convex and the
# interface planar)
function edgekind(a, (v, w))
    s = intersect(surfaceset(a, v), surfaceset(a, w))
    nb = count(j -> a.surfaces[j][1] == SimplexAdapt.BOUNDARY, s)
    length(s) == 0 && return :interior
    length(s) == 1 && return nb == 1 ? :boundary : :interface
    length(s) == 2 && return nb == 2 ? :ridge : :interfaceridge
    return :corner
end

# scale the metric field by s (edge lengths by √s): the vertex metrics with their determinants, the background
# logarithms and the cached qualities alike
function scalemetric!(a, s)
    a.M .*= s
    a.detM .= det.(a.M)
    for (k, c) in enumerate(a.cells)
        isfree(c) || isghost(c) || (a.quality[k] = cellquality(a, c))
    end
    map!(L -> L + log(s) * I, a.blogM, a.blogM)
    return a
end

"""
    crackstate(d) -> (a, ws, t, p)

The Kuhn mesh of `[0, 1]^d` with `n = 4` and a crack: the interior facet `t` (with interior vertices) is a boundary
facet of a new tag on both sides, and the simplex on one side is split into `d` simplices by the vertex `p` at the
centroid of `t`. The collapse of `p` onto a vertex of `t` is visible, conserves the geometry and can be matched, but
would close `t` on both sides by ghosts with the same vertices: only Proposition 1 rejects it.
"""
function crackstate(d)
    x, cells, facets, facet_tags = kuhn(4, d)
    interior(v) = all(ξ -> 0 < ξ < 1, x[v])
    k, i = first((k, i) for (k, c) in enumerate(cells) for i in 1:d+1 if all(interior, StaticArrays.deleteat(c, i)))
    t = StaticArrays.deleteat(cells[k], i)
    push!(x, sum(x[t]) / d)
    p = Int32(length(x))
    c = popat!(cells, k)
    append!(cells, [setindex(c, p, j) for j in 1:d+1 if j != i])
    facets = vcat(facets, [setindex(t, p, j) for j in 1:d], [t])
    facet_tags = vcat(facet_tags, fill(Int32(2d + 1), d + 1))
    a = Adaptation(x, cells, fill(SMatrix{d,d}(1.0I), length(x)); facets, facet_tags)
    return a, Workspace(a), t, p
end

# allocations of collapses around the vertex p of a split of (v, w): of p onto v rejected after the complete evaluation
# (qmin) and by the new edge length (ℓmax), of v onto p rejected before the evaluation (v must lie on more surfaces
# than p), and of p onto v accepted; and whether the last one removed p
function collapseallocations(ws, a, v, w)
    p = nextvertex(ws, a)
    splitedge!(ws, a, v, w) || error("split rejected")
    n = @allocated collapseedge!(ws, a, p, v; qmin = Inf)
    n += @allocated collapseedge!(ws, a, p, v; ℓmax = 0.0)
    n += @allocated collapseedge!(ws, a, v, p)
    n += @allocated collapseedge!(ws, a, p, v)
    return n, a.vcell[p] == 0
end

@testset "edge collapse, d = $d" for d in 2:4
    @testset "collapse of $kind vertices" for kind in (:interior, :boundary, :interface, :ridge, :interfaceridge)
        a, ws = kuhnstate(2, d)
        edges = filter(e -> edgekind(a, e) == kind, alledges(a))
        @test isempty(edges) == (d == 2 && kind in (:ridge, :interfaceridge))
        for (v, w) in edges[1:min(end, 3)]
            before = cellsets(a)
            p = nextvertex(ws, a)
            @test splitedge!(ws, a, v, w)
            # p must not leave its surfaces, and no vertex may be collapsed onto p off its own surfaces
            for u in adjacent(ws, a, p)
                surfaceset(a, p) ⊆ surfaceset(a, u) || @test !collapseedge!(ws, a, p, u)
                surfaceset(a, u) ⊆ surfaceset(a, p) || @test !collapseedge!(ws, a, u, p)
            end
            @test check(a)
            @test collapseedge!(ws, a, p, v)                    # along the edge: undoes the split
            @test check(a)
            @test cellsets(a) == before
            @test a.vcell[p] == 0
            @test !collapseedge!(ws, a, p, v)                   # p is gone
        end
        @test ws.inconsistent[] == 0
    end

    @testset "hierarchy rule" begin
        a, ws = kuhnstate(2, d)
        for v in findall(a.frozen), u in adjacent(ws, a, v)
            @test !collapseedge!(ws, a, v, u)                   # corners are never removed
        end
        # a face vertex onto a ridge vertex (a corner in 2D) along the face is accepted, the reverse is not
        isboundary(j) = a.surfaces[j][1] == SimplexAdapt.BOUNDARY
        v, w = first((v, w) for (v, w) in Iterators.flatten((e, reverse(e)) for e in alledges(a))
                     if edgekind(a, (v, w)) == :boundary && length(surfaceset(a, v)) == 2 &&
                        all(isboundary, surfaceset(a, v)) && length(surfaceset(a, w)) == 1)
        p = nextvertex(ws, a)
        @test splitedge!(ws, a, v, w)
        @test length(surfaceset(a, p)) == 1
        @test !collapseedge!(ws, a, v, p)
        @test collapseedge!(ws, a, p, v)
        @test check(a)
        # a face vertex onto an interior vertex is rejected (the center is interior without the interface)
        b, wb = kuhnstate(2, d; interface = false)
        m = findfirst(v -> isempty(surfaceset(b, v)), eachindex(b.x))
        faces = filter(f -> length(surfaceset(b, f)) == 1, adjacent(wb, b, m))
        @test !isempty(faces)
        @test all(f -> !collapseedge!(wb, b, f, m), faces)
        @test check(b)
        # vertices on the same surface (one boundary tag), joined by an edge through the interior: rejected, since the
        # edge does not lie on the surface
        x, cells, facets = kuhn(2, d)
        c = Adaptation(x, cells, fill(SMatrix{d,d}(1.0I), length(x)); facets)
        wc = Workspace(c)
        v0 = findfirst(==(SVector(ntuple(i -> i == 1 ? 0.0 : 0.5, d))), x)
        v1 = findfirst(==(SVector(ntuple(i -> i == 1 ? 0.5 : i == 2 ? 1.0 : 0.5, d))), x)
        @test surfaceset(c, v0) == surfaceset(c, v1) == [1]
        @test (min(v0, v1), max(v0, v1)) in alledges(c)
        @test !collapseedge!(wc, c, v0, v1)
        @test !collapseedge!(wc, c, v1, v0)
        @test check(c)
        @test ws.inconsistent[] == wb.inconsistent[] == wc.inconsistent[] == 0
    end

    # a fine metric refines the Kuhn mesh with n = 2; the metric scaled by 1/4 (lengths halved) coarsens it again
    h0, H = d == 4 ? (0.15, 0.5) : (0.08, 1 / 3)
    layer(x) = (h = h0 + 0.6 * abs(x[1] - 0.45); Diagonal(SVector(ntuple(i -> i == 1 ? 1 / h^2 : 1 / H^2, d))))
    @testset "collapseedges!, qmin = $qmin, ℓmax = $ℓmax" for qmin in (Inf, 0.0), ℓmax in (Inf, sqrt(2))
        a, ws = kuhnstate(2, d, layer)
        # without DOF control: with it, the splits of the coarse 4D mesh would be mostly rejected
        splitedges!(ws, a, sqrt(2); qmin = 0, fdof = Inf)
        scalemetric!(a, 1 / 4)
        n0, ℓ0, q0 = ncells(a), maximum(edgelengths(a)), SimplexAdapt.extremes(a).qmin
        n, _ = collapseedges!(ws, a; qmin, ℓmax, debug = true)
        @test n > 0
        @test ncells(a) < n0 / 2
        @test all(v -> a.vcell[v] > 0, findall(a.frozen))
        @test maximum(edgelengths(a)) <= max(ℓ0, ℓmax)
        # every edge still shorter than √2/2 is one whose collapse is rejected in both directions (Caplan Alg. 3.4,
        # lines 12, 18, 23, 25)
        for (v, w) in alledges(a)
            edgelength(a.M[v], a.M[w], a.x[w] - a.x[v]) < sqrt(2) / 2 || continue
            @test !collapseedge!(ws, a, v, w; qmin = min(qmin, q0), ℓmax)
            @test !collapseedge!(ws, a, w, v; qmin = min(qmin, q0), ℓmax)
        end
        @test check(a)
        @test ws.inconsistent[] == 0
    end

    @testset "random splits and collapses, seed $seed" for seed in 1:(d == 4 ? 3 : 6)
        rng = Xoshiro(100 + seed)
        a, ws = kuhnstate(2, d, randmetric(rng, d))
        ncollapse = 0
        for _ in 1:(d == 4 ? 80 : 160)
            c = a.cells[rand(rng, filter(k -> !isghost(a.cells[k]), livecells(a)))]
            i, j = randperm(rng, d + 1)[1:2]
            if rand(rng) < 0.5
                @test splitedge!(ws, a, c[i], c[j])
            else
                collapseedge!(ws, a, c[i], c[j]) || continue
                ncollapse += 1
            end
            @test check(a)
        end
        @test ncollapse > 0
        @test ws.inconsistent[] == 0
    end

    @testset "Proposition 1" begin
        a, ws, t, p = crackstate(d)
        @test check(a)
        v1 = t[1]
        ball!(ws.cavity, ws, a, p)
        @test surfaceset(a, p) == edgesurfaces!(ws, a, p, v1)   # the hierarchy rule holds
        anycavity!(ws, a)
        @test star!(ws, a, v1, a.x[v1])                         # visible
        @test connect!(ws, a, v1)                               # matched
        @test conserves(ws, a, v1, a.x[v1])                     # geometry-conserving
        @test !isunique(ws, a, v1)                              # but t would be closed twice
        @test !evaluate(ws, a, v1, a.x[v1], a.M[v1]).valid
        @test !collapseedge!(ws, a, p, v1)
        @test check(a)
        @test ws.inconsistent[] == 0
    end

    @testset "Proposition 1 from the outer simplices" begin
        # Proposition 1 by definition: no simplex of the star is twice in it or in the ball of p outside C
        function unique_by_definition(ws, a, p)
            sets = [sort(setindex(a.cells[f.k], p, f.i)) for f in ws.boundary if !SimplexAdapt.containsp(a, f, p)]
            append!(sets, [sort(a.cells[k]) for k in ball!(ws.ball, ws, a, p) if !(k in ws.cavity)])
            return allunique(sets)
        end
        # cavities: the simplices k, and balls and shells of their vertices; re-insertion vertices: those of the cavity
        # and its outer simplices. All simplices of a Kuhn mesh, those around the crack of crackstate
        a, ws, t, p = crackstate(d)
        around = unique(k for v in (p, t...) for k in ball!(ws.ball, ws, a, v))
        nonunique, mismatches = 0, 0
        for (a, ws, ks) in ((kuhnstate(2, d)..., nothing), (a, ws, around)), k in something(ks, livecells(a))
            u, w = filter(!iszero, a.cells[k])
            for cavity in ([k], ball!(Int32[], ws, a, u), shell!(Int32[], ws, a, u, w))
                copy!(ws.cavity, cavity)
                anycavity!(ws, a)
                for f in ws.boundary, p in a.cells[f.o]
                    p == 0 && continue
                    nonunique += !isunique(ws, a, p)
                    mismatches += isunique(ws, a, p) != unique_by_definition(ws, a, p)
                end
            end
        end
        @test nonunique > 0 && mismatches == 0
    end

    @testset "allocations and inference" begin
        a, ws = kuhnstate(2, d)
        # an edge on a face from a vertex on more surfaces: the complete evaluation, including geometric fidelity
        v, w = first((v, w) for (v, w) in alledges(a)
                     if edgekind(a, (v, w)) == :boundary && length(surfaceset(a, v)) > 1)
        for _ in 1:2                                             # warm-up
            collapseallocations(ws, a, v, w)
            @test check(a)
        end
        @test collapseallocations(ws, a, v, w) == (0, true)
        @test check(a)
        p = nextvertex(ws, a)
        splitedge!(ws, a, v, w)
        @test @inferred(collapseedge!(ws, a, p, v)) === true
        @test @inferred(collapseedges!(ws, a; debug = true)) isa Tuple{Int,Int}
        @test check(a)
        @test ws.inconsistent[] == 0
    end
end
