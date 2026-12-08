# Tests of the cavity kernel: balls and shells, splits of every kind of edge, geometric fidelity, Proposition 1, random
# operator sequences and allocations.

livecells(a) = [Int32(k) for k in eachindex(a.cells) if !isfree(a.cells[k])]
livevertices(a) = [Int32(v) for v in eachindex(a.x) if a.vcell[v] > 0]
surfaceset(a, v) = a.geosets[a.geo[v]]

# all edges (v, w), v < w, of the real simplices
alledges(a) = unique!(sort!([minmax(c[i], c[j]) for c in a.cells if !isfree(c) && !isghost(c)
                             for j in 2:length(c) for i in 1:j-1]))

# split (v, w) without acceptance criteria, check the state and the classification of the new vertex
function checksplit!(ws, a, v, w)
    expected = intersect(surfaceset(a, v), surfaceset(a, w))   # the domain is convex and the interface planar
    p = nextvertex(ws, a)
    splitedge!(ws, a, v, w) || return false
    return check(a) && surfaceset(a, p) == expected && a.x[p] == (a.x[v] + a.x[w]) / 2
end

# the metric of the random tests: anisotropic, rotated and varying in space
function randmetric(rng, d)
    Q = qr(@SMatrix(randn(rng, d, d))).Q
    g = @SVector(randn(rng, d))
    function metric(x)
        h = 0.3 * exp(dot(g, x) / 4)
        M = SMatrix{d,d}(Q) * Diagonal(SVector(ntuple(i -> 1 / (i * h)^2, d))) * SMatrix{d,d}(Q)'
        return (M + M') / 2
    end
    return metric
end

# allocations of the kernels for the vertex p, the edge (v, w) and the split of (v, w); the ball of p is applied
function allocations(ws, a, p, v, w)
    xp = (a.x[v] + a.x[w]) / 2
    q = nextvertex(ws, a)
    Mp, _ = interpolatemetric(a, xp, v, w)
    n = (@allocated ball!(ws.ball, ws, a, p)) + (@allocated shell!(ws.cavity, ws, a, v, w))
    n += (@allocated cavity!(ws, a, v, w)) + @allocated SimplexAdapt.outer!(ws, a)
    n += @allocated interpolatemetric(a, xp, v, w)
    s = evaluate(ws, a, q, xp, Mp)
    n += @allocated evaluate(ws, a, q, xp, Mp)
    ball!(ws.cavity, ws, a, p)                               # the ball re-inserted from p: frees and reuses its slots
    anycavity!(ws, a)
    evaluate(ws, a, p, a.x[p], a.M[p])
    n += @allocated apply!(ws, a, p)
    n += @allocated smoothvertex!(ws, a, p)
    return n, s.valid
end

@testset "cavity kernel, d = $d" for d in 2:4
    @testset "ball and shell" begin
        a, ws = kuhnstate(2, d)
        rng = Xoshiro(d)
        for _ in 1:10                                        # free slots and new vertices in the state
            c = a.cells[rand(rng, filter(k -> !isghost(a.cells[k]), livecells(a)))]
            splitedge!(ws, a, c[1], c[2])
        end
        @test check(a)
        live = livecells(a)
        for v in livevertices(a)
            @test sort(ball!(ws.ball, ws, a, v)) == filter(k -> v in a.cells[k], live)
        end
        for (v, w) in alledges(a)
            @test sort(shell!(ws.cavity, ws, a, v, w)) == filter(k -> v in a.cells[k] && w in a.cells[k], live)
        end
        # ∂C of a ball or shell from the facets opposite its center vertices, completed by `outer!`, equals ∂C by marks
        function sameboundary(v, w)
            general = copy(anycavity!(ws, a))
            cavity!(ws, a, v, w)
            return SimplexAdapt.outer!(ws, a) == general
        end
        @test all(v -> (ball!(ws.cavity, ws, a, v); sameboundary(v, v)), livevertices(a))
        @test all(e -> (shell!(ws.cavity, ws, a, e...); sameboundary(e...)), alledges(a))
        v, w = first(alledges(a))
        u = first(u for u in livevertices(a) if u != v && !((min(u, v), max(u, v)) in alledges(a)))
        @test isempty(shell!(ws.cavity, ws, a, v, u))         # no edge
        @test_throws ArgumentError shell!(ws.ball, ws, a, v, w)
    end

    @testset "split of $kind edges" for kind in (:interior, :boundary, :interface, :ridge, :interfaceridge)
        a, ws = kuhnstate(2, d)
        boundary(j) = a.surfaces[j][1] == SimplexAdapt.BOUNDARY
        function haskind((v, w))
            s = intersect(surfaceset(a, v), surfaceset(a, w))
            kind == :interior && return isempty(s)
            kind == :boundary && return length(s) == 1 && boundary(s[1])
            kind == :interface && return length(s) == 1 && !boundary(s[1])
            kind == :ridge && return length(s) == 2 && all(boundary, s)
            return length(s) == 2 && any(boundary, s) && !all(boundary, s)
        end
        edges = filter(haskind, alledges(a))
        @test isempty(edges) == (d == 2 && kind in (:ridge, :interfaceridge))
        for (v, w) in edges[1:min(end, 3)]
            @test checksplit!(ws, a, v, w)
            haskind((v, w)) && @test !splitedge!(ws, a, v, w)    # the edge is gone
        end
    end

    @testset "geometric fidelity" begin
        a, ws = kuhnstate(4, d)
        # interior vertex: any visible move is accepted, a move out of its ball is not
        p = findfirst(v -> isempty(surfaceset(a, v)) && all(x -> 0.2 < x < 0.8, a.x[v]), eachindex(a.x))
        ball!(ws.cavity, ws, a, p)
        anycavity!(ws, a)
        @test evaluate(ws, a, p, a.x[p] .+ 0.01, a.M[p]).valid
        @test !evaluate(ws, a, p, a.x[p] .+ 0.3, a.M[p]).valid
        # vertex on one boundary face (x₁ = 0): moves within the face are accepted, moves off it are not
        p = findfirst(v -> length(surfaceset(a, v)) == 1 && a.x[v][1] == 0, eachindex(a.x))
        ball!(ws.cavity, ws, a, p)
        anycavity!(ws, a)
        t = setindex(zero(a.x[p]), 0.02, d)
        @test evaluate(ws, a, p, a.x[p] + t, a.M[p]).valid
        @test !evaluate(ws, a, p, a.x[p] + t + setindex(zero(t), 0.01, 1), a.M[p]).valid        # into the domain
        @test !evaluate(ws, a, p, a.x[p] + t - setindex(zero(t), 0.01, 1), a.M[p]).valid        # out of it
        # vertex on the interface x₁ = 1/2: within the plane only
        p = findfirst(v -> length(surfaceset(a, v)) == 1 && a.x[v][1] == 0.5, eachindex(a.x))
        ball!(ws.cavity, ws, a, p)
        anycavity!(ws, a)
        @test evaluate(ws, a, p, a.x[p] + t, a.M[p]).valid
        @test !evaluate(ws, a, p, a.x[p] + setindex(zero(t), 0.01, 1), a.M[p]).valid
        @test check(a)                                       # evaluations do not modify the mesh
    end

    @testset "Proposition 1 and application" begin
        a, ws = kuhnstate(2, d)
        k = findfirst(c -> !isghost(c) && !isfree(c), a.cells)
        p = a.cells[k][1]
        empty!(ws.cavity)
        push!(ws.cavity, k)
        anycavity!(ws, a)
        @test star!(ws, a, p, a.x[p])                        # the simplex itself, re-inserted from its own vertex
        @test isunique(ws, a, p)
        l = a.nbr[k][1]                                      # re-inserted from the vertex of a neighbor beyond the
        @test !isunique(ws, a, a.cells[l][findfirst(==(k), a.nbr[l])])  # shared facet: that neighbor exists
        @test_throws ErrorException apply!(ws, a, p)         # no valid evaluation
        @test evaluate(ws, a, p, a.x[p], a.M[p]).valid
        apply!(ws, a, p)
        @test check(a)
        @test_throws ErrorException apply!(ws, a, p)         # an evaluation is applied once
    end

    @testset "random splits and smoothing, seed $seed" for seed in 1:(d == 4 ? 3 : 6)
        rng = Xoshiro(seed)
        a, ws = kuhnstate(2, d, randmetric(rng, d))
        nsplit, nsmooth = 0, 0
        for _ in 1:(d == 4 ? 60 : 120)
            if rand(rng) < 0.5
                c = a.cells[rand(rng, filter(k -> !isghost(a.cells[k]), livecells(a)))]
                i, j = randperm(rng, d + 1)[1:2]
                @test splitedge!(ws, a, c[i], c[j])            # midpoint splits are always valid on planar surfaces
                nsplit += 1
            else
                smoothvertex!(ws, a, rand(rng, livevertices(a))) || continue
                nsmooth += 1
            end
            @test check(a)
        end
        @test nsmooth > 0
        @test ws.inconsistent[] == 0
    end

    @testset "allocations" begin
        a, ws = kuhnstate(d == 4 ? 2 : 4, d, x -> Diagonal(SVector(ntuple(i -> 10.0 + 5i, d))))
        splitedges!(ws, a, sqrt(2); qmin = 0)                # an irregular mesh
        p = findfirst(v -> a.vcell[v] > 0 && !a.frozen[v] && length(surfaceset(a, v)) == 1, eachindex(a.x))
        # a boundary or interface edge: the complete evaluation, including geometric fidelity
        (v, w) = first(e for e in alledges(a) if !isempty(intersect(surfaceset(a, e[1]), surfaceset(a, e[2]))))
        allocations(ws, a, p, v, w)
        @test allocations(ws, a, p, v, w) == (0, true)
        @test check(a)
        # a series of splits, with room for the new simplices and vertices (amortized growth is not counted)
        foreach(v -> sizehint!(v, 2length(v)),
            (a.cells, a.nbr, a.tag, a.x, a.M, a.bcell, a.geo, a.vcell, a.frozen, a.vtouch))
        edges = alledges(a)[1:3:30]
        splitedge!(ws, a, edges[1]...)
        @test sum(e -> @allocated(splitedge!(ws, a, e...)), edges[2:end]) == 0
        @test check(a)
    end
end

@testset "matching the facets of a star, d = $d" for d in 2:4
    a, ws = kuhnstate(1, d)
    empty!(ws.starnbr)
    append!(ws.starnbr, fill(zero(eltype(ws.starnbr)), 2))
    resize!(ws.facetkeys, 8)
    key(k) = ntuple(i -> Int32(k + i), d)
    match!(k, j, i) = SimplexAdapt.matchfacet!(ws, key(k), Int32(j), Int32(i), 7)
    new!() = SimplexAdapt.reset!(ws.facetmarks, 8)
    new!()
    # the new simplex 1 with a facet of ∂C, in either order, and two new simplices with each other
    @test match!(1, 1, 1) == 1 && match!(1, 0, 5) == -1 && ws.starnbr[1][1] == 5
    @test match!(2, 0, 7) == 1 && match!(2, 2, 2) == -1 && ws.starnbr[2][2] == 7
    @test match!(3, 1, 2) == 1 && match!(3, 2, 1) == -1 && ws.starnbr[1][2] == -2 && ws.starnbr[2][1] == -1
    # a third facet with these vertices, and two facets of ∂C
    @test match!(3, 2, 1) == 0
    new!()
    @test match!(1, 0, 1) == 1 && match!(1, 0, 2) == 0
    # many keys in a full table (collisions are probed)
    new!()
    @test all(k -> match!(k, 1, 1) == 1, 1:8)
    @test all(k -> match!(k, 2, 1) == -1, 1:8)
    k1 = key(1)
    @test (@allocated SimplexAdapt.matchfacet!(ws, k1, Int32(2), Int32(1), 7)) == 0
end
