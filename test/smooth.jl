# Tests of the smoothing step (anisotropic ODT in edge form), the evaluation of moves of interior vertices, and the
# lists and numbering for memory locality: the Hilbert renumbering, the linear-time swap candidates and the active
# lists of collapse passes.

using SimplexAdapt: odtstep, moveball!, uniformball, renumber!, hilbertindex, uniqueedges!, badedges!

# the ODT energy in edge form of the ball ws.cavity of p with p at x, every simplex with the metric M
function odtenergy(ws, a::Adaptation{d}, p, x, M) where {d}
    E = 0.0
    for k in ws.cavity
        c = a.cells[k]
        isghost(c) && continue
        xs = map(v -> v == p ? x : a.x[v], c)
        E += volume(xs) * sum(quadratic(M, xs[i] - xs[j]) for j in 2:d+1 for i in 1:j-1)
    end
    return E
end
quadratic(M, e) = dot(e, M * e)

# the bytes allocated by f() after a first call
allocatedby(f::F) where {F} = (f(); @allocated f())

# the gradient of f at x by central differences, restricted to the directions ts
fdgradient(f, x, ts, h) = [(f(x + h * t) - f(x - h * t)) / 2h for t in ts]

@testset "ODT step, d = $d" for d in 2:4
    # one metric: the step reaches the minimizer of the energy over the ball, on surfaces over the surface
    M = rotatedmetric(d, 0.4, 3, 6)(zero(SVector{d,Float64}))
    a, ws = perturbedstate(d, 2)
    foreach(v -> (a.M[v] = M; a.detM[v] = det(M)), eachindex(a.x))
    units = [SVector(ntuple(i -> Float64(i == j), d)) for j in 1:d]
    nridge = 0
    for p in eachindex(a.x)
        (a.vcell[p] == 0 || a.frozen[p]) && continue
        surfaces = surfaceset(a, p)
        ball!(ws.cavity, ws, a, p)
        Δ = odtstep(ws, a, p)
        E(x) = odtenergy(ws, a, p, x, M)
        # the directions within its faces, interface and ridges: those along which their coordinates are fixed
        axes = [s == SimplexAdapt.BOUNDARY ? (t + 1) ÷ 2 : 1 for (s, t) in a.surfaces[surfaces]]
        @test all(axis -> abs(Δ[axis]) <= 1e-12 * norm(Δ), axes)   # the step stays in them
        ts = filter(u -> all(axis -> u[axis] == 0, axes), units)
        nridge += length(surfaces) >= 2
        # E is quadratic in the position of p: central differences are exact up to round-off
        h = 0.01 / (d == 4 ? 2 : 4)
        @test maximum(abs, fdgradient(E, a.x[p] + Δ, ts, h)) <= 1e-8 * E(a.x[p]) / h
        @test E(a.x[p] + Δ) <= E(a.x[p]) * (1 + 1e-12)
    end
    @test d == 2 || nridge > 0
    # no allocation, for an interior vertex and one on a surface
    for nsurfaces in (0, 1)
        p = findfirst(v -> a.vcell[v] > 0 && !a.frozen[v] && length(surfaceset(a, v)) == nsurfaces, eachindex(a.x))
        ball!(ws.cavity, ws, a, p)
        @test allocatedby(() -> odtstep(ws, a, p)) == 0
    end
end

@testset "moves of interior vertices, d = $d" for d in 2:4
    # the test of moveball! decides as the complete evaluation, with the same qualities, for balls of one cell tag
    # without ghosts
    rng = Xoshiro(d)
    a, ws = perturbedstate(d, 3)
    nvalid, ninvalid = 0, 0
    for _ in 1:200
        p = rand(rng, livevertices(a))
        ball!(ws.cavity, ws, a, p)
        uniformball(a, ws.cavity) || continue
        x = a.x[p] + 0.2 / (d == 4 ? 2 : 4) * @SVector(randn(rng, d))
        Mp, _ = interpolatemetric(a, x, p, p)
        valid = moveball!(ws, a, p, x, Mp, 0.0)
        q = copy(ws.starquality)
        cavity!(ws, a, p)
        s = evaluate(ws, a, p, x, Mp; qmin = 0.0)
        @test valid == s.valid
        valid && @test q == ws.starquality
        nvalid += valid
        ninvalid += !valid
    end
    @test nvalid > 0 && ninvalid > 0
    let p = findfirst(v -> a.vcell[v] > 0 && uniformball(a, ball!(ws.cavity, ws, a, v)), eachindex(a.x))
        ball!(ws.cavity, ws, a, p)
        @test allocatedby(() -> moveball!(ws, a, p, a.x[p], a.M[p], 0.0)) == 0
    end
end

@testset "Hilbert renumbering, d = $d" for d in 2:4
    # the Hilbert curve visits neighboring cells of the grid one after the other
    b = 3
    pts = vec([ntuple(i -> UInt64(I[i]), d) for I in Iterators.product(ntuple(_ -> 0:2^b-1, d)...)])
    h = hilbertindex.(pts, b)
    @test sort(h) == 0:2^(b * d)-1
    p = pts[sortperm(h)]
    @test all(j -> sum(abs.(Int.(p[j+1]) .- Int.(p[j]))) == 1, 1:length(p)-1)
    # the corners of the box are the corners of the grid, also in single precision
    key = SimplexAdapt.hilbertkey([zero(SVector{d,Float32}), ones(SVector{d,Float32})])
    @test key(ones(SVector{d,Float32})) == hilbertindex(ntuple(_ -> UInt64(2)^(64 ÷ d) - 1, d), 64 ÷ d)
    # the renumbered state is valid, the same mesh, with the background renumbered alike
    a, _ = kuhnstate(2, d, rotatedmetric(d, 0.4, 3, 6))
    b = renumber!(deepcopy(a))
    @test check(b)
    @test sort(b.x) == sort(a.x) && b.x != a.x
    @test sort(sort.(extract(b).cells)) != sort(sort.(extract(a).cells))      # renumbered
    @test sort([sort(b.x[c]) for c in extract(b).cells]) == sort([sort(a.x[c]) for c in extract(a).cells])
    @test b.bx == b.x && b.bcells == b.cells[1:length(b.bcells)] && b.bcell == b.vcell
    @test all(v -> b.frozen[v] == a.frozen[findfirst(==(b.x[v]), a.x)], eachindex(b.x))
    @test all(v -> interpolatemetric(b, b.x[v], v, v)[1] ≈ b.M[v], eachindex(b.x))
end

@testset "swap candidates, d = $d" for d in 2:4
    # every edge once with its worst quality, by a counting sort for long lists and by sorting for short ones
    rng = Xoshiro(d)
    nv, nw = 200, 3
    for u in 1:nw, n in (5, 2000)
        entries = [(rand(rng, 1:4) / 4, Int32(u + nw * rand(rng, 0:(nv-u)÷nw)), Int32(rand(rng, 1:9)), Int32(k))
                   for k in 1:n]
        worst = Dict{Tuple{Int32,Int32},Float64}()
        foreach(e -> worst[(e[2], e[3])] = min(get(worst, (e[2], e[3]), Inf), e[1]), entries)
        edges = uniqueedges!(copy(entries), similar(entries, 0), u, nw, nv)
        @test sort([(e[2], e[3]) for e in edges]) == sort(collect(keys(worst)))
        @test all(e -> e[1] == worst[(e[2], e[3])] && (e[1], e[2], e[3], e[4]) in entries, edges)
    end
    # the lists of a pass, for one and several workers
    a, _ = poorstate(d)
    for nw in (1, 3)
        edges = sort!([(e[1], e[2], e[3]) for e in badedges!(SimplexAdapt.Workers(a, nw), a, 0.9)])
        reference = Dict{Tuple{Int32,Int32},Float64}()
        for (k, c) in enumerate(a.cells)
            (isfree(c) || isghost(c) || a.quality[k] > 0.9) && continue
            for j in 2:d+1, i in 1:j-1
                e = minmax(c[i], c[j])
                reference[e] = min(get(reference, e, Inf), a.quality[k])
            end
        end
        @test !isempty(edges) && edges == sort!([(q, v, w) for ((v, w), q) in reference])
    end
end

@testset "active lists of collapse passes, d = $d" for d in 2:4
    # coarsening of a refined mesh in random metrics, checked after every operation; without swap-outs, the last
    # iteration changes nothing, so no short edge may be left whose collapse (in either direction) is accepted: an
    # edge left out of the list of an iteration has end points untouched since it was evaluated on the same balls
    for seed in 1:(d == 4 ? 1 : 2), swapout in (false, true)
        metric = randmetric(Xoshiro(seed), d)
        a, ws = kuhnstate(d == 4 ? 2 : 3, d, x -> 4 * metric(x))
        splitedges!(ws, a, sqrt(2); qmin = 0)
        scalemetric!(a, 1 / 16)
        qlimit = min(extremes(a).qmin, 0.2)
        n, _ = collapseedges!(ws, a; qmin = 0.2, swapout, debug = true)
        @test n > 0 && ws.inconsistent[] == 0
        swapout && continue
        short = [(v, w) for (v, w) in alledges(a) if edgelength(a.M[v], a.M[w], a.x[w] - a.x[v]) < sqrt(2) / 2]
        @test !isempty(short)
        @test !any(short) do (v, w)
            any(((p, q),) -> (b = deepcopy(a); collapseedge!(Workspace(b), b, p, q; qmin = qlimit)), ((v, w), (w, v)))
        end
    end
end
