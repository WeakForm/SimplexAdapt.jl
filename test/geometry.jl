# Tests of curved boundaries through a user projection (`adapt(...; project, curved)`, src/geometry.jl): without them
# the hooks compile to nothing; with them, splits and smoothing put vertices onto the surfaces, collapses and swaps that
# would change curved facets are rejected, folds are rejected, and adaptation converges to the curved domain.

using SimplexAdapt: NoGeometry, splitpoint, surfacemove, fits, edgerank, checkgeometry, withgeometry, outward, PROJTOL

# the curved domains of the tests (test/meshes.jl), by dimension
function curveddomains(d)
    d == 2 && return (("disk", ballmesh(4, 2)),)
    d == 3 && return (("ball", ballmesh(2, 3)), ("cylinder", cylindermesh(2)), ("rotating square", rotatingmesh(3, 3)))
    return (("rotating cube", rotatingmesh(2, 4)),)
end

# the state of the domain m with the uniform metric of size h, and a workspace
function curvedstate(m, h)
    d = length(m.x[1])
    a = Adaptation(m.x, m.cells, fill(SMatrix{d,d}(I / h^2), length(m.x)); m.facets, m.facet_tags, m.project, m.curved)
    return a, Workspace(a)
end

# the distance of x from the curved surface j of the state a with the domain m
surfacedistance(m, a, j, x) = norm(m.project(a.surfaces[j][2], x) - x)

# the curved surfaces among the surfaces s of the state a with the domain m
curvedof(m, a, s) = [j for j in s if a.surfaces[j][1] == SimplexAdapt.BOUNDARY && a.surfaces[j][2] in m.curved]

# the curved surfaces that contain the edge (v, w)
function curvededge(m, a, ws, v, w)
    isempty(shell!(ws.cavity, ws, a, v, w)) && return Int32[]
    return curvedof(m, a, edgesurfaces!(ws, a, v, w))
end

# the largest distance of the boundary facets of the curved tags of a mesh from their surfaces, sampled at the
# barycentric points with weights in multiples of 1/4 (about the one-sided Hausdorff distance)
function hausdorff(mesh, m)
    d = length(mesh.x[1])
    weights = [w for w in Iterators.product(ntuple(_ -> 0:4, d)...) if sum(w) == 4]
    δ = 0.0
    for (f, t) in zip(mesh.facets, mesh.facet_tags)
        t in m.curved || continue
        for w in weights
            y = sum(i -> w[i] / 4 * mesh.x[f[i]], 1:d)
            δ = max(δ, norm(m.project(Int32(t), y) - y))
        end
    end
    return δ
end

# the domain m adapted n times to the limited uniform metric of size h, with or without its projection
function curvedadapt(m, h, n; curved = true, kwargs...)
    d = length(m.x[1])
    f(x) = SMatrix{d,d}(I / h^2)
    mesh = (; m.x, m.cells, m.facets, m.facet_tags)
    for _ in 1:n
        M = limit_metric(f.(mesh.x), implied_metric(mesh.x, mesh.cells))
        mesh = curved ? adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags, m.project, m.curved, kwargs...) :
               adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags, kwargs...)
        @test mesh.stats.inconsistent == 0
    end
    return mesh
end

meshvolume(mesh) = sum(c -> volume(mesh.x[c]), mesh.cells)

@testset "no geometry: the hooks compile to nothing, d = $d" for d in 2:4
    a, ws = kuhnstate(2, d)
    A, W, X = typeof(a), typeof(ws), SVector{d,Float64}
    @test Base.issingletontype(NoGeometry) && sizeof(NoGeometry) == 0 && a.geometry === NoGeometry()
    # the geometry is the last field and takes no space: the other fields keep their offsets
    names = fieldnames(A)[1:end-1]
    R = NamedTuple{names,Tuple{fieldtypes(A)[1:end-1]...}}
    @test fieldnames(A)[end] == :geometry
    @test all(i -> fieldoffset(A, i) == fieldoffset(R, i), eachindex(names)) && sizeof(A) == sizeof(R)
    # every hook returns its argument, `nothing`, or the field its caller would load anyway (`tools/irdiff.jl`
    # compares the whole default path with the code before curved boundaries)
    code(f, types) = filter(!isnothing, only(code_typed(f, types))[1].code)
    @test code(splitpoint, (NoGeometry, W, A, Int32, Int32, X)) == [Core.ReturnNode(Core.Argument(7))]
    @test code(surfacemove, (NoGeometry, A, Int32, X, X)) == [Core.ReturnNode(Core.Argument(5))]
    @test code(checkgeometry, (NoGeometry, A, Dict{Int32,Float64}, Vector{Float64})) == [Core.ReturnNode(nothing)]
    @test code(withgeometry, (A, Nothing, Tuple{})) == [Core.ReturnNode(Core.Argument(2))]
    load, ret = code(fits, (NoGeometry, W, A, Int32, X))
    @test load.head === :call && load.args[2:3] == [Core.Argument(3), QuoteNode(:tagvolume)]
    @test ret == Core.ReturnNode(Core.SSAValue(1))
    # edgerank is length: the code of `length(s)`, with the argument s fourth instead of second
    rank, len = code(edgerank, (NoGeometry, A, Vector{Int32})), code(length, (Vector{Int32},))
    @test string(rank) == replace(string(len), "_2" => "_4")
end

@testset "outward normals, d = $d" for d in 2:4
    # the outward normal of every boundary facet times its measure / d
    a, _ = kuhnstate(1, d; interface = false)
    for c in a.cells
        isghost(c) || continue
        f = StaticArrays.deleteat(c, findfirst(iszero, c))
        n = outward(a, c, 0, zero(SVector{d,Float64}))
        @test norm(n) ≈ simplexmeasure(a.x[f]) / d
        @test all(v -> abs(dot(n, a.x[v] - a.x[f[1]])) < 1e-12, f)                    # normal to the facet
        @test dot(n, sum(a.x[f]) / d .- 0.5) > 0                                      # outward from the center
    end
end

@testset "operators on curved surfaces, d = $d" for d in 2:4
    @testset "$name" for (name, m) in curveddomains(d)
        a, ws = curvedstate(m, 0.2)
        @test check(a)
        # splits of edges on curved surfaces, ridges included: the new vertex on all of them (check: invariant 6b)
        nridge, nmoved = 0, 0
        for (v, w) in alledges(a)
            s = curvededge(m, a, ws, v, w)
            isempty(s) && continue
            p, midpoint = nextvertex(ws, a), (a.x[v] + a.x[w]) / 2
            splitedge!(ws, a, v, w) || continue
            @test check(a)
            @test curvedof(m, a, surfaceset(a, p)) == s && all(j -> surfacedistance(m, a, j, a.x[p]) <= PROJTOL, s)
            nmoved += a.x[p] != midpoint
            nridge += length(surfaceset(a, p)) >= 2
        end
        @test nmoved > 0
        @test (nridge > 0) == !(name in ("disk", "ball"))
        # smoothing moves vertices along the curved surfaces, checked after every move
        before = copy(a.x)
        @test smoothvertices!(ws, a; debug = true) > 0
        @test any(v -> a.vcell[v] > 0 && !isempty(curvedof(m, a, surfaceset(a, v))) && a.x[v] != before[v],
                  eachindex(before))
        # collapses along curved surfaces and swaps of edges on them are rejected: they would change curved facets
        ncollapse, nswap, nedges = 0, 0, 0
        for (v, w) in alledges(a)
            isempty(curvededge(m, a, ws, v, w)) && continue
            nedges += 1
            ncollapse += collapseedge!(ws, a, v, w) + collapseedge!(ws, a, w, v)
            nswap += swapedge!(ws, a, v, w, 0.0, 0.0, Inf)
        end
        @test nedges > 0 && ncollapse == 0 && nswap == 0
        @test check(a) && ws.inconsistent[] == 0
    end
end

@testset "collapses and swaps on a plane declared curved, d = $d" for d in 2:4
    # the cube with every face declared curved, with exact projections: the collapses and swaps the planar state
    # accepts on its boundary are rejected
    x, cells, facets, facet_tags = kuhn(2, d)
    project(t, y) = setindex(y, iseven(t) ? 1.0 : 0.0, (t + 1) ÷ 2)
    M = fill(SMatrix{d,d}(I / 0.3^2), length(x))
    planar = Adaptation(x, cells, M; facets, facet_tags)
    curved = Adaptation(x, cells, M; facets, facet_tags, project, curved = 1:2d)
    onface(a, (v, w)) = length(intersect(surfaceset(a, v), surfaceset(a, w))) == 1
    edges = filter(e -> onface(planar, e), alledges(planar))
    collapsible = filter(e -> (b = deepcopy(planar); collapseedge!(Workspace(b), b, e...)), edges)
    @test !isempty(collapsible)
    @test !any(e -> (b = deepcopy(curved); collapseedge!(Workspace(b), b, e...)), collapsible)
    if d > 2                                                        # in 2D, boundary edges are never swapped
        swappable = filter(e -> (b = deepcopy(planar); swapedge!(Workspace(b), b, e..., 0.0, 0.0, Inf)), edges)
        @test !isempty(swappable)
        @test !any(e -> (b = deepcopy(curved); swapedge!(Workspace(b), b, e..., 0.0, 0.0, Inf)), swappable)
    end
    # adaptation: the same domain and boundary, close to the planar result. Without boundary collapses and swaps the
    # mesh is somewhat finer and less conforming near the faces (one adaptation from 2^d d! simplices: 3D 0.95 and 0.87
    # quasi-unit edges, 4D 0.92 and 0.82, with up to 20 % more simplices)
    f = anisotropicmetric(d, d == 4 ? 0.3 : 0.15, d == 4 ? 0.6 : 0.3)
    p, c = (adapt(x, cells, f.(x); facets, facet_tags, debug = :passes, kw...)
            for kw in ((;), (; project, curved = 1:2d)))
    @test meshvolume(c) ≈ 1
    @test all(((f, t),) -> all(v -> c.x[v][(t + 1) ÷ 2] == (iseven(t) ? 1 : 0), f), zip(c.facets, c.facet_tags))
    @test 0.9 < length(c.cells) / length(p.cells) < 1.35
    @test conformity(c, f).unit > conformity(p, f).unit - 0.15
end

@testset "folds and sagging facets are rejected" begin
    # the bottom of the unit square declared curved, which waives conservation there: a new vertex out of the square
    # in the split of a bottom edge is visible, but tilts the new facets by 67° (rejected) or 22° (accepted)
    x, cells, facets, facet_tags = kuhn(4, 2)
    project(t, y) = SVector(y[1], 0.0)
    M = fill(SMatrix{2,2}(1.0I), length(x))
    v, w = findfirst(==(SVector(0.25, 0.0)), x), findfirst(==(SVector(0.5, 0.0)), x)
    for (a, folded, tilted) in ((Adaptation(x, cells, M; facets, facet_tags, project, curved = (3,)), false, true),
                                (Adaptation(x, cells, M; facets, facet_tags), false, false))  # planar: not conserved
        ws = Workspace(a)
        shell!(ws.cavity, ws, a, v, w)
        cavity!(ws, a, v, w)
        p = nextvertex(ws, a)
        @test star!(ws, a, p, SVector(0.375, -0.3))                             # visible
        @test evaluate(ws, a, p, SVector(0.375, -0.3), M[v]).valid == folded
        @test evaluate(ws, a, p, SVector(0.375, -0.05), M[v]).valid == tilted
    end
    # smoothing: a move of a bottom vertex along the bottom is accepted, out of it (by 11°, no fold) it is rejected,
    # since the facets then sag from the surface
    a = Adaptation(x, cells, M; facets, facet_tags, project, curved = (3,))
    ws = Workspace(a)
    ball!(ws.cavity, ws, a, w)
    cavity!(ws, a, w)
    @test evaluate(ws, a, w, SVector(0.55, 0.0), M[w]).valid
    @test !evaluate(ws, a, w, SVector(0.5, -0.05), M[w]).valid
end

@testset "adaptation to curved domains, d = $d" for d in 2:4
    @testset "$name" for (name, m) in curveddomains(d)
        # one adaptation checked after every operation
        out = curvedadapt(m, d == 4 ? 0.5 : 0.3, 1; debug = true)
        @test check(out.x, out.cells; out.facets, out.facet_tags)
        # refinement: the volume converges to that of the curved domain like h², and the boundary approaches the
        # surface; without the projection both stay at the error of the input polygon
        hs = d == 2 ? (0.2, 0.1, 0.05) : d == 4 ? (0.5, 0.35) : name == "rotating square" ? (0.2, 0.1) : (0.4, 0.2)
        # (the helicoids of the rotating domains are saddles: there, volume errors of either sign cancel)
        meshes = [curvedadapt(m, h, d == 4 ? 2 : 4; debug = :passes) for h in hs]
        errors = [abs(meshvolume(mesh) - m.volume) for mesh in meshes]
        distances = [hausdorff(mesh, m) for mesh in meshes]
        ratio = hs[1] / hs[end]
        @test issorted(distances; rev = true) && distances[1] / distances[end] > ratio^2 / 2
        if name in ("disk", "ball", "cylinder")
            @test issorted(errors; rev = true) && errors[1] / errors[end] > ratio^2 / 2
        end
        polygon = curvedadapt(m, hs[end], d == 4 ? 2 : 4; curved = false)
        @test abs(meshvolume(polygon) - m.volume) > 2errors[end]
        @test hausdorff(polygon, m) > (d == 4 ? 1.25 : 2) * distances[end]
        @test conformity(meshes[end], x -> SMatrix{d,d}(I / hs[end]^2)).unit > (d == 4 ? 0.75 : 0.85)
    end
end

@testset "no overlap, d = $d" for d in 2:3
    # every point of a sample lies in at most one simplex of the adapted mesh (a fold of the boundary would make
    # simplices overlap near it), and every point of the curved domain well inside lies in one
    m = ballmesh(d == 2 ? 4 : 2, d)
    mesh = curvedadapt(m, d == 2 ? 0.1 : 0.3, 3)
    rng = Xoshiro(d)
    bary(c, y) = (J = hcat((mesh.x[c[i]] - mesh.x[c[1]] for i in 2:d+1)...); λ = J \ (y - mesh.x[c[1]]);
                  [1 - sum(λ); λ])
    counts = map(1:500) do _
        y = SVector{d}(2rand(rng, d) .- 1) * 1.05
        (norm(y), count(c -> minimum(bary(c, y)) > 1e-12, mesh.cells))
    end
    @test all(((r, n),) -> n <= 1, counts)
    @test all(((r, n),) -> r > 0.9 || n == 1, counts)
end

# the allocations of the splits of edges of a, after a run on a copy that compiles them
function splitallocations(ws, a, edges)
    b = deepcopy(a)
    foreach(e -> splitedge!(ws, b, e...), edges)
    return sum(e -> @allocated(splitedge!(ws, a, e...)), edges)
end

@testset "curved boundaries: workers, allocations and inference, d = $d" for d in 2:4
    m = last(curveddomains(d))[2]
    M = fill(SMatrix{d,d}(I / 0.3^2), length(m.x))
    # deterministic for a fixed number of workers
    run() = adapt(m.x, m.cells, M; m.facets, m.facet_tags, m.project, m.curved, threads = 3, debug = :passes)
    out = run()
    @test out.x == run().x && out.stats.inconsistent == 0
    r = @inferred adapt(m.x, m.cells, M; m.facets, m.facet_tags, m.project, m.curved)
    @test r.stats.inconsistent == 0
    # the kernels allocate nothing with an analytic projection: splits on a curved surface, smoothing there
    a, ws = curvedstate(m, 0.3)
    foreach(v -> sizehint!(v, 2length(v)),
            (a.cells, a.nbr, a.tag, a.x, a.M, a.detM, a.bcell, a.geo, a.vcell, a.frozen, a.vtouch, a.quality, a.stamp))
    edges = filter(e -> !isempty(curvededge(m, a, ws, e...)), alledges(a))[1:2:end]
    @test splitallocations(ws, a, edges[1:min(end, 8)]) == 0
    p = findfirst(v -> a.vcell[v] > 0 && !a.frozen[v] && !isempty(curvedof(m, a, surfaceset(a, v))), eachindex(a.x))
    smoothvertex!(ws, a, p)
    @test @allocated(smoothvertex!(ws, a, p)) == 0
    @test check(a)
end

@testset "curved boundaries: input errors" begin
    m = ballmesh(2, 2)
    M = fill(SMatrix{2,2}(1.0I), length(m.x))
    run(; kwargs...) = adapt(m.x, m.cells, M; m.facets, m.facet_tags, kwargs...)
    @test_throws "curved boundaries need a projection" run(; curved = (1,))
    @test_throws "a projection needs the tags of the curved boundaries" run(; m.project)
    @test_throws "the curved tag 2 is no boundary tag" run(; m.project, curved = (1, 2))
    @test_throws "must return an SVector{2,Float64}" run(; project = (t, y) -> Vector(y), curved = (1,))
    @test_throws "must return an SVector{2,Float64}" run(; project = (t, y) -> y[1], curved = (1,))
    # a vertex off the surface: named, with its distance
    x = copy(m.x)
    v = findfirst(y -> norm(y) ≈ 1, x)
    x[v] *= 1 - 1e-6
    @test_throws "vertex $v at" adapt(x, m.cells, M; m.facets, m.facet_tags, m.project, m.curved)
    @test_throws "from the curved boundary 1" adapt(x, m.cells, M; m.facets, m.facet_tags, m.project, m.curved)
    # a planar tag that meets a curved one must be planar
    c = cylindermesh(2)
    x = copy(c.x)
    v = findfirst(y -> y[3] == 0 && norm(y[SVector(1, 2)]) < 0.5, x)
    x[v] = setindex(x[v], -0.01, 3)
    @test_throws "meets a curved boundary and is not planar" adapt(x, c.cells, fill(SMatrix{3,3}(1.0I), length(x));
                                                                   c.facets, c.facet_tags, c.project, c.curved)
end
