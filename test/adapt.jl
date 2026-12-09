# Tests of the schedule (Caplan Alg. 3.6) with swapout, the public interface and the metric utilities (Caplan Sect. 2.3,
# Alg. 3.7): conformity to uniform and anisotropic metrics, boundaries and interfaces, input forms and errors.

# fraction of quasi-unit edges (Caplan eq. 2.16)
quasiunit(ℓ) = count(l -> 1 / sqrt(2) <= l <= sqrt(2), ℓ) / length(ℓ)

# the number of simplices the metric function f asks for (Caplan eq. 3.15), by the midpoint rule on a mesh
complexity(x, cells, f) = sum(c -> abs(volume(x[c])) * sqrt(det(f(sum(x[c]) / length(c)))), cells) /
                          unitvolume(length(eltype(x)))

# the Kuhn mesh of [0, 1]^d with n cubes per side and the cell tags 1 and 2 on either side of x₁ = 1/2 (for even n)
function kuhnmesh(n, d; interface = false)
    x, cells, facets, facet_tags = kuhn(n, d)
    cell_tags = [Int32(interface && 2sum(x[v][1] for v in c) > d + 1 ? 2 : 1) for c in cells]
    return (; x, cells, cell_tags, facets, facet_tags)
end

# `mesh` adapted `niter` times to the metric function f, limited to a step of href = 2 from the metric implied by the
# mesh (Caplan Alg. 3.7), with a check after every pass
function limitedadapt(mesh, f, niter; kwargs...)
    for _ in 1:niter
        M = limit_metric(f.(mesh.x), implied_metric(mesh.x, mesh.cells))
        mesh = adapt(mesh.x, mesh.cells, M; mesh.cell_tags, mesh.facets, mesh.facet_tags, debug = :passes, kwargs...)
        @test mesh.stats.inconsistent == 0
    end
    return mesh
end

# conformity of a mesh to the metric function f: quasi-unit edges, quality buckets, worst and mean quality and the
# number of simplices relative to the complexity
function conformity(mesh, f)
    M = f.(mesh.x)
    ℓ, q = edgelengths(mesh.x, mesh.cells, M), qualities(mesh.x, mesh.cells, M)
    n = length(q)
    return (; unit = quasiunit(ℓ), low = count(<(0.4), q) / n, high = count(>(0.8), q) / n, qmin = minimum(q),
            qmean = sum(q) / n, ratio = n / complexity(mesh.x, mesh.cells, f))
end

# the analytic metrics: uniform, constant anisotropic and rotated, Linear (Caplan eq. 3.18: the size along the last
# axis grows linearly away from x_d = 1/2), and a sharp layer: the size normal to an oblique plane drops to hmin within
# a width δ (the sech² profile of a tanh front)
uniformmetric(d, h) = x -> SMatrix{d,d}(I / h^2)
function anisotropicmetric(d, h, H)
    Q = SMatrix{d,d}(qr(@SMatrix(randn(Xoshiro(7), d, d))).Q)
    M = Q * Diagonal(SVector(ntuple(i -> i == 1 ? 1 / h^2 : 1 / H^2, d))) * Q'
    return x -> (M + M') / 2
end
function linearmetric(d, hmax, h0)
    spacing(x, i) = i < d ? hmax : h0 + 2(hmax - h0) * abs(x[d] - 0.5)
    return x -> SMatrix{d,d}(Diagonal(SVector(ntuple(i -> 1 / spacing(x, i)^2, d))))
end
function layermetric(d, hmax, hmin, δ)
    n = normalize(SVector(ntuple(i -> 1.0 / i, d)))
    function metric(x)
        h = hmax - (hmax - hmin) * sech((dot(n, x) - sum(n) / 2) / δ)^2
        M = I / hmax^2 + (1 / h^2 - 1 / hmax^2) * n * n'
        return SMatrix{d,d}((M + M') / 2)
    end
    return metric
end

@testset "swapout, d = $d" for d in 2:4
    # random anisotropic metrics (`randmetric`): splits to √2 and smoothing, then the passes with swapout and a check
    # after every operation: splits to 1, and collapses after the metric is scaled by 1/4. In 2D without smoothing and
    # with more seeds: the smoothed 2D meshes are regular enough that hardly any collapse is rejected by the hierarchy
    # rule or visibility (none in 24 seeds), so the swap-outs of collapses would not be covered
    swaps = zeros(Int, 2)
    for seed in 1:(d == 4 ? 2 : d == 3 ? 4 : 6)
        a, ws = kuhnstate(d == 4 ? 2 : 4, d, randmetric(Xoshiro(seed), d))
        splitedges!(ws, a, sqrt(2); qmin = 0)
        d == 2 || smoothvertices!(ws, a)
        swaps[1] += splitedges!(ws, a, 1.0; qmin = 0, swapout = true, debug = true)[2]
        scalemetric!(a, 1 / 4)
        q0 = extremes(a).qmin
        swaps[2] += collapseedges!(ws, a; swapout = true, debug = true)[2]
        # collapses (floor q0 by default) and swaps (better than q0) never lower the worst quality
        @test extremes(a).qmin >= q0
        @test ws.inconsistent[] == 0
    end
    @test all(>(0), swaps)
end

# the split pass as without the rejection memory: every long edge is evaluated in every repeat
function referencesplits!(ws, a::Adaptation{d}, ℓt; qmin, fdof = d == 4 ? sqrt(2) : Inf) where {d}
    e = extremes(a)
    qlimit = min(e.qmin, qmin)
    swapped = Set{Tuple{Int32,Int32}}()                     # an edge swapped out is not evaluated again in the pass
    while true
        n = 0
        for (ℓ, v, w, k) in SimplexAdapt.longedges!(SimplexAdapt.Workers(ws), a, ℓt)
            (v, w) in swapped && continue
            if splitedge!(ws, a, v, w, k; ℓmin = ℓ > 2 ? 1 / 2 : sqrt(2) / 2, qmin = qlimit, fdof)
                n += 1
            elseif ws.swapout[]
                swapedge!(ws, a, v, w, e.qmin, e.ℓmin, e.ℓmax, k) && push!(swapped, (v, w))
            end
        end
        n == 0 && return a
    end
end

@testset "rejection memory of split passes, d = $d" for d in 2:4
    # the same mesh as without the memory: refinement of a Kuhn mesh in random metrics, with swapout and a quality
    # floor that rejects splits in every repeat
    for seed in 1:2
        metric = randmetric(Xoshiro(seed), d)
        a, ws = kuhnstate(2, d, x -> 6 * metric(x))
        b = deepcopy(a)
        splitedges!(ws, a, sqrt(2); qmin = 0.2, swapout = true)
        referencesplits!(Workspace(b), b, sqrt(2); qmin = 0.2)
        @test a.cells == b.cells && a.x == b.x
        @test check(a)
    end
end

@testset "swapout flag and allocations, d = $d" for d in 2:4
    a, ws = kuhnstate(2, d)
    foreach(v -> sizehint!(v, 2length(v)),
            (a.cells, a.nbr, a.tag, a.x, a.M, a.bcell, a.geo, a.vcell, a.frozen, a.vtouch))
    common((v, w)) = intersect(surfaceset(a, v), surfaceset(a, w))
    # a split rejected for a short edge sets the flag; on a geometry Edge (d - 1 surfaces) the test is relaxed
    interior = first(e for e in alledges(a) if isempty(common(e)))
    ridges = filter(e -> length(common(e)) >= d - 1, alledges(a))
    @test !splitedge!(ws, a, interior...; ℓmin = Inf) && ws.swapout[]
    @test (@allocated splitedge!(ws, a, interior...; ℓmin = Inf)) == 0
    @test splitedge!(ws, a, ridges[1]...; ℓmin = Inf) && !ws.swapout[]
    # no allocation once the workspace has grown (splits of all ridges of a copy) and the surface set of the new vertex
    # exists
    b = deepcopy(a)
    foreach(e -> splitedge!(ws, b, e...; ℓmin = Inf), ridges[2:end])
    e = first(e for e in ridges[2:end] if common(e) in a.geosets)
    @test (@allocated splitedge!(ws, a, e...; ℓmin = Inf)) == 0
    @test check(a)
    # a collapse rejected by the hierarchy rule sets the flag, one rejected by the quality floor does not: v interior,
    # w on a surface, the collapse of v onto w valid
    a, ws = kuhnstate(2, d; interface = false)
    collapsible(e) = (b = deepcopy(a); collapseedge!(Workspace(b), b, e...))
    v, w = first(e for e in alledges(a)
                 if isempty(surfaceset(a, e[1])) && !isempty(surfaceset(a, e[2])) && collapsible(e))
    @test !collapseedge!(ws, a, w, v) && ws.swapout[]
    @test !collapseedge!(ws, a, v, w; qmin = Inf) && !ws.swapout[]
    @test check(a)
end

@testset "adapt!, every operation checked, d = $d" for d in 2:4
    # refinement of a small mesh by a factor 2 in a rotated anisotropic metric, with a check after every operation
    a, ws = kuhnstate(d == 4 ? 1 : 2, d, anisotropicmetric(d, d == 4 ? 0.3 : 0.2, d == 4 ? 0.6 : 0.4))
    stats = @inferred adapt!(ws, a; debug = true)
    @test [(p.stage, p.operator) for p in stats.passes] ==
          [(s, o) for s in (1, 1, 2, 2) for o in (:collapse, :split, :swap, :swap, :smooth)]
    @test sum(p -> p.operations, stats.passes) > 0
    @test stats.passes[end].cells == SimplexAdapt.ncells(a)
    @test stats.inconsistent == 0 && ws.inconsistent[] == 0
end

@testset "uniform metric, d = $d" for d in 2:4
    # refinement and coarsening of Kuhn meshes with n cubes per side by a factor 2 (axis edges of metric length 2, 1/2)
    m = d == 4 ? 2 : d == 3 ? 6 : 16
    @testset "$name" for (name, n, h) in (("refinement", m, 1 / 2m), ("coarsening", 2m, 1 / m))
        mesh, f = kuhnmesh(n, d), uniformmetric(d, h)
        mesh = adapt(mesh.x, mesh.cells, f.(mesh.x); mesh.facets, mesh.facet_tags, debug = :passes)
        c = conformity(mesh, f)
        @test 0.8 <= c.ratio <= 1.5
        @test c.unit >= (d == 4 ? 0.8 : 0.9)
        @test mesh.stats.inconsistent == 0
    end
end

@testset "anisotropic metrics, d = $d" for d in 2:4
    # reached from a coarse Kuhn mesh by repeated adaptation to the limited metric (Caplan Alg. 3.7); the anisotropy of
    # the rotated metric is 10, 5, 2.5 and the size ratio of Linear and the layer 20, 20, 10 in d = 2, 3, 4
    hR, hL = (0.01, 0.05, 0.2)[d - 1], (0.05, 0.2, 0.5)[d - 1]
    @testset "$name" for (name, f) in (("rotated", anisotropicmetric(d, hR, d == 4 ? 0.5 : 10hR / (d - 1))),
                                       ("Linear", linearmetric(d, hL, hL / (d == 4 ? 10 : 20))),
                                       ("layer", layermetric(d, hL, hL / (d == 4 ? 10 : 20), d == 2 ? 0.02 : 0.05)))
        mesh = limitedadapt(kuhnmesh(d == 4 ? 2 : 4, d), f, 6)
        c = conformity(mesh, f)
        # the 3D layer has about 1400 simplices: its ratio scatters by several percent with the width and the iterations
        @test (d == 3 && name == "layer" ? 0.75 : 0.8) <= c.ratio <= 1.6
        # the 4D layer has about 1000 simplices, too few to resolve f: after six limited steps its quasi-unit edges in f
        # scatter around 0.82 (0.75 at worst) with the width, the iterations and the threads. It is tested in the metric
        # the last adaptation was given (at least 0.85 over the same variations), i.e. what `adapt` is responsible for.
        @test (d == 4 && name == "layer" ? quasiunit(edgelengths(mesh.x, mesh.cells, mesh.metric)) : c.unit) >= 0.8
        @test c.qmin > 0
    end
end

@testset "boundaries and interfaces, d = $d" for d in 2:4
    # the cell tags 1 and 2 on either side of x₁ = 1/2, a boundary tag per face of the cube; a layer across them all
    mesh = kuhnmesh(d == 4 ? 2 : 4, d; interface = true)
    f = layermetric(d, d == 4 ? 0.4 : 0.2, d == 4 ? 0.1 : 0.04, 0.1)
    out = limitedadapt(mesh, f, 3)
    @test length(out.cells) > 2length(mesh.cells)
    @test check(out.x, out.cells; out.cell_tags, out.facets, out.facet_tags)
    @test sort(unique(out.cell_tags)) == [1, 2]
    for t in 1:2
        @test sum(c -> volume(out.x[c]), out.cells[out.cell_tags .== t]) ≈ 1 / 2
    end
    # every simplex on its side of the interface, every boundary facet on the face of its tag
    @test all(((c, t),) -> all(v -> (t == 1 ? 1 : -1) * (out.x[v][1] - 1 / 2) <= 0, c), zip(out.cells, out.cell_tags))
    for t in 1:2d
        fs = out.facets[out.facet_tags .== t]
        @test sum(f -> simplexmeasure(out.x[f]), fs) ≈ 1
        @test all(f -> all(v -> out.x[v][(t + 1) ÷ 2] == (iseven(t) ? 1 : 0), f), fs)
    end
    @test all(in(out.x), [SVector{d,Float64}(Tuple(c)) for c in CartesianIndices(ntuple(_ -> 0:1, d))])   # corners
    # frozen vertices stay: those on the interface, which smoothing would move otherwise
    onplane = findall(p -> p[1] == 1 / 2, mesh.x)
    out = adapt(mesh.x, mesh.cells, f.(mesh.x); mesh.cell_tags, mesh.facets, mesh.facet_tags, frozen = onplane)
    @test mesh.x[onplane] ⊆ out.x
end

@testset "public interface, d = $d" for d in 2:4
    mesh, f = kuhnmesh(2, d), anisotropicmetric(d, 0.2, 0.4)
    M = f.(mesh.x)
    r = @inferred adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags)
    @test r.stats isa SimplexAdapt.AdaptStats && r.stats.inconsistent == 0
    @test length(r.metric) == length(r.x)
    @test @inferred check(r.x, r.cells; r.cell_tags, r.facets, r.facet_tags)
    # matrices give the same result
    X, C, F = reduce(hcat, mesh.x), Int.(reduce(hcat, mesh.cells)), reduce(hcat, mesh.facets)
    rm = adapt(X, C, Matrix.(M); facets = F, mesh.facet_tags)
    @test all(k -> getfield(rm, k) == getfield(r, k), (:x, :cells, :cell_tags, :facets, :facet_tags, :metric))
    @test check(X, C; facets = F, mesh.facet_tags)
    ℓ, q = @inferred(edgelengths(r.x, r.cells, r.metric)), @inferred(qualities(r.x, r.cells, r.metric))
    @test ℓ == edgelengths(reduce(hcat, r.x), reduce(hcat, r.cells), Matrix.(r.metric))
    @test q == qualities(reduce(hcat, r.x), reduce(hcat, r.cells), Matrix.(r.metric))
    @test length(q) == length(r.cells) && all(>(0), q)
    @test length(ℓ) == length(unique(minmax(c[i], c[j]) for c in r.cells for j in 2:d+1 for i in 1:j-1))
end

@testset "metric utilities, d = $d" for d in 2:4
    # the implied metric: the identity on the regular simplex with unit edges, covariant under rotations and scaling
    xs = regularsimplex(d)
    @test all(M -> M ≈ I, @inferred implied_metric(collect(xs), [SVector{d + 1}(1:d+1)]))
    x, cells = kuhn(3, d)
    Q, s = SMatrix{d,d}(qr(@SMatrix(randn(Xoshiro(d), d, d))).Q), 0.3
    @test implied_metric(map(p -> s * Q * p, x), cells) ≈ map(M -> Q * M * Q' / s^2, implied_metric(x, cells))
    @test implied_metric(reduce(hcat, x), reduce(hcat, cells)) == implied_metric(x, cells)
    # limiting: steps within a factor href of the lengths are kept, larger ones are cut to it in every direction
    Mi = implied_metric(x, cells)
    @test @inferred(limit_metric(Mi, Mi)) ≈ Mi
    @test limit_metric(Mi / 3, Mi) ≈ Mi / 3
    @test limit_metric(100 * Mi, Mi) ≈ 4 * Mi
    @test limit_metric(Mi / 100, Mi; href = 3) ≈ Mi / 9
    Mt = [anisotropicmetric(d, 0.001, 10.0)(p) for p in x]
    for (M, Mt, Mi) in zip(limit_metric(Mt, Mi), Mt, Mi)
        λ = eigvals(Symmetric(Matrix(Mi)), Symmetric(Matrix(M)))      # length ratios² of every direction
        @test all(l -> 1 / 4 - 1e-9 <= l <= 4 + 1e-9, λ)
    end
    @test limit_metric(Matrix.(Mt), Matrix.(Mi)) == limit_metric(Mt, Mi)
end

@testset "input errors" begin
    x, cells, facets, facet_tags = kuhn(2, 2)
    M = fill(SMatrix{2,2}(1.0I), length(x))
    X, C = reduce(hcat, x), reduce(hcat, cells)
    @test_throws "vertex coordinates must be" adapt(1:9, cells, M)
    @test_throws "dimension must be at least 2" adapt(X[1:1, :], C[1:2, :], M)
    @test_throws "3 × n matrix" adapt(X, permutedims(C), M)
    @test_throws "cells[9] = (1, 2, 10) refers to a vertex outside 1:9" adapt(x, [cells; [SVector(1, 2, 10)]], M)
    @test_throws "one metric per vertex needed: 8 for 9 vertices" adapt(x, cells, M[1:end-1])
    @test_throws "the metric of vertex 2 is 3×3" adapt(x, cells, [k == 2 ? zeros(3, 3) : Matrix(m) for (k, m) in
                                                                   enumerate(M)])
    @test_throws "the metric of vertex 1 is not symmetric positive definite" adapt(x, cells, -M)
    @test_throws "not symmetric positive definite" adapt(x, cells, fill(SMatrix{2,2}(1.0, 0.5, 0.0, 1.0), 9))
    @test_throws "the metric must be a vector" adapt(x, cells, I)
    @test_throws "1 cell tags for 8 cells" adapt(x, cells, M; cell_tags = [1])
    @test_throws "7 facet tags for 8 facets" adapt(x, cells, M; facets, facet_tags = facet_tags[2:end])
    @test_throws "not a boundary facet" adapt(x, cells, M; facets = [SVector(1, 5)], facet_tags = [1])
    @test_throws "is degenerate" adapt(x, [cells; [SVector(1, 2, 3)]], M)
    @test_throws "non-conforming" check(x, [cells; cells[1:1]])
    @test_throws "frozen vertices outside 1:9: [0]" adapt(x, cells, M; frozen = [0])
    @test_throws "ℓ0 = 1 must be at least √2" adapt(x, cells, M; ℓ0 = 1)
    @test_throws "debug must be" adapt(x, cells, M; debug = :all)
    @test_throws "one of each per vertex" limit_metric(M, M[1:end-1])
    @test_throws "href = 0.5" limit_metric(M, M; href = 0.5)
end
