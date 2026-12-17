using SimplexAdapt, StaticArrays, LinearAlgebra, Random, Test
using SimplexAdapt: Adaptation, check, extract, symeigen, spdlog, spdexp, edgelength, volume, quality, elementmetric
using SimplexAdapt: Workspace, ball!, shell!, cavity!, star!, isunique, evaluate, apply!, nextvertex, isfree, isghost,
                    locate, interpolatemetric, splitedge!, splitedges!, smoothvertex!, smoothvertices!, connect!,
                    conserves, edgesurfaces!, collapseedge!, collapseedges!
using SimplexAdapt: relocate!, extremes, cellquality, worstquality, swapedge!, swapedges!, adapt!, simplexmeasure,
                    unitvolume

include("meshes.jl")

# ∂C of any cavity `ws.cavity`, by marks, with the outer simplices (as `cavity!` and `outer!`, which the package
# needs only for balls and shells)
function anycavity!(ws::Workspace{d,N}, a) where {d,N}
    ws.applicable[] = 0
    SimplexAdapt.reset!(ws.incavity, length(a.cells))
    foreach(k -> SimplexAdapt.mark!(ws.incavity, k), ws.cavity)
    empty!(ws.boundary)
    uniform = true
    for k in ws.cavity
        c, n = a.cells[k], a.nbr[k]
        uniform &= !isghost(c) && a.tag[k] == a.tag[ws.cavity[1]]
        for i in 1:N
            SimplexAdapt.ismarked(ws.incavity, n[i]) && continue
            push!(ws.boundary, (; k, i = Int32(i), o = n[i], m = Int32(findfirst(==(k), a.nbr[n[i]]))))
        end
    end
    ws.uniform[] = uniform
    ws.outer[] = true
    return ws.boundary
end

randspd(rng, d) = (A = @SMatrix(randn(rng, d, d)); SMatrix{d,d}(A * A' + 0.1I))

# vertices of the regular simplex with unit edges in ℝ^d (columns of the centered standard simplex in ℝ^(d+1),
# expressed in an orthonormal basis of the hyperplane)
function regularsimplex(d)
    E = Matrix{Float64}(I, d + 1, d + 1) ./ sqrt(2)
    B = nullspace(ones(1, d + 1))
    xs = [SVector{d}(B' * E[:, i]) for i in 1:d+1]
    return SVector{d + 1}(volume(SVector{d + 1}(xs)) > 0 ? xs : [xs[2], xs[1], xs[3:end]...])
end

@testset "SimplexAdapt" begin
    @testset "metric primitives, d = $d" for d in 2:4
        rng = Xoshiro(d)
        for _ in 1:20
            A = randspd(rng, d)
            λ, Q = symeigen(A)
            @test Q * Diagonal(λ) * Q' ≈ A
            @test Q' * Q ≈ I
            @test spdexp(spdlog(A)) ≈ A
        end
        A = randspd(rng, d)
        @test (@allocated symeigen(A)) == 0
        # edge length: constant metric gives the plain metric length, and it is symmetric
        Mp, Mq, e = randspd(rng, d), randspd(rng, d), @SVector(randn(rng, d))
        @test edgelength(Mp, Mp, e) ≈ sqrt(e' * Mp * e)
        @test edgelength(Mp, Mq, e) == edgelength(Mq, Mp, -e)          # bitwise symmetric
        # the logarithmic mean of ℓ and ℓ(1 + 5e-7), and of ℓ and 2ℓ
        @test edgelength(Mp, Mp * (1 + 1e-6), e) ≈ sqrt(e' * Mp * e) * (1 + 0.25e-6) rtol = 1e-9
        @test edgelength(Mp, 4Mp, e) ≈ sqrt(e' * Mp * e) / log(2)
        @test all(v -> SimplexAdapt.rootpower(v, Val(d)) ≈ v^(2 / d), exp.(5 .* randn(rng, 100)))
        # the bounds of the logarithmic mean decide a threshold test as the edge length would, also at the threshold
        @test all(1:5000) do _
            Mp = randspd(rng, d) * exp(2randn(rng))
            Mq = randspd(rng, d) * exp(2randn(rng))
            e = @SVector(randn(rng, d))
            l, L = SimplexAdapt.endlengths(Mp, Mq, e)
            ℓ, t = edgelength(Mp, Mq, e), exp(2randn(rng))
            all(s -> ((ℓ > s) <= SimplexAdapt.maybelonger(l, L, s)) && ((ℓ < s) <= SimplexAdapt.maybeshorter(l, L, s)),
                (t, ℓ, ℓ * (1 + eps()), ℓ * (1 - eps()), l, L, (l + L) / 2, sqrt(l * L)))
        end
        # quality: 1 for the unit regular simplex, invariant under affine maps with the matching metric
        xs = regularsimplex(d)
        @test quality(xs, SMatrix{d,d}(1.0I)) ≈ 1
        @test quality(xs, SMatrix{d,d}(1.0I)) == quality(xs, SMatrix{d,d}(1.0I))
        F = @SMatrix(randn(rng, d, d)) + 3I
        ys = map(x -> F * x, xs)
        @test abs(quality(ys, inv(F * F'))) ≈ 1
        @test quality(SVector{d + 1}([xs[2], xs[1], xs[3:end]...]), SMatrix{d,d}(1.0I)) ≈ -1
        Ms = SVector{3}(SMatrix{d,d}(1.0I), SMatrix{d,d}(4.0I), SMatrix{d,d}(2.0I))
        @test elementmetric(Ms) == (Ms[2], 4.0^d)
        @test (@allocated quality(xs, A)) == 0
    end

    @testset "adaptation state, d = $d" for d in 2:4
        n = 3
        x, cells, facets, facet_tags = kuhn(n, d)
        I_d = SMatrix{d,d}(1.0I)
        metric = fill(I_d, length(x))
        a = Adaptation(x, shuffle(Xoshiro(1), cells), metric; facets, facet_tags)   # input orientation is irrelevant
        @test check(a)
        nb = 2d * n^(d - 1) * factorial(d - 1)               # boundary facets of the Kuhn mesh
        @test count(SimplexAdapt.isghost, a.cells) == nb
        @test length(a.surfaces) == 2d
        @test sum(a.frozen) == 2^d                           # the cube corners
        @test a.cellmeasure[0] ≈ 1
        @test all(≈(1), a.surfmeasure)

        # extraction returns the input mesh (up to orientation and order)
        m = extract(a)
        @test m.x == x
        @test sort(sort.(m.cells)) == sort(sort.(cells))
        @test sort(sort.(m.facets)) == sort(sort.(facets))
        @test sort(collect(zip(sort.(m.facets), m.facet_tags))) == sort(collect(zip(sort.(facets), facet_tags)))

        # interfaces between cell tags are surfaces; vertices on them are classified on them
        tags = [Int32(sum(x[v][1] for v in c) / (d + 1) < 0.5 ? 1 : 2) for c in cells]
        b = Adaptation(x, cells, metric; cell_tags = tags, facets, facet_tags)
        @test check(b)
        @test (Int32(1), Int32(2)) in b.surfaces
        j = findfirst(==((Int32(1), Int32(2))), b.surfaces)
        onface = [v for v in eachindex(x) if j in b.geosets[b.geo[v]]]
        @test !isempty(onface)
        @test b.cellmeasure[1] + b.cellmeasure[2] ≈ 1

        # the check catches corruption
        c = deepcopy(a)
        k = findfirst(!SimplexAdapt.isghost, c.cells)
        c.nbr[k] = SimplexAdapt.swapat(c.nbr[k], 1, 2)
        @test_throws ErrorException check(c)
        c = deepcopy(a)
        c.x[findfirst(!, c.frozen)] += SVector(ntuple(_ -> 0.01, d))
        @test_throws ErrorException check(c)                 # boundary measure or volume changes
        c = deepcopy(a)
        c.cells[k] = SimplexAdapt.swapat(c.cells[k], 1, 2)
        @test_throws ErrorException check(c)

        # input errors
        @test_throws ArgumentError Adaptation(x, cells, metric[1:end-1])
        @test_throws ArgumentError Adaptation(x, cells, fill(-I_d, length(x)))
        @test_throws ArgumentError Adaptation(x, vcat(cells, cells[1:1]), metric)       # a facet in three simplices
        boundary = sort.(facets)
        inner = first(f for c in cells for i in 1:d+1 for f in (StaticArrays.deleteat(c, i),) if !(sort(f) in boundary))
        @test_throws ArgumentError Adaptation(x, cells, metric; facets = [inner], facet_tags = [1])   # interior tag
    end

    include("cavity.jl")
    include("background.jl")
    include("operators.jl")
    include("collapse.jl")
    include("swap.jl")
    include("smooth.jl")
    include("adapt.jl")
    include("gradation.jl")
    include("parallel.jl")
    include("geometry.jl")
end
