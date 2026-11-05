# Test meshes: Kuhn (Freudenthal) triangulations of the unit cube in any dimension with tagged boundary facets.

permutations(v) =
    length(v) <= 1 ? [v] : [vcat(v[i], p) for i in eachindex(v) for p in permutations(deleteat!(copy(v), i))]

"""
    kuhn(n, d) -> (x, cells, facets, facet_tags)

`n^d` cubes of `[0, 1]^d`, each split into `d!` simplices along the paths of its permutations. Boundary facets on
`x_k = 0` get tag `2k - 1`, on `x_k = 1` tag `2k`.
"""
function kuhn(n, d)
    id(I) = Int32(1 + sum(I[k] * (n + 1)^(k - 1) for k in 1:d))
    x = vec([SVector{d,Float64}(Tuple(I) ./ n) for I in Iterators.product(ntuple(_ -> 0:n, d)...)])
    cells = SVector{d + 1,Int32}[]
    for I in Iterators.product(ntuple(_ -> 0:n-1, d)...), p in permutations(collect(1:d))
        J = collect(I)
        vs = [id(J)]
        for k in p
            J[k] += 1
            push!(vs, id(J))
        end
        push!(cells, SVector{d + 1,Int32}(vs))
    end
    facets, facet_tags = SVector{d,Int32}[], Int32[]
    for c in cells, i in 1:d+1
        f = StaticArrays.deleteat(c, i)
        for k in 1:d, (s, t) in ((0.0, 2k - 1), (1.0, 2k))
            all(v -> x[v][k] == s, f) && (push!(facets, f); push!(facet_tags, t))
        end
    end
    return x, cells, facets, facet_tags
end

"""
    kuhnstate(n, d, metric = x -> I; interface = true) -> (a, ws)

Adaptation state of `kuhn(n, d)` with the vertex metrics `metric(x)` and, if `interface`, the cell tags 1 and 2 on
either side of `x₁ = 1/2` (a planar interface for even `n`), and a workspace for it.
"""
function kuhnstate(n, d, metric = x -> I; interface = true)
    x, cells, facets, facet_tags = kuhn(n, d)
    cell_tags = [Int32(interface && 2sum(x[v][1] for v in c) > d + 1 ? 2 : 1) for c in cells]
    a = Adaptation(x, cells, [SMatrix{d,d,Float64}(metric(y)) for y in x]; cell_tags, facets, facet_tags)
    return a, Workspace(a)
end
