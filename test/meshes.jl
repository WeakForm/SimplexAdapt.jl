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

# Curved domains as mapped Kuhn meshes, whose boundary vertices lie on the curved surfaces exactly, with a projection
# onto every curved tag (`adapt(...; project, curved)`).

# the point y of the cube [-1, 1]^k mapped radially onto the ball: the cube of radius r (max norm) to the sphere of r
roundoff(y) = (r = norm(y); r == 0 ? y : y * maximum(abs, y) / r)

"""
    ballmesh(n, d) -> (; x, cells, facets, facet_tags, project, curved, volume)

The unit ball in ℝ^d (the disk in 2D) from `kuhn(n, d)` on `[-1, 1]^d`, one boundary tag 1 (curved).
"""
function ballmesh(n, d)
    x, cells, facets, _ = kuhn(n, d)
    x = map(p -> roundoff(2p .- 1), x)
    project(t, y) = y / norm(y)
    return (; x, cells, facets, facet_tags = fill(Int32(1), length(facets)), project, curved = (1,),
            volume = (π, 4π / 3, π^2 / 2)[d-1])
end

"""
    cylindermesh(n) -> (; x, cells, facets, facet_tags, project, curved, volume)

The cylinder of radius 1 and height 1 from `kuhn(n, 3)`: the lateral surface tag 1 (curved), the bottom and top tags
2 and 3 (planar, with ridges on the lateral surface).
"""
function cylindermesh(n)
    x, cells, facets, tags = kuhn(n, 3)
    x = map(p -> SVector(roundoff(2 * p[SVector(1, 2)] .- 1)..., p[3]), x)
    facet_tags = map(t -> Int32(t <= 4 ? 1 : t - 3), tags)
    project(t, y) = (r = norm(y[SVector(1, 2)]); SVector(y[1] / r, y[2] / r, y[3]))
    return (; x, cells, facets, facet_tags, project, curved = (1,), volume = Float64(π))
end

# the rotation of the point y in the (x₁, x₂) plane about (1/2, 1/2) by the angle θ
function rotate(y, θ)
    s, c = sincos(θ)
    u, v = y[1] - 0.5, y[2] - 0.5
    return setindex(setindex(y, c * u - s * v + 0.5, 1), s * u + c * v + 0.5, 2)
end

"""
    rotatingmesh(n, d; ω = π / 4) -> (; x, cells, facets, facet_tags, project, curved, volume)

The space-time domain of the unit square (d = 3) or cube (d = 4) rotating about its axis through (1/2, 1/2) at the
angular velocity ω for a time 1, `kuhn(n, d)` mapped by `(y, t) ↦ (R(ωt) y, t)`: the faces x₁ = 0, 1 and x₂ = 0, 1
(tags 1 to 4) are helicoidal and curved; x₃ = 0, 1 in 4D and the time faces are planar. The map preserves volume: the
exact volume is 1. The projection rotates back, sets the coordinate of the face and rotates forward (keeping t).
"""
function rotatingmesh(n, d; ω = π / 4)
    x, cells, facets, facet_tags = kuhn(n, d)
    x = map(y -> rotate(y, ω * y[d]), x)
    function project(t, y)
        z = rotate(y, -ω * y[end])
        return rotate(setindex(z, iseven(t) ? 1.0 : 0.0, (t + 1) ÷ 2), ω * y[end])
    end
    return (; x, cells, facets, facet_tags, project, curved = 1:4, volume = 1.0)
end
