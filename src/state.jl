# The adaptation state: the working mesh closed by ghost simplices, vertex metrics and classification, and the static
# background mesh. Construction, validity check and extraction. Design: CONTRIBUTING.md, "Data layout", "Invariants",
# "Boundaries".

const FREE = Int32(-1)            # first vertex of a free simplex slot
const BOUNDARY = typemin(Int32)   # first entry of the surface key of a boundary tag

"""
    Adaptation{d,N,T,L,G}

Working state of one adaptation (internal; see CONTRIBUTING.md, "Data layout"). Surfaces are the geometric entities
vertices can be classified on: `(BOUNDARY, t)` for boundary tag `t`, `(a, b)` with `a < b` for the interface between
cell tags `a` and `b`. `geosets[geo[v]]` is the sorted set of surfaces vertex `v` lies on; `geosets[1]` is empty.
`geometry` is `NoGeometry()` for planar boundaries, or the `Geometry` of curved ones (see `geometry.jl`).
"""
struct Adaptation{d,N,T,L,G}
    x::Vector{SVector{d,T}}
    M::Vector{SMatrix{d,d,T,L}}
    detM::Vector{T}                  # det(M[v]), for the element metric (Caplan eq. 2.14)
    bcell::Vector{Int32}
    geo::Vector{Int32}
    vcell::Vector{Int32}
    frozen::Vector{Bool}             # not a BitVector: workers set the flags of different vertices concurrently
    cells::Vector{SVector{N,Int32}}
    nbr::Vector{SVector{N,Int32}}
    tag::Vector{Int32}
    quality::Vector{T}               # quality of the real simplex in a slot (see `cellquality`), NaN for a ghost
    stamp::Vector{Int}               # time of the last change of a simplex slot (see "Data layout")
    clock::Base.RefValue{Int}        # number of mesh changes so far: the time of the last one
    vtouch::Vector{Int}              # per vertex slot, the time of the last change of a simplex containing it
    surfaces::Vector{Tuple{Int32,Int32}}
    geosets::Vector{Vector{Int32}}
    bx::Vector{SVector{d,T}}
    bcells::Vector{SVector{N,Int32}}
    bnbr::Vector{SVector{N,Int32}}
    blogM::Vector{SMatrix{d,d,T,L}}
    cellmeasure::Dict{Int32,T}       # reference volume per cell tag
    surfmeasure::Vector{T}           # reference measure per surface
    geometry::G                      # last: `NoGeometry` has zero size, so the other fields keep their offsets
end

isfree(c) = c[1] == FREE
isghost(c) = any(iszero, c)
facet(c, i) = sort(deleteat(c, i))

# swap local positions i and j
swapat(c, i, j) = setindex(setindex(c, c[j], i), c[i], j)

# [f(i) for i in 1:n] (elements of type R) on all Julia threads, for the loops over every item of construction. If f
# throws, it is called again on the first item where it threw, so that the error is that of the first invalid item
function threadedmap(f::F, ::Type{R}, n) where {F,R}
    out = Vector{R}(undef, n)
    failed = fill(n + 1, Threads.nthreads())
    Threads.@threads for t in eachindex(failed)
        i = 0
        try
            for outer i in chunk(t, n, length(failed))
                out[i] = f(i)
            end
        catch
            failed[t] = i
        end
    end
    minimum(failed) <= n && f(minimum(failed))
    return out
end

# for every simplex and local vertex the simplex sharing the opposite facet, 0 if none. The facets go to buckets by a
# hash of their vertex sets, and are matched within each bucket, which is small enough to be sorted in cache, the
# buckets on all Julia threads
function neighbors(cells::AbstractVector{SVector{N,Int32}}, live = trues(length(cells))) where {N}
    nb = nextpow(2, max(1, N * length(cells) ÷ 1024))
    bucket(c, i) = facethash(Tuple(facet(c, i))) & (nb - 1) + 1
    start = zeros(Int, nb + 1)                       # the facets of bucket b are ids[start[b]:start[b+1]-1]
    for (k, c) in enumerate(cells), i in 1:N
        live[k] && (start[bucket(c, i)+1] += 1)
    end
    start[1] = 1
    cumsum!(start, start)
    ids = Vector{Int}(undef, start[end] - 1)         # facet i of simplex k is (k - 1) N + i
    next = start[1:nb]
    for (k, c) in enumerate(cells), i in 1:N
        live[k] || continue
        b = bucket(c, i)
        ids[next[b]] = (k - 1) * N + i
        next[b] += 1
    end
    flat = zeros(Int32, N * length(cells))           # the neighbor across every facet
    bad = Vector{Any}(nothing, Threads.nthreads())   # per thread, a facet of more than two simplices
    Threads.@threads for t in eachindex(bad)
        fs = Tuple{NTuple{N - 1,Int32},Int}[]
        for b in chunk(t, nb, length(bad))
            empty!(fs)
            for f in view(ids, start[b]:start[b+1]-1)
                push!(fs, (Tuple(facet(cells[(f - 1) ÷ N + 1], (f - 1) % N + 1)), f))
            end
            sort!(fs)
            j = 1
            while j <= length(fs)
                if j < length(fs) && fs[j+1][1] == fs[j][1]
                    j + 1 < length(fs) && fs[j+2][1] == fs[j][1] && (bad[t] = fs[j][1]; break)
                    f, g = fs[j][2], fs[j+1][2]
                    flat[f], flat[g] = (g - 1) ÷ N + 1, (f - 1) ÷ N + 1
                    j += 2
                else
                    j += 1
                end
            end
            bad[t] === nothing || break
        end
    end
    t = findfirst(!isnothing, bad)
    t === nothing ||
        throw(ArgumentError("non-conforming mesh: the facet $(bad[t]) is shared by more than two simplices"))
    return [SVector{N,Int32}(ntuple(i -> flat[(k - 1) * N + i], Val(N))) for k in eachindex(cells)]
end

"""
    Adaptation(x, cells, metric; cell_tags, facets, facet_tags, frozen, project, curved)

Closed adaptation state of the mesh with vertex coordinates `x` (vector of `SVector{d}`), simplices `cells` (vector of
`SVector{d+1}` or `(d + 1) × n` matrix of vertex indices, any orientation) and one symmetric positive definite
`metric` per vertex (vector of `d × d` matrices; the identity if `nothing`). `facets` (as `cells`, with `d` vertices)
with `facet_tags` tag boundary facets (vertex order does not matter); untagged boundary facets get tag 0, untagged
cells tag 0. `frozen` vertices (a mask or vertex numbers) are never moved or removed; corners (vertices on `d` or more
surfaces) are frozen as well. The boundary tags `curved` are curved surfaces with the projection `project` (see
`withgeometry`). Invalid input raises an `ArgumentError` naming the problem.
"""
function Adaptation(x::AbstractVector{SVector{d,T}}, cells, metric; cell_tags = nothing, facets = nothing,
                    facet_tags = nothing, frozen = nothing, project = nothing, curved = ()) where {d,T}
    d >= 2 || throw(ArgumentError("meshes in ℝ^$d are not supported: the dimension must be at least 2"))
    N, nv = d + 1, length(x)
    simplices = cellvector(cells, Val(N), nv, "cells")
    isempty(simplices) && throw(ArgumentError("the mesh has no cells"))
    M = metricvector(metric, Val(d), T, nv)
    bfacets = facets === nothing ? SVector{d,Int32}[] : cellvector(facets, Val(d), nv, "facets")
    ctags = tagvector(cell_tags, length(simplices), "cell")
    ftags = tagvector(facet_tags, length(bfacets), "facet")
    fixed = frozenmask(frozen, nv)

    # orient the input simplices positively
    rc = threadedmap(SVector{N,Int32}, length(simplices)) do k
        c = simplices[k]
        v = normvolume(x[c])
        abs(v) > VISTOL || throw(ArgumentError("cell $k with the vertices $(Tuple(c)) is degenerate"))
        v > 0 ? c : swapat(c, 1, 2)
    end
    bnbr = neighbors(rc)

    # close the mesh: one ghost per boundary facet, an odd permutation of the cell with the opposite vertex set to 0
    ftag = sort!([(Tuple(sort(f)), t) for (f, t) in zip(bfacets, ftags)])
    used = falses(length(ftag))
    cs, tag = copy(rc), ctags
    for (k, c) in enumerate(rc), i in 1:N
        iszero(bnbr[k][i]) || continue
        key = Tuple(facet(c, i))
        r = searchsorted(ftag, (key,), by = first)
        isempty(r) || (used[first(r)] = true)
        i1, i2 = i == 1 ? (2, 3) : i == 2 ? (1, 3) : (1, 2)
        push!(cs, swapat(setindex(c, Int32(0), i), i1, i2))
        push!(tag, isempty(r) ? Int32(0) : ftag[first(r)][2])
    end
    all(used) || throw(ArgumentError("tagged facet $(ftag[findfirst(!, used)][1]) is not a boundary facet " *
                                     "(interior facet tags are not supported)"))
    nbr = neighbors(cs)
    any(n -> any(iszero, n), nbr) && throw(ArgumentError("the boundary is not a closed manifold"))

    vcell = zeros(Int32, nv)
    for (k, c) in enumerate(rc), v in c
        vcell[v] = k
    end
    any(iszero, vcell) && throw(ArgumentError("vertices used by no cell: $(findall(iszero, vcell))"))

    surfaces = Tuple{Int32,Int32}[]
    sets = classify(cs, nbr, tag, nv, surfaces; grow = true)
    geosets = unique(vcat([Int32[]], sets))
    geo = Int32.(indexin(sets, geosets))
    fixed .|= length.(sets) .>= d

    # the real simplices come first in `cs`, so background and working simplex numbers agree: bcell = vcell
    a = Adaptation{d,N,T,d * d,NoGeometry}(collect(x), M, threadedmap(v -> det(M[v]), T, nv), copy(vcell), geo, vcell,
                                Vector{Bool}(fixed), cs, nbr, tag, fill(T(NaN), length(cs)), zeros(Int, length(cs)),
                                Ref(0), zeros(Int, nv), surfaces, geosets, collect(x), rc, bnbr,
                                threadedmap(v -> spdlog(M[v]), eltype(M), nv), Dict{Int32,T}(), T[], NoGeometry())
    copyto!(a.quality, threadedmap(k -> cellquality(a, cs[k]), T, length(rc)))

    cm, sm = measures(a)
    merge!(a.cellmeasure, cm)
    append!(a.surfmeasure, sm)
    return withgeometry(a, project, curved)
end

# key of the surface carried by a facet between simplices with tags ta, tb that are ghosts if ga, gb; or nothing
function surfacebetween(ta, ga, tb, gb)
    ga && gb && return nothing                   # only facets containing the ghost vertex
    ga && return (BOUNDARY, ta)
    gb && return (BOUNDARY, tb)
    ta == tb && return nothing
    return minmax(ta, tb)
end

# key of the surface carried by the facet opposite local vertex i of simplex k, or nothing
function surfacekey(cells, nbr, tag, k, i)
    c, l = cells[k], nbr[k][i]
    isghost(c) && return nothing                 # facets of ghosts are seen from the real side
    return surfacebetween(tag[k], false, tag[l], isghost(cells[l]))
end

# surfaces of every vertex from the boundary and interface facets incident to it; `surfaces` is the surface list
# (extended when `grow`, else an unknown surface is an error)
function classify(cells, nbr, tag, nv, surfaces; grow = false)
    sets = [Int32[] for _ in 1:nv]
    for (k, c) in enumerate(cells)
        (isfree(c) || isghost(c)) && continue
        for i in eachindex(c)
            s = surfacekey(cells, nbr, tag, k, i)
            s === nothing && continue
            j = findfirst(==(s), surfaces)
            if j === nothing
                grow || error("invalid adaptation state: surface $s did not exist in the input")
                push!(surfaces, s)
                j = length(surfaces)
            end
            for v in deleteat(c, i)
                insert!(sets[v], searchsortedfirst(sets[v], j), j)
            end
        end
    end
    return unique!.(sets)
end

# quality of the real simplex c in the metric of its vertex of largest determinant (Caplan eqs. 2.14, 2.17)
cellquality(a::Adaptation, c) = quality(a.x[c], elementmetric(a.M[c], a.detM[c])...)

# measure of a k-simplex embedded in ℝ^d
function simplexmeasure(xs::SVector{K,SVector{d,T}}) where {K,d,T}
    J = SMatrix{d,K - 1,T}(ntuple(n -> xs[(n - 1) ÷ d + 2][(n - 1) % d + 1] - xs[1][(n - 1) % d + 1], Val(d * (K - 1))))
    return sqrt(max(det(J' * J), zero(T))) / factorial(K - 1)
end

# volume per cell tag and measure per surface
function measures(a::Adaptation{d,N,T}) where {d,N,T}
    cm = Dict{Int32,T}()
    sm = zeros(T, length(a.surfaces))
    for (k, c) in enumerate(a.cells)
        (isfree(c) || isghost(c)) && continue
        cm[a.tag[k]] = get(cm, a.tag[k], zero(T)) + volume(a.x[c])
        for i in 1:N
            s = surfacekey(a.cells, a.nbr, a.tag, k, i)
            s === nothing && continue
            l = a.nbr[k][i]
            s[1] != BOUNDARY && l < k && continue        # interface facets once
            sm[findfirst(==(s), a.surfaces)] += simplexmeasure(a.x[deleteat(c, i)])
        end
    end
    return cm, sm
end

# sign of the permutation taking the vertex list a to b (same set)
function parity(a::SVector{K}, b::SVector{K}) where {K}
    p = map(v -> findfirst(==(v), b), a)
    return iseven(count(p[i] > p[j] for j in 2:K for i in 1:j-1)) ? 1 : -1
end

"""
    check(a::Adaptation; rtol = 1e-10)

Verify the invariants of CONTRIBUTING.md ("Invariants"); throw an error naming the first violation, else return `true`.
"""
function check(a::Adaptation{d,N,T}; rtol = 1e-10) where {d,N,T}
    bad(msg) = error("invalid adaptation state: " * msg)
    nv = length(a.x)
    live = .!isfree.(a.cells)
    all(<=(a.clock[]), a.stamp) || bad("a simplex slot is stamped later than the last mesh change")
    for (k, c) in enumerate(a.cells)
        live[k] || continue
        allunique(c) || bad("simplex $k has repeated vertices $c")
        all(v -> v == 0 || (1 <= v <= nv && a.vcell[v] > 0), c) || bad("simplex $k refers to removed vertices: $c")
        count(iszero, c) <= 1 || bad("simplex $k has more than one ghost vertex: $c")
        isghost(c) && continue
        volume(a.x[c]) > 0 || bad("simplex $k has non-positive volume $(volume(a.x[c]))")
        isapprox(a.quality[k], cellquality(a, c); rtol) || bad("the cached quality of simplex $k is out of date")
    end
    # adjacency equals the one recomputed from scratch (covers symmetry, shared facets, closedness, uniqueness)
    nbr = try
        neighbors(a.cells, live)
    catch e
        bad(sprint(showerror, e))
    end
    for k in findall(live)
        nbr[k] == a.nbr[k] || bad("neighbors of simplex $k are $(a.nbr[k]), expected $(nbr[k])")
        any(iszero, nbr[k]) && bad("simplex $k has a facet without neighbor (mesh not closed)")
        for i in 1:N
            l = nbr[k][i]
            m = findfirst(==(k), nbr[l])
            (-1)^(i + m) * parity(deleteat(a.cells[k], i), deleteat(a.cells[l], m)) == -1 ||
                bad("simplices $k and $l are inconsistently oriented")
        end
        c = a.cells[k]
        if isghost(c)
            isghost(a.cells[nbr[k][findfirst(iszero, c)]]) && bad("ghost $k does not close a boundary facet")
            (BOUNDARY, a.tag[k]) in a.surfaces || bad("ghost $k has tag $(a.tag[k]), which is no boundary tag")
        end
    end
    for v in 1:nv
        k = a.vcell[v]
        k == 0 && continue
        isapprox(a.detM[v], det(a.M[v]); rtol) || bad("the metric determinant of vertex $v is out of date")
        live[k] && !isghost(a.cells[k]) && v in a.cells[k] ||
            bad("vcell of vertex $v is $k, which is no live real simplex containing it")
    end
    cm, sm = measures(a)
    checkgeometry(a.geometry, a, cm, sm)         # curved surfaces: on them, and the measures they change (6b, 6)
    for (t, m) in a.cellmeasure
        isapprox(get(cm, t, zero(T)), m; rtol) || bad("volume of cell tag $t is $(get(cm, t, zero(T))), expected $m")
    end
    keys(cm) ⊆ keys(a.cellmeasure) || bad("new cell tags appeared")
    for (j, m) in enumerate(a.surfmeasure)
        isapprox(sm[j], m; rtol) || bad("measure of surface $(a.surfaces[j]) is $(sm[j]), expected $m")
    end
    sets = classify(a.cells, a.nbr, a.tag, nv, a.surfaces)
    for v in 1:nv
        a.vcell[v] == 0 || sets[v] == a.geosets[a.geo[v]] ||
            bad("vertex $v is classified on $(a.geosets[a.geo[v]]), but lies on the surfaces $(sets[v])")
    end
    return true
end

"""
    extract(a::Adaptation) -> (; x, cells, cell_tags, facets, facet_tags, metric)

The current mesh with consecutive vertex numbers, without ghosts; boundary facets come from the ghosts.
"""
function extract(a::Adaptation{d,N,T}) where {d,N,T}
    id = zeros(Int32, length(a.x))
    n = 0
    for v in eachindex(a.x)
        a.vcell[v] > 0 && (id[v] = n += 1)
    end
    keep = id .> 0
    cells, cell_tags = SVector{N,Int32}[], Int32[]
    facets, facet_tags = SVector{d,Int32}[], Int32[]
    for (k, c) in enumerate(a.cells)
        isfree(c) && continue
        if isghost(c)
            push!(facets, map(v -> id[v], deleteat(c, findfirst(iszero, c))))
            push!(facet_tags, a.tag[k])
        else
            push!(cells, map(v -> id[v], c))
            push!(cell_tags, a.tag[k])
        end
    end
    return (; x = a.x[keep], cells, cell_tags, facets, facet_tags, metric = a.M[keep])
end
