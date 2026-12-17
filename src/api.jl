# The public interface: input forms and their validation, `adapt`, `check` and conformity statistics. Design:
# CONTRIBUTING.md, "Public API".

# ---------------------------------------------------------------------------------------------------------------------
# Input forms: vertices as a vector of static vectors or the columns of a d × n matrix, simplices and facets likewise
# with vertex indices, metrics as a vector of d × d matrices. Errors name the argument and the expected form.

# the columns of A as static vectors of length K, with the entries converted by f
columns(A::AbstractMatrix, ::Val{K}, f = identity) where {K} =
    [SVector{K}(ntuple(i -> f(A[i, j]), Val(K))) for j in axes(A, 2)]

# vertex coordinates as a vector of SVector{d} of floats
vertexvector(x::AbstractVector{<:StaticVector{d,<:Real}}) where {d} = map(p -> SVector{d}(float.(p)), x)
vertexvector(x::AbstractMatrix{<:Real}) = columns(x, Val(size(x, 1)), float)
vertexvector(x) =
    throw(ArgumentError("the vertex coordinates must be a vector of SVector{d} or a d × n matrix, got $(summary(x))"))

# simplices (K = d + 1) or facets (K = d) as a vector of SVector{K,Int32} of vertex numbers in 1:nv
function cellvector(cells, ::Val{K}, nv, name) where {K}
    cs = if cells isa AbstractVector{<:StaticVector{K,<:Integer}}
        cells
    elseif cells isa AbstractMatrix{<:Integer} && size(cells, 1) == K
        columns(cells, Val(K))
    else
        throw(ArgumentError("the $name must be a vector of SVector{$K} or a $K × n matrix of vertex numbers, " *
                            "got $(summary(cells))"))
    end
    for (k, c) in enumerate(cs)
        all(v -> 1 <= v <= nv, c) || throw(ArgumentError("$name[$k] = $(Tuple(c)) refers to a vertex outside 1:$nv"))
    end
    return map(SVector{K,Int32}, cs)
end

# metrics as a vector of symmetric positive definite SMatrix{d,d,T}, one per vertex; the identity for `nothing`
metricvector(::Nothing, ::Val{d}, ::Type{T}, nv) where {d,T} = fill(SMatrix{d,d,T}(I), nv)
function metricvector(metric, ::Val{d}, ::Type{T}, nv) where {d,T}
    metric isa AbstractVector{<:AbstractMatrix} ||
        throw(ArgumentError("the metric must be a vector of $d × $d matrices, one per vertex, got $(summary(metric))"))
    length(metric) == nv || throw(ArgumentError("one metric per vertex needed: $(length(metric)) for $nv vertices"))
    return threadedmap(SMatrix{d,d,T,d * d}, nv) do v
        m = metric[v]
        size(m) == (d, d) || throw(ArgumentError("the metric of vertex $v is $(summary(m)), expected $d × $d"))
        M = SMatrix{d,d,T}(m)
        isspd(M) || throw(ArgumentError("the metric of vertex $v is not symmetric positive definite: $M"))
        (M + M') / 2
    end
end

# tags as Int32, one per item; 0 for all if `nothing`
tagvector(::Nothing, n, name) = zeros(Int32, n)
function tagvector(tags::AbstractVector{<:Integer}, n, name)
    length(tags) == n || throw(ArgumentError("$(length(tags)) $name tags for $n $(name)s: one per $name needed"))
    return Int32.(collect(tags))
end
tagvector(tags, n, name) = throw(ArgumentError("the $name tags must be a vector of integers, got $(summary(tags))"))

# frozen vertices as a mask, from a mask or vertex numbers
frozenmask(::Nothing, nv) = falses(nv)
function frozenmask(frozen::AbstractVector{Bool}, nv)
    length(frozen) == nv || throw(ArgumentError("the frozen mask has $(length(frozen)) entries for $nv vertices"))
    return BitVector(frozen)
end
function frozenmask(frozen::AbstractVector{<:Integer}, nv)
    outside = filter(v -> !(1 <= v <= nv), frozen)
    isempty(outside) || throw(ArgumentError("frozen vertices outside 1:$nv: $outside"))
    mask = falses(nv)
    mask[frozen] .= true
    return mask
end
frozenmask(frozen, nv) =
    throw(ArgumentError("frozen must be a mask or a vector of vertex numbers, got $(summary(frozen))"))

# ---------------------------------------------------------------------------------------------------------------------
# Adaptation

"""
    adapt(x, cells, metric; cell_tags, facets, facet_tags, frozen, kwargs...)
        -> (; x, cells, cell_tags, facets, facet_tags, metric, stats)

Adapt the simplicial mesh with vertex coordinates `x` and simplices `cells` to the Riemannian `metric` given at its
vertices (Caplan Alg. 3.6): the result has edges of about unit length in the metric (most in `[1/√2, √2]`) and
simplices of good quality in it. Its metric is the input metric interpolated at the new vertices.

- `x`: a vector of `SVector{d}` or a `d × n` matrix; `cells`: a vector of `SVector{d+1}` or a `(d + 1) × m` matrix of
  vertex numbers, in any orientation; `metric`: one symmetric positive definite `d × d` matrix (`SMatrix` or `Matrix`)
  per vertex.
- `cell_tags`: an integer per cell (subdomains; their interfaces are preserved like boundaries), by default 0.
- `facets` (as `cells`, with `d` vertices) and `facet_tags`: tags of boundary facets; untagged ones get tag 0. The
  boundary of every tag must be planar (piecewise planar boundaries need a tag per plane), unless it is curved.
- `project` and `curved`: curved boundaries. `curved` holds the boundary tags whose surfaces are curved, and
  `project(tag::Int32, x::SVector{d})` returns the point of the surface of `tag` nearest to `x`, as an `SVector{d}` of
  the coordinate type (it need not be the closest one, but it must be idempotent and move a point near the surface by
  about its distance to it). All workers call it concurrently: it must be pure and thread-safe (no shared mutable
  state, the same result for the same input). Splits put their new vertex onto the surfaces of the edge, smoothing
  moves vertices along them; collapses and swaps that would change facets of a curved tag are rejected, so curved
  boundaries are refined, not coarsened. Where surfaces meet (ridges), points are projected onto them alternately; a
  planar tag that meets a curved one must be planar (its plane is computed). Every input vertex on a curved tag must
  lie on its surface, up to `1e-8` times the bounding box diagonal (else an `ArgumentError` names the vertex and its
  distance). Without `project`, the boundary is kept exactly as given.
- `frozen`: vertices that are neither moved nor removed (a mask or vertex numbers). Vertices on `d` or more surfaces
  (boundary tags and interfaces), such as the corners of a box, are always kept.
- `threads`: the number of workers, by default the number of Julia threads. The result is deterministic for a fixed
  number of workers, and depends on it.
- `kwargs`: options of the schedule, see `SimplexAdapt.adapt!`; `ℓ0 = 2`, `fdof` (√2 in 4D), `swapout = true`.

The output has the same form as `x` and `cells` given as vectors (`SVector`s, `Int32` vertex numbers, positively
oriented simplices); `stats` are the statistics of every pass (`SimplexAdapt.AdaptStats`). The operators assume that
the metric is within about a factor 2 of the mesh in every direction; for larger steps, adapt repeatedly to the metric
limited by `limit_metric` (Caplan Alg. 3.7).

# Example
The unit square with one tag per side, adapted to a size that grows along `x₁` (several adaptations to the limited
metric, since the target is far from the initial mesh):
```julia
using SimplexAdapt, StaticArrays
x = [SVector(0.0, 0.0), SVector(1.0, 0.0), SVector(1.0, 1.0), SVector(0.0, 1.0)]
cells = [SVector(1, 2, 3), SVector(1, 3, 4)]
facets, facet_tags = [SVector(1, 2), SVector(2, 3), SVector(3, 4), SVector(4, 1)], 1:4
metric(p) = SMatrix{2,2}(1.0, 0.0, 0.0, 1.0) / (0.01 + 0.1p[1])^2
mesh = (; x, cells, facets, facet_tags)
for _ in 1:8
    M = limit_metric(metric.(mesh.x), implied_metric(mesh.x, mesh.cells))
    global mesh = adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags)
end
ℓ = edgelengths(mesh.x, mesh.cells, metric.(mesh.x))
count(l -> 1 / √2 <= l <= √2, ℓ) / length(ℓ)                  # the fraction of quasi-unit edges
```
"""
function adapt(x, cells, metric; cell_tags = nothing, facets = nothing, facet_tags = nothing, frozen = nothing,
               project = nothing, curved = (), threads = Threads.nthreads(), kwargs...)
    # renumbered along the Hilbert curve for memory locality (the output is numbered anew anyway)
    a = renumber!(Adaptation(vertexvector(x), cells, metric; cell_tags, facets, facet_tags, frozen, project, curved))
    stats = adapt!(Workers(a, threads), a; kwargs...)
    return merge(extract(a), (; stats))
end

"""
    check(x, cells; cell_tags, facets, facet_tags) -> true

Check that the mesh is valid input for `adapt` (input forms as there): a conforming mesh of non-degenerate simplices
with a closed manifold boundary, tags only on boundary facets. Throws an `ArgumentError` naming the first problem.
"""
function check(x, cells; cell_tags = nothing, facets = nothing, facet_tags = nothing)
    return check(Adaptation(vertexvector(x), cells, nothing; cell_tags, facets, facet_tags))
end

# ---------------------------------------------------------------------------------------------------------------------
# Conformity statistics (as in Caplan Table 3.4 and Fig. 3.14)

"""
    edgelengths(x, cells, metric) -> Vector

The length of every edge of the mesh, each once, under the metric given at the vertices (Caplan eq. 2.12). Input forms
as for `adapt`. The fraction in `[1/√2, √2]` (Caplan eq. 2.16) measures metric conformity (Caplan Table 3.4).
"""
function edgelengths(x, cells, metric)
    xs = vertexvector(x)
    return lengths(xs, cellvector(cells, Val(length(eltype(xs)) + 1), length(xs), "cells"),
                   metricvector(metric, Val(length(eltype(xs))), eltype(eltype(xs)), length(xs)))
end

"""
    qualities(x, cells, metric) -> Vector

The quality of every simplex of the mesh under the metric given at the vertices (Caplan eq. 2.17 in the metric of the
vertex of largest determinant, eq. 2.14): 1 for the regular simplex with unit edges, 0 for a degenerate one,
independent of the orientation. Input forms as for `adapt`. Caplan reports the fraction above 0.8 (Table 3.4).
"""
function qualities(x, cells, metric)
    xs = vertexvector(x)
    return cellqualities(xs, cellvector(cells, Val(length(eltype(xs)) + 1), length(xs), "cells"),
                         metricvector(metric, Val(length(eltype(xs))), eltype(eltype(xs)), length(xs)))
end

# the same for the current mesh of an adaptation state
edgelengths(a::Adaptation) = lengths(a.x, realcells(a), a.M)
qualities(a::Adaptation) = cellqualities(a.x, realcells(a), a.M)

realcells(a::Adaptation) = [c for c in a.cells if !isfree(c) && !isghost(c)]

lengths(x, cells, M) = [edgelength(M[v], M[w], x[w] - x[v]) for (v, w) in edgelist(cells)]

cellqualities(x, cells, M) = [abs(quality(x[c], elementmetric(M[c])...)) for c in cells]
