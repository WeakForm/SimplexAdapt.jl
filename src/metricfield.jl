# Metric fields on a mesh: the metric implied by the mesh (Caplan Sect. 2.3, pp. 35–37), the limiting of the step
# from it to a target metric (Caplan Alg. 3.7, p. 60) and size gradation (Alauzet Sect. 4–5). Design: CONTRIBUTING.md,
# "Method" (metric steps, gradation).

"""
    implied_metric(x, cells) -> Vector{SMatrix{d,d}}

The metric implied by the mesh at each vertex: the one under which its simplices have about unit edges. The metric of
a simplex is the one under which all its edges have unit length, `M = (A Aᵗ)⁻¹` with `A` the Jacobian of the map from
the regular simplex with unit edges (Caplan eq. 2.19), and the metric of a vertex is the log-Euclidean mean of those of
its simplices weighted by their volumes (Caplan eq. 2.15). Caplan instead fits a continuous metric to the complexity
and edge lengths of the mesh by minimizing eq. 2.23. Input forms as for `adapt`.
"""
implied_metric(x, cells) = impliedmetric(vertexvector(x), cells)

function impliedmetric(x::Vector{SVector{d,T}}, cells) where {d,T}
    cs = cellvector(cells, Val(d + 1), length(x), "cells")
    # A = J A_Δ⁻¹ for the Jacobians J of the simplex and A_Δ of the regular one (columns x_i - x_1), so that
    # (A Aᵗ)⁻¹ = J⁻ᵗ A_Δᵗ A_Δ J⁻¹, where A_Δᵗ A_Δ has the entries e_i ⋅ e_j = 1 for i = j and 1/2 else
    G = smatrix((i, j) -> i == j ? one(T) : one(T) / 2, Val(d), T)
    L = zeros(SMatrix{d,d,T,d * d}, length(x))
    w = zeros(T, length(x))
    for c in cs
        J = jacobian(x[c])
        Jinv = inv(J)
        v = abs(det(J))
        Lc = v * spdlog(Jinv' * G * Jinv)
        for i in c
            L[i] += Lc
            w[i] += v
        end
    end
    all(>(0), w) || throw(ArgumentError("vertices used by no cell: $(findall(iszero, w))"))
    return map((L, w) -> spdexp(L / w), L, w)
end

"""
    limit_metric(target, implied; href = 2) -> Vector{SMatrix{d,d}}

The `target` metric at each vertex with its step from the `implied` metric limited to a factor `href` of the edge
lengths in every direction (Caplan Alg. 3.7, lines 4–7, with eq. 2.45). The step matrix `s = log(Mᵢ^-½ Mₜ Mᵢ^-½)`
is limited by its eigenvalues, `|λ(s)| ≤ 2 log href`, rather than entrywise as in eq. 2.45: the limit is then
independent of the coordinate axes and bounds the change of the length of every edge by the factor `href`. Repeated
adaptations to the limited metric reach the target (Caplan Alg. 3.7). Both arguments are vectors of symmetric
positive definite matrices (`SMatrix` or `Matrix`), one per vertex.
"""
function limit_metric(target::AbstractVector{<:AbstractMatrix}, implied::AbstractVector{<:AbstractMatrix}; href = 2)
    length(target) == length(implied) ||
        throw(ArgumentError("$(length(target)) target and $(length(implied)) implied metrics: one of each per vertex"))
    href >= 1 || throw(ArgumentError("the refinement factor href = $href must be at least 1"))
    d, T, nv = metricdimension(implied), float(eltype(eltype(implied))), length(implied)
    return limitmetric(metricvector(target, Val(d), T, nv), metricvector(implied, Val(d), T, nv), href)
end

# the dimension of a vector of metrics, statically known for static matrices
metricdimension(::AbstractVector{<:StaticMatrix{d,d}}) where {d} = d
metricdimension(M::AbstractVector) = isempty(M) ? throw(ArgumentError("no metrics given")) : size(first(M), 1)

function limitmetric(Mt::Vector{SMatrix{d,d,T,L}}, Mi::Vector{SMatrix{d,d,T,L}}, href) where {d,T,L}
    b = T(href)^2                    # the bound of the eigenvalues of exp(s)
    return map(Mt, Mi) do Mt, Mi
        R, P = relative(Mi, Mt)                                    # Mᵢ^½ and exp(s) (Caplan Alg. 3.7, line 5)
        M = R * spdmap(μ -> clamp(μ, 1 / b, b), P) * R             # lines 6–7, 7 as the inverse of 5
        (M + M') / 2
    end
end

"""
    gradate_metric(x, cells, metric; β = 1.5) -> Vector{SMatrix{d,d}}

The `metric` given at the vertices, refined where it changes faster than the gradation `β` allows (Alauzet,
metric-space gradation): every vertex `p` asks for its metric grown at the rate `β` along each edge `pq`,
`η² Mₚ` at `q` with `η = 1 / (1 + ℓₚ(pq) ln β)` and `ℓₚ(pq)` the length of the edge in `Mₚ` (Alauzet eq. 9), and the
metric of `q` is intersected with these (eq. 11, see `intersect_metric`) until no metric changes. Along a straight
path of edges, the size requested by `p` grows linearly with the distance in `Mₚ`, by the factor `1 + ln β` per edge of
unit length in `Mₚ` (eq. 8), and keeps the shape of `Mₚ`.

The result is never coarser than `metric` in any direction, and on every edge `pq`, `η² Mₚ ≤ (1 + 10⁻⁶) M_q` as
quadratic forms (`GRADETOL`): a gradated field is returned unchanged. It does not depend on the numbering of the
vertices or on the number of threads: every iteration reduces the metrics of all vertices next to a change at once,
from the metrics of the iteration before, with the grown metrics taken in an order of their own (decreasing
determinant). Input forms as for `adapt`; `β > 1`.
"""
function gradate_metric(x, cells, metric; β = 1.5)
    β > 1 || throw(ArgumentError("the gradation β = $β must be greater than 1"))
    return gradatemetric(vertexvector(x), cells, metric, β)
end

# tolerance of the gradation condition, relative to the metric: below it, a grown metric does not change a vertex
const GRADETOL = 1e-6

function gradatemetric(x::Vector{SVector{d,T}}, cells, metric, β) where {d,T}
    nv = length(x)
    start, adj = vertexneighbors(edgelist(cellvector(cells, Val(d + 1), nv, "cells")), nv)
    M = metricvector(metric, Val(d), T, nv)
    active, queued = collect(Int32(1):Int32(nv)), fill(false, nv)
    while !isempty(active)
        active = gradestep!(M, x, start, adj, active, queued, log(T(β)))
    end
    return M
end

# every edge of the simplices `cells` once, as (v, w) with v < w, sorted
edgelist(cells::Vector{SVector{N,Int32}}) where {N} =
    unique!(sort!([minmax(c[i], c[j]) for c in cells for j in 2:N for i in 1:j-1]))

# the neighbors of every vertex: those of v are adj[start[v]:start[v+1]-1]
function vertexneighbors(edges, nv)
    start = zeros(Int, nv + 1)
    for (v, w) in edges
        start[v+1] += 1
        start[w+1] += 1
    end
    start[1] = 1
    cumsum!(start, start)
    adj, next = Vector{Int32}(undef, start[end] - 1), start[1:nv]
    for (v, w) in edges
        adj[next[v]], adj[next[w]] = w, v
        next[v] += 1
        next[w] += 1
    end
    return start, adj
end

# one iteration of the gradation (Alauzet Sect. 5.1, PDF p. 7, with the reductions of an iteration applied at once): the
# reduced metrics of the `active` vertices, from the metrics of the iteration before, on all Julia threads. Returns the
# vertices next to a changed one, which are active in the next iteration
function gradestep!(M::Vector{SMatrix{d,d,T,L}}, x, start, adj, active, queued, lnβ) where {d,T,L}
    reduced = threadedmap(i -> gradevertex(M, x, start, adj, active[i], lnβ), Tuple{SMatrix{d,d,T,L},Bool},
                          length(active))
    next = Int32[]
    for (q, (Mq, changed)) in zip(active, reduced)
        changed || continue
        M[q] = Mq
        for p in view(adj, start[q]:start[q+1]-1)
            queued[p] || (queued[p] = true; push!(next, p))
        end
    end
    foreach(p -> queued[p] = false, next)
    return sort!(next)                   # for memory locality; the result does not depend on the order
end

# the metric of vertex p grown along the edge to q: η² Mₚ with η = 1 / (1 + ℓₚ(pq) ln β) (Alauzet eq. 9)
function grownmetric(M, x, p, q, lnβ)
    η = 1 / (1 + sqrt(quadratic(M[p], x[q] - x[p])) * lnβ)
    return η^2 * M[p]
end

"""
    gradevertex(M, x, start, adj, q, lnβ) -> (Mq, changed)

The metric of vertex `q` intersected with the metrics of its neighbors grown along their edges to `q` (Alauzet
eq. 11), and whether it changed. Only the grown metrics that are finer than `M[q]` by more than `GRADETOL` in some
direction count; they are intersected in the order of decreasing `(det, entries)`, which does not depend on the
numbering (the intersection of more than two metrics depends on the order, Alauzet Remark 2.2), each once.
Allocation-free.
"""
function gradevertex(M::Vector{SMatrix{d,d,T,L}}, x, start, adj, q, lnβ) where {d,T,L}
    λ, Q = symeigen(M[q])
    Rinv = Q * Diagonal(1 ./ sqrt.(λ)) * Q'                                # M_q^-½
    Mq, changed = M[q], false
    last = (T(Inf), Tuple(Mq))                                             # the key of the last one intersected
    while true
        found, best, bestkey = false, Mq, (T(-Inf), Tuple(Mq))
        for i in start[q]:start[q+1]-1
            G = grownmetric(M, x, adj[i], q, lnβ)
            # the largest eigenvalue of G relative to M_q is at most the largest row sum (Gershgorin): skip those that
            # are not finer than M[q], and therefore not than Mq, in any direction
            P = Rinv * G * Rinv
            maximum(k -> sum(j -> abs(P[k, j]), 1:d), 1:d) > 1 + GRADETOL || continue
            key = (det(G), Tuple(G))
            if isless(key, last) && isless(bestkey, key)
                found, best, bestkey = true, G, key
            end
        end
        found || return Mq, changed
        Mq, c = intersection(Mq, best, GRADETOL)
        changed |= c
        last = bestkey
    end
end
