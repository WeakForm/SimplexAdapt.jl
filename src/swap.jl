# Edge and facet swaps (Caplan Table 3.1, Alg. 3.2 and 3.3, pp. 50, 54–55): the shell of an edge or the two simplices
# of a facet, re-inserted from one of their vertices. Design: CONTRIBUTING.md, "Method", "Boundaries".

# quality of the real simplex c in the metric of its vertex of largest determinant (Caplan eqs. 2.14, 2.17)
cellquality(a::Adaptation, c) = quality(a.x[c], elementmetric(a.M[c]))

# worst quality of the real simplices among cs, whose vertices are all in the mesh
function worstquality(a::Adaptation{d,N,T}, cs) where {d,N,T}
    q = T(Inf)
    for c in cs
        isghost(c) || (q = min(q, cellquality(a, c)))
    end
    return q
end

"""
    swapedge!(ws, a, v, w, q0, ℓmin, ℓmax, k = 0) -> Bool

Swap the edge `(v, w)` (`k`: a simplex that may contain the edge, a hint for the shell): re-insert its shell from the
vertex `p` of the shell, other than `v` and `w`, whose star has the best worst quality (Caplan Alg. 3.3). Accepted if
that quality exceeds `q0`, the edges at `p` stay within `[ℓmin, ℓmax]` (the edge length range of the mesh, so that
swaps never widen it) and the insertion is valid (see `evaluate`). Geometry hierarchy (Caplan p. 51): `p` must lie on
every surface containing the edge, and edges on `d - 1` or more surfaces (Caplan's geometry Edges) are not swapped.
"""
function swapedge!(ws::Workspace, a::Adaptation{d,N,T}, v, w, q0, ℓmin, ℓmax, k = 0) where {d,N,T}
    isempty(shell!(ws.cavity, ws, a, v, w, k)) && return false
    cavity!(ws, a)
    surfaces = edgesurfaces!(ws, a, v, w)
    length(surfaces) >= d - 1 && return false                      # no swap along a geometry Edge (Caplan p. 51)
    best, qbest = zero(Int32), T(q0)
    for (j, l) in enumerate(ws.cavity), p in a.cells[l]
        (p == 0 || p == v || p == w) && continue                    # (Caplan Alg. 3.3, line 7)
        findfirst(m -> p in a.cells[m], ws.cavity) == j || continue # every vertex of N(C) once
        surfaces ⊆ a.geosets[a.geo[p]] || continue                  # g_p ⪯ g_e (Caplan Alg. 3.3, line 9)
        # lines 12–20 of Caplan Alg. 3.3, but strictly better than the best so far: every swap then raises the sorted
        # list of qualities of the mesh, so swap passes end (`qmin` only rejects the worse candidates early)
        s = evaluate(ws, a, p, a.x[p], a.M[p]; qmin = qbest)
        s.valid && s.qmin > qbest && ℓmin <= s.ℓmin && s.ℓmax <= ℓmax || continue
        best, qbest = p, s.qmin
    end
    best == 0 && return false                                       # (Caplan Alg. 3.3, line 23)
    # the workspace holds the star evaluated last: that of the best vertex is rebuilt unless it was the last
    ws.applicable[] == best || evaluate(ws, a, best, a.x[best], a.M[best])
    apply!(ws, a, best)                                             # (Caplan Alg. 3.3, line 25)
    return true
end

"""
    swapfacet!(ws, a, k, i, q0, ℓmin, ℓmax) -> Bool

Swap the facet opposite local vertex `i` of simplex `k`: re-insert the two simplices sharing it from the vertex of `k`
opposite the facet, which replaces them by the `d` simplices around the edge joining their opposite vertices (Caplan
Table 3.1; the 2-3 swap in 3D). Accepted as `swapedge!`. Facets on a surface are not swapped.
"""
function swapfacet!(ws::Workspace, a::Adaptation, k, i, q0, ℓmin, ℓmax)
    l = a.nbr[k][i]
    # a ghost or two cell tags: the facet is on a surface, which the swap would remove
    (isghost(a.cells[k]) || isghost(a.cells[l]) || a.tag[k] != a.tag[l]) && return false
    empty!(ws.cavity)
    push!(ws.cavity, k, l)
    cavity!(ws, a)
    # of the vertices N(C), those of the facet re-insert C itself and the two opposite ones give the same star
    p = a.cells[k][i]
    s = evaluate(ws, a, p, a.x[p], a.M[p]; qmin = q0)
    s.valid && s.qmin > q0 && ℓmin <= s.ℓmin && s.ℓmax <= ℓmax || return false
    apply!(ws, a, p)
    return true
end

# the edges of the simplices of quality at most qt, each once as (q, v, w, k) with the worst quality q of those
# simplices (that of its shell) and one of them, k, worst first: the candidates of Caplan Alg. 3.2 (lines 2–6) without
# visiting every edge
function badedges!(ws::Workspace{d,N}, a::Adaptation, qt) where {d,N}
    edges = empty!(ws.edges)
    for (k, c) in enumerate(a.cells)
        (isfree(c) || isghost(c)) && continue
        q = cellquality(a, c)
        q > qt && continue
        for j in 2:N, i in 1:j-1
            push!(edges, (q, minmax(c[i], c[j])..., Int32(k)))
        end
    end
    sort!(edges; alg = QuickSort, by = e -> (e[2], e[3], e[1]))
    n = 0
    for e in edges                                   # the first entry of every edge is its worst
        n > 0 && edges[n][2] == e[2] && edges[n][3] == e[3] && continue
        edges[n+=1] = e
    end
    return sort!(resize!(edges, n); alg = QuickSort)
end

# facet swaps of the simplices of quality at most qt; simplices created on the way are left to the next iteration
function swapfacets!(ws::Workspace, a::Adaptation{d,N}, qt, ℓmin, ℓmax, debug) where {d,N}
    n = 0
    for k in eachindex(a.cells)
        c = a.cells[k]
        (isfree(c) || isghost(c)) && continue
        q = cellquality(a, c)
        q > qt && continue
        for i in 1:N
            l = a.nbr[k][i]
            isghost(a.cells[l]) && continue
            swapfacet!(ws, a, k, i, min(q, cellquality(a, a.cells[l])), ℓmin, ℓmax) || continue
            n += 1
            debug && check(a)
            break                                    # k is gone
        end
    end
    return n
end

"""
    swapedges!(ws, a, qt; maxiter = typemax(Int), facetswaps = true, debug = false) -> number of swaps

Swap the edges whose shell has a simplex of quality at most `qt`, each with the worst quality of its shell as `q0`
(see `swapedge!`; Caplan Alg. 3.2), those of the worst simplices first, until an iteration swaps nothing or for
`maxiter` iterations (Caplan p. 53: until no change for `qt = 0.4`, five iterations for `qt = 0.8`). The edge length
range of the mesh is taken at the start of every iteration and never widens. With `facetswaps`, the simplices still of
quality at most `qt` after the edge swaps of an iteration try facet swaps (`swapfacet!`; in 2D these are edge swaps).
With `debug`, the state is checked after every swap.
"""
function swapedges!(ws::Workspace, a::Adaptation{d}, qt; maxiter = typemax(Int), facetswaps = true,
                    debug = false) where {d}
    total = 0
    for _ in 1:maxiter
        (; ℓmin, ℓmax) = extremes(a)                                # (Caplan Alg. 3.3, lines 1–2), O(n)
        n = 0
        for (_, v, w, k) in badedges!(ws, a, qt)
            # earlier swaps may have removed the edge (empty shell) or changed its shell
            isempty(shell!(ws.cavity, ws, a, v, w, k)) && continue
            q0 = worstquality(a, (a.cells[l] for l in ws.cavity))  # (Caplan Alg. 3.2, line 4)
            q0 > qt && continue                                     # (Caplan Alg. 3.2, line 5)
            swapedge!(ws, a, v, w, q0, ℓmin, ℓmax, ws.cavity[1]) || continue  # a fresh hint for the shell
            n += 1
            debug && check(a)
        end
        facetswaps && d > 2 && (n += swapfacets!(ws, a, qt, ℓmin, ℓmax, debug))
        total += n
        n == 0 && break
    end
    return total
end
