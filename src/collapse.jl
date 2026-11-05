# Edge collapse (Caplan Table 3.1 and Alg. 3.4, pp. 50, 53–56): the ball of a vertex v₀, re-inserted from a vertex v₁
# of it, which keeps its coordinates and metric. Design: CONTRIBUTING.md, "Method", "Boundaries".

# the surfaces (sorted indices into a.surfaces, in ws.set) of the boundary and interface facets that contain the edge
# (v, w), seen from the simplices ws.cavity, which must include the shell of the edge
function edgesurfaces!(ws::Workspace{d,N}, a::Adaptation, v, w) where {d,N}
    set = empty!(ws.set)
    for k in ws.cavity
        c = a.cells[k]
        v in c && w in c || continue
        for i in 1:N
            (c[i] == v || c[i] == w) && continue             # the facets opposite v or w do not contain the edge
            s = surfacekey(a.cells, a.nbr, a.tag, k, i)
            s === nothing && continue
            j = Int32(findfirst(==(s), a.surfaces)::Int)
            j in set || push!(set, j)
        end
    end
    # sorted once at the end: `insert!` at the front of an emptied vector allocates (in every other call)
    return sort!(set; alg = InsertionSort)
end

# length of the longest edge a collapse of v0 onto v1 creates, with ws.cavity the ball of v0: the edges from v1 to the
# vertices of the ball that are not in the shell of (v0, v1), since those of the shell stay adjacent to v1
function newedgelength(ws::Workspace{d,N,T}, a::Adaptation, v0, v1) where {d,N,T}
    reset!(ws.vmarks, length(a.x))
    for k in ws.cavity
        c = a.cells[k]
        v1 in c || continue
        for q in c
            q == 0 || mark!(ws.vmarks, q)
        end
    end
    ℓmax = zero(T)
    for k in ws.cavity, q in a.cells[k]
        (q == 0 || ismarked(ws.vmarks, q)) && continue
        mark!(ws.vmarks, q)
        ℓmax = max(ℓmax, edgelength(a.M[v1], a.M[q], a.x[q] - a.x[v1]))
    end
    return ℓmax
end

"""
    collapseedge!(ws, a, v0, v1; qmin = -Inf, ℓmax = Inf) -> Bool

Remove vertex `v0` by collapsing the edge `(v0, v1)` onto `v1`: the ball of `v0` is re-inserted from `v1`, which keeps
its coordinates and metric (Caplan Table 3.1). Rejected if `v0` is frozen, if the hierarchy rule forbids it (the edge
must lie on every surface of `v0`, so `v1` must too; CONTRIBUTING.md, "Boundaries"), if the insertion is invalid (see
`evaluate`) or a new simplex has a quality below `qmin` (Caplan Alg. 3.4, lines 12, 18, 23, 25), and if a new edge at
`v1` is longer than `ℓmax`, which keeps collapses from creating edges that a split would undo. False as well if `v0`
or `v1` has been removed or `(v0, v1)` is no edge.
"""
function collapseedge!(ws::Workspace, a::Adaptation{d,N,T}, v0, v1; qmin = T(-Inf), ℓmax = T(Inf)) where {d,N,T}
    (a.vcell[v0] == 0 || a.vcell[v1] == 0 || a.frozen[v0]) && return false
    # the hierarchy rule (Caplan Alg. 3.4, line 12): set(v0) ⊆ set(v1), the cheap test first (it is implied by the
    # second, but needs no ball), and every surface of v0 contains the edge (those containing it are surfaces of v0)
    s0 = a.geosets[a.geo[v0]]
    s0 ⊆ a.geosets[a.geo[v1]] || return false
    ball!(ws.cavity, ws, a, v0)
    any(k -> v1 in a.cells[k], ws.cavity) || return false
    isempty(s0) || edgesurfaces!(ws, a, v0, v1) == s0 || return false
    ℓmax == Inf || newedgelength(ws, a, v0, v1) <= ℓmax || return false
    cavity!(ws, a)
    s = evaluate(ws, a, v1, a.x[v1], a.M[v1])
    s.valid && s.qmin >= qmin || return false
    apply!(ws, a, v1)                                        # frees v0, the only vertex inside C
    return true
end

# call f(ℓ, v, w, k) once for every edge (v, w), v < w, with its length ℓ and a simplex k containing it (f must not use
# ws.ball or ws.vmarks)
function foreachedge(f::F, ws::Workspace, a::Adaptation) where {F}
    for v in eachindex(a.x)
        a.vcell[v] == 0 && continue
        reset!(ws.vmarks, length(a.x))
        for k in ball!(ws.ball, ws, a, v), w in a.cells[k]
            (w <= v || ismarked(ws.vmarks, w)) && continue      # each edge from its lower vertex; skips the ghost
            mark!(ws.vmarks, w)
            f(edgelength(a.M[v], a.M[w], a.x[w] - a.x[v]), Int32(v), w, k)
        end
    end
    return nothing
end

# the edges shorter than ℓt in both directions, each with a simplex containing it, shortest first (Caplan Alg. 3.4,
# lines 4–8)
function shortedges!(ws::Workspace, a::Adaptation, ℓt)
    edges = empty!(ws.edges)
    foreachedge(ws, a) do ℓ, v, w, k
        ℓ < ℓt && push!(edges, (ℓ, v, w, k), (ℓ, w, v, k))
    end
    return sort!(edges; alg = QuickSort)
end

"""
    collapseedges!(ws, a; qmin = nothing, ℓmax = Inf, debug = false) -> number of collapses

Collapse the edges shorter than `√2/2`, each in both directions, shortest first, until a pass accepts no collapse
(Caplan Alg. 3.4). Collapses must not create simplices of a quality below `qmin`, by default the worst one of the mesh
at the start, nor edges longer than `ℓmax` (see `collapseedge!`). With `debug`, the state is checked after every
collapse.
"""
function collapseedges!(ws::Workspace, a::Adaptation{d,N,T}; qmin = nothing, ℓmax = T(Inf),
                        debug = false) where {d,N,T}
    qlimit = qmin === nothing ? extremes(a).qmin : T(qmin)            # (Caplan Alg. 3.4, line 1)
    total = 0
    while true
        n = 0
        # a collapse removes v0 with its edges and keeps all other edges with their lengths: an entry is stale only if
        # one of its vertices is gone (the new edges at v1 wait for the next pass)
        for (_, v0, v1, _) in shortedges!(ws, a, sqrt(T(2)) / 2)
            if collapseedge!(ws, a, v0, v1; qmin = qlimit, ℓmax)
                n += 1
                debug && check(a)
            end
            # TODO(swapout): a collapse rejected by the hierarchy rule or by visibility falls back to edge swaps here
            # (Caplan Alg. 3.4, lines 13–15, 19–21)
        end
        total += n
        n == 0 && return total
    end
end
