# Edge collapse (Caplan Table 3.1 and Alg. 3.4, pp. 50, 53–56): the ball of a vertex v₀, re-inserted from a vertex v₁
# of it, which keeps its coordinates and metric. Design: CONTRIBUTING.md, "Method", "Boundaries".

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
or `v1` has been removed or `(v0, v1)` is no edge. A collapse rejected by the hierarchy rule (a frozen `v0` included)
or by visibility sets `ws.swapout` (Caplan Alg. 3.4, lines 12–15, 18–21).
"""
function collapseedge!(ws::Workspace, a::Adaptation{d,N,T}, v0, v1; qmin = T(-Inf), ℓmax = T(Inf)) where {d,N,T}
    ws.swapout[] = false
    (a.vcell[v0] == 0 || a.vcell[v1] == 0) && return false
    # the hierarchy rule (Caplan Alg. 3.4, line 12): v0 is no geometry Node (frozen), set(v0) ⊆ set(v1), the cheap
    # tests first (the second is implied by the third, but needs no ball), and every surface of v0 contains the edge
    # (those containing it are surfaces of v0)
    s0 = a.geosets[a.geo[v0]]
    !a.frozen[v0] && s0 ⊆ a.geosets[a.geo[v1]] || return swapout!(ws)
    ball!(ws.cavity, ws, a, v0)
    any(k -> v1 in a.cells[k], ws.cavity) || return false
    isempty(s0) || edgesurfaces!(ws, a, v0, v1) == s0 || return swapout!(ws)
    ℓmax == Inf || newedgelength(ws, a, v0, v1) <= ℓmax || return false
    cavity!(ws, a, v0)
    if !evaluate(ws, a, v1, a.x[v1], a.M[v1]; qmin).valid
        # an invisible star is swapped out (Caplan Alg. 3.4, line 18); the evaluation stops at the first new simplex
        # that fails a test, so visibility alone is tested apart
        star!(ws, a, v1, a.x[v1]) || return swapout!(ws)
        return false
    end
    hasroom(ws) || return defer!(ws)
    apply!(ws, a, v1)                                        # frees v0, the only vertex inside C
    return true
end

# the edges shorter than ℓt, each once with a simplex containing it, shortest first (Caplan Alg. 3.4, lines 4–8), in a
# list per worker (see `candidates!`); with since >= 0, only those with an end point touched after that time (see
# `foreachedge`)
function shortedges!(wk::Workers, a::Adaptation, ℓt, since = -1)
    foreachworker(wk) do w
        ws = wk.ws[w]
        edges = empty!(ws.edges)
        foreachedge((l, L) -> maybeshorter(l, L, ℓt), ws, a, since, w:length(wk.ws):length(a.x);
                    both = false) do ℓ, v, u, k
            ℓ < ℓt && push!(edges, (ℓ, v, u, k))
        end
    end
    return candidates!(wk, false, ℓ -> floor(Int, 4log2(ℓ)))
end

"""
    collapseedges!(wk, a; qmin = Inf, ℓmax = Inf, swapout = false, debug = false) -> (collapses, swaps)

Collapse the edges shorter than `√2/2`, shortest first, each in both directions (the lower vertex number onto the
higher one first), until a pass accepts no collapse (Caplan Alg. 3.4), with the workers `wk` (or one workspace; see
`process!`). Collapses must not create simplices of a quality below the worst one of the mesh at the start or `qmin`,
whichever is lower, nor edges longer than `ℓmax` (see `collapseedge!`). With `swapout`, an edge whose collapses are
both rejected, one of them by the hierarchy rule or by visibility, is swapped instead (see `swapedge!`), with the
worst quality and the edge length range of the mesh at the start as bounds. After the first iteration, only the edges
with an end point touched since the previous iteration began are listed: the collapses and the swap of an edge depend
only on the balls of its end points, and the bounds are fixed for the pass, so an edge left out was rejected on its
current balls before. An edge whose ball changes during an iteration, before its turn, is evaluated in the next
iteration and not in this one, which changes results; no edge is lost. With `debug`, the state is checked after every
collapse and swap.
"""
function collapseedges!(wk::Workers, a::Adaptation{d,N,T}; qmin = T(Inf), ℓmax = T(Inf), swapout = false,
                        debug = false) where {d,N,T}
    e = extremes(wk, a)
    qlimit = min(e.qmin, T(qmin))                                    # (Caplan Alg. 3.4, line 1)
    collapses, swaps = 0, 0
    since, iteration = -1, a.clock[]                                 # the changes since the iteration before the last
    while true
        # a collapse removes v0 with its edges, a swap the edge (v, w) only; all other edges keep their lengths: an
        # entry is stale only if its edge is gone (the new edges wait for the next iteration)
        edges = shortedges!(wk, a, sqrt(T(2)) / 2, since)
        # the cavity of a worker of a round: the balls of both end points (the shell of the edge is in them)
        function prepare(ws, i)
            ws.serial[] && return one(Int32)
            (_, v, w, _) = edges[i]
            (a.vcell[v] == 0 || a.vcell[w] == 0) && return zero(Int32)
            ball!(ws.cavity, ws, a, v)
            append!(ws.cavity, ball!(ws.ball, ws, a, w))
            return one(Int32)
        end
        function commit(ws, i, _)
            (_, v, w, k) = edges[i]
            collapseedge!(ws, a, v, w; qmin = qlimit, ℓmax) && return 1
            ws.deferred[] && return 0
            swappable = ws.swapout[]
            collapseedge!(ws, a, w, v; qmin = qlimit, ℓmax) && return 1
            ws.deferred[] && return 0
            # the hint k of the list is a simplex of the worker's cavity only in serial passes
            swapout && (swappable || ws.swapout[]) &&                   # (Caplan Alg. 3.4, lines 13–15, 19–21)
                swapedge!(ws, a, v, w, e.qmin, e.ℓmin, e.ℓmax, ws.serial[] ? k : 0) && return 2
            return 0
        end
        n, s = process!(prepare, commit, wk, a; debug)
        collapses += n
        swaps += s
        n == 0 && return (collapses, swaps)
        since, iteration = iteration, a.clock[]
    end
end

collapseedges!(ws::Workspace, a::Adaptation; kwargs...) = collapseedges!(Workers(ws), a; kwargs...)
