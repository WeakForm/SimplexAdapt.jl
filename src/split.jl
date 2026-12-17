# Edge split (Caplan Table 3.1 and Alg. 3.5, pp. 50, 53–57): the shell of an edge, re-inserted from a new vertex at its
# midpoint. Design: CONTRIBUTING.md, "Method", "Boundaries".

# surface set (interned in a.geosets) of a new vertex on the edge (v, w) whose shell is ws.cavity: the surfaces that
# contain the edge. A worker of a parallel round cannot intern a new set: it returns 0 and leaves the set in
# `ws.newsets` for the serial step before the next round
function edgegeo!(ws::Workspace, a::Adaptation, v, w)
    set = edgesurfaces!(ws, a, v, w)
    g = findfirst(==(set), a.geosets)
    g === nothing || return Int32(g)
    ws.serial[] || (push!(ws.newsets, copy(set)); return zero(Int32))
    push!(a.geosets, copy(set))
    return Int32(length(a.geosets))
end

"""
    splitedge!(ws, a, v, w, k = 0; ℓmin = 0, qmin = -Inf, fdof = Inf) -> Bool

Split the edge `(v, w)` at its midpoint (`k`: a simplex that may contain the edge, a hint for the shell). Accepted if
the insertion is valid (see `evaluate`), no new edge is shorter than `ℓmin` (unless the edge lies on `d - 1` or more
surfaces, a geometry Edge, or on a curved surface, see `edgerank`), no new simplex has a quality below `qmin` and the
number of new simplices is at most `fdof` times their metric volume in unit simplices (Caplan Alg. 3.5, lines 22, 27,
29). The new vertex lies on the surfaces containing the edge (projected onto the curved ones, see `splitpoint`) and
gets the background metric. A split rejected for a short edge sets `ws.swapout` (Caplan Alg. 3.5, lines 22–26).
"""
function splitedge!(ws::Workspace, a::Adaptation{d,N,T}, v, w, k = 0; ℓmin = zero(T), qmin = T(-Inf),
                    fdof = T(Inf)) where {d,N,T}
    ws.swapout[] = false
    ws.serial[] || !isempty(ws.freeverts) || return defer!(ws)
    isempty(shell!(ws.cavity, ws, a, v, w, k)) && return false
    # on a curved surface the midpoint projected onto it, before the metric and the tests see it (see `splitpoint`)
    xp = splitpoint(a.geometry, ws, a, v, w, (a.x[v] + a.x[w]) / 2)
    xp === nothing && return false
    Mp, bk = interpolatemetric(a, xp, v, w)
    p = nextvertex(ws, a)
    # the cheap test first, as in Caplan Alg. 3.5 (line 22): the new edges join p to the vertices of the shell. It is
    # relaxed on geometry Edges (Caplan p. 57), edges on d - 1 or more surfaces or on a curved one, which no swap can
    # remove (see `edgerank`)
    if first(edgerange(ws, a, (a.cells[l] for l in ws.cavity), p, xp, Mp)) < ℓmin
        edgerank(a.geometry, a, edgesurfaces!(ws, a, v, w)) >= d - 1 || return swapout!(ws)
    end
    cavity!(ws, a, v, w)
    s = evaluate(ws, a, p, xp, Mp; qmin)
    s.valid && fdof * s.volume / unitvolume(d) >= s.count || return false
    geo = edgegeo!(ws, a, v, w)
    geo > 0 && hasroom(ws) || return defer!(ws)
    newvertex!(ws, a, xp, Mp, bk, geo, length(a.geosets[geo]) >= d) == p || error("vertex slots out of order")
    apply!(ws, a, p)
    return true
end

# shortest and longest edge and worst simplex quality of the mesh, or of the simplices in the slots ks
function extremes(a::Adaptation{d,N,T}, ks = eachindex(a.cells)) where {d,N,T}
    ℓmin, ℓmax, qmin = T(Inf), zero(T), T(Inf)
    for k in ks
        c = a.cells[k]
        (isfree(c) || isghost(c)) && continue
        xs, Ms = a.x[c], a.M[c]
        qmin = min(qmin, a.quality[k])
        for j in 2:N, i in 1:j-1
            l, L = endlengths(Ms[i], Ms[j], xs[j] - xs[i])
            maybelonger(l, L, ℓmax) || maybeshorter(l, L, ℓmin) || continue     # the extremes cannot change
            ℓ = edgelength(Ms[i], Ms[j], xs[j] - xs[i])
            ℓmin, ℓmax = min(ℓmin, ℓ), max(ℓmax, ℓ)
        end
    end
    return (; ℓmin, ℓmax, qmin)
end

# the edges longer than ℓt, each with a simplex containing it, longest first (Caplan Alg. 3.5, lines 7–12); with
# since >= 0, only those touched after that time (see `foreachedge`). In a list per worker (see `candidates!`)
function longedges!(wk::Workers, a::Adaptation, ℓt, since = -1)
    foreachworker(wk) do w
        ws = wk.ws[w]
        edges = empty!(ws.edges)
        foreachedge((l, L) -> maybelonger(l, L, ℓt), ws, a, since, w:length(wk.ws):length(a.x)) do ℓ, v, u, k
            ℓ > ℓt && push!(edges, (ℓ, v, u, k))
        end
    end
    return candidates!(wk, true, ℓ -> -floor(Int, 4log2(ℓ)))                   # classes of a factor 2^¼
end

"""
    splitedges!(wk, a, ℓt; fdof = (d == 4 ? √2 : Inf), qmin = Inf, swapout = false, debug = false)
        -> (splits, swaps)

Split the edges longer than `ℓt`, longest first, until a pass accepts no split (Caplan Alg. 3.5), with the workers `wk`
(or one workspace; see `process!`). Splits must not create edges shorter than `√2/2` (`1/2` when splitting edges
longer than 2; see `splitedge!` for geometry Edges), nor simplices of a quality below the worst one of the mesh or
`qmin`, whichever is lower (taken at the start), and are limited by the DOF control factor `fdof` (Caplan p. 53–54).
With `swapout`, an edge whose split is rejected for a short edge is swapped instead (see `swapedge!`), with the worst
quality and the edge length range of the mesh at the start as bounds. An edge whose split (and swap) was rejected is
not evaluated again until its shell changes (see `isrejected`); after the first iteration, only the edges touched since
the previous iteration began are listed, so an edge whose shell changes during an iteration waits for the next one.
With `debug`, the state is checked after every split and swap.
"""
function splitedges!(wk::Workers, a::Adaptation{d,N,T}, ℓt; fdof = d == 4 ? sqrt(T(2)) : T(Inf), qmin = T(Inf),
                     swapout = false, debug = false) where {d,N,T}
    e = extremes(wk, a)
    qlimit = min(e.qmin, T(qmin))                                    # (Caplan Alg. 3.5, line 4)
    splits, swaps = 0, 0
    forget!(wk)
    since, iteration = -1, a.clock[]                                 # the changes since the iteration before the last
    while true
        # a split or swap of (v, w) removes that edge and keeps all other edges: the other entries stay valid (the new
        # edges wait for the next pass)
        edges = longedges!(wk, a, ℓt, since)
        # the split and swap of an edge have bounds fixed for the pass: rejected on an unchanged shell, they are
        # rejected again
        prepare(ws, i) = prepareedge!(wk, ws, a, edges, i)
        function commit(ws, i, k)
            (ℓ, v, w, _) = edges[i]
            # Caplan Alg. 3.5 (lines 1–3) bounds the new edges by the shortest edge of the mesh, at least 1/2; here by
            # the collapse threshold √2/2, so that splits create no edge the next collapse pass removes, and by 1/2 for
            # edges longer than 2 (CONTRIBUTING.md, "Deviations from the thesis")
            ℓmin = ℓ > 2 ? T(1 / 2) : sqrt(T(2)) / 2
            splitedge!(ws, a, v, w, k; ℓmin, qmin = qlimit, fdof) && return 1
            # (Caplan Alg. 3.5, lines 23–25)
            if swapout && ws.swapout[] && swapedge!(ws, a, v, w, e.qmin, e.ℓmin, e.ℓmax, k)
                # an edge swapped out is not evaluated again in the pass, even where a later swap recreates it: the
                # swap-outs need not raise the quality of their shell, and repeated ones only move long edges around
                rejected!(ws, a, v, w, typemax(Int))
                return 2
            end
            ws.deferred[] || rejected!(ws, a, v, w)
            return 0
        end
        n, s = process!(prepare, commit, wk, a; debug)
        nextrejected!(wk)
        splits += n
        swaps += s
        n == 0 && return (splits, swaps)
        since, iteration = iteration, a.clock[]
    end
end

splitedges!(ws::Workspace, a::Adaptation, ℓt; kwargs...) = splitedges!(Workers(ws), a, ℓt; kwargs...)
