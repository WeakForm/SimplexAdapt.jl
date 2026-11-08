# Edge split (Caplan Table 3.1 and Alg. 3.5, pp. 50, 53–57): the shell of an edge, re-inserted from a new vertex at its
# midpoint. Design: CONTRIBUTING.md, "Method", "Boundaries".

# surface set (interned in a.geosets) of a new vertex on the edge (v, w) whose shell is ws.cavity: the surfaces that
# contain the edge
function edgegeo!(ws::Workspace, a::Adaptation, v, w)
    set = edgesurfaces!(ws, a, v, w)
    g = findfirst(==(set), a.geosets)
    g === nothing || return Int32(g)
    push!(a.geosets, copy(set))
    return Int32(length(a.geosets))
end

"""
    splitedge!(ws, a, v, w, k = 0; ℓmin = 0, qmin = -Inf, fdof = Inf) -> Bool

Split the edge `(v, w)` at its midpoint (`k`: a simplex that may contain the edge, a hint for the shell). Accepted if
the insertion is valid (see `evaluate`), no new edge is shorter than `ℓmin` (unless the edge lies on `d - 1` or more
surfaces, a geometry Edge), no new simplex has a quality below `qmin` and the number of new simplices is at most
`fdof` times their metric volume in unit simplices (Caplan Alg. 3.5, lines 22, 27, 29). The new vertex lies on the
surfaces containing the edge and gets the background metric. A split rejected for a short edge sets `ws.swapout`
(Caplan Alg. 3.5, lines 22–26).
"""
function splitedge!(ws::Workspace, a::Adaptation{d,N,T}, v, w, k = 0; ℓmin = zero(T), qmin = T(-Inf),
                    fdof = T(Inf)) where {d,N,T}
    ws.swapout[] = false
    isempty(shell!(ws.cavity, ws, a, v, w, k)) && return false
    xp = (a.x[v] + a.x[w]) / 2
    Mp, bk = interpolatemetric(a, xp, v, w)
    p = nextvertex(ws, a)
    # the cheap test first, as in Caplan Alg. 3.5 (line 22): the new edges join p to the vertices of the shell. It is
    # relaxed on geometry Edges (Caplan p. 57), edges on d - 1 or more surfaces, which no swap can remove
    if first(edgerange(ws, a, (a.cells[l] for l in ws.cavity), p, xp, Mp)) < ℓmin
        length(edgesurfaces!(ws, a, v, w)) >= d - 1 || return swapout!(ws)
    end
    cavity!(ws, a)
    s = evaluate(ws, a, p, xp, Mp; qmin)
    s.valid && fdof * s.volume / unitvolume(d) >= s.count || return false
    geo = edgegeo!(ws, a, v, w)
    newvertex!(ws, a, xp, Mp, bk, geo, length(a.geosets[geo]) >= d) == p || error("vertex slots out of order")
    apply!(ws, a, p)
    return true
end

# shortest and longest edge and worst simplex quality of the mesh
function extremes(a::Adaptation{d,N,T}) where {d,N,T}
    ℓmin, ℓmax, qmin = T(Inf), zero(T), T(Inf)
    for (k, c) in enumerate(a.cells)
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
# since >= 0, only those touched after that time (see `foreachedge`)
function longedges!(ws::Workspace, a::Adaptation, ℓt, since = -1)
    edges = empty!(ws.edges)
    foreachedge((l, L) -> maybelonger(l, L, ℓt), ws, a, since) do ℓ, v, w, k
        ℓ > ℓt && push!(edges, (ℓ, v, w, k))
    end
    return sort!(edges; alg = QuickSort, rev = true)
end

"""
    splitedges!(ws, a, ℓt; fdof = (d == 4 ? √2 : Inf), qmin = Inf, swapout = false, debug = false)
        -> (splits, swaps)

Split the edges longer than `ℓt`, longest first, until a pass accepts no split (Caplan Alg. 3.5). Splits must not
create edges shorter than `√2/2` (`1/2` when splitting edges longer than 2; see `splitedge!` for geometry Edges), nor
simplices of a quality below the worst one of the mesh or `qmin`, whichever is lower (taken at the start), and are
limited by the DOF control factor `fdof` (Caplan p. 53–54). With `swapout`, an edge whose split is rejected for a
short edge is swapped instead (see `swapedge!`), with the worst quality and the edge length range of the mesh at the
start as bounds. An edge whose split (and swap) was rejected is not evaluated again until its shell changes (see
`isrejected`); after the first iteration, only the edges touched since the previous iteration began are listed, so
an edge whose shell changes during an iteration waits for the next one. With `debug`, the state is checked after every
split and swap.
"""
function splitedges!(ws::Workspace, a::Adaptation{d,N,T}, ℓt; fdof = d == 4 ? sqrt(T(2)) : T(Inf), qmin = T(Inf),
                     swapout = false, debug = false) where {d,N,T}
    e = extremes(a)
    qlimit = min(e.qmin, T(qmin))                                    # (Caplan Alg. 3.5, line 4)
    splits, swaps = 0, 0
    empty!(ws.rejected)
    growvtouch!(ws, a)
    since, iteration = -1, a.clock[]                                 # the changes since the iteration before the last
    while true
        n, old = 0, length(ws.rejected)
        # a split or swap of (v, w) removes that edge and keeps all other edges: the other entries stay valid (the new
        # edges wait for the next pass)
        for (ℓ, v, w, k) in longedges!(ws, a, ℓt, since)
            # the split and swap of an edge have bounds fixed for the pass: rejected on an unchanged shell, they are
            # rejected again
            t = rejectiontime(ws, old, v, w)
            if untouched(ws, v, w, t)                                # no shell to build
                rejected!(ws, a, v, w)
                continue
            end
            isempty(shell!(ws.cavity, ws, a, v, w, k)) && continue
            if isrejected(ws, a, t)
                rejected!(ws, a, v, w)
                continue
            end
            k = ws.cavity[1]                                         # a hint that gives the same shell
            # Caplan Alg. 3.5 (lines 1–3) bounds the new edges by the shortest edge of the mesh, at least 1/2; here by
            # the collapse threshold √2/2, so that splits create no edge the next collapse pass removes, and by 1/2 for
            # edges longer than 2 (CONTRIBUTING.md, "Deviations from the thesis")
            ℓmin = ℓ > 2 ? T(1 / 2) : sqrt(T(2)) / 2
            if splitedge!(ws, a, v, w, k; ℓmin, qmin = qlimit, fdof)
                n += 1
            elseif swapout && ws.swapout[] && swapedge!(ws, a, v, w, e.qmin, e.ℓmin, e.ℓmax, k)
                swaps += 1                                           # (Caplan Alg. 3.5, lines 23–25)
            else
                rejected!(ws, a, v, w)
                continue
            end
            debug && check(a)
        end
        nextrejected!(ws, old)
        splits += n
        n == 0 && return (splits, swaps)
        since, iteration = iteration, a.clock[]
    end
end
