# Edge swaps (Caplan Table 3.1, Alg. 3.2 and 3.3, pp. 50, 54–55): the shell of an edge, re-inserted from one of its
# vertices. Design: CONTRIBUTING.md, "Method", "Boundaries".

# factor by which a swap of the quality passes must raise the worst quality of its shell (the idea of Mmg's
# `MMG3D_SSWAPIMPROVE`, with a smaller value); swap-outs only need a strict improvement of their bound
const SWAPIMPROVE = 1.01

# worst quality of the real simplices among the slots ks
function worstquality(a::Adaptation{d,N,T}, ks) where {d,N,T}
    q = T(Inf)
    for k in ks
        isghost(a.cells[k]) || (q = min(q, a.quality[k]))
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
`swapshell!(ws, a, v, w, q0, ℓmin, ℓmax, improve = 1)` does the same for the shell of the edge in `ws.cavity`, and
requires a quality above `improve * q0`.
"""
function swapedge!(ws::Workspace, a::Adaptation, v, w, q0, ℓmin, ℓmax, k = 0)
    return !isempty(shell!(ws.cavity, ws, a, v, w, k)) && swapshell!(ws, a, v, w, q0, ℓmin, ℓmax)
end

function swapshell!(ws::Workspace, a::Adaptation{d,N,T}, v, w, q0, ℓmin, ℓmax, improve = one(T)) where {d,N,T}
    cavity!(ws, a)
    # a shell of one cell tag without ghosts has no boundary or interface facets: its edge lies on no surface
    surfaces = ws.uniform[] ? empty!(ws.set) : edgesurfaces!(ws, a, v, w)
    length(surfaces) >= d - 1 && return false                      # no swap along a geometry Edge (Caplan p. 51)
    candidates = empty!(ws.candidates)                              # every vertex of N(C) once
    reset!(ws.vmarks, length(a.x))
    for l in ws.cavity, p in a.cells[l]
        (p == 0 || p == v || p == w || ismarked(ws.vmarks, p)) && continue  # (Caplan Alg. 3.3, line 7)
        mark!(ws.vmarks, p)
        surfaces ⊆ a.geosets[a.geo[p]] && push!(candidates, p)     # g_p ⪯ g_e (Caplan Alg. 3.3, line 9)
    end
    best, qbest = zero(Int32), T(q0) * T(improve)
    for p in candidates
        # lines 12–20 of Caplan Alg. 3.3, but strictly better than the best so far: every swap then raises the sorted
        # list of qualities of the mesh, so swap passes end (`qmin` only rejects the worse candidates early)
        s = evaluate(ws, a, p, a.x[p], a.M[p]; qmin = qbest)
        s.valid && s.qmin > qbest && ℓmin <= s.ℓmin && s.ℓmax <= ℓmax || continue
        best, qbest = p, s.qmin
    end
    best == 0 && return false                                       # (Caplan Alg. 3.3, line 23)
    # the workspace holds the star evaluated last: that of the best vertex is rebuilt unless it was the last
    ws.applicable[] == best || evaluate(ws, a, best, a.x[best], a.M[best])
    hasroom(ws) || return defer!(ws)
    apply!(ws, a, best)                                             # (Caplan Alg. 3.3, line 25)
    return true
end

# the edges of the simplices of quality at most qt, each once as (q, v, w, k) with the worst quality q of those
# simplices (that of its shell) and one of them, k, worst first: the candidates of Caplan Alg. 3.2 (lines 2–6) without
# visiting every edge; with since >= 0, only the edges whose two end points were touched after that time. Every worker
# sends the edges of a part of the simplices to the owners of their lower vertices, which list them (see `candidates!`)
function badedges!(wk::Workers{d,N}, a::Adaptation, qt, since = -1) where {d,N}
    nw = length(wk.ws)
    foreachworker(wk) do w
        nw == 1 ? empty!(wk.ws[w].edges) : foreach(empty!, wk.ws[w].outbox)   # one worker lists the edges itself
        for k in chunk(w, length(a.cells), nw)
            c = a.cells[k]
            (isfree(c) || isghost(c)) && continue
            q = a.quality[k]
            q > qt && continue
            for j in 2:N, i in 1:j-1
                (since < 0 || (a.vtouch[c[i]] > since && a.vtouch[c[j]] > since)) || continue
                v, u = minmax(c[i], c[j])
                push!(nw == 1 ? wk.ws[w].edges : wk.ws[w].outbox[owner(v, nw)], (q, v, u, Int32(k)))
            end
        end
    end
    foreachworker(wk) do w
        edges = wk.ws[w].edges
        nw == 1 || (empty!(edges); foreach(ws -> append!(edges, ws.outbox[w]), wk.ws))
        # the outbox of this worker to itself is read (above) by this worker only: free now as a buffer
        uniqueedges!(edges, wk.ws[w].outbox[w], w, nw, length(a.x))
    end
    return candidates!(wk, false, q -> floor(Int, 20q))                        # classes of 0.05
end

# every edge (q, v, w, k) of the list once, with its worst q, for the list of worker u of nw (the edges of the vertices
# v = u, u + nw, ... up to nv): sorted by (v, w, q), each edge then from its first entry. A long list (the first
# iteration of a pass) is grouped by v in linear time first, by a counting sort into tmp, so that only the short groups
# are sorted
function uniqueedges!(edges, tmp, u, nw, nv)
    bykey(e) = (e[2], e[3], e[1])
    if length(edges) <= nv ÷ (4nw)
        sort!(edges; alg = QuickSort, by = bykey)
    else
        group(v) = (v - u) ÷ nw + 1                  # the number of v among the vertices of the worker
        start = zeros(Int, cld(nv, nw) + 1)          # after the sum: start[g] entries before group g
        foreach(e -> start[group(e[2])+1] += 1, edges)
        cumsum!(start, start)
        resize!(tmp, length(edges))
        foreach(e -> tmp[start[group(e[2])]+=1] = e, edges)
        copyto!(edges, tmp)
        empty!(tmp)
        i = 1
        while i <= length(edges)
            j = i
            while j < length(edges) && edges[j+1][2] == edges[i][2]
                j += 1
            end
            sort!(view(edges, i:j); alg = QuickSort, by = bykey)
            i = j + 1
        end
    end
    n = 0
    for e in edges                                   # the first entry of every edge is its worst
        n > 0 && edges[n][2] == e[2] && edges[n][3] == e[3] && continue
        edges[n+=1] = e
    end
    return resize!(edges, n)
end

"""
    swapedges!(wk, a, qt; maxiter = typemax(Int), debug = false) -> number of swaps

Swap the edges whose shell has a simplex of quality at most `qt`, each with the worst quality of its shell as `q0`
raised by the factor `SWAPIMPROVE` (see `swapedge!`; Caplan Alg. 3.2), those of the worst simplices first, until an
iteration swaps nothing or for `maxiter` iterations (Caplan p. 53: until no change for `qt = 0.4`, five iterations for
`qt = 0.8`), with the workers `wk` (or one workspace; see `process!`). The edge length range of the mesh is taken at
the start of every iteration and never widens, so a shell whose swap was rejected is not evaluated again until it
changes (see `isrejected`). After the first iteration, only the edges touched since the previous iteration began are
listed, so an edge whose shell changes during an iteration waits for the next one. With `debug`, the state is checked
after every swap.
"""
function swapedges!(wk::Workers, a::Adaptation{d,N,T}, qt; maxiter = typemax(Int), debug = false) where {d,N,T}
    total = 0
    forget!(wk)
    ℓmin, ℓmax, extreme = T(Inf), zero(T), true
    since, iteration = -1, a.clock[]
    for _ in 1:maxiter
        # (Caplan Alg. 3.3, lines 1–2), O(n): a swap removes only its edge and creates edges within the range, so the
        # range changes only if a swap removed an edge of extreme length
        extreme && ((; ℓmin, ℓmax) = extremes(wk, a))
        range = (ℓmin, ℓmax)
        edges = badedges!(wk, a, qt, since)
        # a shell unchanged since its swap was rejected: q0 is the same and the length range only narrows
        prepare(ws, i) = prepareedge!(wk, ws, a, edges, i)
        function commit(ws, i, k)
            (_, v, w, _) = edges[i]
            ws.serial[] || shell!(ws.cavity, ws, a, v, w, k)        # a worker of a round prepared other shells since
            q0 = worstquality(a, ws.cavity)                         # (Caplan Alg. 3.2, line 4)
            q0 > qt && return 0                                     # (Caplan Alg. 3.2, line 5)
            if !swapshell!(ws, a, v, w, q0, range..., SWAPIMPROVE)
                ws.deferred[] || rejected!(ws, a, v, w)
                return 0
            end
            ℓ = edgelength(a.M[v], a.M[w], a.x[w] - a.x[v])
            return ℓ == range[1] || ℓ == range[2] ? 2 : 1           # 2: an edge of extreme length
        end
        n, nextreme = process!(prepare, commit, wk, a; debug)
        nextrejected!(wk)
        extreme = nextreme > 0
        total += n + nextreme
        n + nextreme == 0 && break
        since, iteration = iteration, a.clock[]
    end
    return total
end

swapedges!(ws::Workspace, a::Adaptation, qt; kwargs...) = swapedges!(Workers(ws), a, qt; kwargs...)
