# Edge split (Caplan Table 3.1 and Alg. 3.5, pp. 50, 53–57): the shell of an edge, re-inserted from a new vertex at its
# midpoint. Design: CONTRIBUTING.md, "Method", "Boundaries".

# surface set (interned in a.geosets) of a new vertex on the edge (v, w) whose shell is ws.cavity: the surfaces of the
# boundary and interface facets of the shell that contain the edge
function edgegeo!(ws::Workspace{d,N}, a::Adaptation, v, w) where {d,N}
    set = empty!(ws.set)
    for k in ws.cavity, i in 1:N
        c = a.cells[k]
        (c[i] == v || c[i] == w) && continue                 # the facets opposite v or w do not contain the edge
        s = surfacekey(a.cells, a.nbr, a.tag, k, i)
        s === nothing && continue
        j = Int32(findfirst(==(s), a.surfaces)::Int)
        r = searchsorted(set, j)
        isempty(r) && insert!(set, first(r), j)
    end
    g = findfirst(==(set), a.geosets)
    g === nothing || return Int32(g)
    push!(a.geosets, copy(set))
    return Int32(length(a.geosets))
end

"""
    splitedge!(ws, a, v, w, k = 0; ℓmin = 0, qmin = -Inf, fdof = Inf) -> Bool

Split the edge `(v, w)` at its midpoint (`k`: a simplex that may contain the edge, a hint for the shell). Accepted if
the insertion is valid (see `evaluate`), no new edge is shorter than `ℓmin`, no new simplex has a quality below
`qmin` and the number of new simplices is at most `fdof` times their metric volume in unit simplices (Caplan Alg. 3.5,
lines 22, 27, 29). The new vertex lies on the surfaces containing the edge and gets the background metric.
"""
function splitedge!(ws::Workspace, a::Adaptation{d,N,T}, v, w, k = 0; ℓmin = zero(T), qmin = T(-Inf),
                    fdof = T(Inf)) where {d,N,T}
    isempty(shell!(ws.cavity, ws, a, v, w, k)) && return false
    xp = (a.x[v] + a.x[w]) / 2
    Mp, bk = interpolatemetric(a, xp, v, w)
    p = nextvertex(ws, a)
    # the cheap test first, as in Caplan Alg. 3.5 (line 22): the new edges join p to the vertices of the shell
    first(edgerange(ws, a, (a.cells[l] for l in ws.cavity), p, xp, Mp)) >= ℓmin || return false
    cavity!(ws, a)
    s = evaluate(ws, a, p, xp, Mp)
    s.valid && s.qmin >= qmin && fdof * s.volume / unitvolume(d) >= s.count || return false
    geo = edgegeo!(ws, a, v, w)
    newvertex!(ws, a, xp, Mp, bk, geo, length(a.geosets[geo]) >= d) == p || error("vertex slots out of order")
    apply!(ws, a, p)
    return true
end

# shortest and longest edge and worst simplex quality of the mesh
function extremes(a::Adaptation{d,N,T}) where {d,N,T}
    ℓmin, ℓmax, qmin = T(Inf), zero(T), T(Inf)
    for c in a.cells
        (isfree(c) || isghost(c)) && continue
        xs, Ms = a.x[c], a.M[c]
        qmin = min(qmin, quality(xs, elementmetric(Ms)))
        for j in 2:N, i in 1:j-1
            ℓ = edgelength(Ms[i], Ms[j], xs[j] - xs[i])
            ℓmin, ℓmax = min(ℓmin, ℓ), max(ℓmax, ℓ)
        end
    end
    return (; ℓmin, ℓmax, qmin)
end

# the edges longer than ℓt, each with a simplex containing it, longest first (Caplan Alg. 3.5, lines 7–12)
function longedges!(ws::Workspace, a::Adaptation, ℓt)
    edges = empty!(ws.edges)
    for v in eachindex(a.x)
        a.vcell[v] == 0 && continue
        reset!(ws.vmarks, length(a.x))
        for k in ball!(ws.ball, ws, a, v), w in a.cells[k]
            (w <= v || ismarked(ws.vmarks, w)) && continue      # each edge from its lower vertex; skips the ghost
            mark!(ws.vmarks, w)
            ℓ = edgelength(a.M[v], a.M[w], a.x[w] - a.x[v])
            ℓ > ℓt && push!(edges, (ℓ, Int32(v), w, k))
        end
    end
    sort!(edges; alg = QuickSort, rev = true)
    return edges
end

"""
    splitedges!(ws, a, ℓt; fdof = (d == 4 ? √2 : Inf), qmin = nothing, debug = false) -> number of splits

Split the edges longer than `ℓt`, longest first, until a pass accepts no split (Caplan Alg. 3.5). Splits must not
create edges shorter than the shortest edge of the mesh, clamped to `[1/2, √2/2]`, nor simplices of a quality below
`qmin`, by default the worst one of the mesh (both taken at the start), and are limited by the DOF control factor
`fdof` (Caplan p. 53–54). With `debug`, the state is checked after every split.
"""
function splitedges!(ws::Workspace, a::Adaptation{d,N,T}, ℓt; fdof = d == 4 ? sqrt(T(2)) : T(Inf), qmin = nothing,
                     debug = false) where {d,N,T}
    e = extremes(a)
    ℓmin, qworst = e.ℓmin, e.qmin
    qlimit = qmin === nothing ? qworst : T(qmin)
    # Caplan Alg. 3.5 (lines 1–3) only clamps from below; the upper bound, the lower end of the quasi-unit range (Caplan
    # eq. 2.16), lets a mesh without short edges be refined: otherwise no edge shorter than 2ℓmin could be split
    ℓmin = clamp(ℓmin, T(1 / 2), sqrt(T(2)) / 2)
    total = 0
    while true
        n = 0
        for (_, v, w, k) in longedges!(ws, a, ℓt)
            if splitedge!(ws, a, v, w, k; ℓmin, qmin = qlimit, fdof)
                n += 1
                debug && check(a)
            end
            # TODO(swapout): a rejected split falls back to edge swaps here (Caplan Alg. 3.5, lines 23–26)
        end
        total += n
        n == 0 && return total
    end
end
