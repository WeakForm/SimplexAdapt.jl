# Vertex smoothing (Caplan Alg. 3.1 and eq. 3.10, pp. 50, 52–54): the ball of a vertex, re-inserted from the moved
# vertex. Design: CONTRIBUTING.md, "Method", "Boundaries".

"""
    smoothvertex!(ws, a, p; ω = 0.2, qmin = 0.4) -> Bool

Move vertex `p` by the edge forces of Caplan eq. 3.10 with relaxation `ω`, using only the edges to neighbors whose
surface set contains that of `p` (Caplan p. 52), so that `p` moves within its planar surfaces. Accepted if the ball
of `p` stays visible and geometry-conserving (see `evaluate`) and no simplex of it gets a quality below both `qmin`
and the worst quality of the ball before the move; the metric is re-interpolated at the new position. Frozen vertices
never move. The topology is not modified (Caplan Alg. 3.1): the star of `p` is its ball.
"""
function smoothvertex!(ws::Workspace, a::Adaptation{d,N,T}, p; ω = T(0.2), qmin = T(0.4)) where {d,N,T}
    a.frozen[p] && return false
    ball!(ws.cavity, ws, a, p)
    xp, Mp, gp = a.x[p], a.M[p], a.geosets[a.geo[p]]
    reset!(ws.vmarks, length(a.x))
    Δ = zero(SVector{d,T})
    for k in ws.cavity, q in a.cells[k]
        (q == 0 || q == p || ismarked(ws.vmarks, q)) && continue
        mark!(ws.vmarks, q)
        a.geo[q] == a.geo[p] || gp ⊆ a.geosets[a.geo[q]] || continue
        e = xp - a.x[q]
        ℓ = edgelength(Mp, a.M[q], e)
        Δ += (1 - ℓ^4) * exp(-ℓ^4) * e / ℓ                   # e / ℓ: the unit vector of the edge in the metric
    end
    x̃ = xp + ω * Δ                                           # (Caplan eq. 3.10)
    x̃ == xp && return false
    M̃, bk = interpolatemetric(a, x̃, p, p)
    # Caplan Alg. 3.1 tests visibility only; moves may then flatten simplices without bound
    q0 = min(T(qmin), worstquality(a, ws.cavity))
    cavity!(ws, a, p)
    evaluate(ws, a, p, x̃, M̃; qmin = q0).valid || return false
    relocate!(ws, a, p, x̃, M̃, bk)
    return true
end

"""
    smoothvertices!(wk, a; ω = 0.2, qmin = 0.4, debug = false) -> number of moved vertices

One smoothing pass over all vertices (Caplan Alg. 3.1; see `smoothvertex!`), with the workers `wk` (or one workspace;
see `process!`). With `debug`, the state is checked after every move.
"""
function smoothvertices!(wk::Workers, a::Adaptation{d,N,T}; ω = T(0.2), qmin = T(0.4), debug = false) where {d,N,T}
    # the vertices of every worker (see `owner`), for several workers in an order scattered over the mesh
    order = vertexlists!(wk, a)
    function prepare(ws, i)
        p = order[i]
        (a.vcell[p] == 0 || a.frozen[p]) && return zero(Int32)
        ws.serial[] || ball!(ws.cavity, ws, a, p)
        return one(Int32)
    end
    commit(ws, i, _) = smoothvertex!(ws, a, order[i]; ω, qmin) ? 1 : 0
    return first(process!(prepare, commit, wk, a; debug))
end

smoothvertices!(ws::Workspace, a::Adaptation; kwargs...) = smoothvertices!(Workers(ws), a; kwargs...)
