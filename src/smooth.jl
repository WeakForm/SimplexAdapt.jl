# Vertex smoothing (Caplan Alg. 3.1, p. 50; the step by anisotropic optimal Delaunay triangulation in edge form, after
# Chen:2004aa and Chen:2007aa): the ball of a vertex, re-inserted from the moved vertex. Design:
# CONTRIBUTING.md, "Method", "Boundaries".

const HALVINGS = 3       # a rejected step is halved up to this many times

"""
    smoothvertex!(ws, a, p; qmin = 0.4) -> Bool

Move vertex `p` by a Newton step on the anisotropic ODT energy of its ball (see `odtstep`), restricted to the tangent
space of its surfaces (and projected onto the curved ones, see `surfacemove`), halved up to `HALVINGS` times on
rejection. A move is accepted if the ball of `p` stays visible and geometry-conserving (see `evaluate`; for a ball of
one cell tag without ghosts, visibility and the quality floor decide, see `moveball!`) and no simplex of it gets a
quality below both `qmin` and the worst quality of the ball before the move; the metric is re-interpolated at the new
position. Frozen vertices never move. The topology is not modified (Caplan Alg. 3.1): the star of `p` is its ball.
"""
function smoothvertex!(ws::Workspace, a::Adaptation{d,N,T}, p; qmin = T(0.4)) where {d,N,T}
    a.frozen[p] && return false
    ball!(ws.cavity, ws, a, p)
    xp = a.x[p]
    Δ = odtstep(ws, a, p)
    # Caplan Alg. 3.1 tests visibility only; moves may then flatten simplices without bound
    q0 = min(T(qmin), worstquality(a, ws.cavity))
    interior = uniformball(a, ws.cavity)
    # a move of an interior vertex changes no outer simplex: the cavity boundary, which the check of parallel rounds
    # reads (`disjoint!`), is left empty, and it has no outer simplices (see `outer!`)
    interior ? (empty!(ws.boundary); ws.outer[] = false) : cavity!(ws, a, p)
    for _ in 0:HALVINGS
        # on curved surfaces the step projected onto them, halved if that fails (see `surfacemove`)
        x̃ = surfacemove(a.geometry, a, p, xp + Δ, Δ)
        x̃ === nothing && (Δ /= 2; continue)
        x̃ == xp && return false
        M̃, bk = interpolatemetric(a, x̃, p, p)
        if interior ? moveball!(ws, a, p, x̃, M̃, q0) : evaluate(ws, a, p, x̃, M̃; qmin = q0).valid
            relocate!(ws, a, p, x̃, M̃, bk)
            return true
        end
        Δ /= 2
    end
    return false
end

# whether the simplices ks (a ball) are real and of one cell tag
function uniformball(a::Adaptation, ks)
    t = a.tag[first(ks)]
    return all(k -> !isghost(a.cells[k]) && a.tag[k] == t, ks)
end

"""
    moveball!(ws, a, p, xp, Mp, qmin) -> Bool

The evaluation of the move of vertex `p` to `xp` with metric `Mp` for a ball `ws.cavity` of one cell tag without
ghosts: valid if every simplex of the ball, with `p` moved, is visible (Caplan eq. 3.4) and has a quality of at least
`qmin`. The new qualities go to `ws.starquality`, in the order of the ball, as `evaluate` leaves them for a ball. The
other tests of `evaluate` cannot fail (CONTRIBUTING.md, "Data layout"): the moved simplices are the cones from `p`
over the facets of the ball opposite `p`, which stay in place, with the same vertex sets and neighbors (Proposition 1
and the matching hold), and the facets that move lie inside one cell tag (no surface changes); the cell tag volume is
that of the cones over the fixed link, which does not depend on the apex.
"""
function moveball!(ws::Workspace{d,N,T}, a::Adaptation, p, xp, Mp, qmin) where {d,N,T}
    ws.applicable[] = 0
    empty!(ws.starquality)
    δp = det(Mp)
    for k in ws.cavity
        c = a.cells[k]
        xs = map(v -> v == p ? xp : a.x[v], c)
        vol = volume(xs)
        normvolume(xs, vol) > VISTOL || return false
        M, δ = elementmetric(map(v -> v == p ? Mp : a.M[v], c), map(v -> v == p ? δp : a.detM[v], c))
        q = quality(xs, M, δ, vol)
        q < qmin && return false
        push!(ws.starquality, q)
    end
    ws.applicable[] = p
    return true
end

"""
    odtstep(ws, a, p) -> Δ

The step of vertex `p` with its ball in `ws.cavity`: one Newton step on the anisotropic ODT energy in edge form

    E(p) = Σ_τ |τ| L_τ,   L_τ = Σ_{i<j} |xᵢ - xⱼ|²_{Mτ},

the sum over the real simplices `τ` of the ball, `Mτ` its element metric (Caplan eq. 2.14) taken as constant. For one
metric `M`, `|τ| L_τ / ((d+1)(d+2))` is the integral over `τ` of the error of the linear interpolant of the quadratic
`|x|²_M`, so that `E` is, up to a constant factor and a term that does not depend on `p`, the energy of optimal Delaunay
triangulations (Chen:2004aa, Def. 2.2 and Thm. 2.4, PDF p. 4; the smoothing condition eq. 1.3, PDF p. 2), with the
metric as the Hessian of the interpolated function (the anisotropic setting of Chen:2007aa, Lemma 2.1, PDF p. 4); the
ball volume is constant (`Σ_τ ∇|τ| = 0`), so `E` is quadratic in `p` with the Hessian `2(d+2) |Ω_p| M`, and the step
reaches its minimizer, the ODT point in the coordinates `M^½ x`. With a metric
per simplex, the gradient is exact,

    ∇E = Σ_τ (L_τ ∇|τ| + 2 |τ| Mτ Σ_{k ≠ p} (x_p - x_k)),

and the Hessian is taken as `H = 2(d+2) Σ_τ |τ| Mτ`, its value for one metric (derived here; checked by finite
differences against the energy). On planar surfaces, the Newton step restricted to their tangent space, which is the
`H`-orthogonal projection of the full step (see `tangentbasis`); the ball volume stays constant there too.
"""
function odtstep(ws::Workspace, a::Adaptation{d,N,T}, p) where {d,N,T}
    xp = a.x[p]
    H, G = zero(SMatrix{d,d,T}), zero(SVector{d,T})
    for k in ws.cavity
        c = a.cells[k]
        isghost(c) && continue
        xs = a.x[c]
        f = deleteat(xs, findfirst(==(p), c))                   # the facet opposite p
        v = volume(xs)
        # ∇|τ| = |τ| J⁻ᵀ e_d (Jacobi's formula), J the Jacobian with the edges from f[1] to the other vertices, p last
        J = smatrix((r, j) -> (j < d ? f[j+1][r] : xp[r]) - f[1][r], Val(d), T)
        g = v * (transpose(J) \ SVector(ntuple(j -> T(j == d), Val(d))))
        Mτ, _ = elementmetric(a.M[c], a.detM[c])
        L = zero(T)
        for j in 2:N, i in 1:j-1
            L += quadratic(Mτ, xs[j] - xs[i])
        end
        H += 2(d + 2) * v * Mτ
        G += L * g + 2v * (Mτ * sum(y -> xp - y, f))
    end
    isempty(a.geosets[a.geo[p]]) && return -(H \ G)
    # in the tangent space with the H-orthonormal basis B (unused vectors 0): -B Bᵀ G, the H-orthogonal projection
    # of -(H \ G)
    B, ∇E = tangentbasis(ws, a, p, H), G
    return -sum(b -> b * dot(b, ∇E), B)
end

# basis of the tangent space of the surfaces of p, orthonormal in the inner product of H (Gram–Schmidt): the span of
# the edges to the neighbors on all surfaces of p, at most d minus the number of its surfaces vectors (planar
# surfaces), the edges to the same neighbors as in Caplan's smoothing (p. 52); unused vectors are 0
function tangentbasis(ws::Workspace, a::Adaptation{d,N,T}, p, H) where {d,N,T}
    gp = a.geosets[a.geo[p]]
    kmax = d - length(gp)
    B = zero(SVector{d,SVector{d,T}})
    k = 0
    kmax > 0 || return B
    reset!(ws.vmarks, length(a.x))
    for l in ws.cavity, q in a.cells[l]
        (q == 0 || q == p || ismarked(ws.vmarks, q)) && continue
        mark!(ws.vmarks, q)
        a.geo[q] == a.geo[p] || gp ⊆ a.geosets[a.geo[q]] || continue
        e = a.x[q] - a.x[p]
        r = e
        for j in 1:k
            r -= B[j] * dot(B[j], H * r)
        end
        n2 = quadratic(H, r)
        n2 > T(1e-6) * quadratic(H, e) || continue      # (nearly) in the span already
        k += 1
        B = setindex(B, r / sqrt(n2), k)
        k == kmax && break
    end
    return B
end

"""
    smoothvertices!(wk, a; qmin = 0.4, debug = false) -> number of moved vertices

One smoothing pass over all vertices (Caplan Alg. 3.1; see `smoothvertex!`), with the workers `wk` (or one workspace;
see `process!`). With `debug`, the state is checked after every move.
"""
function smoothvertices!(wk::Workers, a::Adaptation{d,N,T}; qmin = T(0.4), debug = false) where {d,N,T}
    # the vertices of every worker (see `owner`), for several workers in an order scattered over the mesh
    order = vertexlists!(wk, a)
    function prepare(ws, i)
        p = order[i]
        (a.vcell[p] == 0 || a.frozen[p]) && return zero(Int32)
        ws.serial[] || ball!(ws.cavity, ws, a, p)
        return one(Int32)
    end
    commit(ws, i, _) = smoothvertex!(ws, a, order[i]; qmin) ? 1 : 0
    return first(process!(prepare, commit, wk, a; debug))
end

smoothvertices!(ws::Workspace, a::Adaptation; kwargs...) = smoothvertices!(Workers(ws), a; kwargs...)
