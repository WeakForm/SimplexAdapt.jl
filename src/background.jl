# The metric field: log-Euclidean interpolation on the static background mesh (Caplan p. 33–34, eq. 2.15). Design:
# CONTRIBUTING.md, "Method" (metric field).

const MAXWALK = 10_000   # bound on the steps of a walk through the background mesh
const BARYTOL = 1e-10    # barycentric coordinates down to -BARYTOL count as inside (points on facets)

# barycentric coordinates of x in the background simplex k
function barycentric(a::Adaptation, k, x)
    xs = a.bx[a.bcells[k]]
    μ = jacobian(xs) \ (x - xs[1])
    return pushfirst(μ, 1 - sum(μ))
end

"""
    locate(a, x, k) -> (k, λ, inside)

The background simplex `k` containing the point `x` and the barycentric coordinates `λ` of `x` in it, by walking from
background simplex `k` across the facet of the most negative coordinate. `inside` is false if the walk leaves the
background mesh (or exceeds `MAXWALK` steps); then `k` is the last simplex visited.
"""
function locate(a::Adaptation, x, k)
    λ = barycentric(a, k, x)
    for _ in 1:MAXWALK
        λmin, i = findmin(λ)
        λmin >= -BARYTOL && return k, λ, true
        l = a.bnbr[k][i]
        iszero(l) && return k, λ, false
        k = l
        λ = barycentric(a, k, x)
    end
    return k, λ, false
end

"""
    interpolatemetric(a, x, v, w) -> (M, k)

The metric at the point `x`: the log-Euclidean interpolation (Caplan eq. 2.15) with the barycentric weights of the
background simplex `k` containing `x`, found by walking from the background simplex of the nearby vertex `v`. Outside
the background mesh, the log-Euclidean mean of the metrics of the edge end points `v` and `w` (Caplan p. 34).
"""
function interpolatemetric(a::Adaptation{d,N}, x, v, w) where {d,N}
    k, λ, inside = locate(a, x, a.bcell[v])
    c = a.bcells[k]
    L = inside ? sum(i -> λ[i] * a.blogM[c[i]], 1:N) : (spdlog(a.M[v]) + spdlog(a.M[w])) / 2
    return spdexp(L), k
end
