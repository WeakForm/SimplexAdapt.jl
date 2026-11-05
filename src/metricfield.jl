# Metric fields on a mesh: the metric implied by the mesh (Caplan Sect. 2.3, pp. 35–37) and the limiting of the step
# from it to a target metric (Caplan Alg. 3.7, p. 60). Design: CONTRIBUTING.md, "Method" (metric steps).

"""
    implied_metric(x, cells) -> Vector{SMatrix{d,d}}

The metric implied by the mesh at each vertex: the one under which its simplices have about unit edges. The metric of
a simplex is the one under which all its edges have unit length, `M = (A Aᵗ)⁻¹` with `A` the Jacobian of the map from
the regular simplex with unit edges (Caplan eq. 2.19), and the metric of a vertex is the log-Euclidean mean of those of
its simplices weighted by their volumes (Caplan eq. 2.15). Caplan instead fits a continuous metric to the complexity
and edge lengths of the mesh by minimizing eq. 2.23. Input forms as for `adapt`.
"""
implied_metric(x, cells) = impliedmetric(vertexvector(x), cells)

function impliedmetric(x::Vector{SVector{d,T}}, cells) where {d,T}
    cs = cellvector(cells, Val(d + 1), length(x), "cells")
    # A = J A_Δ⁻¹ for the Jacobians J of the simplex and A_Δ of the regular one (columns x_i - x_1), so that
    # (A Aᵗ)⁻¹ = J⁻ᵗ A_Δᵗ A_Δ J⁻¹, where A_Δᵗ A_Δ has the entries e_i ⋅ e_j = 1 for i = j and 1/2 else
    G = smatrix((i, j) -> i == j ? one(T) : one(T) / 2, Val(d), T)
    L = zeros(SMatrix{d,d,T,d * d}, length(x))
    w = zeros(T, length(x))
    for c in cs
        J = jacobian(x[c])
        Jinv = inv(J)
        v = abs(det(J))
        Lc = v * spdlog(Jinv' * G * Jinv)
        for i in c
            L[i] += Lc
            w[i] += v
        end
    end
    all(>(0), w) || throw(ArgumentError("vertices used by no cell: $(findall(iszero, w))"))
    return map((L, w) -> spdexp(L / w), L, w)
end

"""
    limit_metric(target, implied; href = 2) -> Vector{SMatrix{d,d}}

The `target` metric at each vertex with its step from the `implied` metric limited to a factor `href` of the edge
lengths in every direction (Caplan Alg. 3.7, lines 4–7, with eq. 2.45). The step matrix `s = log(Mᵢ^-½ Mₜ Mᵢ^-½)`
is limited by its eigenvalues, `|λ(s)| ≤ 2 log href`, rather than entrywise as in eq. 2.45: the limit is then
independent of the coordinate axes and bounds the change of the length of every edge by the factor `href`. Repeated
adaptations to the limited metric reach the target (Caplan Alg. 3.7). Both arguments are vectors of symmetric
positive definite matrices (`SMatrix` or `Matrix`), one per vertex.
"""
function limit_metric(target::AbstractVector{<:AbstractMatrix}, implied::AbstractVector{<:AbstractMatrix}; href = 2)
    length(target) == length(implied) ||
        throw(ArgumentError("$(length(target)) target and $(length(implied)) implied metrics: one of each per vertex"))
    href >= 1 || throw(ArgumentError("the refinement factor href = $href must be at least 1"))
    d, T, nv = metricdimension(implied), float(eltype(eltype(implied))), length(implied)
    return limitmetric(metricvector(target, Val(d), T, nv), metricvector(implied, Val(d), T, nv), href)
end

# the dimension of a vector of metrics, statically known for static matrices
metricdimension(::AbstractVector{<:StaticMatrix{d,d}}) where {d} = d
metricdimension(M::AbstractVector) = isempty(M) ? throw(ArgumentError("no metrics given")) : size(first(M), 1)

function limitmetric(Mt::Vector{SMatrix{d,d,T,L}}, Mi::Vector{SMatrix{d,d,T,L}}, href) where {d,T,L}
    b = T(href)^2                    # the bound of the eigenvalues of exp(s)
    return map(Mt, Mi) do Mt, Mi
        λ, Q = symeigen(Mi)
        R = Q * Diagonal(sqrt.(λ)) * Q'                                    # Mᵢ^½
        Rinv = Q * Diagonal(1 ./ sqrt.(λ)) * Q'
        P = Rinv * Mt * Rinv                                               # exp(s) (Caplan Alg. 3.7, line 5)
        M = R * spdmap(μ -> clamp(μ, 1 / b, b), (P + P') / 2) * R         # lines 6–7, 7 as the inverse of 5
        (M + M') / 2
    end
end
