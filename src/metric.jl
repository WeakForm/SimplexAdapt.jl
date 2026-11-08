# Metric geometry: eigen-decomposition, logarithm and exponential of SPD matrices; edge lengths, volumes and qualities
# in a metric (Caplan Sect. 2.2–2.3, pp. 32–35). Design: CONTRIBUTING.md, "Method".

# d × d static matrix with entries f(i, j)
@inline smatrix(f, ::Val{d}, ::Type{T}) where {d,T} =
    SMatrix{d,d,T}(ntuple(k -> f((k - 1) % d + 1, (k - 1) ÷ d + 1), Val(d * d)))

"""
    symeigen(A) -> (λ, Q)

Eigenvalues `λ` and orthonormal eigenvectors (columns of `Q`) of a symmetric static matrix, `A ≈ Q * Diagonal(λ) * Q'`.
Cyclic Jacobi rotations in pure Julia: no allocation, unlike the LAPACK fallback of StaticArrays above 3 × 3.
"""
function symeigen(A::SMatrix{d,d,T}) where {d,T}
    Q = one(A)
    tol = eps(T)^2 * sum(abs2, A)
    for _ in 1:30
        offdiagonal2(A) <= tol && break
        for q in 2:d, p in 1:q-1
            a = A[p, q]
            iszero(a) && continue
            θ = (A[q, q] - A[p, p]) / 2a
            t = (θ < 0 ? -one(T) : one(T)) / (abs(θ) + hypot(θ, one(T)))
            c = 1 / hypot(t, one(T))
            s = t * c
            J = smatrix(Val(d), T) do i, j                     # the rotation in the (p, q) plane
                i == j && return i == p || i == q ? c : one(T)
                return i == p && j == q ? s : i == q && j == p ? -s : zero(T)
            end
            A = J' * A * J
            Q = Q * J
        end
    end
    return diag(A), Q
end

# squared Frobenius norm of the strict upper triangle (a function barrier: a generator inside `symeigen` would capture
# the reassigned `A` in a box)
offdiagonal2(A::SMatrix{d,d,T}) where {d,T} = sum(abs2(A[i, j]) for j in 2:d for i in 1:j-1; init = zero(T))

# f applied to the eigenvalues of the symmetric matrix A (`F` forces specialization: f is only passed on, to broadcast)
function spdmap(f::F, A::SMatrix) where {F}
    λ, Q = symeigen(A)
    B = Q * Diagonal(f.(λ)) * Q'
    return (B + B') / 2
end

# symmetric up to round-off and positive definite
isspd(M::SMatrix) = M ≈ M' && all(>(0), first(symeigen((M + M') / 2)))

"""
    spdlog(M), spdexp(L)

Matrix logarithm of a symmetric positive definite matrix and exponential of a symmetric one (Caplan p. 33).
"""
spdlog(M::SMatrix) = spdmap(log, M)
spdexp(L::SMatrix) = spdmap(exp, L)

# eᵗ M e, summed in a fixed order: StaticArrays' `dot` sums with `@simd`, which lets the compiler reorder and fuse the
# sum differently wherever it is inlined, so that the same length or quality could differ in the last bit between call
# sites (and a cached value from its recomputation)
quadratic(M::SMatrix, e::SVector) = sum(e .* (M * e))

"""
    edgelength(Mp, Mq, e)

Length of the edge vector `e = q - p` under the metrics `Mp`, `Mq` of its end points, assuming a geometric variation of
the length along the edge (Caplan eq. 2.12): the logarithmic mean of the end point lengths.
"""
function edgelength(Mp::SMatrix, Mq::SMatrix, e::SVector)
    # ordered, so that the length is the same to the last bit from either end point
    l, L = minmax(sqrt(quadratic(Mp, e)), sqrt(quadratic(Mq, e)))
    x = L / l - 1                                # r - 1 for r = L / l; ℓ = l (r - 1) / log r
    return x < 1e-4 ? l * (1 + x / 2 - x^2 / 12) : l * x / log1p(x)
end

# the lengths of the edge vector e under the metrics of its end points (ordered), for threshold tests by the bounds of
# the logarithmic mean: `edgelength` lies between √(lL) and (l + L)/2
@inline endlengths(Mp::SMatrix, Mq::SMatrix, e::SVector) = minmax(sqrt(quadratic(Mp, e)), sqrt(quadratic(Mq, e)))

# margin of the threshold tests by these bounds, far above round-off: a test decided by a bound agrees with the test
# of the edge length itself (which is computed only when the bound does not decide)
const BOUNDTOL = 1e-12

# whether the length of the edge with end point lengths l <= L can exceed t: false only if (l + L)/2 is below t
@inline maybelonger(l, L, t) = (l + L) / 2 >= t * (1 - BOUNDTOL)

# whether the length of the edge with end point lengths l <= L can be below t: false only if √(lL) is above t
@inline maybeshorter(l, L, t) = l * L <= t^2 * (1 + BOUNDTOL)

# columns x_i - x_1
jacobian(xs::SVector{N,SVector{d,T}}) where {N,d,T} = smatrix((i, j) -> xs[j+1][i] - xs[1][i], Val(d), T)

"""
    volume(xs)

Signed Euclidean volume of the simplex with vertices `xs` (positive for positive orientation).
"""
volume(xs::SVector{N,SVector{d,T}}) where {N,d,T} = det(jacobian(xs)) / factorial(d)

"""
    normvolume(xs, v = volume(xs))

Signed volume `v` of the simplex with vertices `xs` divided by the `d`-th power of its longest edge: a scale-invariant
measure of degeneracy (`unitvolume(d)` for the regular simplex).
"""
function normvolume(xs::SVector{N,SVector{d,T}}, v = volume(xs)) where {N,d,T}
    h2 = zero(T)                                 # a loop: a nested generator is not unrolled, and slow
    for j in 2:N, i in 1:j-1
        h2 = max(h2, sum(abs2, xs[j] - xs[i]))
    end
    h = sqrt(h2)
    return v / prod(ntuple(_ -> h, Val(d)))      # a product: a power with an integer exponent is slow (compensated)
end

const VISTOL = 1e-12     # smallest `normvolume` of a valid simplex

# volume of the regular simplex with unit edges and the normalization β of the quality (Caplan eq. 2.17)
unitvolume(d) = sqrt(d + 1) / (factorial(d) * 2^(d / 2))
qualityscale(d) = d * (d + 1) / 2 / unitvolume(d)^(2 / d)

"""
    elementmetric(Ms, δs = det.(Ms)) -> (M, det(M))

The metric used for a whole simplex: the vertex metric of largest determinant (Caplan eq. 2.14), and its determinant;
`δs` are the determinants of the vertex metrics `Ms`.
"""
function elementmetric(Ms::SVector{N,<:SMatrix}, δs = map(det, Ms)) where {N}
    k = argmax(δs)
    return Ms[k], δs[k]
end

"""
    quality(xs, M, δ = det(M), v = volume(xs))

Quality of the simplex with vertices `xs` and volume `v` under the constant metric `M` with determinant `δ` (Caplan
eq. 2.17): 1 for the regular simplex with unit edges, 0 for a degenerate one, negative for an inverted one.
"""
function quality(xs::SVector{N,SVector{d,T}}, M::SMatrix{d,d}, δ = det(M), v = volume(xs)) where {N,d,T}
    v = sqrt(δ) * v
    s = zero(T)
    for j in 2:N, i in 1:j-1
        s += quadratic(M, xs[i] - xs[j])
    end
    return qualityscale(d) * copysign(rootpower(abs(v), Val(d)), v) / s
end

# v^(2/d) for v ≥ 0 (the exponent of Caplan eq. 2.17), by the fast roots where the exponent allows
rootpower(v, ::Val{2}) = v
rootpower(v, ::Val{3}) = (r = cbrt(v); r * r)
rootpower(v, ::Val{4}) = sqrt(v)
rootpower(v, ::Val{d}) where {d} = v^(2 / d)
