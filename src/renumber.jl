# Renumbering of a new adaptation state along the Hilbert curve, for memory locality: the operators visit balls and
# shells, whose vertices and simplices are then mostly near each other in memory. Design: CONTRIBUTING.md,
# "Performance".

# the index of the point with integer coordinates X (each in 0:2^b - 1) along the d-dimensional Hilbert curve of order
# b (Skilling, Programming the Hilbert curve, AIP Conf. Proc. 707, 2004: `AxestoTranspose`, then the bits of the
# transpose interleaved, most significant first)
function hilbertindex(X::NTuple{d,UInt64}, b) where {d}
    X = MVector(X)
    M = one(UInt64) << (b - 1)
    Q = M
    while Q > 1                                      # inverse undo
        P = Q - 1
        for i in 1:d
            if X[i] & Q != 0
                X[1] ⊻= P                            # invert
            else
                t = (X[1] ⊻ X[i]) & P                # exchange
                X[1] ⊻= t
                X[i] ⊻= t
            end
        end
        Q >>= 1
    end
    for i in 2:d                                     # Gray encode
        X[i] ⊻= X[i-1]
    end
    t = zero(UInt64)
    Q = M
    while Q > 1
        X[d] & Q != 0 && (t ⊻= Q - 1)
        Q >>= 1
    end
    h = zero(UInt64)
    for j in b-1:-1:0, i in 1:d
        h = h << 1 | ((X[i] ⊻ t) >> j & one(UInt64))
    end
    return h
end

# the function that gives the Hilbert index of a point in the bounding box of the points xs, on a grid of 2^b cells
# per side with the same spacing in every direction (b = 64 ÷ d bits per coordinate). In Float64, which holds 2^b - 1
# exactly for every d ≥ 2 (in Float32, 2^32 - 1 rounds up and would wrap around)
function hilbertkey(xs::AbstractVector{SVector{d,T}}) where {d,T}
    lo = Float64.(reduce((p, q) -> min.(p, q), xs))
    hi = Float64.(reduce((p, q) -> max.(p, q), xs))
    b = 64 ÷ d
    top = 2.0^b - 1
    s = top / max(maximum(hi - lo), floatmin(Float64))
    return y -> hilbertindex(ntuple(i -> unsafe_trunc(UInt64, clamp((y[i] - lo[i]) * s, 0.0, top)), Val(d)), b)
end

# A[p] in place
reorder!(A::AbstractVector, p) = copyto!(A, A[p])

"""
    renumber!(a) -> a

Renumber the vertices of the new adaptation state `a` along the Hilbert curve through their coordinates and the
simplices along the curve through their centroids (the real simplices first, as at construction, then the ghosts by
the centroids of their real vertices), the background mesh with them. The mesh is the same up to numbering; the order
of the candidates with equal keys, the direction in which a collapse is tried first and the order of smoothing depend
on the numbering, and so does the result.
"""
function renumber!(a::Adaptation{d,N,T}) where {d,N,T}
    nv, nr = length(a.x), length(a.bcells)
    a.clock[] == 0 && length(a.bx) == nv || error("only a newly constructed adaptation state can be renumbered")
    key = hilbertkey(a.x)
    centroid(c) = sum(v -> v == 0 ? zero(SVector{d,T}) : a.x[v], c) / count(!iszero, c)
    ckeys = map(c -> key(centroid(c)), a.cells)
    vorder = sortperm(map(key, a.x))
    corder = [sortperm(ckeys[1:nr]); nr .+ sortperm(ckeys[nr+1:end])]
    vnew, cnew = invperm(vorder), invperm(corder)
    foreach(A -> reorder!(A, vorder), (a.x, a.M, a.detM, a.bcell, a.geo, a.vcell, a.frozen, a.vtouch, a.bx, a.blogM))
    foreach(A -> reorder!(A, corder), (a.cells, a.nbr, a.tag, a.quality, a.stamp))
    foreach(A -> reorder!(A, view(corder, 1:nr)), (a.bcells, a.bnbr))
    newvertex(v) = v == 0 ? v : Int32(vnew[v])
    newcell(k) = k == 0 ? k : Int32(cnew[k])
    foreach(C -> map!(c -> map(newvertex, c), C, C), (a.cells, a.bcells))
    foreach(C -> map!(n -> map(newcell, n), C, C), (a.nbr, a.bnbr))
    foreach(K -> map!(newcell, K, K), (a.vcell, a.bcell))
    return a
end
