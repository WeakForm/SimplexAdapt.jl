# The cavity kernel (Caplan Sect. 3.2, pp. 44–50): balls and shells, the cavity boundary, evaluation and application of
# the insertion of a star, slot allocation. Every operator is one choice of a cavity C and a re-insertion vertex p
# (Caplan Table 3.1) plus its acceptance criterion; the kernel works on the closed mesh and needs no case for ghosts.
# Design: CONTRIBUTING.md, "Method", "Data layout".

const GEOTOL = 1e-10     # relative change of a cell tag volume or surface measure accepted as round-off

"""
    Marks

Visited marks as epoch stamps: `reset!` starts a new epoch in O(1), so nothing is cleared between operations.
"""
struct Marks
    stamp::Vector{UInt32}
    epoch::Base.RefValue{UInt32}
end
Marks() = Marks(UInt32[], Ref(zero(UInt32)))

# a new epoch for the items 1:n, all unmarked
function reset!(m::Marks, n)
    l = length(m.stamp)
    if l < n
        resize!(m.stamp, n)
        fill!(view(m.stamp, l+1:n), zero(UInt32))
    end
    m.epoch[] += one(UInt32)
    if iszero(m.epoch[])                         # wrapped around after 2^32 epochs
        fill!(m.stamp, zero(UInt32))
        m.epoch[] = one(UInt32)
    end
    return m
end
ismarked(m::Marks, i) = i <= length(m.stamp) && m.stamp[i] == m.epoch[]
mark!(m::Marks, i) = (m.stamp[i] = m.epoch[]; m)

# a facet of ∂C: local facet `i` of the cavity simplex `k`, which is local facet `m` of the outer simplex `o`
const BoundaryFacet = @NamedTuple{k::Int32, i::Int32, o::Int32, m::Int32}

"""
    Workspace(a::Adaptation, n = 1)

Scratch buffers and visited marks of the operators on `a`, for one of `n` workers (see CONTRIBUTING.md, "Data
layout"); it holds free slots of `a`, so it serves only `a`. The
cavity `C` is `cavity`, its boundary `∂C` is `boundary`; the star `B(p, ∂C)` evaluated last is `star` with `startag`,
`starvol` (Euclidean volumes), `starquality` (qualities, NaN for ghosts; complete after a valid `evaluate`) and
`starnbr`, whose entries are `r > 0` for the outer simplex of `boundary[r]` and `r < 0` for the new simplex `star[-r]`.
"""
struct Workspace{d,N,T}
    incavity::Marks                              # simplices of C
    visited::Marks                               # simplices seen by the current traversal
    vmarks::Marks                                # vertices
    cavity::Vector{Int32}
    boundary::Vector{BoundaryFacet}
    ball::Vector{Int32}                          # balls for seed searches, edge lists and stamps
    star::Vector{SVector{N,Int32}}
    startag::Vector{Int32}
    starvol::Vector{T}
    starquality::Vector{T}
    starnbr::Vector{SVector{N,Int32}}
    slots::Vector{Int32}                         # simplex slots of the star once applied
    facetkeys::Vector{Tuple{NTuple{d,Int32},Int32,Int32}}   # hash table of `connect!`: (vertex set, new simplex or 0,
                                                            # local facet or ∂C entry)
    facetmarks::Marks                            # the slots of `facetkeys` in use
    removed::Vector{Int32}                       # vertices removed with C
    tagvolume::Vector{Tuple{Int32,T,T}}          # (cell tag, change of volume, scale)
    surfchange::Vector{T}                        # change of measure per surface
    surfscale::Vector{T}
    set::Vector{Int32}                           # surface set of a new vertex
    candidates::Vector{Int32}                    # re-insertion vertices of a swap
    edges::Vector{Tuple{T,Int32,Int32,Int32}}    # (key, v, w, simplex containing (v, w)); key: a length or quality
    outbox::Vector{Vector{Tuple{T,Int32,Int32,Int32}}}   # such edges for each worker, by the owner of v (see `owner`)
    rejected::Vector{Vector{Tuple{Int32,Int32,Int}}}     # (v, w, time) of the edges this worker rejected in the
                                                 # current iteration of a pass, by the owner of v (see `nextrejected!`)
    freecells::Vector{Int32}                     # the free simplex and vertex slots of this worker (see `newcell!`)
    freeverts::Vector{Int32}
    newsets::Vector{Vector{Int32}}               # surface sets a deferred split needs (see `edgegeo!`)
    entries::Vector{Tuple{Int32,Int32,Int,Int,Int}}   # candidates of a round (see `process!`): (number, hint, time of
                                                      # the preparation, first and last of its vertices in `reserved`)
    reserved::Vector{Int32}                      # the vertices of the cavities of the candidates of a round
    won::Vector{Bool}                            # per entry, whether it was selected (see `select!`)
    ndeferred::Base.RefValue{Int}                # `carry` holds deferred candidates after this many entries
    carry::Vector{Tuple{Int32,Int32,Int,Int,Int}}     # the candidates left to the next round, their vertices in `kept`
    kept::Vector{Int32}
    counts::Vector{Int}                          # operations of a pass by kind (see `process!`)
    serial::Base.RefValue{Bool}                  # the worker runs alone: it may grow the mesh arrays and advance the
                                                 # clock (see `newcell!`, `apply!`)
    deferred::Base.RefValue{Bool}                # the last operation needs a serial step first (see `defer!`)
    uniform::Base.RefValue{Bool}                 # C has a single cell tag and no ghost
    applicable::Base.RefValue{Int32}             # p of the last valid evaluation, 0 if none
    swapout::Base.RefValue{Bool}                 # the last split or collapse was rejected by a test after which
                                                 # Caplan swaps the edge out instead (see `swapout!`)
    inconsistent::Base.RefValue{Int}             # stars rejected by `connect!` (a bug if ever nonzero)
    outer::Base.RefValue{Bool}                   # `outer!` has completed ∂C and marked C
end

function Workspace(a::Adaptation{d,N,T}, n = 1) where {d,N,T}
    return Workspace{d,N,T}(Marks(), Marks(), Marks(), Int32[], BoundaryFacet[], Int32[], SVector{N,Int32}[], Int32[],
                            T[], T[], SVector{N,Int32}[], Int32[], Tuple{NTuple{d,Int32},Int32,Int32}[],
                            Marks(), Int32[], Tuple{Int32,T,T}[], zeros(T, length(a.surfaces)),
                            zeros(T, length(a.surfaces)), Int32[], Int32[], Tuple{T,Int32,Int32,Int32}[],
                            [Tuple{T,Int32,Int32,Int32}[] for _ in 1:n], [Tuple{Int32,Int32,Int}[] for _ in 1:n],
                            Int32[], Int32[], Vector{Int32}[], Tuple{Int32,Int32,Int,Int,Int}[], Int32[], Bool[],
                            Ref(0), Tuple{Int32,Int32,Int,Int,Int}[], Int32[], zeros(Int, 3), Ref(true), Ref(false),
                            Ref(false), Ref(zero(Int32)), Ref(false), Ref(0), Ref(false))
end

# reject a split or collapse at a test after which Caplan swaps the edge out instead (Alg. 3.4, lines 12–15, 18–21;
# Alg. 3.5, lines 22–26): the passes read `ws.swapout`, which the operators clear on entry
swapout!(ws::Workspace) = (ws.swapout[] = true; false)

# reject an operation that a worker of a parallel round cannot complete without a serial step (more slots, a new
# surface set); the round leaves its candidate to the next one (see `process!`)
defer!(ws::Workspace) = (ws.deferred[] = true; false)

"""
    Insertion{T}

Evaluation of the insertion of a star `B(p, ∂C)`. `valid`: every new real simplex is visible (Caplan eq. 3.4), no
simplex is repeated (Proposition 1, p. 49) and the volume of every cell tag and the measure of every surface are
conserved. `qmin`: worst quality of the new real simplices; `ℓmin`, `ℓmax`: extreme lengths of the edges at `p`;
`volume`: metric volume (Caplan eq. 2.14) and `count`: number of the new real simplices. Only `valid` is set when it is
false.
"""
struct Insertion{T}
    valid::Bool
    qmin::T
    ℓmin::T
    ℓmax::T
    volume::T
    count::Int
end

# ---------------------------------------------------------------------------------------------------------------------
# Slots: the only places where simplices and vertices are created and freed. Every worker takes slots from its own
# pool and returns them there, so that workers never share a free list; the mesh arrays grow only when a pool is empty

# n more free simplex slots for the worker; only serial code may grow the mesh arrays
function growcells!(ws::Workspace{d,N,T}, a::Adaptation, n) where {d,N,T}
    for _ in 1:n
        push!(a.cells, setindex(zero(SVector{N,Int32}), FREE, 1))
        push!(a.nbr, zero(SVector{N,Int32}))
        push!(a.tag, zero(Int32))
        push!(a.quality, T(NaN))
        push!(a.stamp, 0)
        push!(ws.freecells, length(a.cells))
    end
    return ws
end

# n more free vertex slots for the worker
function growvertices!(ws::Workspace{d,N,T}, a::Adaptation, n) where {d,N,T}
    for _ in 1:n
        push!(a.x, zero(SVector{d,T}))
        push!(a.M, zero(eltype(a.M)))
        push!(a.detM, zero(T))
        push!(a.bcell, zero(Int32))
        push!(a.geo, one(Int32))
        push!(a.vcell, zero(Int32))
        push!(a.frozen, false)
        push!(a.vtouch, 0)
        push!(ws.freeverts, length(a.x))
    end
    return ws
end

# whether the worker can apply the star evaluated last: a worker of a parallel round must take the new simplices from
# its pool, which then holds the slots of the cavity too
hasroom(ws::Workspace) = ws.serial[] || length(ws.freecells) + length(ws.cavity) >= length(ws.star)

# a slot for a new simplex (its contents are set by the caller)
function newcell!(ws::Workspace, a::Adaptation)
    isempty(ws.freecells) && growcells!(ws, a, 1)
    return pop!(ws.freecells)
end

function freecell!(ws::Workspace, a::Adaptation, k)
    a.cells[k] = setindex(a.cells[k], FREE, 1)
    push!(ws.freecells, k)
    return a
end

# the number `newvertex!` will return next
nextvertex(ws::Workspace, a::Adaptation) = isempty(ws.freeverts) ? Int32(length(a.x) + 1) : ws.freeverts[end]

# a new vertex; it is live once `apply!` has inserted a simplex containing it (until then, `vcell` is 0)
function newvertex!(ws::Workspace, a::Adaptation, x, M, bcell, geo, frozen)
    isempty(ws.freeverts) && growvertices!(ws, a, 1)
    v = pop!(ws.freeverts)
    a.x[v], a.M[v], a.detM[v], a.bcell[v], a.geo[v], a.vcell[v], a.frozen[v] = x, M, det(M), bcell, geo, 0, frozen
    return v
end

function freevertex!(ws::Workspace, a::Adaptation, v)
    a.vcell[v] = 0
    push!(ws.freeverts, v)
    return a
end

# ---------------------------------------------------------------------------------------------------------------------
# Cavities

# the simplices reachable from simplex k across facets opposite local vertices u with cross(u), into buf, in the order
# they are found; only up to the first simplex l with stop(l), which is then the last one
function march!(buf, ws::Workspace{d,N}, a::Adaptation, k, cross::F, stop::G = Returns(false)) where {d,N,F,G}
    empty!(buf)
    reset!(ws.visited, length(a.cells))
    mark!(ws.visited, k)
    push!(buf, k)
    stop(k) && return buf
    j = 1
    while j <= length(buf)
        c, n = a.cells[buf[j]], a.nbr[buf[j]]
        for i in 1:N
            (cross(c[i]) && !ismarked(ws.visited, n[i])) || continue
            mark!(ws.visited, n[i])
            push!(buf, n[i])
            stop(n[i]) && return buf
        end
        j += 1
    end
    return buf
end

"""
    ball!(buf, ws, a, v) -> buf

All live simplices containing vertex `v` (ghosts included), by marching from `vcell[v]` across the facets containing
`v`, i.e. those not opposite `v` (Caplan App. C, p. 130).
"""
ball!(buf, ws::Workspace, a::Adaptation, v) = march!(buf, ws, a, a.vcell[v], u -> u != v)

"""
    shell!(buf, ws, a, v, w, k = 0) -> buf

All simplices containing the edge `(v, w)`, by marching across the facets containing it from simplex `k` if it
contains the edge, else from the first one found in the ball of `v`. Empty if `(v, w)` is no edge. `buf` must not be
`ws.ball`.
"""
function shell!(buf, ws::Workspace, a::Adaptation, v, w, k = 0)
    buf === ws.ball && throw(ArgumentError("the shell cannot be built in the ball buffer"))
    seed = Int32(k)
    if !(1 <= k <= length(a.cells) && !isfree(a.cells[k]) && v in a.cells[k] && w in a.cells[k])
        a.vcell[v] == 0 && return empty!(buf)
        march!(ws.ball, ws, a, a.vcell[v], u -> u != v, l -> w in a.cells[l])   # the ball of v up to the edge
        seed = ws.ball[end]
        w in a.cells[seed] || return empty!(buf)
    end
    return march!(buf, ws, a, seed, u -> u != v && u != w)
end

# the surfaces (sorted indices into a.surfaces, in ws.set) of the boundary and interface facets that contain the edge
# (v, w), seen from the simplices ws.cavity, which must include the shell of the edge
function edgesurfaces!(ws::Workspace{d,N}, a::Adaptation, v, w) where {d,N}
    set = empty!(ws.set)
    for k in ws.cavity
        c = a.cells[k]
        v in c && w in c || continue
        for i in 1:N
            (c[i] == v || c[i] == w) && continue             # the facets opposite v or w do not contain the edge
            s = surfacekey(a.cells, a.nbr, a.tag, k, i)
            s === nothing && continue
            j = Int32(findfirst(==(s), a.surfaces)::Int)
            j in set || push!(set, j)
        end
    end
    # sorted once at the end: `insert!` at the front of an emptied vector allocates (in every other call)
    return sort!(set; alg = InsertionSort)
end

# call f(ℓ, v, w, k) once for every edge (v, w), v < w, with its length ℓ and a simplex k containing it (f must not use
# ws.ball or ws.vmarks), unless possible(l, L) is false for the end point lengths l <= L of the edge: then its length,
# whose logarithmic mean is the expensive part, is not computed. Only the edges from the vertices `vs`: each edge from
# its lower end point. With since >= 0, only the edges whose two end points were touched after time since (a superset
# of the edges whose shell changed after it), or with `both = false` one of them at least (a superset of the edges
# whose balls changed after it), each from its lower touched end point
function foreachedge(f::F, possible::G, ws::Workspace, a::Adaptation, since = -1, vs = eachindex(a.x);
                     both = true) where {F,G}
    touched(u) = since < 0 || a.vtouch[u] > since
    for v in vs
        (a.vcell[v] == 0 || !touched(v)) && continue
        reset!(ws.vmarks, length(a.x))
        for k in ball!(ws.ball, ws, a, v), w in a.cells[k]
            (w == 0 || w == v || ismarked(ws.vmarks, w)) && continue
            mark!(ws.vmarks, w)
            if w < v
                (both || touched(w)) && continue                # listed from w
            else
                both && !touched(w) && continue
            end
            l, L = endlengths(a.M[v], a.M[w], a.x[w] - a.x[v])
            possible(l, L) && f(edgelength(a.M[v], a.M[w], a.x[w] - a.x[v]), min(Int32(v), w), max(Int32(v), w), k)
        end
    end
    return nothing
end

"""
    cavity!(ws, a, v, w = v) -> ws.boundary

Collect the boundary `∂C` of the cavity `ws.cavity`, the ball of `v` (`w == v`) or the shell of the edge `(v, w)`: the
facets of its simplices opposite `v` or `w`, with the simplex behind them (Caplan's cache, p. 49). Every other facet
contains `v` (and `w`), so the simplex behind it is in the cavity: neither marks nor the outer simplices are needed,
which most evaluations reject before they use them. The local index of a facet in its outer simplex and the marks of
the simplices of `C` are set by `outer!`, which `evaluate` calls once the star is visible.
"""
function cavity!(ws::Workspace{d,N}, a::Adaptation, v, w = v) where {d,N}
    ws.applicable[] = 0
    ws.outer[] = false
    empty!(ws.boundary)
    t = a.tag[ws.cavity[1]]
    uniform = true
    for k in ws.cavity
        c, n = a.cells[k], a.nbr[k]
        uniform &= !isghost(c) && a.tag[k] == t
        for i in 1:N
            (c[i] == v || c[i] == w) && push!(ws.boundary, (; k, i = Int32(i), o = n[i], m = zero(Int32)))
        end
    end
    ws.uniform[] = uniform
    return ws.boundary
end

# the local index of every facet of ∂C in its outer simplex, and the marks of the simplices of C (see `cavity!`)
function outer!(ws::Workspace, a::Adaptation)
    ws.outer[] && return ws.boundary
    ws.outer[] = true
    for (b, f) in enumerate(ws.boundary)
        ws.boundary[b] = (; f.k, f.i, f.o, m = Int32(findfirst(==(f.k), a.nbr[f.o])::Int))
    end
    reset!(ws.incavity, length(a.cells))
    foreach(k -> mark!(ws.incavity, k), ws.cavity)
    return ws.boundary
end

# ---------------------------------------------------------------------------------------------------------------------
# Rejections remembered by a pass

# the time of the rejection of the edge (v, w) among the first n entries of the list r of rejections (v, w, time),
# sorted; -1 if it has none
function rejectiontime(r, n, v, w)
    j = searchsortedfirst(view(r, 1:n), (v, w, 0))
    return j <= n && r[j][1] == v && r[j][2] == w ? r[j][3] : -1
end

"""
    untouched(a, v, w, t) -> Bool

Whether the edge `(v, w)`, rejected at time `t >= 0`, provably has an unchanged shell since then, without building
it: every change of a simplex touches all its vertices (`a.vtouch`, set with the stamps), so a simplex of the shell
stamped after `t` would have touched both `v` and `w` after `t`. A simplex removed from the shell does too: `v` and `w`
stay on the boundary of its cavity, so the outer simplices there, and the new ones, are touched. For that reason the
edge also still exists. Valid only within a pass that removes no vertices (the split and swap passes): a removed
vertex lies inside its cavity and is not touched.
"""
untouched(a::Adaptation, v, w, t) = t >= 0 && (a.vtouch[v] <= t || a.vtouch[w] <= t)

"""
    isrejected(ws, a, t) -> Bool

Whether an operation on the edge with the cavity `ws.cavity` rejected at time `t` (-1: never, see `rejectiontime`) is
still rejected: no simplex of the cavity has changed since time `t` (its stamp, see CONTRIBUTING.md, "Data layout").
Then it would be rejected again, as long as the acceptance bounds have not widened: the evaluation depends only on the
simplices of `C`, the coordinates and metrics of their vertices, and the outer simplices of `∂C` (Proposition 1 too,
see `isunique`), whose replacement stamps the simplex of `C` next to them.
"""
isrejected(ws::Workspace, a::Adaptation, t) = t >= 0 && all(k -> a.stamp[k] <= t, ws.cavity)

# the worker of n that owns vertex v: it lists the candidate edges (v, w), v < w, of a pass and keeps their rejections
owner(v, n) = (v - 1) % n + 1

# record that the operation on the edge (v, w) is rejected at time t: now, or for the rest of the pass (`typemax(Int)`)
rejected!(ws::Workspace, a::Adaptation, v, w, t = a.clock[]) =
    push!(ws.rejected[owner(v, length(ws.rejected))], (Int32(v), Int32(w), t))

# merge the rejections after the first n (sorted) entries of the list r into them, sorted for `rejectiontime`, keeping
# the latest entry of every edge (edges not listed in an iteration keep their rejection)
function nextrejected!(r::Vector{Tuple{Int32,Int32,Int}}, n)
    m = length(r) - n
    sort!(view(r, n+1:n+m); alg = QuickSort)
    for t in n+1:n+m                                 # a copy of the new entries past the end
        push!(r, r[t])
    end
    i, j, l = n, n + 2m, n + m                       # backward merge: slot l is filled next
    while j > n + m
        if i >= 1 && r[i] > r[j]
            r[l] = r[i]
            i -= 1
        else
            r[l] = r[j]
            j -= 1
        end
        l -= 1
    end
    resize!(r, n + m)
    keep = 0
    for e in r
        keep > 0 && r[keep][1] == e[1] && r[keep][2] == e[2] && (r[keep] = e; continue)
        r[keep+=1] = e
    end
    return resize!(r, keep)
end

# ---------------------------------------------------------------------------------------------------------------------
# Evaluation of the insertion of B(p, ∂C), without modifying the mesh

# does the facet f of ∂C contain p
containsp(a, f::BoundaryFacet, p) = (c = a.cells[f.k]; p in c && c[f.i] != p)

"""
    star!(ws, a, p, xp, Mp = nothing; qmin = -Inf) -> Bool

Build the star `B(p, ∂C)` of the vertex `p` at `xp` (Caplan eq. 3.3): on every facet of `∂C` not containing `p`, the
simplex of `C` owning it with the opposite vertex replaced by `p`, with its tag. False as soon as a new real simplex
is not visible, i.e. has no positive volume (Caplan eq. 3.4), or would be made from a ghost (`p` beyond the boundary);
given the metric `Mp` of `p`, also as soon as one has a quality below `qmin` (Caplan eqs. 2.14, 2.17). Each simplex
is tested as soon as it is built, so that a rejected star is mostly built in part only.
"""
function star!(ws::Workspace{d,N,T}, a::Adaptation, p, xp, Mp = nothing; qmin = T(-Inf)) where {d,N,T}
    ws.applicable[] = 0                          # the star evaluated last is replaced
    empty!(ws.star)
    empty!(ws.startag)
    empty!(ws.starvol)
    empty!(ws.starquality)
    empty!(ws.starnbr)
    δp = Mp === nothing ? zero(T) : det(Mp)
    for (b, f) in enumerate(ws.boundary)
        containsp(a, f, p) && continue
        c = a.cells[f.k]
        new = setindex(c, p, f.i)
        vol, q = zero(T), T(NaN)
        if !isghost(new)
            isghost(c) && return false
            xs = map(v -> v == p ? xp : a.x[v], new)
            vol = volume(xs)
            normvolume(xs, vol) > VISTOL || return false
            if Mp !== nothing
                M, δ = elementmetric(map(v -> v == p ? Mp : a.M[v], new), map(v -> v == p ? δp : a.detM[v], new))
                q = quality(xs, M, δ, vol)
                q < qmin && return false
            end
        end
        push!(ws.star, new)
        push!(ws.startag, a.tag[f.k])
        push!(ws.starvol, vol)
        push!(ws.starquality, q)
        push!(ws.starnbr, setindex(zero(SVector{N,Int32}), Int32(b), f.i))
    end
    return true
end

"""
    isunique(ws, a, p) -> Bool

Proposition 1 (Caplan p. 49): no simplex of the star `B(p, ∂C)` is already in the remainder `R` of the ball of `p`
outside `C`. In a valid state, the vertices of a facet lie in exactly two simplices (invariant 3), so a simplex with
the vertices of the new simplex on the facet `f` of `∂C` is the outer simplex of `f`, and no two new simplices have
the same vertices: the test is whether the outer simplex of a facet is that facet joined to `p`. Needs `outer!`.
"""
isunique(ws::Workspace, a::Adaptation, p) = !any(f -> a.cells[f.o][f.m] == p, ws.boundary)

"""
    connect!(ws, a, p) -> Bool

Neighbors of the star across its facets containing `p` (`ws.starnbr`): another new simplex sharing the facet, or the
outer simplex of a facet of `∂C` containing `p`. Every such facet of `∂C` must be consumed exactly once (Caplan
p. 49). Otherwise the star is rejected and counted in `ws.inconsistent`: after Proposition 1 this cannot happen in a
valid state, so a nonzero count is a bug, but it must not abort an adaptation.
"""
function connect!(ws::Workspace{d,N}, a::Adaptation, p) where {d,N}
    # at most N - 1 facets per new simplex and one per facet of ∂C: a table at most half full
    n = max(1, (N - 1) * length(ws.star) + length(ws.boundary))
    mask = nextpow(2, 2n) - 1
    resize!(ws.facetkeys, mask + 1)
    reset!(ws.facetmarks, mask + 1)
    pending = 0                                  # facets not matched yet
    for (j, c) in enumerate(ws.star), i in 1:N
        c[i] == p && continue
        r = matchfacet!(ws, Tuple(facet(c, i)), Int32(j), Int32(i), mask)
        r == 0 && return inconsistent!(ws)
        pending += r
    end
    for (b, f) in enumerate(ws.boundary)
        containsp(a, f, p) || continue
        r = matchfacet!(ws, Tuple(facet(a.cells[f.k], f.i)), Int32(0), Int32(b), mask)
        r == 0 && return inconsistent!(ws)
        pending += r
    end
    return pending == 0 ? true : inconsistent!(ws)
end

inconsistent!(ws::Workspace) = (ws.inconsistent[] += 1; false)

const MATCHED = typemin(Int32)                   # table entry of a facet seen twice

# Enter the facet with vertex set `key` of new simplex j > 0 (local facet i) or of ∂C (j = 0, entry i) into the table;
# link it if its partner is there. Returns 1 if the facet waits for its partner, -1 if it found it, and 0 if this is
# a third facet with these vertices or the partner is a second facet of ∂C (see `connect!`).
function matchfacet!(ws::Workspace, key, j, i, mask)
    slot = facethash(key) & mask
    while ismarked(ws.facetmarks, slot + 1)
        k2, j2, i2 = ws.facetkeys[slot+1]
        if k2 == key
            (j2 == MATCHED || (j == 0 && j2 == 0)) && return 0
            j > 0 && (ws.starnbr[j] = setindex(ws.starnbr[j], j2 == 0 ? i2 : -j2, i))
            j2 > 0 && (ws.starnbr[j2] = setindex(ws.starnbr[j2], j == 0 ? i : -j, i2))
            ws.facetkeys[slot+1] = (key, MATCHED, zero(Int32))
            return -1
        end
        slot = (slot + 1) & mask
    end
    mark!(ws.facetmarks, slot + 1)
    ws.facetkeys[slot+1] = (key, j, i)
    return 1
end

# multiplicative hash of a sorted vertex set
function facethash(key)
    h = 0x811c9dc5
    for v in key
        h = (h ⊻ (v % UInt32)) * 0x01000193
    end
    return Int(h ⊻ (h >> 15))
end

# add the change v of the volume of cell tag t
function addvolume!(list, t, v)
    j = findfirst(e -> e[1] == t, list)
    j === nothing ? push!(list, (t, v, abs(v))) : (list[j] = (t, list[j][2] + v, list[j][3] + abs(v)))
    return list
end

# add the change μ of the measure of surface s; false if s is not a surface of the input
function addsurface!(ws, a, s, μ)
    j = findfirst(==(s), a.surfaces)
    j === nothing && return false
    ws.surfchange[j] += μ
    ws.surfscale[j] += abs(μ)
    return true
end

"""
    conserves(ws, a, p, xp) -> Bool

Geometric fidelity of the insertion: the real volume removed equals the volume inserted per cell tag, and the measure
of every surface (boundary tag or cell tag interface) is unchanged, up to the relative tolerance `GEOTOL`. This keeps
planar boundaries and interfaces exact; where a cavity touches a curved surface, `fits` replaces part of it. Needs
`connect!`. Only facets containing `p` or inside `C` change: the facets of `∂C` without `p` keep both sides.
"""
function conserves(ws::Workspace{d,N,T}, a::Adaptation, p, xp) where {d,N,T}
    # one cell tag without ghosts: a valid star fills C exactly, and no surface facet changes
    ws.uniform[] && return true
    fill!(ws.surfchange, zero(T))
    fill!(ws.surfscale, zero(T))
    empty!(ws.tagvolume)
    half = one(T) / 2                            # facets inside C and B are seen from both sides
    for k in ws.cavity
        c = a.cells[k]
        isghost(c) || addvolume!(ws.tagvolume, a.tag[k], -volume(a.x[c]))
        for i in 1:N
            l = a.nbr[k][i]
            inside = ismarked(ws.incavity, l)
            inside || (p in c && c[i] != p) || continue
            s = surfacebetween(a.tag[k], isghost(c), a.tag[l], isghost(a.cells[l]))
            s === nothing && continue
            addsurface!(ws, a, s, -(inside ? half : one(T)) * simplexmeasure(a.x[deleteat(c, i)]))
        end
    end
    for (j, c) in enumerate(ws.star)
        g = isghost(c)
        g || addvolume!(ws.tagvolume, ws.startag[j], ws.starvol[j])
        for i in 1:N
            c[i] == p && continue
            r = ws.starnbr[j][i]
            o = r > 0 ? ws.boundary[r].o : Int32(0)
            tb, gb = r < 0 ? (ws.startag[-r], isghost(ws.star[-r])) : (a.tag[o], isghost(a.cells[o]))
            s = surfacebetween(ws.startag[j], g, tb, gb)
            s === nothing && continue
            μ = (r < 0 ? half : one(T)) * simplexmeasure(map(v -> v == p ? xp : a.x[v], deleteat(c, i)))
            addsurface!(ws, a, s, μ) || return false
        end
    end
    # the volume changes to test (none where a curved surface moves), or nothing if the geometry rejects (see `fits`)
    tagvolume = fits(a.geometry, ws, a, p, xp)
    tagvolume === nothing && return false
    all(e -> abs(e[2]) <= GEOTOL * e[3], tagvolume) || return false
    return all(j -> abs(ws.surfchange[j]) <= GEOTOL * ws.surfscale[j], eachindex(ws.surfchange))
end

# shortest and longest edge from vertex p at xp with metric Mp to the other vertices of the simplices cs
function edgerange(ws::Workspace{d,N,T}, a::Adaptation, cs, p, xp, Mp) where {d,N,T}
    ℓmin, ℓmax = T(Inf), zero(T)
    reset!(ws.vmarks, length(a.x))
    for c in cs, q in c
        (q == p || q == 0 || ismarked(ws.vmarks, q)) && continue
        mark!(ws.vmarks, q)
        ℓ = edgelength(Mp, a.M[q], a.x[q] - xp)
        ℓmin, ℓmax = min(ℓmin, ℓ), max(ℓmax, ℓ)
    end
    return ℓmin, ℓmax
end

"""
    evaluate(ws, a, p, xp, Mp; qmin = -Inf) -> Insertion

Evaluate the insertion of the star `B(p, ∂C)` for the cavity `ws.cavity` (prepared by `cavity!`) and the re-insertion
vertex `p` at `xp` with metric `Mp`, without modifying the mesh. `p` may be an existing vertex (then its coordinates
and metric are taken from `xp`, `Mp`) or `nextvertex(ws, a)`. A new simplex of a quality below `qmin` makes the
insertion invalid; this cheap test comes with visibility, as each new simplex is built (see `star!`), before
Proposition 1, the matching and conservation, since it rejects most candidates of a pass. After a valid evaluation,
`apply!(ws, a, p)` performs the insertion.
"""
function evaluate(ws::Workspace{d,N,T}, a::Adaptation, p, xp, Mp; qmin = T(-Inf)) where {d,N,T}
    ws.applicable[] = 0
    invalid = Insertion(false, T(NaN), T(NaN), T(NaN), T(NaN), 0)
    star!(ws, a, p, xp, Mp; qmin) || return invalid
    outer!(ws, a)
    isunique(ws, a, p) && connect!(ws, a, p) && conserves(ws, a, p, xp) || return invalid
    q, volume, count = T(Inf), zero(T), 0
    δp = det(Mp)
    for (j, c) in enumerate(ws.star)
        isghost(c) && continue
        q = min(q, ws.starquality[j])
        volume += sqrt(maximum(map(v -> v == p ? δp : a.detM[v], c))) * ws.starvol[j]     # (Caplan eq. 2.14)
        count += 1
    end
    ℓmin, ℓmax = edgerange(ws, a, ws.star, p, xp, Mp)
    ws.applicable[] = p
    return Insertion(true, q, ℓmin, ℓmax, volume, count)
end

# ---------------------------------------------------------------------------------------------------------------------
# Application

# every vertex of the simplex c, which changed at time t, is touched at t (the ghost vertex is not a slot)
touch!(a::Adaptation, c, t) = foreach(v -> v == 0 || (a.vtouch[v] = t), c)

"""
    apply!(ws, a, p)

Replace the cavity by the star evaluated last for `p` (CONTRIBUTING.md, "Orientation", "Tags through operators"): the
simplices of `C` are freed, the new ones take their neighbors from `ws.starnbr`, `vcell` is updated and the vertices
inside `C` (other than `p`) are freed. A new vertex `p` must have been created by `newvertex!` before. Coordinates and
metric of `p` are left to the caller. The new simplices and the outer simplices of `∂C` are stamped.
"""
function apply!(ws::Workspace{d,N}, a::Adaptation, p) where {d,N}
    ws.applicable[] == p || error("apply! needs a valid evaluation of the insertion of vertex $p")
    ws.applicable[] = 0
    t = ws.serial[] ? (a.clock[] += 1) : a.clock[]             # a round has one time (see `process!`)
    # vertices inside C: on no facet of ∂C
    reset!(ws.vmarks, length(a.x))
    for f in ws.boundary, v in deleteat(a.cells[f.k], f.i)
        v == 0 || mark!(ws.vmarks, v)
    end
    removed = empty!(ws.removed)
    for k in ws.cavity, v in a.cells[k]
        (v == 0 || v == p || ismarked(ws.vmarks, v)) && continue
        mark!(ws.vmarks, v)
        push!(removed, v)
    end
    # the outer simplices keep the vertices of ∂C; vertices of new real simplices get one of those below
    for f in ws.boundary
        isghost(a.cells[f.o]) && continue
        foreach(v -> a.vcell[v] = f.o, deleteat(a.cells[f.k], f.i))
    end
    foreach(k -> freecell!(ws, a, k), ws.cavity)
    empty!(ws.slots)
    foreach(_ -> push!(ws.slots, newcell!(ws, a)), ws.star)
    for (j, c) in enumerate(ws.star)
        k = ws.slots[j]
        a.cells[k] = c
        a.tag[k] = ws.startag[j]
        a.quality[k] = ws.starquality[j]
        a.stamp[k] = t
        touch!(a, c, t)
        a.nbr[k] = map(r -> r < 0 ? ws.slots[-r] : ws.boundary[r].o, ws.starnbr[j])
        for r in ws.starnbr[j]
            r > 0 || continue
            f = ws.boundary[r]
            a.nbr[f.o] = setindex(a.nbr[f.o], k, f.m)
            a.stamp[f.o] = t                                        # a neighbor replaced
            touch!(a, a.cells[f.o], t)
        end
        isghost(c) || foreach(v -> a.vcell[v] = k, c)
    end
    foreach(v -> freevertex!(ws, a, v), removed)
    return a
end

"""
    relocate!(ws, a, p, x, M, k)

Move vertex `p` to `x` with metric `M` and background simplex `k` after a valid evaluation of its ball `ws.cavity`
re-inserted from `p` at `x` (`evaluate`, or `moveball!` for a ball of one cell tag without ghosts): vertex smoothing,
which leaves the topology unchanged (Caplan Alg. 3.1). The simplices of the ball get the qualities of the evaluation
(the star of a ball has one simplex per simplex of the ball, in the same order) and are stamped.
"""
function relocate!(ws::Workspace, a::Adaptation, p, x, M, k)
    ws.applicable[] == p || error("relocate! needs a valid evaluation of the move of vertex $p")
    ws.applicable[] = 0
    a.x[p], a.M[p], a.detM[p], a.bcell[p] = x, M, det(M), k
    t = ws.serial[] ? (a.clock[] += 1) : a.clock[]             # a round has one time (see `process!`)
    for (j, l) in enumerate(ws.cavity)
        isghost(a.cells[l]) || (a.quality[l] = ws.starquality[j])
        a.stamp[l] = t
        touch!(a, a.cells[l], t)
    end
    return a
end
