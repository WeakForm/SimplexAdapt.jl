# Parallel passes: every worker lists the candidates of a pass that it owns, and the candidates are processed in
# rounds. The workers prepare the candidates of a round concurrently, a serial step selects in order those whose
# cavities share no vertex with an earlier selected one, and the workers apply these concurrently. Design:
# CONTRIBUTING.md, "Parallel adaptation".

const DEFER = -1                 # `commit` result: leave the candidate to the next round
const ROUNDSIZE = 64             # candidates per worker and round

"""
    Workers(a, n = Threads.nthreads())
    Workers(ws::Workspace)

The workspaces of `n` workers on the adaptation `a`, the candidate lists of a pass, one per worker, the rejections a
pass remembers, by the owner of the edge (see `owner`, `isrejected`), and the vertices taken by the selected candidates
of a round (see `process!`). With one worker, a pass processes its candidates one after the other, in order.
"""
struct Workers{d,N,T}
    ws::Vector{Workspace{d,N,T}}
    edges::Vector{Tuple{T,Int32,Int32,Int32}}    # the candidate edges of a pass (see `candidates!`)
    order::Vector{Int32}                         # the vertices of a smoothing pass (see `vertexlists!`)
    lists::Vector{UnitRange{Int}}                # the candidates of every worker, in order
    cursor::Vector{Int}                          # per list, the first candidate not yet in a round
    fresh::Vector{Int32}                         # the new candidates of a round
    carried::Vector{Tuple{Int32,Int32}}          # the candidates left by the last round: (worker, entry of its carry)
    winners::Vector{Tuple{Int32,Int32}}          # the selected candidates of a round: (worker, entry)
    rejected::Vector{Vector{Tuple{Int32,Int32,Int}}}    # (v, w, time) of the edges a pass rejected, per owner
    old::Vector{Int}                             # per owner, the rejections before the current iteration (sorted)
    taken::Marks                                 # the vertices of the cavities selected in a round
    written::Marks                               # with `debug`, the outer simplices the operations of a round changed
    round::Base.RefValue{Int}                    # number of rounds so far
    slack::Base.RefValue{Int}                    # free simplex slots per candidate a worker holds before a round
end

function Workers(ws::Workspace{d,N,T}) where {d,N,T}
    return Workers{d,N,T}([ws], Tuple{T,Int32,Int32,Int32}[], Int32[], [1:0], [1], Int32[], Tuple{Int32,Int32}[],
                          Tuple{Int32,Int32}[], [Tuple{Int32,Int32,Int}[]], [0], Marks(), Marks(), Ref(0), Ref(4N))
end

function Workers(a::Adaptation, n = Threads.nthreads())
    n >= 1 || throw(ArgumentError("the number of workers must be at least 1, got $n"))
    wk = Workers(Workspace(a))
    foreach(_ -> push!(wk.ws, Workspace(a)), 2:n)
    for _ in 2:n
        push!(wk.lists, 1:0)
        push!(wk.cursor, 1)
        push!(wk.rejected, eltype(wk.rejected)())
        push!(wk.old, 0)
    end
    for ws in wk.ws, _ in 2:n
        push!(ws.outbox, eltype(ws.outbox)())
        push!(ws.rejected, eltype(ws.rejected)())
    end
    return wk
end

# f(w) for every worker w, concurrently
function foreachworker(f::F, wk::Workers) where {F}
    length(wk.ws) == 1 && return f(1)
    Threads.@threads for w in eachindex(wk.ws)
        f(w)
    end
    return nothing
end

# the w-th of n parts of 1:m
chunk(w, m, n) = (w - 1) * m ÷ n + 1:w * m ÷ n

# shortest and longest edge and worst simplex quality of the mesh (see `extremes`), from a part per worker
function extremes(wk::Workers{d,N,T}, a::Adaptation) where {d,N,T}
    length(wk.ws) == 1 && return extremes(a)
    parts = Vector{@NamedTuple{ℓmin::T, ℓmax::T, qmin::T}}(undef, length(wk.ws))
    foreachworker(w -> parts[w] = extremes(a, chunk(w, length(a.cells), length(wk.ws))), wk)
    return (; ℓmin = minimum(e -> e.ℓmin, parts), ℓmax = maximum(e -> e.ℓmax, parts),
            qmin = minimum(e -> e.qmin, parts))
end

# forget the rejections of the last pass
function forget!(wk::Workers)
    foreach(empty!, wk.rejected)
    fill!(wk.old, 0)
    return wk
end

# the time of the rejection of the edge (v, w) before the current iteration of a pass, -1 if none
function rejectiontime(wk::Workers, v, w)
    u = owner(v, length(wk.ws))
    return rejectiontime(wk.rejected[u], wk.old[u], v, w)
end

# merge the rejections of the workers in the current iteration of a pass into those of the owners of the edges
function nextrejected!(wk::Workers)
    foreachworker(wk) do u
        foreach(ws -> append!(wk.rejected[u], ws.rejected[u]), wk.ws)
        nextrejected!(wk.rejected[u], wk.old[u])
        wk.old[u] = length(wk.rejected[u])
    end
    foreach(ws -> foreach(empty!, ws.rejected), wk.ws)
    return wk
end

# a mix of the bits of (v, w) (the finalizer of SplitMix64), to scatter candidates over the mesh
function scramble(v, w)
    x = UInt64(v) << 32 | UInt64(w)
    x = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27)) * 0x94d049bb133111eb
    return x ⊻ (x >> 31)
end

"""
    candidates!(wk, rev, class) -> edges

The candidates `(key, v, w, k)` of a pass from the lists `ws.edges` of the workers, each sorted by the key (`rev`:
largest first) for one worker; for several, in the order of the classes `class(key)` (monotone in the key) and within a
class scattered over the mesh, so that the candidates of a round seldom share vertices (see `process!`): sorted lists
put neighbors next to each other, such as the edges of one bad simplex. Sets `wk.lists` to the ranges of the lists in
`edges`.
"""
function candidates!(wk::Workers, rev, class::F) where {F}
    if length(wk.ws) == 1
        edges = sort!(only(wk.ws).edges; alg = QuickSort, rev)
        wk.lists[1] = eachindex(edges)
        return edges
    end
    foreachworker(wk) do w
        sort!(wk.ws[w].edges; alg = QuickSort, by = e -> (class(e[1]), scramble(e[2], e[3])))
    end
    n = 0
    for (w, ws) in enumerate(wk.ws)
        wk.lists[w] = n+1:n+length(ws.edges)
        n += length(ws.edges)
    end
    resize!(wk.edges, n)
    foreachworker(w -> copyto!(wk.edges, first(wk.lists[w]), wk.ws[w].edges, 1, length(wk.lists[w])), wk)
    return wk.edges
end

# the vertex slots of every worker (see `owner`) as the candidates of a smoothing pass, for several workers scattered
# over the mesh (see `candidates!`); sets `wk.lists`
function vertexlists!(wk::Workers, a::Adaptation)
    nw, nv = length(wk.ws), length(a.x)
    resize!(wk.order, nv)
    n = 0
    for w in 1:nw
        wk.lists[w] = n+1:n+length(w:nw:nv)
        n += length(w:nw:nv)
    end
    foreachworker(wk) do w
        order = copyto!(view(wk.order, wk.lists[w]), w:nw:nv)
        nw == 1 || sort!(order; by = p -> scramble(p, p))
    end
    return wk.order
end

"""
    process!(prepare, commit, wk, a; debug = false) -> counts

Process the candidates of a pass in the lists `wk.lists`, each in order. `prepare(ws, i)` decides on the current mesh
whether candidate `i` needs an operation: 0 if not, else a positive hint for it (a simplex of its cavity), with its
cavity in `ws.cavity` (needed only if `!ws.serial[]`). `commit(ws, i, hint)` performs the operation and returns its
kind, 1 to 3, which is counted, 0 if it was rejected, or `DEFER` (see `defer!`). With `debug`, the state is checked
after every operation.

With one worker, every candidate is committed right after its preparation. With more, the candidates go in rounds of
up to `ROUNDSIZE` per worker: those left by the last round, and new ones taken from the lists in turn. The workers
prepare them on the mesh at the start of the round, concurrently, each every `nw`-th of them; a serial step selects, in
order (left ones first), those whose cavities share no vertex with the cavity of a candidate selected before; the
workers commit the selected ones concurrently, in equal shares, and leave the others to the next round. A candidate
left over keeps its preparation while no vertex of its cavity is touched. The selected candidates have disjoint
cavities, and outer simplices of `∂C` too: an outer simplex has `d ≥ 2` vertices on its facet of `∂C`, or `d - 1` and
the ghost vertex, which in 2D needs the ghosts next to a cavity listed with it (see `prepared!`). So their operations
neither see nor touch each other's simplices, except for touching the vertex of an outer simplex opposite `∂C` (with
the same time). Every change of a round has the time of the round (see `apply!`), and rejections made in the
preparation that of the round before. The result is deterministic for a fixed number of workers.
"""
function process!(prepare::F, commit::G, wk::Workers, a::Adaptation; debug = false) where {F,G}
    foreach(ws -> fill!(ws.counts, 0), wk.ws)
    if length(wk.ws) == 1
        ws = only(wk.ws)
        for i in only(wk.lists)
            hint = prepare(ws, Int32(i))
            hint == 0 && continue
            count!(ws, commit(ws, Int32(i), hint)) && debug && check(a)
        end
        return ntuple(c -> ws.counts[c], 3)
    end
    foreach(ws -> ws.serial[] = false, wk.ws)
    wk.cursor .= first.(wk.lists)
    empty!(wk.carried)
    barrier, n = Barrier(length(wk.ws)), Ref(0)
    # a thread per worker, unless there are more workers than threads or `adapt` runs within threads already
    if length(wk.ws) <= Threads.nthreads() && ccall(:jl_in_threaded_region, Cint, ()) == 0
        Threads.@threads :static for w in eachindex(wk.ws)
            rounds!(prepare, commit, wk, w, a, barrier, n, debug)
        end
    else                                                             # workers that share threads take turns
        @sync for w in eachindex(wk.ws)
            Threads.@spawn rounds!(prepare, commit, wk, w, a, barrier, n, debug)
        end
    end
    foreach(ws -> ws.serial[] = true, wk.ws)
    return ntuple(c -> sum(ws -> ws.counts[c], wk.ws), 3)
end

# the rounds of a pass (see `process!`) on worker w, one task per worker: worker 1 does the serial steps, between
# barriers; n[] is the number of candidates of the current round
function rounds!(prepare::F, commit::G, wk::Workers, w, a::Adaptation, barrier, n, debug) where {F,G}
    nw = length(wk.ws)
    try
        while true
            if w == 1
                admit!(wk, ROUNDSIZE * nw - length(wk.carried))
                n[] = length(wk.carried) + length(wk.fresh)          # the candidates of the round, in order
                n[] > 0 && (wk.round[] += 1; prepareround!(wk, a, cld(n[], nw)))
            end
            wait!(barrier)
            n[] == 0 && return
            prepareall!(prepare, wk, w, a, w:nw:n[])
            wait!(barrier)
            w == 1 && (select!(wk, a, n[]); a.clock[] += 1)       # the time of the changes of this round
            wait!(barrier)
            if !debug
                commitround!(commit, wk, w, a)
            elseif w == 1                                            # one after the other, checked after each
                reset!(wk.written, length(a.cells))
                foreach(u -> commitround!(commit, wk, u, a; debug), 1:nw)
            end
            wait!(barrier)
            w == 1 && carryover!(wk, n[])
        end
    catch
        abort!(barrier)
        rethrow()
    end
end

# the candidates left to the next round: those of the n of this round that were not selected, in order, then the
# deferred ones
function carryover!(wk::Workers, n)
    nw = length(wk.ws)
    empty!(wk.carried)
    for p in 1:n
        w, j = (p - 1) % nw + 1, (p - 1) ÷ nw + 1
        wk.ws[w].won[j] || push!(wk.carried, (Int32(w), wk.ws[w].carryat[j]))
    end
    for (w, ws) in enumerate(wk.ws), j in ws.ndeferred[]+1:length(ws.carry)
        push!(wk.carried, (Int32(w), Int32(j)))
    end
    return wk
end

"""
    Barrier(n)

A barrier for the `n` tasks of the workers of a pass: `wait!` returns once all have arrived. A waiting task spins for a
while (rounds are short) and then sleeps until the last one arrives, so that workers that share a thread, or whose
threads the system suspends, do not keep the others spinning. If one task fails, `abort!` makes the others fail too
instead of waiting for it.
"""
struct Barrier
    arrived::Threads.Atomic{Int}
    generation::Threads.Atomic{Int}
    aborted::Threads.Atomic{Bool}
    sleeping::Threads.Condition
    n::Int
end
Barrier(n) = Barrier(Threads.Atomic{Int}(0), Threads.Atomic{Int}(0), Threads.Atomic{Bool}(false), Threads.Condition(),
                     n)

const SPINS = 10_000             # tests of a barrier before a waiting task sleeps

function wait!(b::Barrier)
    g = b.generation[]
    if Threads.atomic_add!(b.arrived, 1) == b.n - 1                 # the last one releases the others
        b.arrived[] = 0
        @lock b.sleeping begin
            b.generation[] = g + 1
            notify(b.sleeping)
        end
        return b
    end
    for _ in 1:SPINS
        b.generation[] == g || return b
        b.aborted[] && error("a worker of the pass failed")
        ccall(:jl_cpu_pause, Cvoid, ())
    end
    @lock b.sleeping while b.generation[] == g
        b.aborted[] && error("a worker of the pass failed")
        wait(b.sleeping)
    end
    return b
end

abort!(b::Barrier) = (b.aborted[] = true; @lock(b.sleeping, notify(b.sleeping)); b)


# up to m new candidates for a round in `wk.fresh`, taken from the lists in turn
function admit!(wk::Workers, m)
    empty!(wk.fresh)
    while length(wk.fresh) < m
        left = count(u -> wk.cursor[u] <= last(wk.lists[u]), eachindex(wk.lists))
        left == 0 && break
        share = cld(m - length(wk.fresh), left)
        for u in eachindex(wk.lists)
            k = min(share, last(wk.lists[u]) - wk.cursor[u] + 1, m - length(wk.fresh))
            k > 0 || continue
            append!(wk.fresh, wk.cursor[u]:wk.cursor[u] + k - 1)
            wk.cursor[u] += k
        end
    end
    return wk.fresh
end
# count the result c of a commit; whether it was an operation
function count!(ws::Workspace, c)
    c > 0 && (ws.counts[c] += 1)
    return c > 0
end

# the serial step before a round in which every worker commits at most m candidates: the surface sets the deferred
# splits need, and free slots for every candidate of a worker
function prepareround!(wk::Workers, a::Adaptation, m)
    short = false                                                    # a worker may have run out of slots
    for ws in wk.ws
        short |= ws.deferred[] && isempty(ws.newsets)                # (else, the deferral may be for a set only)
        for set in ws.newsets
            set in a.geosets || push!(a.geosets, set)
        end
        empty!(ws.newsets)
        ws.deferred[] = false
    end
    short && (wk.slack[] *= 2)
    for ws in wk.ws
        k = m
        growcells!(ws, a, max(0, wk.slack[] * k - length(ws.freecells)))
        growvertices!(ws, a, max(0, k - length(ws.freeverts)))       # an operation creates at most one vertex
    end
    return wk
end

# the candidates at the positions ps of a round for worker w, one entry each: those left by the last round
# (`wk.carried`), then the new ones (`wk.fresh`); each is prepared, unless its preparation still holds, and lists the
# vertices of its cavity
function prepareall!(prepare::F, wk::Workers, w, a::Adaptation, ps) where {F}
    ws = wk.ws[w]
    empty!(ws.entries)
    empty!(ws.reserved)
    for p in ps
        if p > length(wk.carried)
            prepared!(prepare, ws, a, wk.fresh[p-length(wk.carried)])
            continue
        end
        (u, j) = wk.carried[p]
        src = wk.ws[u]
        (i, hint, t, first, last) = src.carry[j]
        if all(l -> a.vtouch[src.kept[l]] <= t, first:last)         # no simplex of the cavity changed since time t
            append!(ws.reserved, view(src.kept, first:last))
            push!(ws.entries, (i, hint, t, length(ws.reserved) - (last - first), length(ws.reserved)))
        else
            prepared!(prepare, ws, a, i)
        end
    end
    return ws
end

# prepare candidate i and list the vertices of its cavity (none if it needs no operation: hint 0). In 2D also those of
# the ghosts next to its ghosts: a ghost facet has a single real vertex, so two cavities without a common vertex could
# share such an outer ghost (see `process!`)
function prepared!(prepare::F, ws::Workspace{d}, a::Adaptation, i) where {F,d}
    hint = prepare(ws, i)
    first = length(ws.reserved) + 1
    hint == 0 && (push!(ws.entries, (i, Int32(0), a.clock[], first, first - 1)); return ws)
    reset!(ws.vmarks, length(a.x))
    for l in ws.cavity
        reserve!(ws, a.cells[l])
        d == 2 && isghost(a.cells[l]) && foreach(o -> reserve!(ws, a.cells[o]), a.nbr[l])
    end
    push!(ws.entries, (i, Int32(hint), a.clock[], first, length(ws.reserved)))
    return ws
end

# list the vertices of the simplex c that are not listed yet
function reserve!(ws::Workspace, c)
    for v in c
        (v == 0 || ismarked(ws.vmarks, v)) && continue
        mark!(ws.vmarks, v)
        push!(ws.reserved, v)
    end
    return ws
end

# select the n candidates of a round, in order (position p is entry (p - 1) ÷ nw + 1 of worker (p - 1) % nw + 1), whose
# cavities share no vertex with that of a candidate selected before; the winners go to `wk.winners` as (worker, entry).
# A candidate that needs no operation is done (selected, but not a winner)
function select!(wk::Workers, a::Adaptation, n)
    reset!(wk.taken, length(a.x))
    empty!(wk.winners)
    foreach(ws -> resize!(ws.won, length(ws.entries)), wk.ws)
    nw = length(wk.ws)
    for p in 1:n
        w, j = (p - 1) % nw + 1, (p - 1) ÷ nw + 1
        ws = wk.ws[w]
        (_, hint, _, first, last) = ws.entries[j]
        ws.won[j] = !any(l -> ismarked(wk.taken, ws.reserved[l]), first:last)
        (ws.won[j] && hint != 0) || continue
        foreach(l -> mark!(wk.taken, ws.reserved[l]), first:last)
        push!(wk.winners, (Int32(w), Int32(j)))
    end
    return wk
end

# worker w commits every nw-th winner of a round, so that the workers share them evenly, and leaves the candidates it
# prepared that were not selected (at `ws.carryat`), then the deferred ones it committed, with the vertices of their
# cavities, to the next round. Afterwards, `ws.deferred` tells whether an operation was deferred
function commitround!(commit::G, wk::Workers, w, a::Adaptation; debug = false) where {G}
    ws = wk.ws[w]
    empty!(ws.carry)
    empty!(ws.kept)
    resize!(ws.carryat, length(ws.entries))
    for j in eachindex(ws.entries)
        ws.won[j] && continue
        carry!(ws, ws, j)
        ws.carryat[j] = length(ws.carry)
    end
    ws.ndeferred[] = length(ws.carry)
    for n in w:length(wk.ws):length(wk.winners)
        (u, j) = wk.winners[n]
        (i, hint) = wk.ws[u].entries[j]
        ws.deferred[] = false
        c = commit(ws, i, hint)
        if c != DEFER && !ws.deferred[]
            count!(ws, c) && debug && (check(a); disjoint!(wk, ws, a))
            continue
        end
        carry!(ws, wk.ws[u], j)
    end
    ws.deferred[] = length(ws.carry) > ws.ndeferred[]
    return ws
end

# with `debug`, after an operation of a round (one after the other): no outer simplex it changed was changed by another
# operation of the round (see `process!`)
function disjoint!(wk::Workers, ws::Workspace, a::Adaptation)
    reset!(ws.visited, length(a.cells))
    for f in ws.boundary
        (a.stamp[f.o] == a.clock[] && !ismarked(ws.visited, f.o)) || continue          # changed by this operation
        mark!(ws.visited, f.o)
        ismarked(wk.written, f.o) && error("invalid round: two operations changed the outer simplex $(f.o)")
        mark!(wk.written, f.o)
    end
    return wk
end

# leave entry j of worker src, with the vertices of its cavity, to the next round
function carry!(ws::Workspace, src::Workspace, j)
    (i, hint, t, first, last) = src.entries[j]
    append!(ws.kept, view(src.reserved, first:last))
    push!(ws.carry, (i, hint, t, length(ws.kept) - (last - first), length(ws.kept)))
    return ws
end
