# The schedule of the operators (Caplan Sect. 3.4 and Alg. 3.6, pp. 52–58) and its statistics. Design:
# CONTRIBUTING.md, "Method".

"""
    PassStats

One pass of the schedule: its `stage` (1 or 2 of Caplan Alg. 3.6), `operator` (`:collapse`, `:split`, `:swap` or
`:smooth`), `target` (the edge length above which edges are split, the quality below which simplices are improved by
swaps, `NaN` for the others), the number of accepted `operations`, the `swapouts` (edges swapped since their split or
collapse was rejected), the `time` in seconds and the number of `cells` after the pass.
"""
struct PassStats
    stage::Int
    operator::Symbol
    target::Float64
    operations::Int
    swapouts::Int
    time::Float64
    cells::Int
end

"""
    AdaptStats

Statistics of one adaptation: `passes`, a vector of `PassStats` in the order of the schedule, and `inconsistent`, the
number of stars rejected since their facets could not be matched (a bug if nonzero; see `connect!`).
"""
struct AdaptStats
    passes::Vector{PassStats}
    inconsistent::Int
end

function Base.show(io::IO, ::MIME"text/plain", s::AdaptStats)
    total = sum(p -> p.time, s.passes; init = 0.0)
    println(io, "AdaptStats: ", length(s.passes), " passes in ", round(total; digits = 3), " s, ", s.inconsistent,
            " inconsistent stars")
    print(io, " stage  operator  target  operations  swapouts  time [s]     cells")
    for p in s.passes
        target = isnan(p.target) ? "" : string(round(p.target; digits = 3))
        print(io, "\n", lpad(p.stage, 6), "  ", rpad(p.operator, 8), lpad(target, 8), lpad(p.operations, 12),
              lpad(p.swapouts, 10), lpad(round(p.time; digits = 3), 10), lpad(p.cells, 10))
    end
end

# number of real simplices
ncells(a::Adaptation) = count(c -> !isfree(c) && !isghost(c), a.cells)

"""
    adapt!(wk, a; ℓ0 = 2, fdof = (d == 4 ? √2 : Inf), swapout = true, qsplit = 0.2, qcollapse = 0.2, ℓmax = Inf,
           debug = false) -> AdaptStats

Adapt the mesh of `a` to its metric field by the schedule of Caplan Alg. 3.6: two stages, each done twice, of
collapses, splits of the edges longer than `ℓ0` (first stage) and `√2` (second stage), swaps targeting simplices of
quality below 0.4 (until no change) and 0.8 (one iteration), and smoothing. Unlike Alg. 3.6, the 0.8 swaps run one
iteration instead of five and the last pass of both swaps (lines 20–22) is left out (see CONTRIBUTING.md, "Deviations
from the thesis"). `fdof` is the DOF control factor of splits (Caplan p. 53–54); with `swapout`, rejected splits and
collapses fall back to edge swaps (Caplan p. 53). Splits and collapses must not create simplices of quality below the
worst quality of the mesh at the start of the pass (Caplan Alg. 3.4, 3.5) or `qsplit` and `qcollapse`, whichever is
lower: Caplan's floor alone (`Inf`) blocks the refinement of meshes of uniform quality such as Kuhn meshes. `ℓmax`
bounds the new edges of collapses (see `collapseedge!`). The passes run on the workers `wk` (`Workers`, or one
`Workspace`; see `process!`). `debug = :passes` checks the state after every pass, `debug = true` after every
operation as well.
"""
function adapt!(wk::Workers, a::Adaptation{d,N,T}; ℓ0 = 2, fdof = d == 4 ? sqrt(T(2)) : T(Inf), swapout = true,
                qsplit = T(0.2), qcollapse = T(0.2), ℓmax = T(Inf), debug = false) where {d,N,T}
    ℓ0 >= sqrt(2) || throw(ArgumentError("ℓ0 = $ℓ0 must be at least √2, the split target of the second stage"))
    fdof > 0 || throw(ArgumentError("the DOF control factor fdof = $fdof must be positive"))
    debug in (false, true, :passes) || throw(ArgumentError("debug must be false, true or :passes, got $debug"))
    debug === false || check(a)
    every = debug === true                                           # check after every operation
    inconsistent = sum(ws -> ws.inconsistent[], wk.ws)
    passes = PassStats[]
    # run one pass f() -> (operations, swapouts) and record it
    function pass!(f, stage, operator, target)
        start = time_ns()
        n, s = f()
        t = (time_ns() - start) / 1e9
        debug === false || check(a)
        push!(passes, PassStats(stage, operator, target, n, s, t, ncells(a)))
    end
    for (stage, ℓt) in ((1, T(ℓ0)), (2, sqrt(T(2)))), _ in 1:2         # (Caplan Alg. 3.6, lines 4–18)
        pass!(() -> collapseedges!(wk, a; qmin = qcollapse, ℓmax, swapout, debug = every), stage, :collapse, NaN)
        pass!(() -> splitedges!(wk, a, ℓt; fdof, qmin = qsplit, swapout, debug = every), stage, :split, ℓt)
        # (Caplan Alg. 3.6, lines 8–9, 16–17; the iterations of Caplan p. 53 for 0.4, one for 0.8)
        pass!(() -> (swapedges!(wk, a, T(0.4); debug = every), 0), stage, :swap, 0.4)
        pass!(() -> (swapedges!(wk, a, T(0.8); maxiter = 1, debug = every), 0), stage, :swap, 0.8)
        pass!(() -> (smoothvertices!(wk, a; debug = every), 0), stage, :smooth, NaN)
    end
    return AdaptStats(passes, sum(ws -> ws.inconsistent[], wk.ws) - inconsistent)
end

adapt!(ws::Workspace, a::Adaptation; kwargs...) = adapt!(Workers(ws), a; kwargs...)
