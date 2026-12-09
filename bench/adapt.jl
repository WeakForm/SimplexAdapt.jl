# Time `adapt` on dumped adaptation inputs with the threads Julia was started with, and report the conformity of the
# output in the interpolated input metric. One CSV row per input; the first input also warms up.
#
#     julia -t 16 --project bench/adapt.jl c007.bin c008.bin ...
#
# Each input is the mesh and target metric of one adaptation, written by the code that produced them (the inputs are
# not part of the repository). Dump format, native byte order: Int64 d, nv, ne, nf; Float64 coordinates (d × nv); Int64
# cells ((d+1) × ne, 0-based, positively oriented); Int64 boundary facets (d × nf, 0-based) and their tags (nf); Float64
# metric (d(d+1)/2 × nv, upper triangle row by row).

using SimplexAdapt, StaticArrays

function readdump(file)
    open(file) do io
        d, nv, ne, nf = (read(io, Int64) for _ in 1:4)
        rd(T, n, m) = (A = Matrix{T}(undef, n, m); read!(io, A); A)
        x = SVector{d}.(eachcol(rd(Float64, d, nv)))
        cells = SVector{d + 1}.(eachcol(rd(Int64, d + 1, ne) .+ 1))
        facets = SVector{d}.(eachcol(rd(Int64, d, nf) .+ 1))
        facet_tags = vec(rd(Int64, 1, nf))
        m = rd(Float64, d * (d + 1) ÷ 2, nv)
        function k(i, j)                         # position of (i, j) in the row-wise upper triangle
            i, j = minmax(i, j)
            return (i - 1) * d - (i - 1) * (i - 2) ÷ 2 + j - i + 1
        end
        metric = [SMatrix{d,d}(ntuple(l -> m[k((l - 1) % d + 1, (l - 1) ÷ d + 1), v], d * d)) for v in 1:nv]
        return (; x, cells, facets, facet_tags, metric)
    end
end

run(input; kwargs...) = adapt(input.x, input.cells, input.metric; input.facets, input.facet_tags, kwargs...)

function report(file)
    input = readdump(file)
    GC.gc()
    time = @elapsed out = run(input)
    ℓ = edgelengths(out.x, out.cells, out.metric)
    q = qualities(out.x, out.cells, out.metric)
    passes = Dict{Symbol,Float64}()
    foreach(p -> passes[p.operator] = get(passes, p.operator, 0.0) + p.time, out.stats.passes)
    println(join((basename(file), length(input.x[1]), length(input.cells), Threads.nthreads(), round(time; digits = 3),
                  length(out.cells), round(count(l -> 1 / √2 <= l <= √2, ℓ) / length(ℓ); digits = 4),
                  round(minimum(q); digits = 4), round(sum(q) / length(q); digits = 4),
                  (round(get(passes, op, 0.0); digits = 3) for op in (:collapse, :split, :swap, :smooth))...,
                  out.stats.inconsistent), ","))
    flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run(readdump(ARGS[1]))                                   # warm-up
    println("file,d,in_cells,threads,time,out_cells,qunit,qmin,qmean,t_collapse,t_split,t_swap,t_smooth,inconsistent")
    foreach(report, ARGS)
end
