# Fingerprints of the outputs of every `adapt` and `adapt!` call of a test suite, and of moving-front sequences like
# those of the benchmarks, to show that two versions of the package compute bit-identical results on the default path
# (no `project`): run with the same test suite and thread count on both versions and compare the files.
#
#     julia -t 4 --project=<version A> tools/bitidentity.jl <test directory> a.txt
#     julia -t 4 --project=<version B> tools/bitidentity.jl <test directory> b.txt
#     cmp a.txt b.txt
#
# The test directory must be the same for both runs (that of the older version, so that both run the same calls). One
# line per call: its number, the dimension, the number of output cells and a hash of the output (coordinates, cells,
# tags, facets, metric, and per pass its operator, target, operations, swap-outs and cells; no times). The result of
# a call is deterministic for a fixed number of workers, which is the number of threads by default.

using SimplexAdapt, StaticArrays, LinearAlgebra

const OUT = Ref{IO}(stdout)
const CALLS = Ref(0)

passhash(stats) = [(p.stage, p.operator, p.target, p.operations, p.swapouts, p.cells) for p in stats.passes]

# the wrapper the test suite calls instead of the package function (Main's binding shadows the exported one; `adapt!`,
# which the test suite imports by name, cannot be wrapped)
function adapt(x, cells, metric; kwargs...)
    out = SimplexAdapt.adapt(x, cells, metric; kwargs...)
    h = hash((out.x, out.cells, out.cell_tags, out.facets, out.facet_tags, out.metric, passhash(out.stats),
              out.stats.inconsistent))
    println(OUT[], CALLS[] += 1, " ", length(out.x[1]), " ", length(out.cells), " ", string(h; base = 16))
    return out
end

# a moving front: the sphere of radius r about the origin, with the size hn across and ht along it and h0 away from it
function frontmetric(d, r, hn, ht, h0)
    return function (y)
        δ = norm(y) - r
        n = y / max(norm(y), 1e-12)
        s = min(1, abs(δ) / (4ht))                                     # blend into the isotropic far field
        a, b = (1 - s) / hn^2 + s / h0^2, (1 - s) / ht^2 + s / h0^2
        return SMatrix{d,d}(a * n * n' + b * (I - n * n'))
    end
end

function front(d, n, steps, hn, ht, h0)
    x, cells, facets, facet_tags = kuhn(n, d)
    for s in 1:steps
        f = frontmetric(d, 0.3 + 0.15s, hn, ht, h0)
        out = adapt(x, cells, f.(x); facets, facet_tags)
        x, cells, facets, facet_tags = out.x, out.cells, out.facets, out.facet_tags
    end
end

function main(testdir, file)
    open(file, "w") do io
        OUT[] = io
        cd(testdir) do
            try
                include(joinpath(testdir, "runtests.jl"))
            catch e
                println(io, "test suite: ", sprint(showerror, e)[1:min(end, 200)])
            end
        end
        Base.invokelatest(front, 2, 8, 4, 0.0005, 0.005, 0.05)       # (kuhn comes from the test suite)
        Base.invokelatest(front, 3, 4, 3, 0.004, 0.02, 0.1)
        Base.invokelatest(front, 4, 2, 2, 0.03, 0.08, 0.25)
    end
end

main(abspath(ARGS[1]), abspath(ARGS[2]))
