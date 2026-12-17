# The optimized typed IR of every method instance reachable from the entry points of an adaptation, for d = 2, 3, 4 and
# the default arguments (planar boundaries), written to files. Run it with the package of two versions and compare the
# files: equal IR with the same Julia and flags gives the same machine code (CONTRIBUTING.md, "Boundaries": the default
# path must not change when curved boundaries are added).
#
#     julia --project=<version A> tools/irdiff.jl a      # writes a.passes.txt and a.construction.txt
#     julia --project=<version B> tools/irdiff.jl b
#     diff a.passes.txt b.passes.txt
#
# The walk follows the `invoke` statements of the IR and the closures it creates (also those run as tasks, such as the
# rounds of the parallel passes and the bodies of `Threads.@threads`), into every method of SimplexAdapt and every
# method specialized on one of its types. The type parameter `NoGeometry` of `Adaptation` is removed from the text, and
# the module-wide counters in generated names are replaced by their ranks (see `renumber`). Two parts: the passes, from
# `adapt!`, and the construction, from `adapt`, which takes the keywords of curved boundaries.

using SimplexAdapt, StaticArrays
using SimplexAdapt: Adaptation, Workers, Workspace, adapt!

normalize(s) = replace(s, r",\s*SimplexAdapt\.NoGeometry\}" => "}")

interesting(mi::Core.MethodInstance) =
    parentmodule(mi.def) === SimplexAdapt || occursin("SimplexAdapt", string(mi.specTypes))

# the signatures to walk from the closure type T: its methods with T in the first place, other arguments as declared
function closuresigs(T)
    sigs = []
    for m in methods(T)
        params = Base.unwrap_unionall(m.sig).parameters
        rest = [p isa Type && !(p isa TypeVar) && isconcretetype(p) ? p : Any for p in params[2:end]]
        push!(sigs, Tuple{T,rest...})
    end
    return sigs
end

# the IR of every method instance reachable from the signatures, by normalized signature
function walk(roots)
    seen = Dict{String,String}()
    queue = Any[roots...]
    while !isempty(queue)
        sig = pop!(queue)
        key = normalize(string(sig))
        haskey(seen, key) && continue
        results = Base.code_typed_by_type(sig; optimize = true)
        ir = (normalize(sprint(show, ci)) * "\n  => " * normalize(string(rt)) for (ci, rt) in results)
        seen[key] = join(ir, "\n")
        for (ci, _) in results, st in ci.code
            st isa Expr || continue
            if st.head === :invoke
                t = st.args[1]
                mi = t isa Core.CodeInstance ? t.def : t
                mi isa Core.ABIOverride && (mi = mi.def)
                mi isa Core.MethodInstance && interesting(mi) && push!(queue, mi.specTypes)
            elseif st.head === :new
                T = st.args[1]
                T isa Type && T <: Function && parentmodule(T) === SimplexAdapt && append!(queue, closuresigs(T))
            end
        end
    end
    return seen
end

# the concrete types of the state of a d-dimensional adaptation with the default arguments
function statetypes(d)
    N, T = d + 1, Float64
    A = isdefined(SimplexAdapt, :NoGeometry) ? Adaptation{d,N,T,d * d,SimplexAdapt.NoGeometry} : Adaptation{d,N,T,d * d}
    return A, Workers{d,N,T}, Workspace{d,N,T}
end

function passes(d)
    A, W, S = statetypes(d)
    kw(debug) = NamedTuple{(:debug,),Tuple{typeof(debug)}}
    return Any[Tuple{typeof(adapt!),W,A}, Tuple{typeof(adapt!),S,A},
               Tuple{typeof(Core.kwcall),kw(true),typeof(adapt!),W,A},
               Tuple{typeof(Core.kwcall),kw(:passes),typeof(adapt!),W,A}]
end

function construction(d)
    N, T = d + 1, Float64
    X, C, M = Vector{SVector{d,T}}, Vector{SVector{N,Int32}}, Vector{SMatrix{d,d,T,d * d}}
    F = Vector{SVector{d,Int32}}
    nt = NamedTuple{(:facets, :facet_tags),Tuple{F,Vector{Int32}}}
    return Any[Tuple{typeof(Core.kwcall),nt,typeof(adapt),X,C,M}, Tuple{typeof(adapt),X,C,M}]
end

function report(io, title, roots)
    seen = walk(roots)
    println(io, "#"^20, " ", title, ": ", length(seen), " method instances, Julia ", VERSION)
    for key in sort!(collect(keys(seen)))
        println(io, "### ", key, "\n", seen[key])
    end
end

# the module-wide counters in the names of closures and keyword bodies (`var"#207#208"`, `var"##adapt!#199"`, not the
# per-function ones `##0`), and in those of captured variables renamed by macros (`Symbol("#220#ℓt")`), replaced by
# their rank among those of their kind in the text: new code anywhere in the module shifts them, while the order of the
# reachable ones stays
const COUNTER = r"(?<!#)#(\d+)"

function renumber(text, name)
    counters(s) = (parse(Int, m.captures[1]) for m in eachmatch(COUNTER, s))
    numbers = sort!(unique!(collect(Iterators.flatten(counters(m.match) for m in eachmatch(name, text)))))
    rank = Dict(n => i for (i, n) in enumerate(numbers))
    canonical(s) = replace(s, COUNTER => c -> "#c" * string(rank[parse(Int, c[2:end])]))
    return replace(text, name => canonical)
end

if abspath(PROGRAM_FILE) == @__FILE__
    for (part, roots) in (("passes", passes), ("construction", construction))
        text = sprint(io -> report(io, part, reduce(vcat, roots.(2:4))))
        write("$(ARGS[1]).$part.txt", renumber(renumber(text, r"var\"[^\"]*\""), r"Symbol\(\"[^\"]*\"\)"))
    end
end
