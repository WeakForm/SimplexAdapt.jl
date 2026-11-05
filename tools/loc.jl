# Lines of code in src/ for the size budget (CONTRIBUTING.md, "Size"): blank lines, comments and docstrings are free.
# usage: julia tools/loc.jl

function loc(file)
    n, doc = 0, false
    for line in eachline(file)
        s = strip(line)
        if doc
            doc = !endswith(s, "\"\"\"")
        elseif startswith(s, "\"\"\"")
            doc = !(length(s) > 3 && endswith(s, "\"\"\""))
        elseif !isempty(s) && !startswith(s, "#")
            n += 1
        end
    end
    return n
end

src = joinpath(@__DIR__, "..", "src")
counts = [(f, loc(joinpath(src, f))) for f in sort(readdir(src)) if endswith(f, ".jl")]
foreach(((f, n),) -> println(rpad(f, 24), lpad(n, 6)), counts)
println(rpad("total (budget 2500)", 24), lpad(sum(last, counts), 6))
