# The README mesh: the unit square adapted to an anisotropic metric along the circle |x - c| = 0.3, with sizes h_n
# across and h_t along it. Writes circle.vtk; docs/render.py renders it (edge colour per GitHub theme) and
# docs/mesh.typ composes the figure:
#     julia --project docs/circle.jl
#     pvpython docs/render.py circle.vtk docs/img/circle-full-light.png 0 1 0 1 0.8 '#2e3436'
#     pvpython docs/render.py circle.vtk docs/img/circle-zoom-light.png 0.785 0.815 0.485 0.515 1.5 '#2e3436'
# and the same with -dark.png and '#d1d7e0'.
using SimplexAdapt, StaticArrays, LinearAlgebra
function metric(p)
    r = p - SVector(0.5, 0.5)
    ρ = norm(r); dist = abs(ρ - 0.3)
    n = ρ > 0 ? r / ρ : SVector(1.0, 0.0)
    t = SVector(-n[2], n[1])
    hn, ht = min(0.06, 0.001 + 0.3dist), min(0.06, 0.015 + 0.3dist)
    return n * n' / hn^2 + t * t' / ht^2
end
x = [SVector(0.0, 0.0), SVector(1.0, 0.0), SVector(1.0, 1.0), SVector(0.0, 1.0)]
cells = [SVector(1, 2, 3), SVector(1, 3, 4)]
facets, facet_tags = [SVector(1, 2), SVector(2, 3), SVector(3, 4), SVector(4, 1)], 1:4
mesh = (; x, cells, facets, facet_tags)
for _ in 1:12
    M = limit_metric(metric.(mesh.x), implied_metric(mesh.x, mesh.cells))
    global mesh = adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags)
end
M = metric.(mesh.x)
ℓ, q = edgelengths(mesh.x, mesh.cells, M), qualities(mesh.x, mesh.cells, M)
println(length(mesh.cells), " cells, quasi-unit ", count(l -> 1 / √2 <= l <= √2, ℓ) / length(ℓ), ", mean quality ",
        sum(q) / length(q), ", min ", minimum(q))
open("circle.vtk", "w") do io
    println(io, "# vtk DataFile Version 3.0\ncircle\nASCII\nDATASET UNSTRUCTURED_GRID\nPOINTS $(length(mesh.x)) double")
    foreach(p -> println(io, p[1], " ", p[2], " 0"), mesh.x)
    println(io, "CELLS $(length(mesh.cells)) $(4length(mesh.cells))")
    foreach(c -> println(io, "3 ", join(c .- 1, " ")), mesh.cells)
    println(io, "CELL_TYPES $(length(mesh.cells))")
    foreach(_ -> println(io, 5), mesh.cells)
end
