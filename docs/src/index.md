# SimplexAdapt.jl

```@raw html
<img class="docs-light-only" src="assets/banner-light.png"
  alt="Mach 10 flow around an Orion-like capsule, seen from upstream and above: the meridian plane lies flat, with the
  density on its far half, where the bow shock wraps around the heat shield, and on its near half the adapted mesh, its
  cells shaded by size, refined along the shock and in the wake">
<img class="docs-dark-only" src="assets/banner-dark.png"
  alt="Mach 10 flow around an Orion-like capsule, seen from upstream and above: the meridian plane lies flat, with the
  density on its far half, where the bow shock wraps around the heat shield, and on its near half the adapted mesh, its
  cells shaded by size, refined along the shock and in the wake">
```

Metric-based adaptation of simplicial meshes of any dimension in Julia, written for 4D space-time meshes (3D + t).
Given a mesh and a Riemannian metric at its vertices, [`adapt`](@ref) returns a mesh whose edges have about unit
length in the metric and whose simplices are well shaped in it. The operators are the dimension-independent cavity
operators of Caplan's thesis (MIT, 2019): edge split, edge collapse, edge swap and vertex smoothing, with a lean form of
his schedule. Cell tags (subdomains and their interfaces), boundary facet tags and frozen vertices are kept through
adaptation, and the passes run in parallel on Julia's threads.

Error estimation, the construction of a metric from a solution and solution transfer belong to the finite element
code. The package depends only on StaticArrays and the standard library. The design, the deviations from the thesis
and the roadmap are in
[`CONTRIBUTING.md`](https://github.com/WeakForm/SimplexAdapt.jl/blob/main/CONTRIBUTING.md).

## Installation

```julia
using Pkg; Pkg.add("SimplexAdapt")
```

The examples below also use StaticArrays for points and matrices.

## First example

The unit square, adapted to a metric that asks for a size of 0.01 at `x₁ = 0`, growing to 0.11 at `x₁ = 1`:

```julia
using SimplexAdapt, StaticArrays

# Two triangles, one boundary tag per side
x = [SVector(0.0, 0.0), SVector(1.0, 0.0), SVector(1.0, 1.0), SVector(0.0, 1.0)]
cells = [SVector(1, 2, 3), SVector(1, 3, 4)]
facets, facet_tags = [SVector(1, 2), SVector(2, 3), SVector(3, 4), SVector(4, 1)], 1:4
metric(p) = SMatrix{2,2}(1.0, 0.0, 0.0, 1.0) / (0.01 + 0.1p[1])^2

# The target is far from the mesh: adapt repeatedly, limited to a factor 2 of the current mesh
mesh = (; x, cells, facets, facet_tags)
for _ in 1:8
    M = limit_metric(metric.(mesh.x), implied_metric(mesh.x, mesh.cells))
    global mesh = adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags)
end

# The fraction of quasi-unit edges, of length in [1/√2, √2] in the metric
ℓ = edgelengths(mesh.x, mesh.cells, metric.(mesh.x))
count(l -> 1 / √2 <= l <= √2, ℓ) / length(ℓ)
```

The snippets in the sections below build on each other (the last one also needs MicroFE.jl): run them in order in one
session, after

```julia
using SimplexAdapt, StaticArrays, LinearAlgebra
```

## Building a metric

A metric is a symmetric positive definite `d × d` matrix at every vertex, an `SMatrix` or a `Matrix`. Written as
`M = Σᵢ eᵢ eᵢᵀ / hᵢ²` with orthonormal eigenvectors `eᵢ`, it asks for the size `hᵢ` in the direction `eᵢ`: an edge of
length `hᵢ` along `eᵢ` has unit length in `M`. The number of vertices of the adapted mesh is about proportional to the
complexity of the metric, the integral of `√det M` over the domain.

```julia
# isotropic: the size h in every direction
isotropic(h) = SMatrix{2,2}(I / h^2)

# anisotropic: a layer along the line x₁ + x₂ = 1, of size 0.005 across the line and 0.05 along it; away from the
# line, the size across it grows to 0.05
n = SVector(1.0, 1.0) / √2              # the unit normal of the line
t = SVector(-n[2], n[1])                # its unit tangent
function layer(p)
    hn = min(0.005 + 0.2abs(n ⋅ p - 1 / √2), 0.05)
    ht = 0.05
    return n * n' / hn^2 + t * t' / ht^2
end

# from the Hessian H of a solution at a vertex: an interpolation error of about tol in every direction, with the
# sizes bounded to [hmin, hmax]
function hessian_metric(H; tol, hmin = 1e-4, hmax = 0.25)
    λ, Q = eigen(Symmetric(H))
    return Q * Diagonal(clamp.(abs.(λ) / tol, 1 / hmax^2, 1 / hmin^2)) * Q'
end
hessian_metric(SMatrix{2,2}(100.0, 0.0, 0.0, -1.0); tol = 0.01)
```

The metric of an existing mesh, the one under which its simplices have about unit edges, is
[`implied_metric`](@ref).

## Adapting

[`adapt`](@ref) takes the vertex coordinates `x` (a vector of `SVector{d}` or a `d × n` matrix), the simplices `cells`
(a vector of `SVector{d+1}` or a `(d + 1) × m` matrix of vertex numbers, in any orientation) and the metric at the
vertices. The dimension `d ≥ 2` is that of the coordinates; 3D and 4D meshes take the same calls with `SVector{3}` and
`SVector{4}`. The keywords are

- `cell_tags`: an integer per cell, for subdomains. The interfaces between them are kept like boundaries.
- `facets` and `facet_tags`: tags of boundary facets (as `cells`, with `d` vertices); untagged boundary facets get tag
  0. The boundary of every tag must be planar: a piecewise planar boundary needs a tag per plane, the polygon of a
  curved boundary a tag per facet, unless the tag is curved.
- `project` and `curved`: curved boundaries. `curved` lists boundary tags whose surfaces are curved, and
  `project(tag, x)` returns a point of the surface of `tag` near `x` (an `SVector{d}`; it must be idempotent, pure and
  thread-safe, since all workers call it). Splits put their new vertex onto the surface and smoothing moves vertices
  along it; collapses and swaps that would change facets of a curved tag are rejected, so curved boundaries are refined
  but not coarsened. The input vertices on a curved tag must lie on its surface. A planar tag that meets a curved one
  must be planar. Without `project`, every boundary is kept exactly as given.
- `frozen`: vertices that are neither moved nor removed, as a mask or vertex numbers. Vertices on `d` or more surfaces
  (boundary tags and interfaces), such as the corners of a box, are always kept.
- `threads`: the number of workers (see [Threads and determinism](@ref)).
- the options of the schedule, `ℓ0`, `fdof`, `swapout`, `qsplit`, `qcollapse`, `ℓmax` and `debug`, described at
  [`SimplexAdapt.adapt!`](@ref).

The unit square as two subdomains that meet at `x₁ = 1/2`:

```julia
x = [SVector(0.0, 0.0), SVector(0.5, 0.0), SVector(1.0, 0.0), SVector(0.0, 1.0), SVector(0.5, 1.0), SVector(1.0, 1.0)]
cells = [SVector(1, 2, 5), SVector(1, 5, 4), SVector(2, 3, 6), SVector(2, 6, 5)]
cell_tags = [1, 1, 2, 2]
facets = [SVector(1, 2), SVector(2, 3), SVector(3, 6), SVector(6, 5), SVector(5, 4), SVector(4, 1)]
facet_tags = [1, 1, 2, 3, 3, 4]

metric(p) = isotropic(0.02 + 0.1p[1])
mesh = (; x, cells, cell_tags, facets, facet_tags)
for _ in 1:6
    M = limit_metric(metric.(mesh.x), implied_metric(mesh.x, mesh.cells))
    global mesh = adapt(mesh.x, mesh.cells, M; mesh.cell_tags, mesh.facets, mesh.facet_tags)
end

# once more, with the vertices on the interface kept in place
oninterface = findall(p -> p[1] == 0.5, mesh.x)
out = adapt(mesh.x, mesh.cells, metric.(mesh.x); mesh.cell_tags, mesh.facets, mesh.facet_tags, frozen = oninterface)
```

The result is a named tuple `(; x, cells, cell_tags, facets, facet_tags, metric, stats)`: vectors of `SVector`s,
`Int32` vertex numbers and tags, positively oriented simplices, the input metric interpolated at the new vertices and
the statistics of every pass ([`SimplexAdapt.AdaptStats`](@ref)). The vertices are numbered anew. The same mesh in the
matrix form:

```julia
X, C, F = reduce(hcat, mesh.x), reduce(hcat, mesh.cells), reduce(hcat, mesh.facets)    # 2 × n, 3 × m, 2 × k
out = adapt(X, C, Matrix.(metric.(mesh.x)); mesh.cell_tags, facets = F, mesh.facet_tags)
```

## Checking the result

[`check`](@ref) tests that a mesh is valid input for `adapt` and throws an `ArgumentError` naming the first problem.
[`edgelengths`](@ref) and [`qualities`](@ref) measure the conformity of a mesh to a metric: the fraction of edges with
lengths in `[1/√2, √2]` (quasi-unit edges), the worst quality and the fraction of simplices of quality above 0.8, as
reported by Caplan.

```julia
check(out.x, out.cells; out.cell_tags, out.facets, out.facet_tags)

quasiunit(ℓ) = count(l -> 1 / √2 <= l <= √2, ℓ) / length(ℓ)
q = qualities(out.x, out.cells, metric.(out.x))
quasiunit(edgelengths(out.x, out.cells, metric.(out.x))), minimum(q), count(>(0.8), q) / length(q)

# the area of each subdomain is kept
area(c) = abs(det([out.x[c[2]] - out.x[c[1]] out.x[c[3]] - out.x[c[1]]])) / 2
[sum(area, out.cells[out.cell_tags .== k]) for k in 1:2]

out.stats                   # time, operations and cells of every pass
out.stats.inconsistent      # 0; anything else is a bug
```

`debug = :passes` checks the internal state of the adaptation after every pass, and `debug = true` after every
operation as well (slow); a failing check is a bug worth reporting with its input.

## Limiting the metric step

The operators assume that the metric is within about a factor 2 of the current mesh in every direction, that is, that
the edges of the mesh have lengths in about `[1/2, 2]` in it. [`limit_metric`](@ref) limits the step from the metric
implied by the mesh to a target metric to the factor `href` (default 2) in every direction. Adapting repeatedly to the
limited metric reaches the target in about as many steps as `href` takes to span the largest ratio of the sizes (here
about 8, from 1 to 0.005), and the steps after that change the mesh little:

```julia
x = [SVector(0.0, 0.0), SVector(1.0, 0.0), SVector(1.0, 1.0), SVector(0.0, 1.0)]
cells = [SVector(1, 2, 3), SVector(1, 3, 4)]
facets, facet_tags = [SVector(1, 2), SVector(2, 3), SVector(3, 4), SVector(4, 1)], 1:4
mesh = (; x, cells, facets, facet_tags)
for _ in 1:10
    M = limit_metric(layer.(mesh.x), implied_metric(mesh.x, mesh.cells))
    global mesh = adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags)
    println(length(mesh.cells), " cells, ", quasiunit(edgelengths(mesh.x, mesh.cells, layer.(mesh.x))), " quasi-unit")
end
```

`limit_metric` limits the step from the mesh to the target, not the variation of the target in space: that is the
gradation of the metric, below.

## Gradation and intersection

Where the requested size changes faster than a mesh can follow, as across the jump of a layer, the edges can only
approximate unit length and the simplices in between are poorly shaped. [`gradate_metric`](@ref) refines the metric
there so that the size grows by at most a factor `1 + ln β` per edge of unit length (about 1.4 for the default
`β = 1.5`), in every direction (Alauzet's metric-space gradation): a vertex with a fine size asks its neighbors for
that size grown along the edge, with the shape of its metric kept. The result is never coarser than the input. Grade
the target before limiting it:

```julia
jump(p) = abs(n ⋅ p - 1 / √2) < 0.01 ? n * n' / 0.002^2 + t * t' / 0.05^2 : isotropic(0.05)
mesh = (; x, cells, facets, facet_tags)
for _ in 1:10
    M = limit_metric(gradate_metric(mesh.x, mesh.cells, jump.(mesh.x)), implied_metric(mesh.x, mesh.cells))
    global mesh = adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags)
end
```

[`intersect_metric`](@ref) combines two metrics at a point into one that is at least as fine as both in every
direction and, in their common principal directions, no finer than the finer of the two: for example a size requested
by a solution and a bound from the geometry:

```julia
intersect_metric(layer(SVector(0.5, 0.5)), isotropic(0.01))
```

## Threads and determinism

The passes run on `threads` workers, by default the number of Julia threads (`julia -t 8`). The result is
deterministic for a fixed number of workers and depends on it, not on the number of threads or their timing; one worker
runs the serial schedule. More workers than physical cores do not pay. `adapt` can also be called from several tasks
at once, each adaptation with its own workers.

```julia
a = adapt(mesh.x, mesh.cells, layer.(mesh.x); mesh.facets, mesh.facet_tags, threads = 4)
b = adapt(mesh.x, mesh.cells, layer.(mesh.x); mesh.facets, mesh.facet_tags, threads = 4)
a.x == b.x && a.cells == b.cells    # true
```

The results can still differ in the last bit between platforms.

## Coupling with a finite element code

An adaptive loop solves on the mesh, builds a metric at its vertices from the solution (for example
`hessian_metric` of a recovered Hessian, above), limits it with `limit_metric`, adapts, and builds the finite element
mesh from the output of `adapt`. The cell and facet tags carry subdomains and boundary conditions over, such as the
physical groups of a Gmsh mesh. `adapt` returns no map between the input and the output mesh: the finite element code
transfers a solution itself, for example by evaluating it on the old mesh at the new vertices.

[MicroFE.jl](https://microfe.schmaeke.dev/stable/) has an extension for SimplexAdapt: `adapt(mesh, metric)` for a
MicroFE mesh returns the new mesh with its tags and tag names, and a map with which `transfer` moves finite element
functions to it.

```julia
using MicroFE, SimplexAdapt, StaticArrays

mesh = cubemesh(range(0, 1, 9), range(0, 1, 9))
uh = interpolate!(FEFunction(Field(mesh, P1)), x -> sin(2π * x[1]))
target(x) = SMatrix{2,2}(1.0, 0.0, 0.0, 1.0) / (0.01 + 0.2abs(x[1] - 0.5))^2
for _ in 1:6
    M = limit_metric(target.(mesh.x), implied_metric(mesh.x, mesh.cells))
    global mesh, meshmap = adapt(mesh, M)
    global uh = transfer(uh, meshmap)
end
```
