# SimplexAdapt.jl

Metric-based adaptation of conforming simplicial meshes in any dimension, written for 4D space-time meshes (3D + t).
Given a mesh and a Riemannian metric at its vertices, it returns a mesh whose edges have about unit length in the
metric, using dimension-independent cavity operators (collapse, split, swaps, smoothing) after Caplan's thesis (MIT,
2019). Initial meshes come from Gmsh or from extruding a spatial mesh in time.

**Status:** under development. Done: metric primitives, the closed adaptation state with boundary and interface
classification, the validity check, the cavity kernel, the background metric, the operators (edge split, edge
collapse, edge swap, vertex smoothing), the schedule, `adapt`, and the implied metric and step limiting. Next:
performance and the remaining metric utilities (see the roadmap in `CONTRIBUTING.md`).

## Usage

The unit square with one boundary tag per side, adapted to a metric that asks for a size of 0.01 at `x₁ = 0` growing
to 0.11 at `x₁ = 1`. Since the target is far from the initial mesh, the mesh is adapted repeatedly to the target
limited to a factor 2 of the current mesh (`limit_metric` around `implied_metric`):

```julia
using SimplexAdapt, StaticArrays
x = [SVector(0.0, 0.0), SVector(1.0, 0.0), SVector(1.0, 1.0), SVector(0.0, 1.0)]
cells = [SVector(1, 2, 3), SVector(1, 3, 4)]
facets, facet_tags = [SVector(1, 2), SVector(2, 3), SVector(3, 4), SVector(4, 1)], 1:4
metric(p) = SMatrix{2,2}(1.0, 0.0, 0.0, 1.0) / (0.01 + 0.1p[1])^2
mesh = (; x, cells, facets, facet_tags)
for _ in 1:8
    M = limit_metric(metric.(mesh.x), implied_metric(mesh.x, mesh.cells))
    global mesh = adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags)
end
ℓ = edgelengths(mesh.x, mesh.cells, metric.(mesh.x))
count(l -> 1 / √2 <= l <= √2, ℓ) / length(ℓ)                  # the fraction of quasi-unit edges
```

Meshes can also be given as a `d × n` matrix of coordinates and a `(d + 1) × m` matrix of vertex numbers, metrics as
`Matrix`es. `adapt` returns the mesh with its tags, the metric at its vertices and statistics of every pass; `check`
validates a mesh, `qualities` gives the simplex qualities in a metric.
