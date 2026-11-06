# SimplexAdapt.jl

Metric-based adaptation of conforming simplicial meshes in any dimension, written for 4D space-time meshes (3D + t).
Given a mesh and a Riemannian metric at its vertices, it returns a mesh whose edges have about unit length in the
metric, using dimension-independent cavity operators (collapse, split, swaps, smoothing) after Caplan's thesis (MIT,
2019). Initial meshes come from Gmsh or from extruding a spatial mesh in time.

![The unit square adapted to a metric along a circle, with a zoom on the layer](docs/img/mesh.png)

*The unit square adapted to a metric along a circle, with sizes 0.001 across and 0.015 along it (`docs/circle.jl`):
5354 triangles, 99 % of the edges of length in [1/√2, √2] in the metric, mean quality 0.95. Right: the red window,
0.03 wide.*

**Status:** under development. Done: metric primitives, the closed adaptation state with boundary and interface
classification, the validity check, the cavity kernel, the operators (edge split, edge collapse, edge swap, vertex
smoothing), the schedule, `adapt`, the implied metric and step limiting, single-thread performance. Next: threading
and the remaining metric utilities (see the roadmap in `CONTRIBUTING.md`).

## Performance

One thread of an AMD Ryzen 9 9950X (Julia 1.12, commit c73291a), against avro (Caplan's C++ code) on identical
inputs: the meshes and limited metrics of all adaptations of an anisotropic adaptive loop for a Poisson problem with
an internal layer of width 0.03 (a line in 2D, a cone in 3D, a sphere growing in time in 4D), 10² to 3.7 · 10⁶
input cells (`docs/data`). Both outputs are measured in the input metric; SA is SimplexAdapt.

| d | time per output cell | avro time / SA time | quasi-unit edges, SA / avro | mean quality, SA / avro |
|---|---|---|---|---|
| 2 | 5.7–14 µs | 11–103 | 0.96–0.99 / 0.84–0.98 | 0.91–0.94 / 0.86–0.92 |
| 3 | 25–48 µs | 4.8–18 | 0.95–0.98 / 0.82–0.94 | 0.83–0.87 / 0.79–0.85 |
| 4 | 77–107 µs | 4.2–10 | 0.92–0.94 / 0.78–0.85 | 0.77–0.80 / 0.69–0.75 |

SimplexAdapt adapted every input, the largest 4D one (3.7 · 10⁶ → 7.3 · 10⁶ pentatopes) in 13 minutes; avro
reached the time limit of 1 h on the inputs of 1.0 · 10⁶ (2D) and 1.7 · 10⁶ cells (3D), so the larger ones were not
run, and crashed on those of 1.8 · 10⁶ and 3.7 · 10⁶ (4D). The time per output cell is constant up to about 2 · 10⁵ cells and then grows, by 2.1
(2D), 1.8 (3D) and 1.3 times (4D) at 4–7 · 10⁶ cells.

![Time per adaptation and fraction of quasi-unit edges against the input size](docs/img/benchmark.svg)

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
