# SimplexAdapt.jl

[![CI](https://github.com/WeakForm/SimplexAdapt.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/WeakForm/SimplexAdapt.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/WeakForm/SimplexAdapt.jl/graph/badge.svg)](https://codecov.io/gh/WeakForm/SimplexAdapt.jl)
[![Docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://simplexadapt.weakform.org/stable/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/banner-dark.png">
  <img alt="Mach 10 flow around an Orion-like capsule, seen from upstream and above: the meridian plane lies flat, with the density on its far half, where the bow shock wraps around the heat shield, and on its near half the adapted mesh, its cells shaded by size, refined along the shock and in the wake" src="docs/src/assets/banner-light.png">
</picture>

Metric-based adaptation of simplicial meshes of any dimension in Julia, written for 4D space-time meshes (3D + t).

- Given a mesh and a Riemannian metric at its vertices, `adapt` returns a mesh whose edges have about unit length in
  the metric
- Dimension-independent cavity operators after Caplan's thesis (MIT, 2019): edge split, edge collapse, edge swap and
  vertex smoothing (by a Newton step on the anisotropic ODT energy), with a lean form of his schedule
- Cell tags (subdomains and their interfaces), boundary facet tags and frozen vertices kept through adaptation
- Curved boundaries through a projection per boundary tag (`adapt(...; project, curved)`): splits and smoothing put
  vertices on the surface; without a projection, planar boundaries are kept exactly, at no cost
- Metric utilities: the metric implied by a mesh, step limiting against it, intersection of metrics and size
  gradation (Alauzet's metric-space law)
- `check` for the validity of a mesh, `edgelengths` and `qualities` in a metric
- Allocation-free kernels, 12–41 times faster than avro on one thread in 4D
- Parallel passes on Julia's threads, 5–7.5 times faster on 16 cores than on one, deterministic for a fixed number of
  threads

Error estimation, metric construction from a solution and solution transfer belong to the finite element code. The
package depends only on StaticArrays and the standard library.

## Installation

```julia
using Pkg; Pkg.add("SimplexAdapt")
```

## Example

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

Meshes can also be given as a `d × n` matrix of coordinates and a `(d + 1) × m` matrix of vertex numbers. `adapt`
returns the mesh with its tags, the metric at its vertices and statistics of every pass. Every export has a docstring
(`?adapt`).

A curved boundary needs a function that projects a point onto the surface of its tag (pure and thread-safe: all
threads call it). The unit disk from the square above, its boundary vertices mapped onto the circle:

```julia
disk = map(p -> (q = 2p .- 1; q * maximum(abs, q) / sqrt(q' * q)), x)  # the corners onto the circle
project(tag, p) = p / sqrt(p' * p)
mesh = adapt(disk, cells, fill(SMatrix{2,2}(1.0, 0.0, 0.0, 1.0) / 0.05^2, 4); facets, facet_tags = fill(1, 4),
             project, curved = (1,))
```

The banner at the top is made by [`docs/banner.sh`](docs/banner.sh): a finite volume solution with MicroFE.jl on
meshes adapted by SimplexAdapt.jl ([`docs/banner.jl`](docs/banner.jl)), rendered with ParaView
([`docs/banner.py`](docs/banner.py)). It needs a checkout of MicroFE.jl, Gmsh and ParaView's `pvpython`.

## Performance

One thread of an AMD Ryzen 9 9950X (Julia 1.13), against avro (Caplan's C++ code) on identical inputs: the meshes and
metrics of an anisotropic adaptive loop for a layer of width 0.03 in 2D, 3D and 4D, with 10² to 3.7 · 10⁶ cells
([`docs/data`](docs/data)).

| d | time per output cell | avro time / SimplexAdapt time | quasi-unit edges, SimplexAdapt / avro |
|---|---|---|---|
| 2 | 2.7–5.8 µs | 16–229 | 0.93–0.99 / 0.84–0.98 |
| 3 | 9.0–15 µs | 10–56 | 0.94–0.98 / 0.84–0.94 |
| 4 | 22–30 µs | 12–41 | 0.92–0.95 / 0.78–0.85 |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/benchmark-dark.svg">
  <img alt="Time per adaptation and fraction of quasi-unit edges against the input size, SimplexAdapt and avro in 2D, 3D and 4D" src="docs/img/benchmark-light.svg">
</picture>

SimplexAdapt adapted every input, the largest (3.7 · 10⁶ to 7.1 · 10⁶ pentatopes) in 3 minutes. avro reached the
1 h limit in 2D from 0.9 · 10⁶ and in 3D from 1.7 · 10⁶ input cells on and crashed in 4D from 1.8 · 10⁶ cells on.

## Contributing

The package is under development. See [`CONTRIBUTING.md`](CONTRIBUTING.md) for the rules, the design and the roadmap.

## License

MIT, see [`LICENSE`](LICENSE).
