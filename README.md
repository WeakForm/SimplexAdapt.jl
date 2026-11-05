# SimplexAdapt.jl

Metric-based adaptation of conforming simplicial meshes in any dimension, written for 4D space-time meshes (3D + t).
Given a mesh and a Riemannian metric at its vertices, it returns a mesh whose edges have about unit length in the
metric, using dimension-independent cavity operators (collapse, split, swaps, smoothing) after Caplan's thesis (MIT,
2019). Initial meshes come from Gmsh or from extruding a spatial mesh in time.

**Status:** under development. Done: metric primitives, the closed adaptation state with boundary and interface
classification, the validity check. Next: the operators and `adapt` (see the roadmap in `CONTRIBUTING.md`).
