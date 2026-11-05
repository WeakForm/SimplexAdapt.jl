# Contributing to SimplexAdapt.jl

SimplexAdapt.jl adapts conforming simplicial meshes of any dimension to a Riemannian metric field: given a mesh and a
metric tensor at every vertex, it returns a mesh whose edges have approximately unit length in the metric and whose
simplices are well shaped in it. It is written for 4D space-time meshes (3D + t, pentatopes), where no compact and
efficient tool exists, and works unchanged in 2D and 3D, where it can be checked against established remeshers. This
file holds the rules, the design decisions and invariants that the code relies on, and the roadmap. User-facing
behavior is documented in the docstrings; coding agents additionally follow `CLAUDE.md`.

## Scope

**In scope:** meshes of `d`-simplices in `ℝ^d`, `d = 2, 3, 4` (any `d ≥ 2` where nothing dimension-specific is
needed); one metric per vertex; the local cavity operators edge collapse, edge split, edge swap and vertex smoothing,
scheduled as in Caplan's thesis; cell tags (subdomains) and boundary facet tags preserved through
adaptation; boundaries that are piecewise planar per tag, or curved through a user projection per tag; mesh-only
metric utilities (complexity scaling, step limiting, implied metric, intersection, gradation); extrusion of a `d`-mesh
into a `(d+1)`-mesh of time slabs.

**Out of scope:** mesh generation from geometry (initial meshes come from Gmsh or `extrude`); finite element
operations, including error estimation, gradient or Hessian recovery and solution transfer (these belong to the
finite element code; the MicroFE.jl interface is a small extension in MicroFE.jl); surface meshes (`d < D`);
CAD kernels; distributed memory.

## Size

The package is small on purpose: the whole of `src/` should stay readable in one sitting.

- Budget: **2500 lines of code in `src/`**, not counting blank lines, comments and docstrings (`julia tools/loc.jl`).
  Report the change with every change. Going over the budget needs a maintainer decision and a reason.
- There is no token golf. Topological code fails quietly, and readable code is the best defense: prefer the clear
  version of an expression to the short one.

## Code

- Lines are at most 120 characters.
- **Public API:** descriptive names, a docstring on every export, clear error messages at API boundaries.
- **Internals** may use short local names where the math does (`x`, `M`, `κ`, `C` for a cavity), but no clever tricks.
- **Dependencies:** Julia stdlibs and StaticArrays. Anything else is decided by the maintainers: propose it with a
  reason. No mesh or geometry frameworks.
- Develop with Julia 1.13; `compat` allows 1.10.

## Performance

- Data-oriented: flat arrays, `Int32` indices, no per-element heap objects, no abstract-typed fields, no `Dict` in hot
  paths. Element-level data uses `SVector`/`SMatrix` with the dimension static.
- Operator kernels (cavity construction, checks, insertion, length and quality evaluation) are allocation-free after
  warm-up: they work in scratch buffers owned by the adaptation state (tested with `@allocated`). Public entry points
  are type-stable (tested with `@inferred`).
- No BLAS or LAPACK: element linear algebra uses StaticArrays only.
- Single-threaded until the roadmap item "Parallel adaptation". Do not add locks or atomics before then.

## Acceptance gates

- All tests pass (`julia --project -e 'using Pkg; Pkg.test()'`), and new code has tests.
- **Every test that modifies a mesh runs with the validity check after every operation** (see "Invariants"), in
  `d = 2, 3, 4`.
- `@inferred` holds on public entry points, and `@allocated == 0` for the operator kernels.
- Throughput (from roadmap item 3 on): adapting the 4D benchmark of `bench/` produces at least 10 000 pentatopes per
  second on one thread. This is about 25× avro, and the level at which metric remeshing can compete with bisection
  plus an iterative solver in our 4D experiments (estimate from the avro runs of 2026-11; to be updated with measured
  solver times).
- The line count change is reported.
- Contracts (data layout, invariants, public API) change only by maintainer decision, and this file is updated with
  them.

## Method

Primary source: Caplan, *Four-Dimensional Anisotropic Mesh Adaptation for Spacetime Numerical Simulations*, PhD
thesis, MIT 2019 (cite key `Caplan:2019aa`; page numbers below are PDF pages). The thesis implementation is avro.
Equations that go into code are copied from the rendered PDF, not from memory or extracted text, and cited in a
comment as `(Caplan eq. 2.17)`.

- **Metric geometry** (Sect. 2.2–2.3, pp. 32–35): edge length with the end point metrics and a geometric variation
  of the length between them (eq. 2.12); simplex volume and quality under one constant metric, that of the vertex
  with the largest determinant (eqs. 2.14, 2.17, the UGAWG convention); quasi-unit edges `[1/√2, √2]` (eq. 2.16).
- **Metric field** (p. 34): the input mesh with its vertex metrics is kept as a static background mesh. New and moved
  vertices get the log-Euclidean interpolation (eq. 2.15) with the barycentric weights of the background simplex that
  contains them, found by walking from the background simplex cached at a nearby vertex. Points outside the background
  mesh (curved boundaries) get the log-Euclidean mean of the edge end points.
- **Cavity operator** (Sect. 3.2, pp. 44–50): remove a cavity `C` (the simplices around a vertex, edge or facet,
  eq. 3.2), insert the star `B(p, ∂C)` of a re-insertion vertex `p` (eq. 3.3). Every operator is one choice of cavity
  and re-insertion vertex (Table 3.1, p. 50): collapse (ball of `v₀`, `p = v₁`), split (shell of an edge, `p` its
  midpoint), edge swap (shell of an edge, `p` a vertex of it), smoothing (ball of `p`, `p` moved). Facet swaps (the
  two simplices of a facet) were implemented and measured: no gain in worst or mean quality in 3D and 4D after edge
  swaps, 20 % slower swap passes; they were removed. Validity of an insertion: positive volumes (visibility,
  eq. 3.4, p. 46) and Proposition 1 (p. 49), which needs only the ball of `p`.
- **Closed mesh:** boundary facets are closed by ghost simplices joining them to a virtual vertex (Alg. 3.6, line 1), so
  every simplex has `d + 1` neighbors and boundary cavities need no special case. Ghosts are removed on output.
- **Schedule:** Alg. 3.6 (p. 58) with collapses (Alg. 3.4) of edges shorter than `√2/2`, splits (Alg. 3.5) of edges
  longer than `ℓ₀ = 2` and then `√2`, swaps (Alg. 3.2, 3.3) targeting qualities below 0.4 and 0.8, smoothing
  (Alg. 3.1, eq. 3.10). Splits and collapses fall back to swaps when rejected (`swapout`). In 4D, splits are
  restricted by the DOF control factor `f_dof = √2` (p. 53–54). Swaps must not lower the worst quality nor widen the
  current edge length range of the mesh.
- **Metric steps:** the operators assume the target metric is within about a factor 2 of the current mesh's implied
  metric (edge lengths in `[1/2, 2]`); larger steps are limited (Alg. 3.7, p. 60, `href = 2`) and reached over several
  adaptations.

**Deviations from the thesis** (each with its reason; keep this list complete):

- Splits reject new edges shorter than the shortest edge of the mesh clamped to `[1/2, √2/2]`. Alg. 3.5 (lines 1–3)
  clamps from below only; taken literally, a mesh without short edges could never be refined, since no edge shorter
  than twice the shortest one could be split. The upper bound is the lower end of the quasi-unit range (eq. 2.16).
- The quality floor of splits and collapses (Alg. 3.5, line 27; Alg. 3.4, line 23; the worst quality of the mesh) can
  be overridden: without swaps it blocks almost all refinement and coarsening of quality-uniform meshes. The schedule
  decides; the default is the thesis rule. `evaluate` tests it right after visibility, before Proposition 1 (cheaper
  rejections, same outcome).
- Collapses optionally reject new edges longer than `ℓmax` (not in Alg. 3.4; default off), so that they do not create
  edges a split would undo. With `ℓmax = √2` no edge ends longer than √2 after coarsening, but more short ones remain.
- Swaps must improve the worst quality of their cavity strictly (Alg. 3.3, line 15 also accepts equality): every swap
  then raises the sorted list of qualities of the mesh, so swap passes terminate. The edge length range a swap must
  not widen is taken once per pass iteration, not per swap (Alg. 3.3, lines 1–2): it only narrows during a pass. The
  candidates of a pass are the edges of the simplices below the target quality, worst first; that is the set of
  Alg. 3.2, lines 2–6, without visiting every edge. Edges on `d - 1` or more surfaces stand for Caplan's geometry
  Edges (p. 51) and are never swapped; in 2D, that is every boundary and interface edge.
- The unit vector `e` of eq. 3.10 is the edge vector divided by its metric length: a step of `ω` is then measured in
  the local mesh size, not in absolute units.
- Geometric fidelity is checked by conservation (volume per cell tag, measure per surface), not by projection onto
  the geometry; cavities of one cell tag without ghosts skip it, since a visible star fills them exactly. A star that
  would turn a ghost into a real simplex (`p` beyond the boundary) is rejected.
- A star whose facets cannot be matched (`connect!`, the cache rule of p. 49) is rejected and counted in
  `Workspace.inconsistent`, not raised as an error: it cannot occur in a valid state after Proposition 1, so tests
  require the count to stay zero, but a bug must not abort an adaptation.

## Data layout

`Adaptation{d,N,T}` (internal, `N = d + 1`) holds the working mesh. Removed items are tombstoned and their slots reused
through free lists; output compacts and renumbers.

- **Vertices:** `x::Vector{SVector{d,T}}`, `M::Vector{SMatrix{d,d,T}}` (the metric), `bcell::Vector{Int32}` (the
  background simplex containing the vertex), `geo::Vector{Int32}` (geometric classification, see "Boundaries"),
  `vcell::Vector{Int32}` (one incident real simplex, the entry point for ball searches), `frozen::BitVector` (vertices
  no operator may move or remove). Vertex 0 is the virtual ghost vertex.
- **Background:** the input coordinates, simplices and neighbors, and `logM`, the logarithms of the input metrics, so
  that interpolation is a weighted sum. Never modified.
- **Simplices:** `cells::Vector{SVector{N,Int32}}`; `nbr::Vector{SVector{N,Int32}}`, the neighbor opposite each local
  vertex; `tag::Vector{Int32}`, the cell tag for real simplices and the boundary facet tag for ghosts.
  `cells[k][1] == -1` marks a free slot.
- **Orientation:** the closed mesh is consistently oriented: two simplices sharing a facet induce opposite
  orientations on it. Real simplices have positive volume. A ghost on the facet opposite local vertex `i` of a real
  simplex `κ` is `κ` with `vᵢ` replaced by 0 and the two other vertices of lowest local index swapped (an odd
  permutation). Insertion replaces, in each simplex of `C` that owns a facet of `∂C`, the vertex opposite that facet
  by `p`; this keeps the orientation consistent without any case for ghosts, and a new real simplex is valid iff its
  volume is positive (visibility).
- **Scratch:** cavity, cavity boundary, inserted star, ball of `p` and edge lists live in a `Workspace`, one per
  (future) worker, passed explicitly to every kernel and operator; nothing scratch is stored in `Adaptation`. Visited
  marks are epoch stamps (`Marks`), so nothing is cleared between operations. Slots are created and freed only through
  `newcell!`, `newvertex!`, `freecell!` and `freevertex!`, so that per-worker slot pools can replace the shared free
  lists. A mesh change goes only through `apply!` (topology) or `relocate!` (smoothing), each after a valid
  `evaluate` of the same re-insertion vertex.
- **Tags through operators:** each facet of `∂C` belongs to exactly one simplex of `C`, and the simplex inserted on it
  inherits that simplex's tag. This one rule carries cell tags and boundary tags (via ghosts) through every operator.

## Invariants

`check(a)` verifies all of them and is run after every operator in the tests (`debug = true`):

1. Every live simplex has `N` distinct vertices; real simplices have positive Euclidean volume (relative tolerance).
2. Neighbor relations are symmetric, and neighbors share exactly the facet opposite the local vertex.
3. Every facet is shared by exactly two simplices (the mesh with ghosts is closed); no two simplices have the same
   vertex set.
4. Ghost facets are exactly the boundary facets, and a ghost's tag is a boundary tag.
5. `vcell[v]` is a live real simplex containing `v` for every live vertex.
6. The volume of each cell tag and the measure of each surface equal their initial values (exact for piecewise planar
   surfaces, up to round-off); no new cell tags or surfaces appear.
7. Every vertex is classified on exactly the surfaces of its incident boundary and interface facets (see
   "Boundaries").
8. Every simplex is consistently oriented with its neighbors (opposite induced orientations on the shared facet).

## Boundaries

- Input: boundary facets with integer tags (Gmsh physical groups); untagged boundary facets get tag 0 and form one
  surface. Tags on interior facets are rejected (internal surfaces are expressed by cell tags).
- **Surfaces** are the boundary tags and the interfaces between cell tags (the facets between simplices of tags `a` and
  `b` form the surface `(a, b)`), so subdomain interfaces are preserved like boundaries.
- **Classification:** each vertex gets the set of surfaces of its incident boundary and interface facets: empty in the
  interior, one surface on a face, two or more on a ridge or corner. Sets are interned to `Int32` ids in `geo`. A
  vertex on `d` or more surfaces, or one the user marks, is a corner and is `frozen`.
- **Hierarchy rule** (our discrete form of Caplan's geometry hierarchy, Sect. 3.3, pp. 51–52): a vertex `v` may be
  removed by collapsing onto `w` only if `set(v) ⊆ set(w)` and the edge lies on all surfaces of `set(v)`. A new vertex
  on an edge lies on the surfaces that contain the edge (those of the boundary and interface facets of its shell that
  contain it). Smoothing moves a vertex only within its surfaces: it uses only neighbors whose set contains its own.
- **Geometry:** for a planar tag, staying on the tag's facets keeps the boundary exact. Curved tags need
  `project(tag, x)`, a user function that returns the closest point on that surface; ridges are handled by projecting
  alternately until converged. Without it, curved boundaries keep the input polygon (no geometry error is introduced,
  but none is removed either).
- Feature detection by angle is not done: put every ridge between different tags. For space-time meshes of
  `Ω × [0, T]` the time faces and the lateral surface are different tags anyway.

## Public API (planned)

- `adapt(x, cells, metric; cell_tags, facets, facet_tags, project, frozen, kwargs...) -> (; x, cells, cell_tags,
  facets, facet_tags, stats)`: one adaptation (Alg. 3.6). `x` and `metric` are vectors of `SVector{d}` /
  symmetric `SMatrix{d,d}` per vertex (matrices are accepted and converted). `stats` holds the edge length and quality
  histograms and timings.
- `check(...)`: validity of an input or output mesh.
- Metric utilities: `optimal_metric(H, vol, complexity; p)` (`L^p`-optimal metric from vertex Hessians), `scale_metric`
  (to a target complexity), `implied_metric(x, cells)`, `limit_metric(M, Mimplied; href)` (Alg. 3.7), `intersect`,
  `gradation`.
- `extrude(x, cells, times; ...)`: `Ω × [t₀, t_n]` as time slabs, each prism split into `d + 1` simplices by the
  staircase rule on global vertex numbers, which is conforming across neighbors.
- Statistics: `edge_lengths`, `qualities` in the metric, for conformity reports (as in Caplan Fig. 3.14).

The MicroFE.jl extension (in MicroFE.jl, loaded when both packages are) adds `adapt(mesh::Mesh, metric) -> Mesh` with
tags and names carried over, and solution transfer by P1 interpolation (`evaluate` at the new vertices).

## Testing

- Meshes: Kuhn triangulations of `[0, 1]^d` (a small generator in `test/`), extruded meshes, and meshes with interior
  tag interfaces and several boundary tags.
- Metrics: uniform isotropic, constant anisotropic and rotated, and the analytic cases of the thesis (Linear, Polar,
  and the tesseract cases of Sect. 3.5), in `d = 2, 3, 4`.
- Properties checked after every operator: the invariants. After `adapt`: edge length conformity (fraction of edges
  in `[1/√2, √2]`), quality histogram, element count against the metric complexity, domain and boundary measures.
- Randomized tests: random operator sequences with random metrics and seeds, stopping at the first invariant
  violation and reporting the seed.
- References: MMG (2D, 3D) and the published avro statistics (4D) for conformity and quality, avro and our own earlier
  runs for speed.

## Roadmap

1. **Core** (topology and checks): package skeleton, metric primitives (log/exp of SPD matrices, length, volume,
   quality, log-Euclidean mean), building the closed adaptation state from `x`, cells and boundary facets, `check`,
   extraction of the output, Kuhn test meshes. No operators yet.
2. **Operators:** cavity kernel with Proposition 1, smoothing, collapse, split, edge swaps; the schedule of
   Alg. 3.6; `adapt` on planar boundaries; tests in `d = 2, 3, 4`.
3. **Performance:** allocation-free kernels, profiling, the throughput gate; edge lists without sorting where
   possible. Known costs (2026-11-05): passes re-evaluate rejected edges in every repeat (the √2 split pass on the 4D
   benchmark spends most of its time there; remember rejections until the shell changes); `longedges!` builds a ball
   per vertex; surface lookups are linear searches in `a.surfaces`. Before threading: `edgegeo!` may append to the
   shared `a.geosets`, and `locate` uses a deterministic walk that can cycle on non-Delaunay meshes (bounded by
   `MAXWALK`; a stochastic walk terminates).
4. **Metric utilities** and `extrude`.
5. **MicroFE.jl extension** (in MicroFE.jl, by maintainer decision there).
7. Later, by demand: curved boundaries through `project`, parallel adaptation (partitioned, interfaces frozen and
   shifted, after Loseille), moving space-time domains.
