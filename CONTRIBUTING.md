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
- Develop with Julia 1.13, which `compat` requires (on 1.10 several kernels allocate, and the allocation tests fail).

## Performance

- Data-oriented: flat arrays, `Int32` indices, no per-element heap objects, no abstract-typed fields, no `Dict` in hot
  paths. Element-level data uses `SVector`/`SMatrix` with the dimension static.
- Operator kernels (cavity construction, checks, insertion, length and quality evaluation) are allocation-free after
  warm-up: they work in scratch buffers owned by the adaptation state (tested with `@allocated`). Public entry points
  are type-stable (tested with `@inferred`).
- No BLAS or LAPACK: element linear algebra uses StaticArrays only.
- Memory locality: `adapt` renumbers the vertices and simplices of the new state, with the background mesh, along the
  Hilbert curve (`renumber!`), once: the balls and shells the operators visit then lie mostly in nearby memory. New
  items take free slots wherever they are, so the locality decays over an adaptation; renumbering before every stage
  or pass was measured and not adopted. The result depends on the numbering, as it did on the numbering of the input.
- Cached values (`detM`, `quality`) are computed by the same function as their recomputation, so that caching does not
  change results. A kernel inlined into several call sites must give the same result at each: StaticArrays' `dot` sums
  with `@simd`, which lets the compiler reorder and fuse the sum differently per call site, so the edge length and
  quality kernels use `quadratic`, which sums in a fixed order. The 3 × 3 determinant of StaticArrays still uses `dot`,
  so `check` compares cached values with a relative tolerance.
- Threads only through the rounds of `process!` (see "Parallel adaptation"), `foreachworker` (the lists of a pass) and
  `threadedmap` and `neighbors` (the loops over every item of construction, and the iterations of `gradate_metric`);
  atomics and a lock only in the `Barrier` of the rounds.

## Acceptance gates

- All tests pass (`julia --project -e 'using Pkg; Pkg.test()'`), and new code has tests. Changes to the parallel passes
  are also tested on several threads (`julia -t 4 --project -e 'using Pkg; Pkg.test()'`): `Pkg.test` runs the tests on
  as many threads as the calling process has, and on one thread the workers take turns.
- **Every test that modifies a mesh runs with the validity check after every operation** (see "Invariants"), in
  `d = 2, 3, 4`.
- `@inferred` holds on public entry points, and `@allocated == 0` for the operator kernels.
- Throughput (from roadmap item 3 on): adapting the 4D benchmark of `bench/` produces at least 10 000 pentatopes per
  second on one thread. This is about 25× avro, and the level at which we estimate that metric remeshing can compete
  with bisection plus an iterative solver in 4D (an estimate from avro runs, 2026-11, to be revised with measured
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
  eq. 3.4, p. 46) and Proposition 1 (p. 49), which needs only the outer simplices of `∂C`: in a valid state, a simplex
  with the vertices of a new simplex contains its facet of `∂C`, so it is the outer simplex there.
- **Closed mesh:** boundary facets are closed by ghost simplices joining them to a virtual vertex (Alg. 3.6, line 1), so
  every simplex has `d + 1` neighbors and boundary cavities need no special case. Ghosts are removed on output.
- **Schedule:** Alg. 3.6 (p. 58) with collapses (Alg. 3.4) of edges shorter than `√2/2`, splits (Alg. 3.5) of edges
  longer than `ℓ₀ = 2` and then `√2`, swaps (Alg. 3.2, 3.3) targeting qualities below 0.4 (until no change) and 0.8
  (one iteration), smoothing (Alg. 3.1, with a Newton step on the anisotropic ODT energy instead of eq. 3.10), and no
  last swap passes (lines 20–22; see the deviations for both). Splits and collapses fall back to swaps when rejected
  (`swapout`: splits for a short edge, Alg. 3.5 line 22, which is relaxed on geometry Edges, p. 57; collapses by the
  hierarchy rule or visibility, Alg. 3.4 lines 12, 18). In 4D, splits are restricted by the DOF control factor
  `f_dof = √2` (p. 53–54). Swaps must not lower the worst quality nor widen the current edge length range of the mesh.
  Splits and collapses must not create simplices of quality below the worst one of the mesh or 0.2, whichever is
  lower (see the deviations).
- **Metric steps:** the operators assume the target metric is within about a factor 2 of the current mesh's implied
  metric (edge lengths in `[1/2, 2]`); larger steps are limited (Alg. 3.7, p. 60, `href = 2`) and reached over several
  adaptations. The implied metric of a simplex is the one under which its edges have unit length (eq. 2.19).
- **Metric intersection and gradation** after Alauzet, *Size gradation control of anisotropic meshes*, Finite Elem.
  Anal. Des. 46 (2010) 181–202 (cite key `Alauzet:2010aa`; page numbers are PDF pages). The intersection of two
  metrics keeps the larger eigenvalue in their common principal directions (simultaneous reduction, Sect. 2.3.1,
  pp. 3–4), computed from the symmetric `P = M₁^-½ M₂ M₁^-½` instead of `M₁⁻¹ M₂` (the same directions; `symeigen`
  applies). Gradation (`gradate_metric`) uses the metric-space law: a vertex `p` asks at its neighbor `q` for
  `η² Mₚ`, `η = 1 / (1 + ℓₚ(pq) ln β)` with `ℓₚ` the length of the edge in `Mₚ` (eq. 9, p. 6), and the metric of `q`
  is intersected with these (eq. 11, p. 7) until nothing changes; `β = 1.5` by default. The law keeps the shape of the
  metric while it grows, lets the size grow linearly along a straight path (the `h`-linear law, eq. 8, the only
  transitive one, which the propagation along edges needs, p. 7) and depends on lengths in the metric only, so it is
  invariant under affine maps like the operators. Not taken: the physical-space law (eq. 10), which makes metrics
  isotropic as they grow and coarsens the mesh at fine anisotropic features (Sect. 6.1.3, p. 17), and the mixed and
  exp-metric-space laws (Sect. 6.2, pp. 17–20), which attenuate the rays that the metric-space law can draw along
  mesh-aligned paths (Sect. 6.1.2, Fig. 23) at the price of a parameter and super-edges, or of a random edge order and
  a growing `β`.

**Deviations from the thesis** (each with its reason; keep this list complete):

- Splits reject new edges shorter than `√2/2`, the collapse threshold (the lower end of the quasi-unit range,
  eq. 2.16), and for edges longer than 2 those shorter than 1/2. Alg. 3.5 (lines 1–3) rejects those shorter than the
  shortest edge of the mesh, at least 1/2. Taken literally, a mesh without short edges could never be refined (no edge
  shorter than twice the shortest one could be split), and once the mesh has an edge below 1/2, splits create edges in
  `[1/2, √2/2)` that the next collapse pass removes. The passes then cycle: on 4D Tesseract Linear 1 without DOF
  control (Caplan Table 3.4; 10 limited adaptations from `kuhn(4, 4)`, measured 2026-11-05), each collapse pass left
  about 4000 edges longer than √2, each √2 split pass about 6000 edges shorter than √2/2, and the mesh ended at 2.07
  times the expected number of simplices, with 90.7 % quasi-unit edges, mean length 0.96, worst and mean quality 0.23
  and 0.74, and 31 % of the simplices above 0.8. With the rule above: 1.25 times, 96.9 %, 1.06, 0.24, 0.82 and 62 %
  (Caplan: 1.17 times, 97.3 %, 1.08, 0.16, 0.80 and 57 %), each adaptation 40 % faster; with DOF control 1.17 times,
  95.3 %, worst quality 0.30, 61 % (before: 1.24 times, 94.7 %, 0.25, 56 %; Caplan 1.09 times, 96.5 %, 0.23, 56 %).
  A bound of `√2/2` for all edges gave the same count but left edges up to 4.2 long and a worst quality of 0.06 with
  DOF control: the bound 1/2 lets very long edges, which must be split anyway, be split. The thesis rule gave the same
  result as the clamp of the shortest edge to `[1/2, √2/2]` used before (2.07 times); so did the thesis quality
  floors, no smoothing guard, no swapout, collapses bounded by `ℓmax = 1.8`, and new vertices with the exact target
  metric instead of the interpolated one (1.9 to 2.2 times).
- The quality floor of splits and collapses (Alg. 3.5, line 27; Alg. 3.4, line 23) is the worst quality of the mesh
  at the start of the pass or 0.2, whichever is lower (`qsplit`, `qcollapse`; `Inf` gives the thesis rule). The thesis
  rule blocks the refinement of meshes of uniform quality: from Kuhn meshes, the anisotropic test cases in 2D and 3D
  and the 4D Linear case end at the initial mesh. Measured (2026-11-05; limiting loop of 8 adaptations, one
  adaptation for the uniform cases; cells relative to the complexity, quasi-unit edges, worst quality) with fixed
  floors 0, 0.1, 0.2, 0.3: 0.2 is within the scatter of 0 and 0.1 in conformity and count and has the best worst
  quality in most cases (3D Linear: 98.9 % and 0.22 against 98.7 % and 0.11 for 0); 0.3 fails some cases (2D
  coarsening ends at 0.33 times the complexity, 3D Linear at 96.5 %). Taking the minimum with the worst quality keeps
  the thesis rule where the mesh is already worse: a fixed 0.2 rejects the splits of long edges at the corners of the
  4D Tesseract Linear case (after 10 adaptations: longest edge 7.4 and worst quality 0.03 with the fixed floor, 4.3
  and 0.07 with the minimum, the same conformity), and the other results change little (3D Linear: worst quality 0.37
  instead of 0.22). Separate floors for splits and collapses (0 and 0.2) gave no consistent gain. `evaluate` tests the
  floor with visibility, as each new simplex is built, before Proposition 1 (cheaper rejections, same outcome).
- Collapses optionally reject new edges longer than `ℓmax` (not in Alg. 3.4; default off), so that they do not create
  edges a split would undo. With `ℓmax = √2` no edge ends longer than √2 after coarsening, but more short ones remain.
  Measured in the schedule: `ℓmax = 2` changes little, `ℓmax = √2` raises the number of simplices (4D: 1.26 to 1.42
  times the complexity for Linear, 1.13 to 2.31 for uniform coarsening) for at most 3.3 points more quasi-unit edges.
- Swapout (Alg. 3.4 lines 13–15, 19–21; Alg. 3.5 lines 23–25): the swap bounds are the worst quality (the thesis's
  `q₀`) and the edge length range of the mesh at the start of the pass, not recomputed per swap. A short edge is
  swapped out only after its collapses in both directions are rejected (Alg. 3.4 lists both directions and swaps after
  the first rejection, which can remove an edge whose reverse collapse is accepted). A frozen vertex counts as a
  geometry Node for the hierarchy rule. The edge lists are not updated after a swap (Alg. 3.4 line 15, 3.5 line 25):
  a swap removes only its edge, so the other entries stay valid, and the new edges wait for the next iteration.
  Geometry edges are not moved to the front of the split list (p. 53): that serves curved geometry only. An edge
  swapped out by a split pass is not evaluated again in that pass, even where a later swap recreates it: swap-outs
  need not raise the quality of their shell, and the same long edges were swapped back and forth while splits
  trickled in (4D layer, one thread: about 85 % of the long edges swapped out in every iteration, up to 11 times per
  pass, for a few splits per iteration). Measured (2026-12-08): split passes 40 to 60 % and whole adaptations 17 to
  24 % faster in 4D, 0 to 4 % in 3D; quasi-unit edges -0.4 to +0.5 points, mean quality -0.004 to +0.008, cells within
  1 %.
- Smoothing rejects a move that gives a simplex of the ball a quality below both 0.4 and the worst quality of the
  ball before the move; Alg. 3.1 tests visibility only, and moves then flatten simplices without bound (measured with
  the edge forces of eq. 3.10; 3D Linear: worst quality 0.000, 96.4 % quasi-unit edges; with the test 0.107 and
  98.7 %; 4D Linear: 0.027 and 94.0 % against 0.292 and 94.5 %). Rejecting any move that lowers the worst quality of
  the ball removes slivers as well but loses mean quality in 4D (0.787 to 0.765).
- The vertex implied metric (`implied_metric`) is the log-Euclidean mean (eq. 2.15) of the element implied metrics
  (eq. 2.19) of the ball, weighted by volume, instead of the minimizer of eq. 2.23 (an optimization over the whole
  mesh, with the edge length penalty eq. 2.22).
- `limit_metric` bounds the eigenvalues of the step matrix `s = log(Mᵢ^-½ Mₜ Mᵢ^-½)` by `2 log href`, not its entries
  (eq. 2.45): the limit is then independent of the coordinate axes and bounds the length change of every edge by
  `href`. Line 7 of Alg. 3.7 is taken as the inverse of line 5, `Mᵢ^½ exp(s) Mᵢ^½`.
- Swaps must improve the worst quality of their cavity strictly (Alg. 3.3, line 15 also accepts equality): every swap
  then raises the sorted list of qualities of the mesh, so swap passes terminate. The swaps of the quality passes must
  raise it by the factor `SWAPIMPROVE` = 1.01 (the idea of Mmg's `MMG3D_SSWAPIMPROVE`); swap-outs only need the strict
  improvement. The edge length range a swap must not widen is taken once per pass iteration, not per swap (Alg. 3.3,
  lines 1–2): it only narrows during a pass. The candidates of a pass are the edges of the simplices below the target
  quality, worst first; that is the set of Alg. 3.2, lines 2–6, without visiting every edge. Edges on `d - 1` or more
  surfaces stand for Caplan's geometry Edges (p. 51) and are never swapped; in 2D, that is every boundary and interface
  edge.
- Active list: after the first iteration of a split or swap pass, only the edges whose two end points were touched
  since the previous iteration began are listed (Alg. 3.2 and 3.5 go over all candidates in every iteration). An edge
  whose shell changes during an iteration, before its turn, is therefore evaluated in the next iteration and not in
  this one, which changes results. Collapse passes list after their first iteration the edges with an end point
  touched since the previous iteration began (Alg. 3.4 goes over all short edges): the collapses and the swap-out of
  an edge depend only on the balls of its end points and on bounds fixed for the pass, so an edge left out was
  rejected on its current balls before. As for the other passes, an edge whose ball changes during an iteration,
  before its turn, waits for the next one, which changes results by order; no edge is lost: without swap-outs, no
  short edge with an accepted collapse remains at the end of a pass (tested).
- Smoothing moves a vertex by a Newton step on the anisotropic ODT energy of its ball in edge form,
  `E(p) = Σ_τ |τ| Σ_{i<j} |xᵢ - xⱼ|²_{Mτ}` (`odtstep`; after Chen:2004aa and Chen:2007aa, see LITERATURE.md;
  derivation in the docstring), restricted to the tangent space of its surfaces (the `H`-orthogonal projection of the
  step), and halves a rejected step up to three times, instead of the edge forces of eq. 3.10 with `ω = 0.2` and one
  trial. The energy is that of the interpolation error of a quadratic with the metric as Hessian, so the step
  equidistributes the mesh in the metric where eq. 3.10 only pulls edges toward unit length. Measured on graded layers
  at equal numbers of simplices: errors of the linear interpolant equal or lower except +2 % on the 3D layer, worst
  quality in 4D 1.6 to 2 times higher, and a scatter of the results over vertex numberings 10 to 20 times smaller. In
  the schedule, the meshes have 10 to 35 % fewer simplices for the same metric (2D 25 to 35 %), at the same or better
  conformity (see roadmap item 3).
- The schedule runs the swaps below 0.8 for one iteration instead of five (p. 53) and leaves out the last swap passes
  of Alg. 3.6 (lines 20–22). Measured with the ODT step on medium-size 4D cases, graded and ungraded, against the full
  swap schedule: 22 to 36 % less time, the same number of simplices within 1 %, mean quality lower by 0.001 to 0.006,
  worst quality lower by 0.03 to 0.06 (0.37 to 0.40 → 0.31 to 0.35 on the graded cases), errors of the linear
  interpolant 1 to 3 % higher; in 2D and 3D (measured with eq. 3.10), 0.86 to 0.90 times the time at equal quality.
- Geometric fidelity is checked by conservation (volume per cell tag, measure per surface), not by projection onto
  the geometry; cavities of one cell tag without ghosts skip it, since a visible star fills them exactly. A star that
  would turn a ghost into a real simplex (`p` beyond the boundary) is rejected.
- With several workers, a pass processes its candidates in rounds (see "Parallel adaptation"): in classes of the sort
  key, scattered within a class, each round on the mesh as it was at its start, and the candidates whose cavities
  overlap that of an earlier selected one later. The order of Alg. 3.2, 3.4 and 3.5 (worst or longest first) holds
  between the classes of the list of one worker only: a round takes candidates from every list in turn.
- Gradation (`gradate_metric`) iterates over vertices instead of edges: every iteration reduces, at once, the metrics of
  all vertices next to one changed in the iteration before, from the metrics of that iteration (Jacobi), and a vertex
  intersects the grown metrics of its neighbors in the order of decreasing determinant (ties by the entries), each
  once, only those finer than its metric by more than `GRADETOL = 1e-6` in some direction. Alauzet (Sect. 5.1, p. 7)
  goes over the edges and reduces both end points in turn (Gauss–Seidel), so that the result depends on the order of
  the edges: the intersection of more than two metrics depends on the order (Remark 2.2, p. 4). The Jacobi form gives
  a result independent of the vertex numbering and of the number of threads, bit for bit (tested), and runs on
  threads (`threadedmap`). Measured (2026-12-14) against the edge loop run to convergence (from earlier research code)
  on Kuhn meshes: on the layer metrics of the tests, which commute, the same result up to round-off (`1e-14` in the
  logarithms of the relative eigenvalues); on random fields (at every vertex a random anisotropic metric, its sizes
  scaled by `exp(z)`, `z` standard normal), the two fixed points differ by up to 1.8 in those logarithms (median 0.06
  to 0.24, 2D to 4D), where the edge loop differs from itself under a renumbering by up to 0.63 (median below
  `5e-4`), with complexities within 1.1 %. `GRADETOL` from `1e-2` to `1e-6` adds at most one iteration and 12 % vertex
  updates.
- A star whose facets cannot be matched (`connect!`, the cache rule of p. 49) is rejected and counted in
  `Workspace.inconsistent`, not raised as an error: it cannot occur in a valid state after Proposition 1, so tests
  require the count to stay zero, but a bug must not abort an adaptation.

## Data layout

`Adaptation{d,N,T,L,G}` (internal, `N = d + 1`, `L = d²`) holds the working mesh. Removed items are tombstoned and
their slots reused through the free lists of the workers; output compacts and renumbers. Its last field, `geometry::G`,
is `NoGeometry()` (a singleton of zero size, so the other fields keep their offsets) or the `Geometry` of curved
boundaries (see "Boundaries").

- **Vertices:** `x::Vector{SVector{d,T}}`, `M::Vector{SMatrix{d,d,T}}` (the metric), `detM::Vector{T}` (its
  determinant, which selects the element metric, Caplan eq. 2.14), `bcell::Vector{Int32}` (the background simplex
  containing the vertex), `geo::Vector{Int32}` (geometric classification, see "Boundaries"), `vcell::Vector{Int32}`
  (one incident real simplex, the entry point for ball searches), `frozen::Vector{Bool}` (vertices no operator may
  move or remove; not a `BitVector`, whose flags share words that workers would write concurrently),
  `vtouch::Vector{Int}` (see "Stamps"). Vertex 0 is the virtual ghost vertex.
- **Background:** the input coordinates, simplices and neighbors, and `logM`, the logarithms of the input metrics, so
  that interpolation is a weighted sum. Never modified.
- **Simplices:** `cells::Vector{SVector{N,Int32}}`; `nbr::Vector{SVector{N,Int32}}`, the neighbor opposite each local
  vertex; `tag::Vector{Int32}`, the cell tag for real simplices and the boundary facet tag for ghosts;
  `quality::Vector{T}`, the quality of real simplices (Caplan eqs. 2.14, 2.17; NaN for ghosts), which every pass reads.
  `cells[k][1] == -1` marks a free slot.
- **Stamps:** `stamp::Vector{Int}`, per simplex slot the time of its last change: filled, a neighbor replaced or a
  vertex moved; time is `clock`, the number of mesh changes (`apply!`, `relocate!`; with several workers, of rounds).
  A pass remembers the edges whose operation it rejected, with the time (`Workers.rejected`, kept over the iterations
  of the pass, one entry per edge, a list per owner of the edge), and skips them while no simplex of their cavity has a
  later stamp: the evaluation depends only on the simplices of the cavity, their vertices and the outer simplices of
  its boundary, and the acceptance bounds of a pass never widen (see `isrejected`). `vtouch` holds per vertex the time
  of the last change of a simplex containing it, set together with the stamps. In a pass that removes no vertices
  (split and swap passes), an edge rejected at time `t` with an end point not touched since `t` still exists and has
  an unchanged shell (`untouched`), so its shell is not built; and the active list of a pass (see the deviations)
  lists only edges with both end points touched since the previous iteration began.
- **Orientation:** the closed mesh is consistently oriented: two simplices sharing a facet induce opposite
  orientations on it. Real simplices have positive volume. A ghost on the facet opposite local vertex `i` of a real
  simplex `κ` is `κ` with `vᵢ` replaced by 0 and the two other vertices of lowest local index swapped (an odd
  permutation). Insertion replaces, in each simplex of `C` that owns a facet of `∂C`, the vertex opposite that facet
  by `p`; this keeps the orientation consistent without any case for ghosts, and a new real simplex is valid iff its
  volume is positive (visibility).
- **Scratch:** cavity, cavity boundary, inserted star, ball of `p` and edge lists live in a `Workspace`, one per
  worker, passed explicitly to every kernel and operator; nothing scratch is stored in `Adaptation`. `Workers` holds
  the workspaces and the state of a pass shared by them (candidate lists, rejections). Visited marks are epoch stamps
  (`Marks`), so nothing is cleared between operations. Slots are created and freed only through `newcell!`,
  `newvertex!`, `freecell!` and `freevertex!`, from and to the free slots of the worker (`Workspace.freecells`,
  `freeverts`); a worker alone (`Workspace.serial`) grows the mesh arrays when its pool is empty, the workers of a
  round only take slots their pools hold. A mesh change goes only through `apply!` (topology) or `relocate!`
  (smoothing), each after a valid evaluation of the same re-insertion vertex: `evaluate`, or for the move of a vertex
  whose ball has one cell tag and no ghost, `moveball!`, which tests visibility and the quality floor only. The other
  tests of `evaluate` cannot fail there: the moved simplices are the cones from `p` over the facets of the ball opposite
  `p` (its link), which stay in place, with unchanged vertex sets and neighbors, so no simplex is repeated
  (Proposition 1) and the facets match as before; the facets that move contain `p` and lie between two simplices of the
  ball, inside one cell tag, so no surface changes; and the signed volumes of the cones over the closed link sum to a
  value independent of the apex, so the volume of the cell tag is conserved. `relocate!` takes the new qualities from
  the evaluation (the star of a ball has a simplex per simplex of the ball, in its order) and leaves the ball in place.
- **Tags through operators:** each facet of `∂C` belongs to exactly one simplex of `C`, and the simplex inserted on it
  inherits that simplex's tag. This one rule carries cell tags and boundary tags (via ghosts) through every operator.

## Parallel adaptation

`adapt(...; threads)` runs every pass with `threads` workers (by default the number of Julia threads). The design keeps
the operators unchanged and serial; only the order in which a pass processes its candidates changes (`process!`):

- **Lists:** the worker `(v - 1) % nw + 1` owns vertex `v` (`owner`). It lists the candidate edges `(v, w)`, `v < w`, of
  a pass (from the balls of its vertices, or sent to it by the workers scanning the simplices) and keeps their
  rejections; the active lists of collapse passes, which keep no rejections, list an edge from its lower end point
  among the touched ones. One worker sorts its list by the key of the pass, as the serial schedule; several sort by
  classes of the key (lengths in factors `2^¼`, qualities in steps of 0.05) and within a class by a hash of the edge
  (`scramble`), so that the candidates of a round are spread over the mesh.
- **Rounds:** a round takes the candidates left by the last one and new ones from the lists in turn, up to `ROUNDSIZE`
  per worker. The workers prepare them concurrently on the mesh as it is at the start of the round (the filters of the
  pass, and the vertices of the cavity); a serial step selects in order those whose cavities share no vertex with that
  of a candidate selected before; the workers commit the selected ones concurrently, in equal shares. A candidate that
  is not selected keeps its preparation for the next round while no vertex of its cavity has been touched.
- **Why the commits do not interfere:** selected cavities share no vertex. An outer simplex of `∂C` has `d ≥ 2`
  vertices in `C`, so it is neither in another cavity nor an outer simplex of one. An outer ghost behind a facet
  through the ghost vertex has only `d - 1` real vertices there: two cavities could share it in 2D, so in 2D a cavity
  also lists the vertices of the ghosts next to its own ghosts; an operation reads and writes only
  its cavity, the outer simplices (neighbors, stamps, the vertex number opposite `∂C`) and the vertices of its cavity.
  The one location two commits may write is `vtouch` of the vertex of an outer simplex opposite `∂C`, both with the
  time of the round. New simplices and vertices come from the pools of the committing worker; an operation that needs
  more slots or a surface set not interned yet is deferred to the next round (`defer!`), after a serial step that
  provides them.
- **Time:** every change of a round has the time of the round (`clock` advances once per round), rejections made in the
  preparation that of the round before. Within a round, no two changes touch the same cavity, so `isrejected` and
  `untouched` keep their meaning.
- **Determinism:** the result depends on the number of workers, not on the number of threads or their timing. One
  worker processes the candidates one after the other, in the order of the serial schedule, with the same result as
  before the parallel passes.
- **Threads:** a task per worker, pinned to a thread of its own while there are enough (as `@threads :static` does,
  which cannot run within threads; unpinned tasks share threads and wait for each other at the barriers: 4D, 32
  threads, 17.6 instead of 7.0 s). The rounds are separated by a barrier at which waiting workers spin briefly and then
  sleep. More workers than physical cores do not pay: on the 16 cores of the benchmark machine, 32 threads (SMT) take
  1.3 to 1.8 times as long as 16.

## Invariants

`check(a)` verifies all of them and is run after every operator in the tests (`debug = true`):

1. Every live simplex has `N` distinct vertices; real simplices have positive Euclidean volume (relative tolerance),
   and `quality[k]` is the quality of real simplex `k` (up to round-off, see "Performance").
2. Neighbor relations are symmetric, and neighbors share exactly the facet opposite the local vertex.
3. Every facet is shared by exactly two simplices (the mesh with ghosts is closed); no two simplices have the same
   vertex set.
4. Ghost facets are exactly the boundary facets, and a ghost's tag is a boundary tag.
5. `vcell[v]` is a live real simplex containing `v`, and `detM[v]` is `det(M[v])` (up to round-off, see "Performance"),
   for every live vertex.
6. The volume of each cell tag and the measure of each surface equal their initial values (exact for piecewise planar
   surfaces, up to round-off); no new cell tags or surfaces appear. With curved boundaries, this holds for the surfaces
   that are not exempt and the cell tags without a vertex on a curved surface (see "Boundaries").
   6b. Every live vertex on a curved surface lies on it (`PROJTOL`).
7. Every vertex is classified on exactly the surfaces of its incident boundary and interface facets (see
   "Boundaries").
8. Every simplex is consistently oriented with its neighbors (opposite induced orientations on the shared facet).
9. No slot is stamped later than `clock`. Every change of a simplex sets its stamp to the time of the change; `check`
   cannot verify this, so the stamps are set only in `newcell!`, `apply!` and `relocate!`.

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
- **Geometry:** for a planar tag, staying on the tag's facets keeps the boundary exact, and conservation (invariant 6)
  enforces it. Without `project`, curved boundaries keep the input polygon (no geometry error is introduced, but none is
  removed either). Curved tags (`adapt(...; project, curved)`, `geometry.jl`) need `project(tag, x)`, a user function
  that returns a point of that surface near `x`: idempotent, pure and thread-safe. This is the reduced version of the
  design (`notes/projection_design.md` of the A1 paper; a later full version may add parametrizations and coarsening):
  - A split of an edge on curved surfaces puts the new vertex at the projected midpoint. On a ridge, the projections
    onto the surfaces of the edge alternate (planar ones onto their plane, computed from their facets) until a sweep
    moves the point by at most `PROJTOL` (`1e-8` times the bounding box diagonal of the input), for at most `MAXPROJ`
    sweeps; one surface takes one projection. The split is rejected if that fails, if the point moves by more than half
    the edge or if the cavity is not visible from it.
  - Smoothing takes the step in the tangent space of the chords (as for planar surfaces) and projects the result; a
    failed projection halves the step.
  - Collapses and swaps that change facets of a curved tag are rejected (`fits`: the re-insertion vertex is an existing
    vertex at its position). Edges on a curved surface count as geometry Edges (`edgerank`): they are not swapped, and
    their splits are not rejected for short edges, since the swap-out that would follow is rejected as well, and the
    edge stayed a long chord (cylinder, `h = 0.2`, the last of 4 adaptations: 83 of 118 long curved edges blocked so
    before the change). Curved boundaries are therefore refined but never coarsened below the resolution of the input.
  - Conservation is waived per cavity, where the cavity contains a ghost of a curved tag: there, the volume changes of
    the cell tags and the measure changes of the exempt surfaces (the curved ones, and planar ones sharing a ridge with
    a curved one, whose measure moves with the ridge) are not tested. In their place, every new boundary facet must be
    within 45° (`FOLDCOS`, Mmg's ridge angle) of the facet it replaces (no fold), and a smoothing move must not increase
    the largest distance of a facet centroid from the curved surface in its cavity. Without the last test, smoothing
    turned boundary facets into chords that no split could bring back (the projected midpoint was not visible from the
    shell): on the cylinder at `h = 0.1`, a Hausdorff distance of 0.23 instead of 0.0025. Other cavities keep the
    full test, so planar tags that do not meet a curved one stay exact. A waiver of whole faces (simpler) would have
    given up exactness on all faces of a box with one curved side, for no saving: the per-cavity test is one scan of
    the cavity, made only in the `Geometry` method.
  - Input: every vertex on a curved tag must lie on its surface within `PROJTOL` (an `ArgumentError` names the vertex
    and its distance); a planar tag that meets a curved one must be planar (checked; else it must be declared curved).
  - Zero cost without `project`: every hook (`splitpoint`, `surfacemove`, `fits`, `edgerank`, `checkgeometry`) has a
    `NoGeometry` method that returns a value the caller has anyway, so the default path compiles to the same code as
    before (`tools/irdiff.jl` compares the optimized typed IR of everything `adapt!` reaches; `test/geometry.jl` checks
    that the hooks compile to a single return and that the field offsets are unchanged). Write a new hook the same
    way: a `NoGeometry` method that returns an argument or `nothing` can leave a placeholder statement in the IR,
    returning an SSA value of the caller (such as `ws.tagvolume`) does not.
- Feature detection by angle is not done: put every ridge between different tags. For space-time meshes of
  `Ω × [0, T]` the time faces and the lateral surface are different tags anyway.

## Public API

- `adapt(x, cells, metric; cell_tags, facets, facet_tags, frozen, kwargs...) -> (; x, cells, cell_tags, facets,
  facet_tags, metric, stats)`: one adaptation (Alg. 3.6). `x` is a vector of `SVector{d}` or a `d × n` matrix,
  `cells` and `facets` vectors of `SVector`s or matrices of vertex numbers, `metric` one symmetric positive definite
  `d × d` matrix (`SMatrix` or `Matrix`) per vertex, `frozen` a mask or vertex numbers. The output holds vectors of
  `SVector`s, `Int32` vertex numbers and tags, the metric interpolated at the output vertices and `stats`
  (`AdaptStats`: time, operations, swapouts and cells of every pass). `threads` is the number of workers (see
  "Parallel adaptation"). `kwargs` are those of `adapt!`: `ℓ0`, `fdof`, `swapout`, `qsplit`, `qcollapse`, `ℓmax`,
  `debug`. Type-stable for `SVector` input. `project` and `curved`: curved boundary tags and their projection
  `project(tag::Int32, x::SVector{d}) -> SVector{d}` (see "Boundaries"), called concurrently by all workers.
- `check(x, cells; cell_tags, facets, facet_tags)`: validity of an input or output mesh.
- Metric utilities: `implied_metric(x, cells)`, `limit_metric(M, Mimplied; href)` (Alg. 3.7), `intersect_metric(A, B)`
  (of two static metrics) and `gradate_metric(x, cells, metric; β = 1.5)` (Alauzet's metric-space gradation). The plan
  named the last two `intersect` and `gradation`: a method of `Base.intersect` for static matrices would be type
  piracy, and an exported function of that name would clash with `Base.intersect`; the names follow `implied_metric`
  and `limit_metric` (to be decided by the maintainers). Planned: `optimal_metric(H, vol, complexity; p)`
  (`L^p`-optimal metric from vertex Hessians), `scale_metric` (to a target complexity).
- Planned: `extrude(x, cells, times; ...)`: `Ω × [t₀, t_n]` as time slabs, each prism split into `d + 1` simplices by
  the staircase rule on global vertex numbers, which is conforming across neighbors.
- Statistics: `edgelengths`, `qualities` in a metric given per vertex, for conformity reports (as in Caplan Fig. 3.14,
  Table 3.4).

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
2. **Operators** (done): cavity kernel with Proposition 1, smoothing, collapse, split, edge swaps; the schedule of
   Alg. 3.6 with swapout; `adapt` on planar boundaries; tests in `d = 2, 3, 4`.
3. **Performance:** allocation-free kernels, profiling, the throughput gate; edge lists without sorting where possible.
   Done in three rounds:
   - First round (2026-11-05; one thread on an AMD Ryzen 9 9950X, Julia 1.12; three cycles of a 4D moving-front
     benchmark and one avro input of 828k pentatopes): 2.7 to 3.0 times faster, 9 800 to 13 800 pentatopes/s, the output
     unchanged except for the fixed summation order of `quadratic` (changes within the scatter between nearby inputs).
     The changes: swap and split passes skip edges whose cavity is unchanged since their rejection (stamps), cached
     `det(M)` and simplex qualities, one determinant per new simplex, Proposition 1 from the outer simplices, quality
     tested as each new simplex is built, the edge length range of a swap pass recomputed only after an extreme edge is
     swapped, shell seeds found without the whole ball.
   - Second round (2026-11-08; same machine; inputs of 0.2M to 3.5M cells in 2D, 3D and 4D dumped from an adaptive loop
     for a moving front, see `bench/adapt.jl`): 1.2 to 1.6 times faster. The changes: threshold tests on edge lengths by
     the bounds of the logarithmic mean, no search for the surfaces of an edge with a uniform shell, no shell for edges
     whose rejection provably still holds (`untouched`), `connect!` by hashing, the powers of `quality` by `sqrt` and
     `cbrt`, the active list and the improvement factor of swaps (see the deviations). The last three change results
     little: quasi-unit edges and mean quality within 0.001, cells within 0.15 %, the worst quality by −0.028 to +0.001
     (it scatters between nearby inputs). The lower bound of the 3D layer case in `test/adapt.jl` is 0.75 since this
     round, by maintainer decision: the swap factor gives 0.79, and the code before the round scatters from 0.76 to 1.09
     over the widths and iteration counts around that case.
   - Third round (2026-12-08; one thread, Julia 1.13; 2D, 3D and 4D cases, graded and ungraded, each adapted from a Kuhn
     mesh through limited metrics to its target, then three moves of the front): the ODT smoothing step with the fast
     test of interior moves, Hilbert renumbering at construction, active collapse lists, linear-time swap candidates,
     the lean schedule and the swap-out rule of split passes (see the deviations), and the cavity boundary of balls
     and shells built from the facets opposite their center vertices. 1.9 to 2.9 times faster over the suites (per
     case 38 to 71 % less time; 4D steps 11 800–20 800 → 36 400–37 100 pentatopes/s); with 2, 4 and 8 threads 1.9 to
     2.3 times faster than before with as many threads. Output: 10 to 35 % fewer simplices for the same metric on the
     graded cases, quasi-unit edges within −0.7 to +0.6 points, worst quality higher in most cases (3D Linear 0.22 →
     0.40), errors of the linear interpolant at equal numbers of simplices equal or lower except +1 to +3 % on two 3D
     cases. Code: 1648 → 1805 lines.

   Known limitations: results depend in the last bit on the platform and, in 3D, on the inlining of StaticArrays' 3 × 3
   determinant. `locate` uses a deterministic walk that can cycle on non-Delaunay meshes (bounded by `MAXWALK`; a
   stochastic walk terminates). Two regressions of the third round were accepted for the speed, by maintainer decision,
   and are left to future work: the graded 3D sphere at every thread count (quasi-unit edges −0.7 to −0.9 points, worst
   quality 0.18–0.22 → 0.12–0.15, simplices above quality 0.8 −3 to −4 points, at 5 to 10 % lower errors), and the
   ungraded 2D layer of stretch 1000 with 8 threads (worst quality 0.58 → 0.014, H1 error +8.5 %; with 2 and 4 threads
   it improves, and the earlier code itself scatters from 0.15 to 0.58 there, since the ungraded layer is not resolved).
   The 4D layer of `test/adapt.jl` (about 1000 simplices, six limited steps) is tested in the metric of its last
   adaptation since this round, by maintainer decision: in the target metric its quasi-unit edges fell from 0.84 ± 0.02
   to 0.82 ± 0.03 over nearby widths, step counts and size ratios (0.78 on the test case itself with 1 and 8 threads;
   worst 0.75), and the mean quality from 0.72 to 0.64, mostly from the ODT step; in the metric it was given it reaches
   0.88 ± 0.01 (at least 0.85, with 1 to 8 threads). The limited iteration converges less closely to a target the mesh
   cannot resolve, while `adapt` meets the metric it is given.
4. **Metric utilities** and `extrude`. Done: `implied_metric`, `limit_metric`; `intersect_metric` and `gradate_metric`
   (2026-12-14; see "Method" and the deviations). Measured on a layer whose size across an oblique plane jumps by a
   factor 20 (2D) and 10 (3D), eight limited adaptations from a Kuhn mesh (`test/gradation.jl`), conformity in the
   metric each mesh was adapted to, without and with gradation (`β = 1.5`), one thread: 2D 912 → 1453 simplices,
   quasi-unit edges 0.967 → 0.995, worst quality 0.07 → 0.73; 3D 2226 → 3344, 0.890 → 0.984, 0.12 → 0.42 (4 threads:
   2D 944 → 1456, 0.974 → 0.997, 0.08 → 0.68; 3D 2328 → 3311, 0.890 → 0.983, 0.20 → 0.53). Cost (AMD Ryzen 9 9950X,
   Julia 1.13): a field of random jumps on a 4D Kuhn mesh of 240 000 pentatopes 1.7 s on one thread, 0.52 s on 4 and
   0.32 s on 8, with the same result; a 3D layer on 4913 vertices 0.05 s, the edge loop of the earlier research code
   0.30 s. Code: 1805 → 1893 lines.
5. **MicroFE.jl extension** (in MicroFE.jl, by maintainer decision there).
6. **Parallel adaptation** (done for the passes, 2026-11-20; see "Parallel adaptation"): rounds of non-overlapping
   cavities instead of partitions with frozen interfaces (after Loseille): 4D meshes have about 20 pentatopes per
   vertex, so a part per thread would be only a few vertices wide, and most cavities would cross an interface. Measured
   on the AMD Ryzen 9 9950X (16 cores, Julia 1.13, threads pinned with `JULIA_EXCLUSIVE=1`; the moving-front inputs of
   item 3, 0.2M to 3.5M cells, against one thread): 5.3 to 7.5 times faster on 16 threads (4D 0.91M cells: 129 →
   17.1 s), 3.6 to 4.7 times on 8. One worker gives the serial output bit for bit (except for the last bit in 3D, see
   "Performance") and is 1 to 3 % slower. With 16 workers, quasi-unit edges change by -0.0018 to +0.0010 and mean
   quality by -0.0019 to -0.0006 (output cells within 0.7 %). Known costs at 16 threads: the work per operation is about
   1.5 times that of one thread (rebuilt cavities, candidates prepared again after their cavity changed, the lower clock
   and shared caches of 16 busy cores), and workers wait at the barrier for about a sixth of the time. 32 to 96
   candidates per worker and round differ by a few percent.
7. **Curved boundaries** (reduced version done, 2026-12-17; see "Boundaries"): `project` per curved tag; splits and
   smoothing on the surfaces, no collapses or swaps of curved facets, conservation waived per cavity. Measured
   (`test/geometry.jl`; isotropic size `h`, 4 limited adaptations from a mapped Kuhn mesh, one thread), the volume
   error and the Hausdorff distance of the boundary (facet centroids and vertices) from the surface, for `h` halved
   twice, and in brackets the input polygon: disk (`h = 0.2`): volume 0.025, 0.0042, 0.0012 (0.088), distance 0.0077,
   0.0017, 0.00058 (0.027); ball (`h = 0.4`): 0.23, 0.055, 0.015 (0.98), 0.040, 0.0098, 0.0027 (0.14); cylinder
   (`h = 0.4`): 0.076, 0.018, 0.0046 (0.31), 0.038, 0.0092, 0.0025 (0.076); the rotating square 2D+t (`h = 0.4`,
   helicoidal sides, where volume errors of either sign cancel): distance 0.023, 0.0067, 0.0018 (0.026); the rotating
   cube 3D+t (`h = 0.5, 0.35, 0.25`, 2 adaptations): 0.067, 0.041, 0.032 (0.058). The cost of the projection is small
   (one thread, untimed sanity runs): the faces of the unit cube declared curved with exact plane projections, against
   the planar default, 2.45 against 2.45 µs per output cell in 2D, 12.2 against 11.1 in 3D and 27.2 against 28.3 in 4D
   (the operations differ: no collapses or swaps on the faces); a ball of 0.3M tetrahedra, 10.3 against 10.5 µs.
   Without `project`, the compiled default path is unchanged (`tools/irdiff.jl`: 414 method instances, `d = 2, 3, 4`)
   and the outputs are bit for bit those of f6907de (`tools/bitidentity.jl`, 1 and 4 threads). Code: 1893 → 2027
   lines. Open: moving space-time domains beyond a rotating box, coarsening along curved surfaces, a parametrization for
   CAD surfaces.
