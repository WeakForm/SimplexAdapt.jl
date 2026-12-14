# Literature

SimplexAdapt.jl implements methods from the publications below. Each entry says what was taken and where it is used,
followed by its BibTeX record. Section, equation and algorithm numbers refer to the publication; page numbers of the
thesis are PDF pages.

## Metric-based adaptation with cavity operators

**Caplan (2019).** Four-dimensional anisotropic mesh adaptation for spacetime numerical simulations. PhD thesis,
Massachusetts Institute of Technology.

The method of the package; its implementation in the thesis is avro.

- Metric geometry (Sect. 2.2–2.3): the edge length with the end point metrics and a geometric variation of the length
  between them (eq. 2.12); simplex volume and quality under one constant metric, that of the vertex with the largest
  determinant (eqs. 2.14, 2.17); quasi-unit edges, of length in `[1/√2, √2]` (eq. 2.16). Used in `src/metric.jl`.
- The metric field (pp. 33–35): the input mesh kept as a static background mesh, with log-Euclidean interpolation of
  its vertex metrics (eq. 2.15) at the barycentric coordinates of the background simplex that contains a point. Used
  in `src/background.jl`.
- The metric under which a simplex has unit edges (eq. 2.19), averaged log-Euclidean at the vertices (eq. 2.15), and
  the limiting of the step from the implied to the target metric (Alg. 3.7, eq. 2.45). Used in `implied_metric` and
  `limit_metric` (`src/metricfield.jl`). The step is limited by its eigenvalues instead of entrywise as in eq. 2.45,
  so that the limit does not depend on the coordinate axes.
- The cavity operator (Sect. 3.2): a cavity (eq. 3.2) replaced by the star of a re-insertion vertex (eq. 3.3), valid
  if every new simplex is visible (eq. 3.4) and none is repeated (Proposition 1, p. 49). Used in `src/cavity.jl`.
- The operators as choices of cavity and re-insertion vertex (Table 3.1): vertex smoothing (Alg. 3.1; the step is the
  ODT step below instead of eq. 3.10), edge swaps (Alg. 3.2, 3.3), edge collapse (Alg. 3.4) and edge split (Alg. 3.5),
  with the DOF control in 4D (pp. 53–54). Used in `src/smooth.jl`, `src/swap.jl`, `src/collapse.jl` and `src/split.jl`.
- The schedule (Sect. 3.4, Alg. 3.6): collapses and splits with swaps when they are rejected (swapout), then swaps
  and smoothing; the boundary closed by ghost simplices (Alg. 3.6, line 1). Used in `src/schedule.jl` and
  `src/state.jl`.
- The complexity of a metric (eq. 3.15) and the fraction of quasi-unit edges as measures of conformity. Used in
  `test/adapt.jl`.

<details><summary>BibTeX</summary>

```bibtex
@phdthesis{Caplan:2019aa,
  author = {Caplan, Philip Claude},
  title  = {Four-Dimensional Anisotropic Mesh Adaptation for Spacetime Numerical Simulations},
  school = {Massachusetts Institute of Technology},
  year   = {2019},
  url    = {https://dspace.mit.edu/handle/1721.1/122367}
}
```

</details>

**Loseille, Alauzet, Menier (2017).** Unique cavity-based operator and hierarchical domain partitioning for fast
parallel generation of anisotropic meshes. *Computer-Aided Design* 85, 53–67.

- The unique cavity-based operator (Sect. 2.5, eq. 1): every mesh modification is the re-insertion of one vertex in a
  cavity, `H_{k+1} = H_k − C_P + B_P`. Caplan's cavity operator generalizes it to any dimension (Sect. 3.2 there).
  Used in `src/cavity.jl`.
- The generation of a unit mesh by collapses and splits followed by an optimization of the quality (Sect. 2.1–2.2),
  which Caplan's schedule builds on (Sect. 3.4 there). Used in `src/schedule.jl`.
- Hierarchical domain partitioning (Sect. 3): the model for parallel adaptation in the roadmap of `CONTRIBUTING.md`.

<details><summary>BibTeX</summary>

```bibtex
@article{Loseille:2017aa,
  author  = {Loseille, Adrien and Alauzet, Fr{\'e}d{\'e}ric and Menier, Victorien},
  title   = {Unique Cavity-Based Operator and Hierarchical Domain Partitioning for Fast Parallel Generation of
             Anisotropic Meshes},
  journal = {Computer-Aided Design},
  year    = {2017},
  volume  = {85},
  pages   = {53--67},
  doi     = {10.1016/j.cad.2016.09.008}
}
```

</details>

## Metric fields

**Alauzet (2010).** Size gradation control of anisotropic meshes. *Finite Elements in Analysis and Design* 46(1–2),
181–202.

- The intersection of two metrics by simultaneous reduction: the larger eigenvalue in their common principal
  directions (Sect. 2.3.1, PDF pp. 3–4); the intersection of more than two depends on the order (Remark 2.2). Used in
  `intersect_metric` (`src/metric.jl`), computed from `M₁^-½ M₂ M₁^-½` instead of `M₁⁻¹ M₂`.
- Size gradation with the metric-space law: every vertex grows its metric along an edge by `η² = (1 + ℓₚ(pq) ln β)⁻²`
  with the length in its own metric (eq. 9, PDF p. 6), and every vertex metric is intersected with the grown metrics of
  its neighbors until nothing changes (eq. 11 and the algorithm of Sect. 5.1, PDF p. 7). Used in `gradate_metric`
  (`src/metricfield.jl`), which reduces all vertices of an iteration at once instead of edge by edge (see the
  deviations in `CONTRIBUTING.md`). The physical-space, mixed and exp-metric-space laws (eqs. 10, 12, Sect. 6.2) are
  not used.

<details><summary>BibTeX</summary>

```bibtex
@article{Alauzet:2010aa,
  author  = {Alauzet, Fr{\'e}d{\'e}ric},
  title   = {Size Gradation Control of Anisotropic Meshes},
  journal = {Finite Elements in Analysis and Design},
  year    = {2010},
  volume  = {46},
  number  = {1--2},
  pages   = {181--202},
  doi     = {10.1016/j.finel.2009.06.028}
}
```

</details>

## Smoothing and memory locality

**Chen, Xu (2004).** Optimal Delaunay triangulations. *Journal of Computational Mathematics* 22(2), 299–308.

- Optimal Delaunay triangulations: meshes that minimize the error of the linear interpolant of `|x|²` (Def. 2.2, Thm.
  2.3, 2.4 for `xᵗHx`, PDF p. 4), and vertex smoothing (eq. 1.3, PDF p. 2) that moves a vertex to the minimizer of that
  error over its ball. The smoothing step of `odtstep` is a Newton step on this energy in the form
  `Σ_τ |τ| Σ_{i<j} |xᵢ - xⱼ|²` (the interpolation error of a quadratic on a simplex), with the metric as Hessian
  (derived in the docstring of `odtstep`). Used in `src/smooth.jl`.

<details><summary>BibTeX</summary>

```bibtex
@article{Chen:2004aa,
  author  = {Chen, Long and Xu, Jinchao},
  title   = {Optimal {Delaunay} Triangulations},
  journal = {Journal of Computational Mathematics},
  year    = {2004},
  volume  = {22},
  number  = {2},
  pages   = {299--308},
  doi     = {10.4208/jcm.v22.n2.p299}
}
```

</details>

**Chen, Sun, Xu (2007).** Optimal anisotropic meshes for minimizing interpolation errors in L^p-norm. *Mathematics of
Computation* 76(257), 179–204.

- The anisotropic setting: the interpolation error of a function with a given Hessian, a metric, as the energy that
  optimal meshes minimize (the error bound by the edge vectors in the Hessian, Lemma 2.1, PDF p. 4). Used in
  `src/smooth.jl` (the element metric as the Hessian of the quadratic).

<details><summary>BibTeX</summary>

```bibtex
@article{Chen:2007aa,
  author  = {Chen, Long and Sun, Pengtao and Xu, Jinchao},
  title   = {Optimal Anisotropic Meshes for Minimizing Interpolation Errors in $L^p$-Norm},
  journal = {Mathematics of Computation},
  year    = {2007},
  volume  = {76},
  number  = {257},
  pages   = {179--204},
  doi     = {10.1090/S0025-5718-06-01896-5}
}
```

</details>

**Skilling (2004).** Programming the Hilbert curve. *AIP Conference Proceedings* 707, 381–387.

- The Hilbert index of a point in `d` dimensions (the transpose form, `AxestoTranspose`, PDF p. 8, with the bits
  interleaved). Used in `hilbertindex` (`src/renumber.jl`) to renumber vertices and simplices for memory locality.

<details><summary>BibTeX</summary>

```bibtex
@inproceedings{Skilling:2004aa,
  author    = {Skilling, John},
  title     = {Programming the {Hilbert} Curve},
  booktitle = {Bayesian Inference and Maximum Entropy Methods in Science and Engineering: 23rd International Workshop},
  series    = {AIP Conference Proceedings},
  volume    = {707},
  pages     = {381--387},
  year      = {2004},
  doi       = {10.1063/1.1751381}
}
```

</details>

## Metrics and unit meshes

**Loseille, Alauzet (2011).** Continuous mesh framework part I: well-posed continuous interpolation error. *SIAM
Journal on Numerical Analysis* 49(1), 38–60.

- Unit elements and unit meshes with respect to a metric (Def. 2.1, 2.6), and the unique metric for which a given
  element is unit (Prop. 2.2), stated for tetrahedra. Its `d`-dimensional form (Caplan eq. 2.19) is the metric of a
  simplex in `implied_metric` (`src/metricfield.jl`).
- Quasi-unit elements, with edge lengths in `[1/√2, √2]` (Def. 2.7), the target of `adapt` and the conformity measure
  of the tests.
- The complexity of a metric, `∫ √det M dx`, the continuous counterpart of the number of vertices (Sect. 2.3). Used in
  `test/adapt.jl`.

<details><summary>BibTeX</summary>

```bibtex
@article{Loseille:2011aa,
  author  = {Loseille, Adrien and Alauzet, Fr{\'e}d{\'e}ric},
  title   = {Continuous Mesh Framework Part I: Well-Posed Continuous Interpolation Error},
  journal = {SIAM Journal on Numerical Analysis},
  year    = {2011},
  volume  = {49},
  number  = {1},
  pages   = {38--60},
  doi     = {10.1137/090754078}
}
```

</details>
