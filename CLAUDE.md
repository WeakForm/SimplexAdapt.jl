# SimplexAdapt.jl — instructions for coding agents

SimplexAdapt.jl adapts simplicial meshes of any dimension to a metric field (cavity operators after Caplan's thesis).
The rules for everyone are in `CONTRIBUTING.md`. Read before writing code: "Size", "Code", "Performance", "Acceptance
gates", and for the files you touch "Method", "Data layout", "Invariants" and "Boundaries". For planning: "Roadmap".

## Rules for agents

- Work only on the files of your task and their tests. Don't change contracts (data layout, invariants, public API in
  `CONTRIBUTING.md`); if one is wrong or missing, stop and report it with a concrete proposal.
- **Every operator you write is tested with `check` after every application, in `d = 2, 3, 4`.** An invariant
  violation is a bug in the operator, never a reason to relax `check`.
- Formulas from the literature are copied from the rendered PDF page and cited in a comment (`(Caplan eq. 2.17)`).
- **Never add, remove, update or instantiate packages yourself.** Propose it with a reason and wait.
- Develop with the installed Julia (1.13). Never install another Julia version.
- Before finishing, run `julia --project -e 'using Pkg; Pkg.test()'`, `julia -t 4 --project -e 'using Pkg; Pkg.test()'`
  (the tests run on as many threads as the calling process has; on one, the parallel workers only take turns) and
  `julia tools/loc.jl`.
- Final report: what was implemented, deviations, test results, line count change, allocation and throughput numbers
  where relevant.
- Commit to your own branch. End messages with `Assisted-by: <model name> <noreply@anthropic.com>`; never use
  `Co-Authored-By` and never add session links or IDs.
