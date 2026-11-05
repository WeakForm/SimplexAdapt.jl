"""
    SimplexAdapt

Metric-based adaptation of conforming simplicial meshes in any dimension (written for 4D space-time meshes). Design,
invariants and roadmap: CONTRIBUTING.md.
"""
module SimplexAdapt

using LinearAlgebra, StaticArrays

include("metric.jl")
include("state.jl")
include("cavity.jl")
include("background.jl")
include("split.jl")
include("smooth.jl")
include("collapse.jl")
include("swap.jl")

end
