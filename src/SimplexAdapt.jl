"""
    SimplexAdapt

Metric-based adaptation of conforming simplicial meshes in any dimension (written for 4D space-time meshes). Design,
invariants and roadmap: CONTRIBUTING.md.
"""
module SimplexAdapt

using LinearAlgebra, StaticArrays

export adapt, check, edgelengths, qualities, implied_metric, limit_metric, intersect_metric, gradate_metric

include("metric.jl")
include("state.jl")
include("renumber.jl")
include("cavity.jl")
include("geometry.jl")
include("background.jl")
include("parallel.jl")
include("split.jl")
include("smooth.jl")
include("collapse.jl")
include("swap.jl")
include("schedule.jl")
include("metricfield.jl")
include("api.jl")

end
