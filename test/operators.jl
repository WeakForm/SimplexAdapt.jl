# Tests of the operator passes: edge splits (Caplan Alg. 3.5) and vertex smoothing (Alg. 3.1).

# lengths of all edges in the vertex metrics
edgelengths(a) = [edgelength(a.M[v], a.M[w], a.x[w] - a.x[v]) for (v, w) in alledges(a)]

ncells(a) = count(c -> !isfree(c) && !isghost(c), a.cells)

@testset "operator passes, d = $d" for d in 2:4
    # metrics giving a few hundred splits (with a check after each) of the Kuhn mesh with n = 2
    h0, H, s = d == 4 ? (0.15, 0.5, 1.5) : (0.08, 1 / 3, 4.0)
    layer(x) = (h = h0 + 0.6 * abs(x[1] - 0.45); Diagonal(SVector(ntuple(i -> i == 1 ? 1 / h^2 : 1 / H^2, d))))
    constant(x) = Diagonal(SVector(ntuple(i -> s * i^2, d)))
    @testset "splitedges!, $name metric, qmin = $qmin" for (name, metric) in (("constant", constant), ("layer", layer)),
                                                          qmin in (nothing, 0.0)
        a, ws = kuhnstate(2, d, metric)
        ℓt = sqrt(2)
        e = SimplexAdapt.extremes(a)
        ℓ0, q0 = e.ℓmin, e.qmin
        n0 = ncells(a)
        n = splitedges!(ws, a, ℓt; qmin, debug = true)
        @test ncells(a) > n0 || n == 0
        qmin === nothing || @test n > 0
        # every edge still longer than ℓt is one whose split is rejected (Caplan Alg. 3.5, lines 22, 27, 29)
        ℓmin = clamp(ℓ0, 1 / 2, sqrt(2) / 2)
        fdof = d == 4 ? sqrt(2) : Inf
        for (v, w) in alledges(a)
            edgelength(a.M[v], a.M[w], a.x[w] - a.x[v]) > ℓt || continue
            @test !splitedge!(ws, a, v, w; ℓmin, qmin = something(qmin, q0), fdof)
        end
        @test check(a)
        @test ws.inconsistent[] == 0
    end

    @testset "smoothvertices!" begin
        a, ws = kuhnstate(2, d, layer)
        splitedges!(ws, a, sqrt(2); qmin = 0)
        frozen = [(v, a.x[v]) for v in eachindex(a.x) if a.frozen[v]]
        moved = smoothvertices!(ws, a; debug = true)
        @test moved > 0
        @test all(((v, x),) -> a.x[v] == x, frozen)
        # vertices stay on their planar surfaces: x₁ = 1/2 on the interface, x_k ∈ {0, 1} on the boundary
        for v in eachindex(a.x)
            a.vcell[v] > 0 || continue
            for j in surfaceset(a, v)
                s, t = a.surfaces[j]
                if s == SimplexAdapt.BOUNDARY
                    @test a.x[v][(t + 1) ÷ 2] == (iseven(t) ? 1 : 0)
                else
                    @test a.x[v][1] == 0.5
                end
            end
        end
        # the metric is re-interpolated at the moved vertices
        @test all(v -> a.vcell[v] == 0 || a.M[v] ≈ interpolatemetric(a, a.x[v], v, v)[1], eachindex(a.x))
        @test ws.inconsistent[] == 0
    end
end
