# Tests of the parallel passes (`process!`): several workers adapt a mesh validly, with a check after every operation,
# and deterministically for a fixed number of workers, on as many threads as Julia has.

using SimplexAdapt: Workers

@testset "several workers, d = $d" for d in 2:4
    @testset "every operation checked, $nw workers" for nw in (2, 3)
        # the case of "adapt!, every operation checked"
        a, _ = kuhnstate(d == 4 ? 1 : 2, d, anisotropicmetric(d, d == 4 ? 0.3 : 0.2, d == 4 ? 0.6 : 0.4))
        wk = Workers(a, nw)
        stats = @inferred adapt!(wk, a; debug = true)
        @test sum(p -> p.operations, stats.passes) > 0
        @test stats.passes[end].cells == SimplexAdapt.ncells(a)
        @test stats.inconsistent == 0
        @test all(ws -> ws.serial[], wk.ws)                        # the workspaces are serial again
    end
    @testset "deterministic for a fixed number of workers" begin
        # a layer that refines and coarsens, so that the rounds leave candidates to the next ones
        f = layermetric(d, d == 4 ? 0.4 : 0.2, d == 4 ? 0.15 : 0.04, 0.1)
        mesh = kuhnmesh(d == 4 ? 2 : 4, d; interface = true)
        M = f.(mesh.x)
        out = [adapt(mesh.x, mesh.cells, M; mesh.cell_tags, mesh.facets, mesh.facet_tags, threads = 4,
                     debug = :passes) for _ in 1:2]
        @test out[1].x == out[2].x && out[1].cells == out[2].cells && out[1].facet_tags == out[2].facet_tags
        @test out[1].stats.inconsistent == 0
        @test check(out[1].x, out[1].cells; out[1].cell_tags, out[1].facets, out[1].facet_tags)
        # close to the serial schedule
        serial = adapt(mesh.x, mesh.cells, M; mesh.cell_tags, mesh.facets, mesh.facet_tags, threads = 1)
        @test abs(conformity(out[1], f).unit - conformity(serial, f).unit) < 0.05
        @test 0.9 < length(out[1].cells) / length(serial.cells) < 1.1
    end
    @test_throws ArgumentError Workers(kuhnstate(1, d)[1], 0)
end

@testset "several workers within threads" begin
    # adaptations run concurrently, each with two workers, give the same mesh
    mesh = kuhnmesh(4, 2)
    M = fill(SMatrix{2,2}(Diagonal(SVector(400.0, 100.0))), length(mesh.x))
    out = Vector{Any}(undef, 2)
    Threads.@threads for i in 1:2
        out[i] = adapt(mesh.x, mesh.cells, M; mesh.facets, mesh.facet_tags, threads = 2)
    end
    @test out[1].x == out[2].x && out[1].cells == out[2].cells
end

@testset "several workers: boundary operations next to each other" begin
    # uniform refinement of a square: rounds with splits of boundary edges one edge apart, whose cavities share an outer
    # ghost unless the ghosts next to a cavity are listed with it (2D); `debug` checks that no two operations of a
    # round change the same outer simplex
    a, _ = kuhnstate(4, 2, x -> I / 0.06^2)
    stats = adapt!(Workers(a, 4), a; debug = true)
    @test stats.inconsistent == 0
end
