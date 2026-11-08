# README banner: supersonic inviscid flow over a cylinder, first-order finite volumes with MicroFE.jl, anisotropic
# metric-based adaptation with SimplexAdapt.jl. Computes the upper half (symmetry on y = 0). Run by docs/banner.sh.
#
# Output (this directory, or $OUT): final.vtu (density per cell and per vertex), checks.txt, log.txt.
using MicroFE, SimplexAdapt, StaticArrays, LinearAlgebra, SparseArrays, WriteVTK, Printf

BLAS.set_num_threads(Threads.nthreads())

env(k, v) = parse(Float64, get(ENV, k, string(v)))
const OUT = mkpath(get(ENV, "OUT", @__DIR__))

const γ = 1.4
const Ma = env("MA", 4.0)                    # freestream Mach number
const R0 = 1.0                               # cylinder radius, centre at the origin
const Xmin, Xmax, Ymax = -6.0, env("XMAX", 46.0), env("YMAX", 12.0)
const Ncyl = 120                             # facets of the polygon of the upper half of the cylinder
const Ncycles = Int(env("CYCLES", 14))
const Nfinal = env("NFINAL", 7000.0)        # target number of cells
const Hmin, Hmax, ARmax = env("HMIN", 0.08), env("HMAX", 2.0), env("AR", 40.0)
const Pnorm = env("P", 8.0)                  # L^p norm of the interpolation error the metric controls
const Sensor = get(ENV, "SENSOR", "rho")     # "rho" or "logrho"

# conserved variables; freestream with ρ = 1, c = 1, so p = 1/γ, u = Ma
conserved(ρ, u, p) = SA[ρ, ρ * u[1], ρ * u[2], p / (γ - 1) + ρ * (u ⋅ u) / 2]
pressure(U) = (γ - 1) * (U[4] - (U[2]^2 + U[3]^2) / 2U[1])
const U∞ = conserved(1.0, SA[Ma, 0.0], 1 / γ)

function flux(U, n)
    p, uₙ = pressure(U), (U[2] * n[1] + U[3] * n[2]) / U[1]
    SA[U[1] * uₙ, U[2] * uₙ + p * n[1], U[3] * uₙ + p * n[2], (U[4] + p) * uₙ], uₙ, sqrt(γ * p / U[1])
end
function hll(U, V, n)
    (F, u, c), (G, v, d) = flux(U, n), flux(V, n)
    a, b = min(u - c, v - d, zero(u)), max(u + c, v + d, zero(u))
    (b * F - a * G + a * b * (V - U)) / (b - a)
end
function speed(U, V, n)
    (_, u, c), (_, v, d) = flux(U, n), flux(V, n)
    max(abs(u) + c, abs(v) + d)
end
# state outside a boundary point: freestream at the inflow (left), the inside state at the supersonic outflow (right,
# top), the mirrored state on the walls (cylinder and symmetry axis)
function ghost(U, (; x, n))
    x[1] < Xmin + 1e-9 ? oftype(U, U∞) :
    x[1] > Xmax - 1e-9 || x[2] > Ymax - 1e-9 ? U :
    U - 2 * (U[2] * n[1] + U[3] * n[2]) * SA[zero(U[1]), n[1], n[2], zero(U[1])]
end

res_int(u, v, (; n)) = hll(inside(u), outside(u), n) ⋅ jump(v)
# the flux on the boundary: on walls only the pressure acts. The mirrored Riemann problem gives a wall pressure
# p + ρ uₙ² + b ρ uₙ, negative where the flow leaves the wall (base of the cylinder), so the wall pressure is the
# cell pressure, with the acoustic correction ρ c uₙ only for flow into the wall
iswall(x) = !(x[1] < Xmin + 1e-9 || x[1] > Xmax - 1e-9 || x[2] > Ymax - 1e-9)
function wallflux(U, n)
    p, uₙ = pressure(U), (U[2] * n[1] + U[3] * n[2]) / U[1]
    pw = p + U[1] * sqrt(γ * p / U[1]) * max(uₙ, zero(uₙ))
    SA[zero(pw), pw * n[1], pw * n[2], zero(pw)]
end
res_bnd(u, v, p) = (iswall(p.x) ? wallflux(u, p.n) : hll(u, ghost(u, p), p.n)) ⋅ v

# ------------------------------------------------------------------------------------------------------------------
# meshes: the initial mesh from Gmsh (polygon of the cylinder with Ncyl facets), classification of the boundary

function initialmesh()
    geo = joinpath(OUT, "initial.geo")
    write(geo, """
    Point(1) = {-1, 0, 0}; Point(2) = {1, 0, 0}; Point(3) = {0, 1, 0}; Point(4) = {0, 0, 0};
    Point(5) = {$Xmin, 0, 0}; Point(6) = {$Xmax, 0, 0}; Point(7) = {$Xmax, $Ymax, 0}; Point(8) = {$Xmin, $Ymax, 0};
    Line(1) = {5, 1}; Circle(2) = {1, 4, 3}; Circle(3) = {3, 4, 2}; Line(4) = {2, 6};
    Line(5) = {6, 7}; Line(6) = {7, 8}; Line(7) = {8, 5};
    Curve Loop(1) = {1, 2, 3, 4, 5, 6, 7};
    Plane Surface(1) = {1};
    Transfinite Curve{2, 3} = $(Ncyl ÷ 2 + 1);
    Field[1] = Distance; Field[1].CurvesList = {2, 3}; Field[1].Sampling = 200;
    Field[2] = Threshold; Field[2].InField = 1; Field[2].SizeMin = 0.05; Field[2].SizeMax = 1.5;
    Field[2].DistMin = 0.2; Field[2].DistMax = 8;
    Background Field = 2;
    Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;
    """)
    run(pipeline(`gmsh $geo -2 -format msh41 -o $(joinpath(OUT, "initial.msh"))`, stdout = devnull))
    m = readmesh(joinpath(OUT, "initial.msh"))
    m.x, m.cells
end

# boundary facets of (x, cells) with tags per straight piece: one tag per facet of the original cylinder polygon, so
# that a facet stays one planar tag after splits and corners of the polygon stay fixed
function boundaryfacets(x, cells)
    count = Dict{NTuple{2,Int32},Int}()
    for c in cells, (i, j) in ((1, 2), (2, 3), (3, 1))
        k = minmax(c[i], c[j])
        count[k] = get(count, k, 0) + 1
    end
    facets, tags = SVector{2,Int32}[], Int32[]
    for ((a, b), n) in count
        n == 1 || continue
        m = (x[a] + x[b]) / 2
        # the axis first: facets on y = 0 next to the cylinder are not part of the polygon. Every tag is then planar.
        t = if abs(m[2]) < 1e-9
            m[1] < 0 ? 1 : 2
        elseif norm(m) < 1.2
            100 + clamp(floor(Int, atan(m[2], m[1]) / (π / Ncyl)), 0, Ncyl - 1)
        elseif abs(m[1] - Xmin) < 1e-9
            3
        elseif abs(m[1] - Xmax) < 1e-9
            4
        else
            5
        end
        push!(facets, SVector(a, b))
        push!(tags, t)
    end
    facets, tags
end

# ------------------------------------------------------------------------------------------------------------------
# the implicit pseudo-transient solve

struct Disc{M,X,Q,J,S}
    mesh::M
    X::X
    Q::Q
    J::J
    vol::S
    r::Vector{Float64}
end
function discretization(mesh)
    X, Q = Field(mesh, P0, 4), Field(mesh, P0)
    Disc(mesh, X, Q, sparsity(X, X; on = (Interior(), Boundary())), assemble((v, _) -> v, Q),
         zeros(4length(mesh.cells)))
end

function residual_jacobian!(d, U)
    fill!(nonzeros(d.J), 0); fill!(d.r, 0)
    linearize!(d.J, d.r, res_int, U, d.X; on = Interior())
    linearize!(d.J, d.r, res_bnd, U, d.X; on = Boundary())
    d.r
end
function speeds(d, U)
    s = assemble((u, v, (; n)) -> speed(inside(u), outside(u), n) * (inside(v) + outside(v)), U, d.Q; on = Interior())
    assemble!(s, (u, v, p) -> speed(u, ghost(u, p), p.n) * v, U, d.Q; on = Boundary())
    s
end
admissible(u) = all(i -> u[i] > 1e-8 && pressure(SVector{4}(u[i:i+3])) > 1e-8, 1:4:length(u))

function steady!(u, d; maxit = 80, tol = 1e-5, cfl0 = 1.0, cflmax = 5e3, growth = 1.4, io = stdout)
    U = FEFunction(d.X, u)
    r0, cfl, iters = 0.0, cfl0, 0
    ρfloor, pfloor = 1e-3, 1e-3 / γ
    for it in 1:maxit
        iters = it
        r = residual_jacobian!(d, U)
        rn = norm(r)
        it == 1 && (r0 = rn)
        rn < tol * r0 && break
        s = speeds(d, U)                       # s_i = Σ speed × facet length
        A = d.J.matrix + Diagonal(repeat(s ./ cfl; inner = 4))
        du = lu(A) \ (-r)
        # per-cell under-relaxation: density and pressure may fall to at most 30 % of their value in one step, which
        # keeps the near-vacuum cells of the base admissible without stalling the rest of the field
        limited, floored = 0, 0
        for i in 1:4:length(u)
            old, δ = SVector{4}(view(u, i:i+3)), SVector{4}(view(du, i:i+3))
            θ = 1.0
            while θ > 1e-6
                new = old + θ * δ
                new[1] >= 0.3old[1] && pressure(new) >= 0.3pressure(old) && break
                θ /= 2
            end
            θ < 1 && (limited += 1)
            v = old + θ * δ
            # floors against the transient near-vacuum in the base at impulsive start (inactive at convergence: checked)
            if v[1] < ρfloor || pressure(v) < pfloor
                floored += 1
                ρv, vel = max(v[1], ρfloor), SA[v[2], v[3]] / max(v[1], ρfloor)
                v = conserved(ρv, vel, max(pressure(v), pfloor))
            end
            u[i:i+3] .= v
        end
        U.u .= u
        cfl = limited == 0 ? min(cfl * growth, cflmax) : limited > length(u) ÷ 400 ? max(cfl / 1.5, 0.5) : cfl
        it % 10 == 0 && @printf(io, "      it %3d  res %.2e  cfl %.1e  limited %d  floored %d\n",
                                it, rn / r0, cfl, limited, floored)
    end
    r = norm(residual_jacobian!(d, U))
    nfloor = count(i -> U.u[i] <= 1.001ρfloor ||
                           pressure(SVector{4}(view(U.u, i:i+3))) <= 1.001pfloor, 1:4:length(U.u))
    @printf(io, "   solved: %d iters, res %.2e (rel %.2e), cells at the floors in the final state: %d, min ρ %.3e\n",
            iters, r, r / r0, nfloor, minimum(view(U.u, 1:4:length(U.u))))
    U
end

# ------------------------------------------------------------------------------------------------------------------
# metric from the density: recovered Hessian, L^p metric scaled to the target cell count, size and stretch limits

function vertexaverage(x, cells, f)
    w, v = zeros(length(x)), zeros(length(x))
    for (e, c) in enumerate(cells)
        a = area(x, c)
        for i in c; w[i] += a; v[i] += a * f[e]; end
    end
    v ./ w, w ./ 3                # vertex dual area (one third of each neighbouring triangle)
end
area(x, c) = abs(det(hcat(x[c[2]] - x[c[1]], x[c[3]] - x[c[1]]))) / 2
function gradP1(x, c, f)
    A = inv(hcat(x[c[2]] - x[c[1]], x[c[3]] - x[c[1]]))'
    A * SA[f[c[2]] - f[c[1]], f[c[3]] - f[c[1]]]
end
function recover(x, cells, f)
    g, w = fill(SVector(0.0, 0.0), length(x)), zeros(length(x))
    for c in cells
        a, grad = area(x, c), gradP1(x, c, f)
        for i in c; g[i] += a * grad; w[i] += a; end
    end
    g ./ w
end
function hessian(x, cells, f)
    g = recover(x, cells, f)
    gx, gy = first.(g), last.(g)
    H1, H2 = recover(x, cells, gx), recover(x, cells, gy)
    [SMatrix{2,2}(H1[i][1], (H1[i][2] + H2[i][1]) / 2, (H1[i][2] + H2[i][1]) / 2, H2[i][2]) for i in eachindex(x)]
end
absspd(H) = (e = eigen(Symmetric(H)); e.vectors * Diagonal(abs.(e.values)) * e.vectors')

# size floor near the cylinder wall: the polygon facets (0.026) cannot be removed, the mesh must conform to them
const HW0, HWS = env("HW0", 0.04), env("HWS", 1.0)
hwall(p) = clamp(HW0 + HWS * (norm(p) - 1), HW0, Hmax)

function metrictarget(x, cells, ρ; N = Nfinal)
    f = Sensor == "logrho" ? log.(ρ) : ρ
    v, dual = vertexaverage(x, cells, f)
    Hs = absspd.(hessian(x, cells, v))
    # the L^p shape, with a small floor against degenerate Hessians
    shape = map(Hs) do H
        e = eigen(Symmetric(H))
        λ = max.(abs.(e.values), 1e-8)
        Hf = e.vectors * Diagonal(λ) * e.vectors'
        det(Hf)^(-1 / (2Pnorm + 2)) * Hf
    end
    clamped(D) = map(eachindex(x)) do i
        e = eigen(Symmetric(D * shape[i]))
        h2 = min(Hmax, hwall(x[i]))^2
        λ = clamp.(e.values, 1 / h2, 1 / Hmin^2)
        λmax = maximum(λ)
        λ = max.(λ, λmax / ARmax^2)
        e.vectors * Diagonal(λ) * e.vectors'
    end
    Ncells(M) = sum(dual[i] * sqrt(det(M[i])) for i in eachindex(x)) / (√3 / 4)
    lo, hi = 1e-6, 1e6
    for _ in 1:50
        D = sqrt(lo * hi)
        Ncells(clamped(D)) < N ? (lo = D) : (hi = D)
    end
    M = clamped(sqrt(lo * hi))
    M, Ncells(M)
end

# ------------------------------------------------------------------------------------------------------------------
# element stretch: longest edge over smallest height, and the largest ratio of semi-axes of the cell's own metric

function stretch(x, c)
    a, b, cc = x[c[2]] - x[c[1]], x[c[3]] - x[c[2]], x[c[1]] - x[c[3]]
    le = max(norm(a), norm(b), norm(cc))
    A = abs(det(hcat(a, -cc))) / 2
    le^2 / (2A)                       # longest edge / height over it = longest edge² / (2 area)
end

# ------------------------------------------------------------------------------------------------------------------
# main loop

function main()
    t0 = time()
    log = open(joinpath(OUT, "log.txt"), "w")
    say(a...) = (println(stdout, a...); println(log, a...); flush(log))
    say("Ma = $Ma, target cells $Nfinal, hmin $Hmin, hmax $Hmax, AR $ARmax, p $Pnorm, sensor $Sensor")

    x, cells = initialmesh()
    facets, facet_tags = boundaryfacets(x, cells)
    say("initial mesh: $(length(x)) vertices, $(length(cells)) cells")
    # initial data: freestream, on the first mesh
    local mesh, d, u, U
    mesh = Mesh(x, cells; colors = nothing)
    x, cells = mesh.x, mesh.cells
    facets, facet_tags = boundaryfacets(x, cells)
    d = discretization(mesh)
    u = reduce(vcat, fill(U∞, length(cells)))
    Ntarget = 4000.0
    for cyc in 1:Ncycles
        U = steady!(u, d; maxit = cyc == 1 ? 200 : 60, cfl0 = cyc == 1 ? 1.0 : 20.0,
                    cflmax = cyc == 1 ? 1e3 : 1e4, io = log)
        u = copy(U.u)
        say(@sprintf("cycle %2d  cells %6d  t = %.0f s", cyc, length(cells), time() - t0))
        cyc == Ncycles && break
        ρ = u[1:4:end]
        Ntarget = min(Nfinal, Ntarget * 1.4)
        M, Ñ = metrictarget(x, cells, ρ; N = Ntarget)
        say("   metric target complexity ", round(Int, Ñ), ", Ntarget ", round(Int, Ntarget))
        Mi = implied_metric(x, cells)
        Ml = limit_metric(M, Mi; href = 2)
        ad = adapt(x, cells, Ml; facets, facet_tags)
        x2, cells2 = ad.x, ad.cells
        # transfer of the cell averages by evaluating the old solution at the centroids of the new cells
        mesh2 = Mesh(x2, cells2; colors = nothing)
        x2, cells2 = mesh2.x, mesh2.cells
        cent = [sum(x2[c]) / 3 for c in cells2]
        new = evaluate(FEFunction(d.X, u), cent)
        d2 = discretization(mesh2)
        u = reduce(vcat, new)
        mesh, d, x, cells = mesh2, d2, x2, cells2
        facets, facet_tags = boundaryfacets(x, cells)
    end

    # checks
    ρ = U.u[1:4:end]
    open(joinpath(OUT, "checks.txt"), "w") do c
        say2(a...) = (println(stdout, a...); println(c, a...); println(log, a...))
        ok = SimplexAdapt.check(x, cells; facets, facet_tags)
        say2("SimplexAdapt.check(final mesh, with facets and tags): ", ok)
        say2("final cells ", length(cells), ", vertices ", length(x))
        # the cylinder polygon: every original facet still present (possibly split), vertices on the circle
        cyl = [f for (f, t) in zip(facets, facet_tags) if t >= 100]
        ids = unique(t for t in facet_tags if t >= 100)
        vs = unique(vcat(([f[1], f[2]] for f in cyl)...))
        rr = [norm(x[v]) for v in vs]
        sag = maximum(abs(norm((x[f[1]] + x[f[2]]) / 2) - 1) for f in cyl)
        # the corners where the polygon meets the axis, and the expected sagitta of a facet of the original polygon
        corner = [minimum(norm(p - SA[s, 0.0]) for p in x) for s in (-1.0, 1.0)]
        say2(@sprintf("corners: nearest vertex to (-1,0) at %.2e, to (1,0) at %.2e; sagitta of an original facet %.2e",
                      corner[1], corner[2], 1 - cos(π / Ncyl / 2)))
        say2(@sprintf("polygon: %d facets carrying %d of %d original tags; vertex radius in [%.6f, %.6f]; midpoint deviation %.2e",
                      length(cyl), length(ids), Ncyl, minimum(rr), maximum(rr), sag))
        st = [stretch(x, c) for c in cells]
        say2(@sprintf("element stretch (longest edge / height): max %.1f, 99%% %.1f, 90%% %.1f, median %.1f",
                      maximum(st), quantile(st, 0.99), quantile(st, 0.9), quantile(st, 0.5)))
        # the implied metric's largest semi-axis ratio per vertex
        ar = map(implied_metric(x, cells)) do M
            e = eigvals(Symmetric(M))
            sqrt(maximum(e) / minimum(e))
        end
        say2(@sprintf("implied-metric semi-axis ratio: max %.1f, 99%% %.1f", maximum(ar), quantile(ar, 0.99)))
        # stagnation line: density along y = small, upstream of the cylinder
        xs = range(-3.0, -1.0, 2001)
        ρs = [v[1] for v in evaluate(U, [SA[xx, 1e-4] for xx in xs])]
        gfac = (γ + 1) * Ma^2 / ((γ - 1) * Ma^2 + 2)
        M2sq = (1 + (γ - 1) / 2 * Ma^2) / (γ * Ma^2 - (γ - 1) / 2)
        # the shock: where ρ crosses the middle between freestream and the RH value
        ρmid = (1 + gfac) / 2
        i = findfirst(>(ρmid), ρs)
        xshock = xs[i - 1] + (ρmid - ρs[i - 1]) / (ρs[i] - ρs[i - 1]) * step(xs)
        standoff = -xshock - R0
        δbillig = R0 * 0.386 * exp(4.67 / Ma^2)
        # behind the normal shock the density keeps rising towards the stagnation value, and the first-order shock is
        # smeared over a few cells. So: the straight-line fit of the smooth layer between shock and nose, extrapolated
        # back to the shock; the raw value on the shock's downstream edge is reported as well
        sel = [k for k in eachindex(xs) if xshock + 0.25 <= xs[k] <= -R0 - 0.1]
        A = [ones(length(sel)) xs[sel]]
        c0, c1 = A \ ρs[sel]
        ρ2fit = c0 + c1 * xshock
        raw = [ρs[k] for k in eachindex(xs) if xshock + 0.05 <= xs[k] <= xshock + 0.12]
        ρ2 = ρ2fit
        say2(@sprintf("stagnation line: fit on x in [%.2f, %.2f], extrapolated ρ2 = %.4f (mean 0.05-0.12 behind the crossing: %.4f)",
                      xshock + 0.25, -R0 - 0.1, ρ2fit, sum(raw) / max(length(raw), 1)))
        say2(@sprintf("Rankine-Hugoniot ρ2/ρ1 at M = %.3f: %.4f  (error of the extrapolated value %.2f%%)",
                      Ma, gfac, 100 * (ρ2 - gfac) / gfac))
        # the plateau right behind the transition: the extrapolation above runs through few piecewise constant cell
        # values and is noisy on coarse meshes; the density rises only slowly here (towards the stagnation value)
        pl = [ρs[k] for k in eachindex(xs) if xshock + 0.15 <= xs[k] <= xshock + 0.30]
        ρpl = sum(pl) / max(length(pl), 1)
        say2(@sprintf("plateau 0.15-0.30 behind the crossing: ρ = %.4f (error %.2f%% against Rankine-Hugoniot)",
                      ρpl, 100 * (ρpl - gfac) / gfac))
        emin = argmin(ρ)
        say2(@sprintf("density: min %.4f at (%.2f, %.2f), max %.4f; cells at the floors in the final state: %d",
                      minimum(ρ), (sum(x[cells[emin]]) / 3)..., maximum(ρ), count(<=(1.001e-3), ρ)))
        say2(@sprintf("shock on the stagnation line at x = %.3f; standoff/radius = %.3f; Billig's correlation (unverified) %.3f",
                      xshock, standoff, δbillig))
        writedlm(joinpath(OUT, "stagnation_line.txt"), [xs ρs])
        # isentropic stagnation density behind the normal shock
        ρ02 = gfac * (1 + (γ - 1) / 2 * M2sq)^(1 / (γ - 1))
        wall = evaluate(U, [SA[-1.0 - 2e-4, 2e-4]])[1][1]
        say2(@sprintf("stagnation point density (cell at the nose) %.4f; isentropic value behind normal shock %.4f",
                      wall, ρ02))
    end
    # output: cell densities and vertex-averaged densities
    Q1, Q0 = Field(mesh, P1), d.Q
    vavg, _ = vertexaverage(x, cells, ρ)
    p1 = FEFunction(Q1, vavg)
    p0 = FEFunction(Q0, ρ)
    p = [pressure(SVector{4}(U.u[4(i-1)+1:4i])) for i in eachindex(cells)]
    Mach = [norm(SVector(U.u[4(i-1)+2], U.u[4(i-1)+3])) / U.u[4(i-1)+1] / sqrt(γ * p[i] / U.u[4(i-1)+1])
            for i in eachindex(cells)]
    writevtk(joinpath(OUT, "final"), mesh; density = p1, density_cell = p0, mach = FEFunction(Q0, Mach))
    say(@sprintf("total time %.0f s", time() - t0))
    close(log)
end

using DelimitedFiles
using Statistics: quantile
abspath(PROGRAM_FILE) == (@__FILE__) && main()
