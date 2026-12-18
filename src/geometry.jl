# Curved boundaries through a user projection per boundary tag: the geometry of an adaptation state and the hooks the
# operators call. Splits and smoothing place vertices on the curved surfaces; collapses and swaps that change facets of
# a curved surface are rejected. Design: CONTRIBUTING.md, "Boundaries".
#
# Every hook has a method for `NoGeometry` (planar boundaries) that returns its argument, `nothing` or a value its caller
# would compute anyway, so that the default path compiles to the same code as without curved boundaries
# (`tools/irdiff.jl`, `test/geometry.jl`). The hooks get only values their caller has computed anyway: every lookup
# happens in the `Geometry` methods.

const PROJTOL = 1e-8        # distance from a surface, relative to the bounding box diagonal, accepted as on it
const MAXPROJ = 30          # sweeps of alternating projections onto the surfaces of a ridge
const FOLDCOS = sqrt(0.5)   # a new boundary facet must be within 45° of the one it replaces (Mmg's ridge angle)

"""
    NoGeometry()

The geometry of an adaptation state with planar boundaries only: the boundary is kept by conservation (see
`conserves`). A singleton, so the field `Adaptation.geometry` takes no space.
"""
struct NoGeometry end

"""
    Geometry{F,d,T}

Curved boundary tags with the user projection `project(tag, x)` (see `adapt`). Per surface (index into
`a.surfaces`): `curved`, `exempt` (curved, or sharing a ridge with a curved surface: its measure changes when a
vertex on the ridge moves) and `plane`, the unit normal and offset of an exempt planar surface, onto which ridge
vertices are projected. `scale` is the diagonal of the bounding box of the input.
"""
struct Geometry{F,d,T}
    project::F
    curved::Vector{Bool}
    exempt::Vector{Bool}
    plane::Vector{Tuple{SVector{d,T},T}}
    curvedtags::Vector{Int32}                    # sorted
    scale::T
end

# the gradient of the volume of the simplex with the vertex coordinates xs with respect to vertex i: normal to the facet
# opposite i, pointing towards i (affine in xs[i], so a difference is exact up to round-off)
function facetgradient(xs::SVector{N,SVector{d,T}}, i) where {N,d,T}
    o = xs[i == 1 ? 2 : 1]                                   # on the facet: the volume with xs[i] = o is 0
    return SVector(ntuple(r -> volume(setindex(xs, o + SVector(ntuple(k -> T(k == r), Val(d))), i)), Val(d)))
end

# the outward normal (times the facet measure / d) of the boundary facet of ghost c, with vertex p at xp
function outward(a::Adaptation{d,N,T}, c, p, xp) where {d,N,T}
    xs = map(v -> v == 0 ? zero(SVector{d,T}) : v == p ? xp : a.x[v], c)
    return facetgradient(xs, findfirst(iszero, c))
end

"""
    withgeometry(a, project, curved) -> Adaptation

The state `a` (with `NoGeometry`) with the curved boundary tags `curved` and their projection `project`; `a` itself
for `project === nothing`. Checks that the tags are boundary tags, that `project` is inferred to return an `SVector`
of the coordinate type, that every input vertex on a curved surface is on it (`PROJTOL`), and computes the planes of
the planar surfaces that share a ridge with a curved one (they must be planar).
"""
function withgeometry(a::Adaptation, ::Nothing, curved)
    isempty(curved) || throw(ArgumentError("curved boundaries need a projection: adapt(...; project = (tag, x) -> y)"))
    return a
end

function withgeometry(a::Adaptation{d,N,T,L}, project, curved) where {d,N,T,L}
    tags = sort!(Int32[t for t in curved])
    isempty(tags) && throw(ArgumentError("a projection needs the tags of the curved boundaries: curved = tags"))
    R = Base.promote_op(project, Int32, SVector{d,T})
    R == SVector{d,T} || throw(ArgumentError("project(tag::Int32, x::SVector{$d,$T}) must return an SVector{$d,$T}, " *
                                             "its return type is inferred as $R"))
    for t in tags
        (BOUNDARY, t) in a.surfaces || throw(ArgumentError("the curved tag $t is no boundary tag of the mesh"))
    end
    curvedj = [s[1] == BOUNDARY && insorted(s[2], tags) for s in a.surfaces]
    exempt = [curvedj[j] || any(set -> j in set && any(i -> curvedj[i], set), a.geosets) for j in eachindex(curvedj)]
    scale = T(norm(reduce((p, q) -> max.(p, q), a.x) - reduce((p, q) -> min.(p, q), a.x)))
    plane = fill((zero(SVector{d,T}), zero(T)), length(a.surfaces))
    for (k, c) in enumerate(a.cells), i in 1:N
        isghost(c) && continue
        s = surfacekey(a.cells, a.nbr, a.tag, k, i)
        j = s === nothing ? 0 : findfirst(==(s), a.surfaces)::Int
        j > 0 && exempt[j] && !curvedj[j] || continue
        xs = a.x[c]
        if iszero(plane[j][1])
            n = normalize(facetgradient(xs, i))
            plane[j] = (n, dot(n, xs[i == 1 ? 2 : 1]))
        end
        all(v -> abs(dot(plane[j][1], a.x[v]) - plane[j][2]) <= PROJTOL * scale, deleteat(c, i)) ||
            throw(ArgumentError("the surface $s meets a curved boundary and is not planar: declare it curved"))
    end
    g = Geometry(project, curvedj, exempt, plane, tags, scale)
    b = Adaptation{d,N,T,L,typeof(g)}(ntuple(i -> getfield(a, i), Val(fieldcount(typeof(a)) - 1))..., g)
    for v in eachindex(b.x), j in b.geosets[b.geo[v]]
        curvedj[j] || continue
        δ = norm(project(b.surfaces[j][2], b.x[v]) - b.x[v])
        δ <= PROJTOL * scale || throw(ArgumentError("vertex $v at $(b.x[v]) is at the distance $δ from the curved " *
                                                    "boundary $(b.surfaces[j][2]); at most $(PROJTOL * scale) " *
                                                    "($PROJTOL times the bounding box diagonal) is accepted"))
    end
    return b
end

# whether vertex v lies on an exempt surface (curved, or planar with a ridge on a curved one)
onexempt(g::Geometry, a, v) = any(j -> g.exempt[j], a.geosets[a.geo[v]])

"""
    onsurfaces(g, a, s, x, reach) -> y or nothing

The point `x` projected onto the exempt surfaces `s` (sorted surface indices): the curved ones by `g.project`, the
planar ones onto their plane, alternately until a sweep moves it by at most `PROJTOL` times the scale (one projection
for one surface). `nothing` if that takes more than `MAXPROJ` sweeps or the point moves farther than `reach`.
"""
function onsurfaces(g::Geometry, a::Adaptation, s, x, reach)
    y = x
    for _ in 1:MAXPROJ
        z = y
        for j in s
            g.exempt[j] || continue
            n, c = g.plane[j]
            z = g.curved[j] ? g.project(a.surfaces[j][2], z) : z - (dot(n, z) - c) * n
        end
        moved = norm(z - y)
        y = z
        count(j -> g.exempt[j], s) == 1 || moved <= PROJTOL * g.scale || continue
        return norm(y - x) <= reach ? y : nothing
    end
    return nothing
end

"""
    splitpoint(geometry, ws, a, v, w, xp) -> xp or nothing

The new vertex of the split of `(v, w)` (its shell in `ws.cavity`) at the midpoint `xp`: on an edge of curved
surfaces, `xp` projected onto the surfaces of the edge, by at most half the edge; `nothing` if that fails, which rejects
the split. An invalid shell (a projection beyond a thin cell) is rejected by `evaluate`.
"""
@inline splitpoint(::NoGeometry, ws, a, v, w, xp) = xp
function splitpoint(g::Geometry, ws, a, v, w, xp)
    onexempt(g, a, v) && onexempt(g, a, w) || return xp
    return onsurfaces(g, a, edgesurfaces!(ws, a, v, w), xp, norm(a.x[w] - a.x[v]) / 2)
end

"""
    surfacemove(geometry, a, p, x, Δ) -> x or nothing

The smoothing move of vertex `p` by `Δ` to `x` (in the tangent space of chords, see `tangentbasis`), projected onto
the curved surfaces of `p` (by at most `|Δ|`); `nothing` if that fails, which halves the step.
"""
@inline surfacemove(::NoGeometry, a, p, x, Δ) = x
surfacemove(g::Geometry, a, p, x, Δ) = onexempt(g, a, p) ? onsurfaces(g, a, a.geosets[a.geo[p]], x, norm(Δ)) : x

"""
    edgerank(geometry, a, s) -> Int

The number of surfaces `s` of an edge, as far as swaps are concerned: `d - 1` for an edge on a curved surface, which
no swap may change (see `fits`), so that it counts as a geometry Edge: it is not swapped, and its split is not
rejected for a short edge (see `splitedge!`).
"""
@inline edgerank(::NoGeometry, a, s) = length(s)
edgerank(g::Geometry, a::Adaptation{d}, s) where {d} = any(j -> g.curved[j], s) ? max(d - 1, length(s)) : length(s)

"""
    fits(geometry, ws, a, p, xp) -> ws.tagvolume or nothing

The geometric tests of the star of `p` at `xp`, after `conserves` has summed the changes of volume and measure: the
volume changes `conserves` must test, or `nothing` if the insertion is rejected. Where the cavity contains a ghost of a
curved tag, they replace conservation: the volumes of the cell tags and the measures of the exempt surfaces are not
conserved (their changes are cleared), a collapse or swap (`p` an existing vertex that keeps its position) is rejected,
since it would change facets of the curved surface, and every new boundary facet must be within 45° (`FOLDCOS`) of
the facet it replaces (no fold). A smoothing move must not increase the largest distance of a facet centroid of the
curved surface from it in the cavity (see `sag`): moves along the surface could otherwise turn facets into chords that
no split can bring back to the surface (the projected midpoint is not visible). Elsewhere conservation decides.
"""
@inline fits(::NoGeometry, ws, a, p, xp) = ws.tagvolume
function fits(g::Geometry, ws, a::Adaptation{d,N,T}, p, xp) where {d,N,T}
    any(k -> isghost(a.cells[k]) && insorted(a.tag[k], g.curvedtags), ws.cavity) || return ws.tagvolume
    moved = p <= length(a.x) && a.vcell[p] != 0         # an existing vertex: a smoothing move, or a collapse or swap
    moved && xp == a.x[p] && return nothing
    sagold, sagnew = zero(T), zero(T)
    for (j, c) in enumerate(ws.star)
        isghost(c) || continue
        k = ws.boundary[ws.starnbr[j][findfirst(==(p), c)::Int]].k                # the ghost it replaces
        n, m = outward(a, c, p, xp), outward(a, a.cells[k], 0, xp)
        dot(n, m) >= FOLDCOS * norm(n) * norm(m) || return nothing
        moved && insorted(a.tag[k], g.curvedtags) && (sagnew = max(sagnew, sag(g, a, c, p, xp, a.tag[k])))
    end
    for k in ws.cavity
        moved && isghost(a.cells[k]) && insorted(a.tag[k], g.curvedtags) || continue
        sagold = max(sagold, sag(g, a, a.cells[k], p, a.x[p], a.tag[k]))
    end
    sagnew <= sagold || return nothing
    foreach(j -> g.exempt[j] && (ws.surfchange[j] = zero(T)), eachindex(ws.surfchange))
    return empty!(ws.tagvolume)
end

# the distance from the curved surface with tag t of the centroid of the boundary facet of ghost c, vertex p at xp
function sag(g::Geometry, a::Adaptation{d,N,T}, c, p, xp, t) where {d,N,T}
    y = sum(v -> v == 0 ? zero(SVector{d,T}) : v == p ? xp : a.x[v], c) / d
    return norm(g.project(t, y) - y)
end

"""
    checkgeometry(geometry, a, cm, sm)

For `check`: every live vertex on a curved surface is on it (`PROJTOL`; invariant 6b), and the measures `cm`, `sm`
of the cell tags with a vertex on a curved surface and of the exempt surfaces, which curved surfaces change, are set
to their reference values (invariant 6).
"""
@inline checkgeometry(::NoGeometry, a, cm, sm) = nothing
function checkgeometry(g::Geometry, a::Adaptation, cm, sm)
    oncurved(v) = v != 0 && any(j -> g.curved[j], a.geosets[a.geo[v]])
    for v in eachindex(a.x), j in a.geosets[a.geo[v]]
        a.vcell[v] > 0 && g.curved[j] || continue
        δ = norm(g.project(a.surfaces[j][2], a.x[v]) - a.x[v])
        δ <= PROJTOL * g.scale || error("invalid adaptation state: vertex $v is at the distance $δ from the curved " *
                                        "surface $(a.surfaces[j])")
    end
    foreach(j -> g.exempt[j] && (sm[j] = a.surfmeasure[j]), eachindex(sm))
    for (k, c) in enumerate(a.cells)
        isfree(c) || isghost(c) || !any(oncurved, c) || (cm[a.tag[k]] = a.cellmeasure[a.tag[k]])
    end
    return nothing
end
