# The system types of the modal shields, and per-axis Bounds of the states at the end of a period.
# Cells are half-open [l, l + g); bounds are closed, an open end is moved down by open_margin.

# ModalActions of one location with the same id and guard are one choice with several outcomes.
struct ModalAction
    action::Action
    target::Int
end

# A location with starts = false is only entered by actions and edges.
struct ModalLocation
    layer::Int
    region::Union{HPolyhedron,Nothing} # nothing: the whole state space
    A::Matrix{Float64}
    U::Zonotope{Float64,Vector{Float64},Matrix{Float64}}
    edges::Vector{Edge}
    actions::Vector{ModalAction}
    starts::Bool
end
ModalLocation(layer, region, A, U, edges, actions; starts::Bool=true) = ModalLocation(layer, region, A, U, edges, actions, starts)

struct ModalHybridSystem{S<:LazySet,C<:LazySet}
    statespace::S
    unsafe::Vector{C}
    locations::Vector{ModalLocation}
end

# A system without modes as one location; its edges must lead back to location 1.
function ModalHybridSystem(system::EuclideanHybridSystem)
    U = Zonotope(Vector{Float64}(LazySets.center(system.input)), Matrix{Float64}(genmat(system.input)))
    location = ModalLocation(1, nothing, Matrix{Float64}(system.flowMatrix), U, system.edges, [ModalAction(act, 1) for act in system.Act])
    return ModalHybridSystem(system.statespace, system.globalConstraints, [location])
end

const Halfspaces = Tuple{Vector{Vector{Float64}},Vector{Float64}}
const Bounds = Tuple{Vector{Float64},Vector{Float64}} # every state is in [lo, hi]

open_margin(g::Float64) = 4MODAL_TOL * max(1.0, g) # exceeds the MODAL_TOL of comparisons

# Bounds after x := M x + j with D′ to D′ + W′ steps left; nothing if no state can jump. Only resets and same-rate translations keep bounds.
# The most time left needs a jump at the piece's start, which the piece before covers unless the state is in the guard at_start.
function jumped_bounds((lo, hi)::Bounds, guard::Halfspaces, M::Matrix{Float64}, j::Vector{Float64}, from::Vector{Float64}, to::Vector{Float64}, D′::Int, W′::Int, δ⁻::Float64, at_start::Bool, g::Float64)
    lo′, hi′ = fill(-Inf, length(j)), fill(Inf, length(j))
    for i in eachindex(j)
        isnan(to[i]) && continue
        least, most = minmax(to[i] * D′ * δ⁻, to[i] * (D′ + W′) * δ⁻)
        to[i] > 0 && !at_start && (most -= open_margin(g))
        if iszero(view(M, i, :))
            lo′[i], hi′[i] = j[i] + least, j[i] + most
        elseif from[i] == to[i] && M[i, i] == 1 && count(!iszero, view(M, i, :)) == 1
            l, h = lo[i], hi[i]
            for (a, c) in zip(guard...) # a guard halfspace on this axis alone bounds the state at the jump
                (a[i] != 0 && count(!iszero, a) == 1) || continue
                a[i] > 0 ? (h = min(h, c / a[i] + most)) : (l = max(l, c / a[i] + least))
            end
            l > h + MODAL_TOL && return nothing
            lo′[i], hi′[i] = l + j[i], h + j[i]
        end
    end
    return lo′, hi′
end

# keep_lo, keep_hi of touching_cells for the bounds; empty below the grid.
function cell_bounds(grid::Grid{D}, (lo, hi)::Bounds) where D
    index(x, i) = floor(Int, clamp((x - grid.lower[i]) / grid.granularity + MODAL_TOL, -1, grid.numCells[i])) + 1
    keep_lo = ntuple(i -> index(lo[i], i), D)
    return keep_lo, ntuple(i -> max(index(hi[i], i), keep_lo[i]), D)
end

# Whether the box [lo, hi) overlaps the region, with regions half-open like cells: a face on a cell border belongs to the cell above.
function box_overlaps_region(region, lo, hi)
    region === nothing && return true
    return all(((a, b),) -> sum(a[i] * (a[i] > 0 ? lo[i] : hi[i]) for i in eachindex(a)) < b - MODAL_TOL, zip(region...))
end

# Whole-period discretization of shape G, from which any box of that shape is discretized (CellDiscretization).
period_discretization(dyn::Dynamics, U, G::Matrix{Float64}, δ⁻::Float64, δ⁺::Float64) =
    CellDiscretization(Zonotope(zeros(size(G, 1)), G), (; δ⁻, δ⁺, dyn.A, dyn.P2A_abs, phiDict=dyn.step_Φ, inputDict=dyn.step_input, U), Val(size(G, 1)))
