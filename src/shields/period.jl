# One period from a box of cells: its end sets per choice and the cells they touch.

# A box centered at m with radius r ends a period in [T m + c - |T| r, T m + c + |T| r - margin], unbounded on untracked axes.
struct PeriodEndMap
    T::Matrix{Float64}
    c::Vector{Float64}
    absT::Matrix{Float64}
    margin::Vector{Float64}
    untracked::BitVector
end

const EndSet = Tuple{Int,Zonotope{Float64,Vector{Float64},Matrix{Float64}},StateBounds} # location, set, bounds

struct LocationData{D}
    dynamics::Dynamics
    layer::Int
    guards::Vector{Halfspaces}
    rate::Vector{Float64} # rate of each axis that only translates, NaN otherwise
    starts::BitArray{D} # cells that start a period here
    fast::BitArray{D} # cells whose block's flowpipe over a period touches no guard and no unsafe set
    wait_end::PeriodEndMap
    action_ends::Vector{PeriodEndMap} # per entry of the location's actions
    discretizations::Vector{Dict{Tuple{Matrix{Float64},Float64},Union{Nothing,CellDiscretization{D}}}} # per depth, per (shape, δ⁺); nothing: seen once
end

struct ShieldContext{D,S}
    system::S
    grid::Grid{D}
    steps::Int
    δ⁻::Float64
    δ⁺::Float64
    maxOrder::Int
    reduceOrder::Int
    max_depth::Int
    locations::Vector{LocationData{D}}
    layers::Vector{Vector{Int}}
    unsafe::Vector{Halfspaces}
    statespace::Halfspaces
    cell::Matrix{Float64} # generators of a cell
    half::Vector{Float64} # its radius
    action_ids::Vector{Int}
    may_act::Vector{Vector{BitArray{D}}} # [location][action]: some state of the cell is in the guard
    must_act::Vector{Vector{BitArray{D}}} # [location][action]: every state of the cell is in the guard
    covers::CoverCache{D}
    exit_bad_for_flow::Bool
    exit_bad_for_actions::Bool
end

function ShieldContext(system::ModalHybridSystem, p::Float64, g::Float64, δ⁻, δ⁺, alg, maxOrder, reduceOrder, max_depth, exit_bad_for_flow, exit_bad_for_actions, fast_block::Int)
    steps = round(Int, p / δ⁻)
    isapprox(steps * δ⁻, p; atol=MODAL_TOL) || throw(ArgumentError("The period $p must be a multiple of δ⁻ = $δ⁻"))
    isinteger(log2(δ⁺ / δ⁻)) || throw(ArgumentError("δ⁺ / δ⁻ must be a power of two"))
    grid = Grid(system.statespace, g)
    D = grid.dimension
    half = [n == 1 ? (h - l) / 2 : g / 2 for (n, l, h) in zip(grid.numCells, low(system.statespace), high(system.statespace))] # one cell: the whole axis
    cell = Matrix{Float64}(genmat(remove_zero_generators(Zonotope(zeros(D), diagm(half)))))

    unsafe = Halfspaces[getHalfSpaceProjections(H) for H in system.unsafe]
    shared = Dict{Tuple{Matrix{Float64},Vector{Float64},Matrix{Float64}},Dynamics}()
    dyns = [get!(() -> Dynamics(loc.A, loc.U, steps, δ⁻, δ⁺, alg, maxOrder, reduceOrder), shared, (loc.A, LazySets.center(loc.U), genmat(loc.U))) for loc in system.locations]
    function end_map(dyn, (T, c))
        T′, V = dyn.Φ[steps+1] * T, dyn.V[steps+1]
        margin = [any(j -> T′[i, j] > 0 && grid.numCells[j] > 1, 1:D) ? open_margin(g) : 0.0 for i in 1:D]
        return PeriodEndMap(T′, dyn.Φ[steps+1] * c + LazySets.center(V), abs.(T′), margin, BitVector(!iszero(view(genmat(V), i, :)) for i in 1:D))
    end
    locations = map(zip(system.locations, dyns)) do (loc, dyn)
        region = loc.region === nothing ? nothing : getHalfSpaceProjections(loc.region)
        starts = loc.starts && region === nothing ? trues(cellshape(grid)) : BitArray(loc.starts && cell_overlaps_region(region, grid, c) for c in CartesianIndices(cellshape(grid)))
        rate = [iszero(view(loc.A, i, :)) && iszero(view(genmat(loc.U), i, :)) ? LazySets.center(loc.U)[i] : NaN for i in 1:D]
        guards = Halfspaces[getHalfSpaceProjections(e.guard) for e in loc.edges]
        fast = fast_cell_mask(grid, dyn, loc.U, vcat(guards, unsafe), half, steps, δ⁻, min(δ⁺, δ⁻ * 2^floor(Int, log2(steps))), fast_block)
        action_ends = PeriodEndMap[end_map(dyns[a.target], (Matrix{Float64}(a.action.jumpMatrix), Vector{Float64}(a.action.jumpVector))) for a in loc.actions]
        LocationData(dyn, loc.layer, guards, rate, starts, fast, end_map(dyn, (Matrix{Float64}(I, D, D), zeros(D))), action_ends,
            [Dict{Tuple{Matrix{Float64},Float64},Union{Nothing,CellDiscretization{D}}}() for _ in 0:max_depth])
    end
    layers = [[li for (li, loc) in enumerate(locations) if loc.layer == layer] for layer in 1:maximum(loc.layer for loc in locations)]

    action_ids = sort!(unique(a.action.id for loc in system.locations for a in loc.actions))
    may_act = [[falses(cellshape(grid)) for _ in action_ids] for _ in locations]
    must_act = deepcopy(may_act)
    for (li, loc) in enumerate(system.locations), a in loc.actions
        all(b -> b.action.id != a.action.id || b.action.guard == a.action.guard, loc.actions) ||
            throw(ArgumentError("location $li has actions with id $(a.action.id) and different guards"))
        ai = searchsortedfirst(action_ids, a.action.id)
        may_act[li][ai], must_act[li][ai] = may_must_masks(grid, a.action.guard)
    end

    statespace = getHalfSpaceProjections(hyperrectangle_to_HPolyhedron(system.statespace))
    return ShieldContext(system, grid, steps, δ⁻, δ⁺, maxOrder, reduceOrder, max_depth, locations, layers, unsafe, statespace, cell, half,
        action_ids, may_act, must_act, CoverCache{D}(), exit_bad_for_flow, exit_bad_for_actions)
end

# Cells in a block of b cells per axis whose flowpipe over a period touches none of sets; b = 0 marks none.
function fast_cell_mask(grid::Grid{D}, dyn::Dynamics, U, sets, half, steps, δ⁻, δ⁺, b) where D
    fast = falses(cellshape(grid))
    b > 0 || return fast
    n = Tuple(grid.numCells)
    bs = min.(b, n)
    r = [n[i] == 1 ? half[i] : bs[i] * grid.granularity / 2 for i in 1:D]
    cd = shape_discretization(dyn, U, Matrix{Float64}(genmat(remove_zero_generators(Zonotope(zeros(D), diagm(r))))), δ⁻, δ⁺)
    for k in CartesianIndices(cld.(n, bs))
        first = min.((Tuple(k) .- 1) .* bs, n .- bs) # the last block per axis ends at the grid edge, overlapping its neighbor
        center = grid.lower .+ first .* grid.granularity .+ r
        first_touch_step(dyn, discretize_cell!(cd, center), sets, steps, δ⁻, δ⁺) == steps || continue
        fast[CartesianIndices(ntuple(i -> first[i] .+ (1:bs[i]), D))] .= true
    end
    return fast
end

# Whether the closed cells covering X's box hull are all fast, so X touches nothing for a period.
function covered_by_fast_cells(grid::Grid{D}, loc::LocationData{D}, X) where D
    c, G, g = LazySets.center(X), genmat(X), grid.granularity
    cells = ntuple(D) do i
        r = sum(abs, view(G, i, :))
        f = floor(Int, (c[i] - r - grid.lower[i]) / g) + 1
        f:max(f, ceil(Int, (c[i]+r-grid.lower[i])/g))
    end
    all(i -> 1 <= first(cells[i]) && last(cells[i]) <= grid.numCells[i], 1:D) || return false
    return all(k -> loc.fast[k], CartesianIndices(cells))
end

cell_low(grid::Grid, c::CartesianIndex) = grid.lower .+ (Tuple(c) .- 1) .* grid.granularity
starting_locations(ctx::ShieldContext, c::CartesianIndex, layer::Int) = filter(li -> ctx.locations[li].starts[c], ctx.layers[layer])
starting_locations(ctx::ShieldContext, cells::CartesianIndices, layer::Int) = filter(li -> any(c -> ctx.locations[li].starts[c], cells), ctx.layers[layer])

# The bounds at the end of a period of the box centered at m with radius r.
function end_bounds(e::PeriodEndMap, m::Vector{Float64}, r::Vector{Float64})
    t, rad = e.T * m, e.absT * r
    lo, hi = t + (e.c - rad), t + ((e.c + rad) - e.margin)
    lo[e.untracked] .= -Inf
    hi[e.untracked] .= Inf
    return lo, hi
end
flow_for(dyn::Dynamics, X, k::Int) = minkowski_sum(linear_map(dyn.Φ[k+1], X), dyn.V[k+1])

# X's discretization, built per shape from its second use; one cache per depth, as discretize_cell! overwrites its result.
function discretize(ctx::ShieldContext, li::Int, X, depth::Int, δ⁺::Float64)
    dyn, U, cache, key = ctx.locations[li].dynamics, ctx.system.locations[li].U, ctx.locations[li].discretizations[depth+1], (genmat(X), δ⁺)
    cd = get(cache, key, false)
    cd === false && (cache[key]=nothing; return decomposed_discretization(X, ctx.δ⁻, δ⁺, dyn.A, dyn.P2A_abs, dyn.step_Φ, U, dyn.step_input)) # first use: no build
    cd === nothing && (cd = cache[key] = shape_discretization(dyn, U, key[1], ctx.δ⁻, δ⁺))
    return discretize_cell!(cd, LazySets.center(X))
end

# Appends the end sets of X, which has D to D + W steps of δ⁻ left; false if the transition is bad.
function end_sets!(out::Vector{EndSet}, ctx::ShieldContext, li::Int, X, D::Int, W::Int, exit_bad::Bool, bounds::StateBounds, depth::Int=0)
    depth > ctx.max_depth && return false # Zeno
    total = D + W
    total == 0 && (push!(out, (li, X, bounds)); return true)
    loc, dyn = ctx.locations[li], ctx.locations[li].dynamics
    δ⁺ = min(ctx.δ⁺, ctx.δ⁻ * 2^floor(Int, log2(total)))
    fast = W == 0 && covered_by_fast_cells(ctx.grid, loc, X) # nothing to touch: no pieces to walk
    disc = fast ? nothing : discretize(ctx, li, X, depth, δ⁺)
    k0 = fast ? total : first_touch_step(dyn, disc, Iterators.flatten((loc.guards, ctx.unsafe)), total, ctx.δ⁻, δ⁺)

    for k in min(k0, W==0 ? total : D):(total-1)
        piece = minkowski_sum(linear_map(dyn.Φ[k+1], disc[ctx.δ⁻]), dyn.V[k+1])
        W > 0 && k >= D && push!(out, (li, piece, bounds)) # states with k + 1 steps left end here, before any return below
        if k >= k0
            any(set -> may_be_inside(piece, set...), ctx.unsafe) && return false
            all_jumped = false
            for (e, guard) in zip(ctx.system.locations[li].edges, loc.guards)
                clipped = may_be_inside(piece, guard...) ? clip_to_polyhedron(piece, guard) : nothing
                clipped === nothing && continue
                D′ = max(D - k - 1, 0) # the piece's states have spent k to k + 1 steps here
                W′ = total - k - D′
                b = bounds_after_jump(bounds, guard, e.jumpMatrix, e.jumpVector, loc.rate, ctx.locations[e.targetLoc].rate, D′, W′, ctx.δ⁻, k == 0, ctx.grid.granularity)
                b === nothing && continue
                jumped = apply_reset(clipped, e.jumpMatrix, e.jumpVector, ctx.maxOrder, ctx.reduceOrder)
                end_sets!(out, ctx, e.targetLoc, jumped, D′, W′, exit_bad, b, depth + 1) || return false
                all_jumped |= must_be_inside(piece, guard...)
            end
            all_jumped && return true
        end
    end
    if W == 0
        final = flow_for(dyn, X, total)
        exit_bad && exits_state_space(ctx, loc, final, bounds) && return false
        push!(out, (li, final, bounds))
    elseif exit_bad
        (exits_state_space(ctx, loc, flow_for(dyn, X, D), bounds) || exits_state_space(ctx, loc, flow_for(dyn, X, total), bounds)) && return false
    end
    return true
end

# Whether part of the set is beyond a face of the state space and in no guard; the guard's own face halfspace is skipped.
function exits_state_space(ctx::ShieldContext, loc::LocationData, set, (lo, hi)::StateBounds)
    for (a, b) in zip(ctx.statespace...)
        i = findfirst(!iszero, a)
        bound = a[i] * (a[i] > 0 ? hi[i] : lo[i])
        min(bound, ρ(a, set)) > b + MODAL_TOL || continue
        beyond = clip_to_polyhedron(set, ([-a], [-b]))
        beyond === nothing && (isfinite(bound) ? (return true) : continue) # exact bounds beat an inexact clip
        in_guard(guard) = all(((c, d),) -> (isapprox(c, -a; atol=MODAL_TOL) && isapprox(d, -b; atol=MODAL_TOL)) || ρ(c, beyond) <= d + MODAL_TOL, zip(guard...))
        any(in_guard, loc.guards) || return true
    end
    return false
end

# Sorted ids of the cells the transitions (location, set, exit_bad, end map) reach, or nothing if one is bad.
function successor_cells(ctx::ShieldContext, transitions, m::Vector{Float64}, r::Vector{Float64})
    out = EndSet[]
    for (li, X, exit_bad, map) in transitions
        end_sets!(out, ctx, li, X, ctx.steps, 0, exit_bad, end_bounds(map, m, r)) || return nothing
    end
    ids, succ = LinearIndices((cellshape(ctx.grid)..., length(ctx.layers))), Int32[]
    for (li, X, b) in out, c in touching_cells(ctx.grid, X, ctx.covers, bounds_to_cell_range(ctx.grid, b)...)
        push!(succ, ids[c, ctx.locations[li].layer])
    end
    return unique!(sort!(succ))
end

# Successors of waiting and of each action (nothing: disabled or bad) from a box of cells; where an action's guard does not hold, the state waits.
function choice_successors(ctx::ShieldContext{D}, cells::CartesianIndices{D}, locs::Vector{Int}) where D
    len = size(cells)
    r = len .* ctx.half
    G = all(==(1), len) ? ctx.cell : Matrix{Float64}(genmat(remove_zero_generators(Zonotope(zeros(D), diagm(r)))))
    Z = Zonotope(cell_low(ctx.grid, first(cells)) .+ len .* ctx.grid.granularity ./ 2, G)
    waiting = successor_cells(ctx, ((li, Z, ctx.exit_bad_for_flow, ctx.locations[li].wait_end) for li in locs), Z.center, r)
    acts = map(eachindex(ctx.action_ids)) do ai
        taking = filter(li -> any(c -> ctx.may_act[li][ai][c], cells), locs)
        isempty(taking) && return nothing
        outcomes = ((a.target, apply_reset(Z, a.action.jumpMatrix, a.action.jumpVector, ctx.maxOrder, ctx.reduceOrder), ctx.exit_bad_for_actions, ctx.locations[li].action_ends[k])
                    for li in taking for (k, a) in enumerate(ctx.system.locations[li].actions) if a.action.id == ctx.action_ids[ai])
        succ = successor_cells(ctx, outcomes, Z.center, r)
        all(li -> all(c -> ctx.must_act[li][ai][c], cells), locs) && return succ
        return succ === nothing || waiting === nothing ? nothing : unique!(sort!(vcat(succ, waiting)))
    end
    return waiting, acts
end
