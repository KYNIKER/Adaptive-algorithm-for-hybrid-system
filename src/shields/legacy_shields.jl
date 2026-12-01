# The old shields, kept for comparison until synthesize_shield replaces them.

can_take_action(ctx::ShieldContext, c::CartesianIndex, layer::Int, ai::Int) = any(li -> ctx.may_act[li][ai][c], starting_locations(ctx, c, layer))

# The old shield, every cell computed once; returns grid, allowed, nothing, (; ctx).
function synthesize_shield_per_cell(system::ModalHybridSystem, p, granularity, δ⁻::Float64, δ⁺::Float64,
    alg::ReachabilityAnalysis.Exponentiation.AbstractExpAlg=ReachabilityAnalysis.Exponentiation.BaseExp, maxOrder::Int=5, reduceOrder::Int=5;
    act_needs_safe_flow::Bool=true, exit_bad_for_flow::Bool=true, exit_bad_for_actions::Bool=true, max_depth::Int=16, fast_block::Int=4, verbose::Bool=false)
    ctx = ShieldContext(system, Float64(p), Float64(granularity), δ⁻, δ⁺, alg, maxOrder, reduceOrder, max_depth, exit_bad_for_flow, exit_bad_for_actions, fast_block)
    return per_cell_shield(ctx, act_needs_safe_flow, verbose)
end

function per_cell_shield(ctx::ShieldContext{D}, act_needs_safe_flow::Bool, verbose::Bool) where D
    grid = ctx.grid
    shape = (cellshape(grid)..., length(ctx.layers))
    cells, ids = CartesianIndices(shape), LinearIndices(shape)
    n, n_acts = length(ids), length(ctx.action_ids)
    split(k) = CartesianIndex(ntuple(i -> k[i], D)), k[D+1]

    computed, dead = falses(n), falses(n)
    flow = Vector{Union{Nothing,Vector{Int32}}}(nothing, n)
    acts = [Vector{Union{Nothing,Vector{Int32}}}(nothing, n) for _ in 1:n_acts]
    for H in ctx.system.unsafe, c in touching_cells(grid, H), layer in eachindex(ctx.layers)
        dead[ids[c, layer]] = true
    end
    for k in cells
        id = ids[k]
        c, layer = split(k)
        locs = starting_locations(ctx, c, layer)
        (dead[id] || isempty(locs)) && continue
        waiting, act_succ = choice_successors(ctx, CartesianIndices(ntuple(i -> c[i]:c[i], D)), locs)
        flow[id] = waiting
        foreach(ai -> acts[ai][id] = act_succ[ai], 1:n_acts)
        computed[id] = true
        verbose && id % 100_000 == 0 && println("$id of $n cells : $(Dates.format(now(), "HH:MM:SS"))")
    end
    allowed = reshape(allowed_choices(choice_type(n_acts), flow, acts, computed, dead, act_needs_safe_flow, !ctx.exit_bad_for_flow, !ctx.exit_bad_for_actions), shape)
    verbose && println("$n cells, dead: $(count(dead))")
    return grid, allow_noop_actions!(allowed, ctx), nothing, (; ctx)
end

# An action no location can take does nothing: allowed where waiting is.
function allow_noop_actions!(allowed::Array{T}, ctx::ShieldContext{D}) where {T,D}
    for k in CartesianIndices(allowed)
        c, layer = CartesianIndex(ntuple(i -> k[i], D)), k[D+1]
        (isodd(allowed[k]) && !isempty(starting_locations(ctx, c, layer))) || continue
        for ai in eachindex(ctx.action_ids)
            can_take_action(ctx, c, layer, ai) || (allowed[k] |= one(T) << ai)
        end
    end
    return allowed
end


# The old refining shield, with leaves held in closures; returns grid, allowed, nothing, (; ctx, per_level, leaf_level, rounds).
function synthesize_shield_legacy(system::ModalHybridSystem, p, coarse_granularity, levels::Int, δ⁻::Float64, δ⁺::Float64,
    alg::ReachabilityAnalysis.Exponentiation.AbstractExpAlg=ReachabilityAnalysis.Exponentiation.BaseExp, maxOrder::Int=5, reduceOrder::Int=5;
    act_needs_safe_flow::Bool=true, exit_bad_for_flow::Bool=true, exit_bad_for_actions::Bool=true, max_rounds::Int=typemax(Int), max_depth::Int=16,
    fast_block::Int=4, verbose::Bool=true)
    ctx = ShieldContext(system, Float64(p), Float64(coarse_granularity) / 2^levels, δ⁻, δ⁺, alg, maxOrder, reduceOrder, max_depth, exit_bad_for_flow, exit_bad_for_actions, fast_block)
    return refine_shield_legacy(ctx, levels, act_needs_safe_flow, max_rounds, verbose)
end

function refine_shield_legacy(ctx::ShieldContext{D}, levels::Int, act_needs_safe_flow::Bool, max_rounds::Int, verbose::Bool) where D
    grid, nc, nl, n_acts = ctx.grid, cellshape(ctx.grid), length(ctx.layers), length(ctx.action_ids)
    T = choice_type(n_acts)
    cell_unsafe = falses(nc..., nl)
    for H in ctx.system.unsafe, c in touching_cells(grid, H), layer in 1:nl
        cell_unsafe[c, layer] = true
    end

    level, corner, layer_of, parent = Int[], CartesianIndex{D}[], Int[], Int[]
    active, computed, inert = BitVector(), BitVector(), BitVector() # inert: no location starts there, or all its cells touch an unsafe set
    flow, acts, enabled = Union{Nothing,Vector{Int32}}[], [Union{Nothing,Vector{Int32}}[] for _ in 1:n_acts], [BitVector() for _ in 1:n_acts]
    leaf_of = zeros(Int32, nc..., nl)
    cells_per_leaf(l) = ntuple(i -> nc[i] == 1 ? 1 : 2^(levels - l), D) # axes of one cell are never split
    leaf_cells(l, c) = CartesianIndices(ntuple(i -> ((c[i]-1)*cells_per_leaf(l)[i]+1):min(c[i]*cells_per_leaf(l)[i], nc[i]), D))
    leaf_cells(id) = leaf_cells(level[id], corner[id])

    function add_leaf!(l, c, layer, par)
        push!(level, l)
        push!(corner, c)
        push!(layer_of, layer)
        push!(parent, par)
        push!(active, true)
        id, b = length(level), leaf_cells(l, c)
        foreach(x -> leaf_of[x, layer] = id, b)
        locs = starting_locations(ctx, b, layer)
        foreach(ai -> push!(enabled[ai], any(li -> any(x -> ctx.may_act[li][ai][x], b), locs)), 1:n_acts)
        push!(computed, !isempty(locs) && !any(x -> cell_unsafe[x, layer], b))
        push!(inert, isempty(locs) || all(x -> cell_unsafe[x, layer], b)) # so are its children: a split cannot help
        w, a = computed[id] ? choice_successors(ctx, b, locs) : (nothing, fill(nothing, n_acts))
        if computed[id] && par != 0
            w = restrict_to_parent(w, flow[par])
            a = [enabled[ai][id] ? restrict_to_parent(a[ai], acts[ai][par]) : nothing for ai in 1:n_acts]
        end
        push!(flow, w)
        foreach(ai -> push!(acts[ai], a[ai]), 1:n_acts)
        return id
    end

    # The allowed choices of every leaf, with successors mapped to the leaves now covering their finest cells.
    function leaf_allowed()
        n, live = length(level), active .& computed
        successor_leaves(list) = list === nothing ? nothing : unique!(sort!(Int32[leaf_of[v] for v in list]))
        leaf_flow = Union{Nothing,Vector{Int32}}[live[id] ? successor_leaves(flow[id]) : nothing for id in 1:n]
        leaf_acts = [Union{Nothing,Vector{Int32}}[live[id] ? successor_leaves(acts[ai][id]) : nothing for id in 1:n] for ai in 1:n_acts]
        dead = BitVector(active[id] && any(x -> cell_unsafe[x, layer_of[id]], leaf_cells(id)) for id in 1:n)
        return allowed_choices(T, leaf_flow, leaf_acts, live, dead, act_needs_safe_flow, !ctx.exit_bad_for_flow, !ctx.exit_bad_for_actions)
    end

    for layer in 1:nl, c in CartesianIndices(cld.(nc, cells_per_leaf(0)))
        add_leaf!(0, c, layer, 0)
    end
    bits = leaf_allowed() # updated in place below: the closures capture it, and a reassigned captured variable is boxed
    verbose && println("Level 0: $(length(level)) leaves, $(count(==(0), bits)) dead")

    # Leaves on the choice boundary, grown by 2^round rings of leaves that lost a choice.
    all_enabled_choices(id) = reduce(|, (one(T) << ai for ai in 1:n_acts if enabled[ai][id]); init=one(T))
    lost_a_choice(id) = active[id] && level[id] < levels && !inert[id] && bits[id] != all_enabled_choices(id)
    neighbourhood = CartesianIndices(ntuple(_ -> -1:1, D))
    neighbour_leaves(id) =
        let b = leaf_cells(id), layer = layer_of[id]
            unique!(Int[leaf_of[y, layer] for x in b for o in neighbourhood for y in (x + o,) if checkbounds(Bool, leaf_of, y, layer) && !(y in b)])
        end
    on_choice_boundary(id) = lost_a_choice(id) && any(v -> bits[v] != bits[id], neighbour_leaves(id))
    to_check = collect(1:length(level)) # leaves whose boundary status may have changed
    rounds = 0
    while rounds < max_rounds
        split, ring = Set{Int}(filter(on_choice_boundary, unique!(to_check))), Int[]
        append!(ring, split)
        for _ in 1:(2^rounds)
            ring = unique!([v for id in ring for v in neighbour_leaves(id) if !(v in split) && lost_a_choice(v)])
            union!(split, ring)
        end
        isempty(split) && break
        rounds += 1
        for id in split
            active[id] = false
            l, f = level[id], ntuple(i -> nc[i] == 1 ? 1 : 2, D)
            for ch in child_cells(corner[id], f) # children beyond the grid do not exist
                all(i -> (ch[i] - 1) * cells_per_leaf(l + 1)[i] < nc[i], 1:D) && add_leaf!(l + 1, ch, layer_of[id], id)
            end
        end
        old = copy(bits)
        copy!(bits, leaf_allowed())
        empty!(to_check) # new leaves and leaves whose choices changed, with their neighbours
        for id in eachindex(level)
            active[id] && (id > length(old) || bits[id] != old[id]) && (push!(to_check, id); append!(to_check, neighbour_leaves(id)))
        end
        verbose && println("Round $rounds: split $(length(split)), active per level ", [count(id -> active[id] && level[id] == l, eachindex(level)) for l in 0:levels])
    end

    allowed = cell_allowed(ctx, bits, leaf_of, cell_unsafe)
    per_level = [count(id -> active[id] && level[id] == l, eachindex(level)) for l in 0:levels]
    verbose && println("Rounds: $rounds, active per level $per_level, dead finest cells: $(count(==(0), allowed))")
    return grid, allowed, nothing, (; ctx, per_level, leaf_level=Int8[level[id] for id in leaf_of], rounds)
end

# Each finest cell takes its leaf's choices; an action no location of the cell can take is allowed exactly where waiting is.
function cell_allowed(ctx::ShieldContext{D}, bits::Vector{T}, leaf_of::Array{Int32}, cell_unsafe::BitArray) where {D,T}
    allowed = zeros(T, size(leaf_of))
    for k in CartesianIndices(allowed)
        c, layer = CartesianIndex(ntuple(i -> k[i], D)), k[D+1]
        locs = starting_locations(ctx, c, layer)
        isempty(locs) && (allowed[k]=cell_unsafe[k] ? zero(T) : one(T); continue)
        a = bits[leaf_of[k]]
        for ai in eachindex(ctx.action_ids)
            any(li -> ctx.may_act[li][ai][c], locs) || (a = isodd(a) ? a | (one(T) << ai) : a & ~(one(T) << ai))
        end
        allowed[k] = a
    end
    return allowed
end
