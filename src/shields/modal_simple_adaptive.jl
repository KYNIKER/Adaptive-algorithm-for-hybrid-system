# modal_simple on leaves: aligned boxes of finest cells, split where they lost a choice, around the border of other choices.
# A leaf's successors are finest cells within its parent's: the parent over-approximates the leaf, so refining only allows more.

# own within outer, per choice: outer over-approximates own, and stands in where own is bad.
inside(own, outer) = outer === nothing ? own : own === nothing ? copy(outer) : filter!(v -> insorted(v, outer), own)

# Like ReACTed_reachable_cell_modal_simple on the finest grid (max_granularity / 2^L), refined from leaves of 2^L cells per axis.
# Returns grid, allowed, nothing, (; ctx, levels, leaf_level) on the finest grid.
function ReACTed_reachable_cell_modal_simple_adaptive(system::ModalHybridSystem, p, max_granularity, L::Int, δ⁻::Float64, δ⁺::Float64,
    alg::ReachabilityAnalysis.Exponentiation.AbstractExpAlg=ReachabilityAnalysis.Exponentiation.BaseExp, maxOrder::Int=5, reduceOrder::Int=5;
    act_needs_safe_flow::Bool=true, exit_bad_for_flow::Bool=true, exit_bad_for_actions::Bool=true, max_rounds::Int=typemax(Int), max_depth::Int=16,
    fast_block::Int=4, verbose::Bool=true)
    ctx = SimpleContext(system, Float64(p), Float64(max_granularity) / 2^L, δ⁻, δ⁺, alg, maxOrder, reduceOrder, max_depth, exit_bad_for_flow, exit_bad_for_actions, fast_block)
    return simple_adaptive_shield(ctx, L, act_needs_safe_flow, max_rounds, verbose)
end

function simple_adaptive_shield(ctx::SimpleContext{D}, L::Int, act_needs_safe_flow::Bool, max_rounds::Int, verbose::Bool) where D
    grid, nc, nl, n_acts = ctx.grid, cellshape(ctx.grid), length(ctx.layers), length(ctx.action_ids)
    T = choice_type(n_acts)
    unsafe = falses(nc..., nl)
    for H in ctx.system.unsafe, c in touching_cells(grid, H), layer in 1:nl
        unsafe[c, layer] = true
    end

    level, corner, layer_of, parent = Int[], CartesianIndex{D}[], Int[], Int[]
    active, computed, inert = BitVector(), BitVector(), BitVector() # inert: no location starts there, or all its cells touch an unsafe set
    flow, acts, enabled = Union{Nothing,Vector{Int32}}[], [Union{Nothing,Vector{Int32}}[] for _ in 1:n_acts], [BitVector() for _ in 1:n_acts]
    leaf_of = zeros(Int32, nc..., nl)
    factor(l) = ntuple(i -> nc[i] == 1 ? 1 : 2^(L - l), D) # axes of one cell are never split
    box(l, c) = CartesianIndices(ntuple(i -> ((c[i]-1)*factor(l)[i]+1):min(c[i] * factor(l)[i], nc[i]), D))
    box(id) = box(level[id], corner[id])

    function add_leaf!(l, c, layer, par)
        push!(level, l); push!(corner, c); push!(layer_of, layer); push!(parent, par); push!(active, true)
        id, b = length(level), box(l, c)
        foreach(x -> leaf_of[x, layer] = id, b)
        locs = starting(ctx, b, layer)
        foreach(ai -> push!(enabled[ai], any(li -> any(x -> ctx.may_act[li][ai][x], b), locs)), 1:n_acts)
        push!(computed, !isempty(locs) && !any(x -> unsafe[x, layer], b))
        push!(inert, isempty(locs) || all(x -> unsafe[x, layer], b)) # so are its children: a split cannot help
        w, a = computed[id] ? box_successors(ctx, b, locs) : (nothing, fill(nothing, n_acts))
        if computed[id] && par != 0
            w = inside(w, flow[par])
            a = [enabled[ai][id] ? inside(a[ai], acts[ai][par]) : nothing for ai in 1:n_acts]
        end
        push!(flow, w)
        foreach(ai -> push!(acts[ai], a[ai]), 1:n_acts)
        return id
    end

    # The allowed choices of every leaf, with successors mapped to the leaves now covering their finest cells.
    function shield()
        n, live = length(level), active .& computed
        leaves(list) = list === nothing ? nothing : unique!(sort!(Int32[leaf_of[v] for v in list]))
        lflow = Union{Nothing,Vector{Int32}}[live[id] ? leaves(flow[id]) : nothing for id in 1:n]
        lacts = [Union{Nothing,Vector{Int32}}[live[id] ? leaves(acts[ai][id]) : nothing for id in 1:n] for ai in 1:n_acts]
        dead = BitVector(active[id] && any(x -> unsafe[x, layer_of[id]], box(id)) for id in 1:n)
        return allowed_choices(T, lflow, lacts, live, dead, act_needs_safe_flow, !ctx.exit_bad_for_flow, !ctx.exit_bad_for_actions)
    end

    for layer in 1:nl, c in CartesianIndices(cld.(nc, factor(0)))
        add_leaf!(0, c, layer, 0)
    end
    bits = shield() # updated in place below: the closures capture it, and a reassigned captured variable is boxed
    verbose && println("Level 0: $(length(level)) leaves, $(count(==(0), bits)) dead")

    # Split the leaves that lost a choice and border a leaf with other choices, grown by 2^round rings of leaves that lost a
    # choice: splitting revives leaves next to the boundary, so it moves outward, and the growing rings follow it in few rounds.
    everything(id) = reduce(|, (one(T) << ai for ai in 1:n_acts if enabled[ai][id]); init=one(T))
    imperfect(id) = active[id] && level[id] < L && !inert[id] && bits[id] != everything(id)
    neighbourhood = CartesianIndices(ntuple(_ -> -1:1, D))
    neighbours(id) = let b = box(id), layer = layer_of[id]
        unique!(Int[leaf_of[y, layer] for x in b for o in neighbourhood for y in (x + o,) if checkbounds(Bool, leaf_of, y, layer) && !(y in b)])
    end
    on_boundary(id) = imperfect(id) && any(v -> bits[v] != bits[id], neighbours(id))
    to_check = collect(1:length(level)) # leaves whose boundary status may have changed
    rounds = 0
    while rounds < max_rounds
        split, ring = Set{Int}(filter(on_boundary, unique!(to_check))), Int[]
        append!(ring, split)
        for _ in 1:2^rounds
            ring = unique!([v for id in ring for v in neighbours(id) if !(v in split) && imperfect(v)])
            union!(split, ring)
        end
        isempty(split) && break
        rounds += 1
        for id in split
            active[id] = false
            l, f = level[id], ntuple(i -> nc[i] == 1 ? 1 : 2, D)
            for ch in child_cells(corner[id], f) # children beyond the grid do not exist
                all(i -> (ch[i] - 1) * factor(l + 1)[i] < nc[i], 1:D) && add_leaf!(l + 1, ch, layer_of[id], id)
            end
        end
        old_bits = copy(bits)
        copy!(bits, shield())
        empty!(to_check) # new leaves and leaves whose choices changed, with their neighbours
        for id in eachindex(level)
            active[id] && (id > length(old_bits) || bits[id] != old_bits[id]) && (push!(to_check, id); append!(to_check, neighbours(id)))
        end
        verbose && println("Round $rounds: split $(length(split)), active per level ", [count(id -> active[id] && level[id] == l, eachindex(level)) for l in 0:L])
    end

    allowed = finest_allowed(ctx, bits, leaf_of, unsafe)
    levels = [count(id -> active[id] && level[id] == l, eachindex(level)) for l in 0:L]
    verbose && println("Rounds: $rounds, active per level $levels, dead finest cells: $(count(==(0), allowed))")
    return grid, allowed, nothing, (; ctx, levels, leaf_level=Int8[level[id] for id in leaf_of], rounds)
end

# Each finest cell takes its leaf's choices; an action no location of the cell can take is allowed exactly where waiting is.
function finest_allowed(ctx::SimpleContext{D}, bits::Vector{T}, leaf_of::Array{Int32}, unsafe::BitArray) where {D,T}
    allowed = zeros(T, size(leaf_of))
    for k in CartesianIndices(allowed)
        c, layer = CartesianIndex(ntuple(i -> k[i], D)), k[D+1]
        locs = starting(ctx, c, layer)
        isempty(locs) && (allowed[k] = unsafe[k] ? zero(T) : one(T); continue)
        a = bits[leaf_of[k]]
        for ai in eachindex(ctx.action_ids)
            any(li -> ctx.may_act[li][ai][c], locs) || (a = isodd(a) ? a | (one(T) << ai) : a & ~(one(T) << ai))
        end
        allowed[k] = a
    end
    return allowed
end
