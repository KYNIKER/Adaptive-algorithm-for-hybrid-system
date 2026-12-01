# The shield on leaves: aligned boxes of 2^(levels - level) cells per axis, split around the border of other choices.

const Successors = Union{Nothing,Vector{Int32}}

child_cells(c::CartesianIndex{N}, factor::NTuple{N,Int}) where N =
    CartesianIndices(ntuple(i -> ((c[i]-1)*factor[i]+1):(c[i]*factor[i]), N))

# A leaf's successors within its parent's, which stand in where the leaf's choice is bad.
restrict_to_parent(own, outer) = outer === nothing ? own : own === nothing ? copy(outer) : filter!(v -> insorted(v, outer), own)

# Refinement and per-finest-cell masks; cells and successors are linear ids over (cells..., layer).
struct Refinement{D}
    levels::Int
    nc::NTuple{D,Int}
    nl::Int
    level::Vector{Int}
    corner::Vector{CartesianIndex{D}}
    layer::Vector{Int}
    active::BitVector
    computed::BitVector
    inert::BitVector
    unsafe::BitVector
    enabled::Vector{BitVector}
    flow::Vector{Successors}
    acts::Vector{Vector{Successors}}
    leaf_of::Vector{Int32}
    cell_starts::BitVector
    cell_unsafe::BitVector
    cell_can::Vector{BitVector}
end

function Refinement(ctx::ShieldContext{D}, levels::Int) where D
    nc, nl, n_acts = cellshape(ctx.grid), length(ctx.layers), length(ctx.action_ids)
    ids = LinearIndices((nc..., nl))
    starts, unsafe, can = falses(length(ids)), falses(length(ids)), [falses(length(ids)) for _ in 1:n_acts]
    for H in ctx.system.unsafe, c in touching_cells(ctx.grid, H), layer in 1:nl
        unsafe[ids[c, layer]] = true
    end
    for layer in 1:nl, li in ctx.layers[layer], c in CartesianIndices(nc)
        ctx.locations[li].starts[c] || continue
        starts[ids[c, layer]] = true
        foreach(ai -> ctx.may_act[li][ai][c] && (can[ai][ids[c, layer]] = true), 1:n_acts)
    end
    return Refinement{D}(levels, nc, nl, Int[], CartesianIndex{D}[], Int[], BitVector(), BitVector(), BitVector(), BitVector(),
        [BitVector() for _ in 1:n_acts], Successors[], [Successors[] for _ in 1:n_acts], zeros(Int32, length(ids)), starts, unsafe, can)
end

cells_per_leaf(ref::Refinement{D}, l::Int) where D = ntuple(i -> ref.nc[i] == 1 ? 1 : 2^(ref.levels - l), D)
function leaf_cells(ref::Refinement{D}, l::Int, c::CartesianIndex{D}) where D
    f = cells_per_leaf(ref, l)
    return CartesianIndices(ntuple(i -> ((c[i]-1)*f[i]+1):min(c[i] * f[i], ref.nc[i]), D))
end
leaf_cells(ref::Refinement, id::Int) = leaf_cells(ref, ref.level[id], ref.corner[id])
cell_ids(ref::Refinement, b::CartesianIndices, layer::Int) = view(LinearIndices((ref.nc..., ref.nl)), b.indices..., layer)

function add_leaf!(ref::Refinement{D}, ctx::ShieldContext{D}, l::Int, c::CartesianIndex{D}, layer::Int, par::Int) where D
    b = leaf_cells(ref, l, c)
    ks = cell_ids(ref, b, layer)
    id = length(ref.level) + 1
    ref.leaf_of[ks] .= id
    starts, unsafe = any(k -> ref.cell_starts[k], ks), any(k -> ref.cell_unsafe[k], ks)
    computed = starts && !unsafe
    push!(ref.level, l); push!(ref.corner, c); push!(ref.layer, layer); push!(ref.active, true)
    push!(ref.computed, computed); push!(ref.unsafe, unsafe); push!(ref.inert, !starts || all(k -> ref.cell_unsafe[k], ks))
    w, a = computed ? choice_successors(ctx, b, length(b) == 1 ? starting_locations(ctx, first(b), layer) : starting_locations(ctx, b, layer)) : (nothing, nothing)
    push!(ref.flow, !computed ? nothing : par == 0 ? w : restrict_to_parent(w, ref.flow[par]))
    for ai in eachindex(ref.acts)
        e = any(k -> ref.cell_can[ai][k], ks)
        push!(ref.enabled[ai], e)
        push!(ref.acts[ai], !(computed && e) ? nothing : par == 0 ? a[ai] : restrict_to_parent(a[ai], ref.acts[ai][par]))
    end
    return id
end

# The choices of every leaf; with levels = 0 leaves are the finest cells in order, so successors need no remap.
function leaf_allowed(ref::Refinement, ::Type{T}, ctx::ShieldContext, act_needs_safe_flow::Bool) where T
    live = ref.active .& ref.computed
    flow, acts = ref.levels == 0 ? (SuccessorLists(ref.flow), SuccessorLists(Iterators.flatten(ref.acts))) : (successor_leaves(ref, (ref.flow,), live), successor_leaves(ref, ref.acts, live))
    return allowed_choices(T, flow, acts, live, ref.active .& ref.unsafe, act_needs_safe_flow, !ctx.exit_bad_for_flow, !ctx.exit_bad_for_actions)
end

function successor_leaves(ref::Refinement, lists, live::BitVector)
    s, tmp = SuccessorLists(), Int32[]
    for l in lists, (id, list) in enumerate(l)
        (live[id] && list !== nothing) || (push_successors!(s, nothing); continue)
        empty!(tmp)
        foreach(v -> push!(tmp, ref.leaf_of[v]), list)
        push_successors!(s, unique!(sort!(tmp)))
    end
    return s
end

function neighbour_leaves!(out::Vector{Int}, ref::Refinement{D}, id::Int) where D
    b = leaf_cells(ref, id)
    empty!(out)
    ids = LinearIndices((ref.nc..., ref.nl))
    for x in b, o in CartesianIndices(ntuple(_ -> -1:1, D))
        y = x + o
        all(i -> 1 <= y[i] <= ref.nc[i], 1:D) && !(y in b) && push!(out, ref.leaf_of[ids[y, ref.layer[id]]])
    end
    return unique!(sort!(out))
end

all_enabled_choices(ref::Refinement, ::Type{T}, id::Int) where T = reduce(|, (one(T) << ai for ai in eachindex(ref.enabled) if ref.enabled[ai][id]); init=one(T))
lost_a_choice(ref::Refinement, bits::Vector{T}, id::Int) where T = ref.active[id] && ref.level[id] < ref.levels && !ref.inert[id] && bits[id] != all_enabled_choices(ref, T, id)
on_choice_boundary(ref::Refinement, bits::Vector, id::Int, buf::Vector{Int}) = lost_a_choice(ref, bits, id) && any(v -> bits[v] != bits[id], neighbour_leaves!(buf, ref, id))

# Boundary leaves among to_check, grown by 2^round rings of leaves that lost a choice.
function leaves_to_split(ref::Refinement, bits::Vector, to_check::Vector{Int}, round::Int, buf::Vector{Int})
    split = Set{Int}(id for id in unique!(sort!(to_check)) if on_choice_boundary(ref, bits, id, buf))
    ring = collect(split)
    for _ in 1:2^round
        next = Int[]
        for id in ring, v in neighbour_leaves!(buf, ref, id)
            v in split || !lost_a_choice(ref, bits, v) || (push!(split, v); push!(next, v))
        end
        ring = next
    end
    return split
end

function synthesize_shield(system::ModalHybridSystem, p, coarse_granularity, levels::Int, δ⁻::Float64, δ⁺::Float64,
    alg::ReachabilityAnalysis.Exponentiation.AbstractExpAlg=ReachabilityAnalysis.Exponentiation.BaseExp, maxOrder::Int=5, reduceOrder::Int=5;
    act_needs_safe_flow::Bool=true, exit_bad_for_flow::Bool=true, exit_bad_for_actions::Bool=true, max_rounds::Int=typemax(Int), max_depth::Int=16,
    fast_block::Int=4, verbose::Bool=true)
    ctx = ShieldContext(system, Float64(p), Float64(coarse_granularity) / 2^levels, δ⁻, δ⁺, alg, maxOrder, reduceOrder, max_depth, exit_bad_for_flow, exit_bad_for_actions, fast_block)
    return refine_shield(ctx, levels, act_needs_safe_flow, max_rounds, verbose)
end

function refine_shield(ctx::ShieldContext{D}, levels::Int, act_needs_safe_flow::Bool, max_rounds::Int, verbose::Bool) where D
    ref = Refinement(ctx, levels)
    T = choice_type(length(ctx.action_ids))
    for layer in 1:ref.nl, c in CartesianIndices(cld.(ref.nc, cells_per_leaf(ref, 0)))
        add_leaf!(ref, ctx, 0, c, layer, 0)
    end
    bits = leaf_allowed(ref, T, ctx, act_needs_safe_flow)
    to_check, buf, rounds = collect(eachindex(bits)), Int[], 0
    while rounds < max_rounds
        split = leaves_to_split(ref, bits, to_check, rounds, buf)
        isempty(split) && break
        rounds += 1
        for id in split
            ref.active[id] = false
            l = ref.level[id] + 1
            for ch in child_cells(ref.corner[id], ntuple(i -> ref.nc[i] == 1 ? 1 : 2, D))
                all(i -> (ch[i] - 1) * cells_per_leaf(ref, l)[i] < ref.nc[i], 1:D) && add_leaf!(ref, ctx, l, ch, ref.layer[id], id)
            end
        end
        old = copy(bits)
        copy!(bits, leaf_allowed(ref, T, ctx, act_needs_safe_flow))
        empty!(to_check)
        for id in eachindex(bits)
            ref.active[id] && (id > length(old) || bits[id] != old[id]) && (push!(to_check, id); append!(to_check, neighbour_leaves!(buf, ref, id)))
        end
    end

    allowed = cell_allowed(ref, bits)
    per_level = [count(id -> ref.active[id] && ref.level[id] == l, eachindex(bits)) for l in 0:levels]
    verbose && println("Rounds: $rounds, active per level $per_level, dead finest cells: $(count(==(0), allowed))")
    return ctx.grid, allowed, nothing, (; ctx, per_level, leaf_level=reshape(Int8[ref.level[id] for id in ref.leaf_of], size(allowed)), rounds)
end

# Each finest cell takes its leaf's choices; an action no location of the cell can take is allowed exactly where waiting is.
function cell_allowed(ref::Refinement, bits::Vector{T}) where T
    allowed = zeros(T, (ref.nc..., ref.nl))
    for k in eachindex(allowed)
        ref.cell_starts[k] || (allowed[k] = ref.cell_unsafe[k] ? zero(T) : one(T); continue)
        a = bits[ref.leaf_of[k]]
        for ai in eachindex(ref.cell_can)
            ref.cell_can[ai][k] || (a = isodd(a) ? a | (one(T) << ai) : a & ~(one(T) << ai))
        end
        allowed[k] = a
    end
    return allowed
end
