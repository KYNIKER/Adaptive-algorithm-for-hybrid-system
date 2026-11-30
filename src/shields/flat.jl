# Building blocks shared by the shields: guard masks of cells and the allowed choices of ids with successor lists.

child_cells(c::CartesianIndex{N}, factor::NTuple{N,Int}) where N =
    CartesianIndices(ntuple(i -> ((c[i]-1)*factor[i]+1):(c[i]*factor[i]), N))


# Wrapper to group HPolyhedron and their constraints
struct CellHalfSpaces{N}
    P::HPolyhedron{Float64,Vector{Float64}}
    a::Matrix{Float64}
    b::Vector{Float64}
end

function CellHalfSpaces(P, ::Val{N}) where N
    cs = constraints_list(P)
    return CellHalfSpaces{N}(HPolyhedron([LazySets.HalfSpace(Vector{Float64}(h.a), Float64(h.b)) for h in cs]),
        Matrix{Float64}(reduce(vcat, (Vector{Float64}(h.a)' for h in cs))), Float64[h.b for h in cs])
end

# How the cell c meets the polyhedron H.P: 0 misses, 1 touches, 2 inside.
# A cell within CELL_MEETS_TOL (relative) of a halfspace still touches it, as for the LazySets.isdisjoint function.
const CELL_MEETS_TOL = 1e-9
function cell_meets(H::CellHalfSpaces{N}, grid::Grid{N}, c::CartesianIndex{N}) where N
    cut = 0
    g = grid.granularity
    @inbounds for k in eachindex(H.b)
        lo = 0.0
        hi = 0.0
        for i in 1:N
            a = H.a[k, i]
            a == 0 && continue
            l = grid.lower[i] + (c[i] - 1) * g
            u = l + g
            lo += a > 0 ? a * l : a * u
            hi += a > 0 ? a * u : a * l
        end
        tol = CELL_MEETS_TOL * max(1.0, abs(H.b[k]), abs(lo), abs(hi))
        lo > H.b[k] + tol && return 0
        hi > H.b[k] + tol && (cut += 1)
    end
    cut == 0 && return 2
    cut == 1 && return 1
    box = Hyperrectangle(grid.lower .+ (index_vector(c) .- 0.5) .* g, fill(g / 2, N))
    return isdisjoint(H.P, box) ? 0 : 1
end

# Cell ids for cells in box of P on grid
function touching_candidates(grid::Grid{N}, P) where N
    lo, hi = low(P), high(P)
    return CartesianIndices(ntuple(i -> cell_range(grid, i, lo[i], hi[i]), N))
end

# Splits the cells intersecting a guard into those touching and those inside.
guard_masks(grid::Grid, ::Nothing) = (trues(cellshape(grid)), trues(cellshape(grid)))
function guard_masks(grid::Grid{N}, P) where N
    H = CellHalfSpaces(P, Val(N))
    touching = falses(cellshape(grid))
    inside = falses(cellshape(grid))
    for c in touching_candidates(grid, P)
        k = cell_meets(H, grid, c)
        touching[c] = k > 0
        inside[c] = k == 2
    end
    return touching, inside
end



# The inverse of the lists succ_off/succ_pool (list b holds succ_pool[succ_off[b]:succ_off[b+1]-1]) over the ids 1:n:
# for id v, the lists holding it are rev_pool[rev_off[v]:rev_off[v+1]-1], in increasing order.
function reverse_csr(succ_off::Vector{Int}, succ_pool::Vector{Int32}, n::Int)
    rev_off = zeros(Int, n + 1)
    for v in succ_pool
        rev_off[v+1] += 1
    end
    rev_off[1] = 1
    for v in 1:n
        rev_off[v+1] += rev_off[v]
    end
    rev_pool = Vector{Int32}(undef, length(succ_pool))
    pos = rev_off[1:n]
    for b in 1:(length(succ_off)-1), i in succ_off[b]:(succ_off[b+1]-1)
        v = succ_pool[i]
        rev_pool[pos[v]] = b
        pos[v] += 1
    end
    return rev_off, rev_pool
end

# Lists as one pool: list b holds pool[off[b]:off[b+1]-1], nothing for an empty one.
function to_csr(lists)
    off, pool = ones(Int, length(lists) + 1), Int32[]
    for (b, list) in enumerate(lists)
        list === nothing || append!(pool, list)
        off[b+1] = length(pool) + 1
    end
    return off, pool
end

# The allowed choices of a shield that computes every id once, as choice bits (see Results below). flow[id] holds the successors of waiting and acts[ai][id] those of action ai, nothing where
# the choice is bad (for an action, or not enabled), for the computed ids. dead holds the ids dead from the start, and
# is updated. A choice without successors is safe only where flow_empty_ok or act_empty_ok says so. An id never computed
# allows waiting. Bad events are pushed backwards along the predecessors, each edge at most once per kind.
function allowed_choices(::Type{T}, flow::Vector{Union{Nothing,Vector{Int32}}}, acts::Vector{Vector{Union{Nothing,Vector{Int32}}}},
    computed::BitVector, dead::BitVector, act_needs_safe_flow::Bool, flow_empty_ok::Bool, act_empty_ok::Bool) where T
    n, n_acts = length(flow), length(acts)
    flow_off, flow_pred = reverse_csr(to_csr(flow)..., n)
    act_off, act_pred = reverse_csr(to_csr(collect(Iterators.flatten(acts)))..., n) # list (ai - 1) n + k is action ai of k

    flow_bad = copy(dead)
    for k in findall(computed)
        succ = flow[k]
        flow_bad[k] = succ === nothing || (isempty(succ) && !flow_empty_ok) || any(v -> dead[v], succ)
    end
    ok = falses(n_acts * n)
    n_ok = zeros(Int, n)
    for ai in 1:n_acts, k in findall(computed)
        succ = acts[ai][k]
        safe = succ !== nothing && (!isempty(succ) || act_empty_ok) && !any(v -> dead[v] || (act_needs_safe_flow && flow_bad[v]), succ)
        safe && (ok[(ai-1)*n+k] = true; n_ok[k] += 1)
    end

    dead_queue, bad_queue = findall(dead), findall(flow_bad)
    die!(k) = computed[k] && !dead[k] && flow_bad[k] && n_ok[k] == 0 && (dead[k] = true; push!(dead_queue, k))
    foreach(die!, 1:n)
    function unsafe!(b) # action edge b leads to a bad id
        ok[b] || return
        ok[b] = false
        k = (b - 1) % n + 1
        n_ok[k] -= 1
        die!(k)
    end
    while !isempty(dead_queue) || !isempty(bad_queue)
        if !isempty(dead_queue)
            v = pop!(dead_queue)
            for k in view(flow_pred, flow_off[v]:flow_off[v+1]-1)
                flow_bad[k] || (flow_bad[k] = true; push!(bad_queue, k); die!(k))
            end
            foreach(unsafe!, view(act_pred, act_off[v]:act_off[v+1]-1))
        else
            v = pop!(bad_queue)
            act_needs_safe_flow && foreach(unsafe!, view(act_pred, act_off[v]:act_off[v+1]-1))
        end
    end

    allowed = zeros(T, n)
    for k in 1:n
        dead[k] && continue
        allowed[k] = computed[k] && flow_bad[k] ? zero(T) : one(T)
        for ai in 1:n_acts
            ok[(ai-1)*n+k] && (allowed[k] |= one(T) << ai)
        end
    end
    return allowed
end

# ---------------------------------------------------------------------------------------------------------------------
# Results. Every shield returns grid, allowed, lost, info: allowed holds the choice bits of each cell (bit 0 waiting a
# period, bit ai the action at position ai; 0 is dead), lost is nothing, and info is a NamedTuple of what only that shield has.

function choice_type(n_acts::Int)
    n_acts < 64 || throw(ArgumentError("at most 63 actions fit in the allowed matrix"))
    return n_acts < 8 ? UInt8 : n_acts < 16 ? UInt16 : n_acts < 32 ? UInt32 : UInt64
end
