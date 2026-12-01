# Guard masks of cells, successor lists, and the allowed choices of ids as a fixpoint.

# A polyhedron with its constraints as dense rows, for testing cells against it.
struct PolyhedronRows{N}
    P::HPolyhedron{Float64,Vector{Float64}}
    a::Matrix{Float64}
    b::Vector{Float64}
end

function PolyhedronRows(P, ::Val{N}) where N
    cs = constraints_list(P)
    return PolyhedronRows{N}(HPolyhedron([LazySets.HalfSpace(Vector{Float64}(h.a), Float64(h.b)) for h in cs]),
        Matrix{Float64}(reduce(vcat, (Vector{Float64}(h.a)' for h in cs))), Float64[h.b for h in cs])
end

# 0 if cell c misses H, 1 if it touches H, 2 if it is inside; outward by MODAL_TOL, relative.
function cell_overlap(H::PolyhedronRows{N}, grid::Grid{N}, c::CartesianIndex{N}) where N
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
        tol = MODAL_TOL * max(1.0, abs(H.b[k]), abs(lo), abs(hi))
        lo > H.b[k] + tol && return 0
        hi > H.b[k] - tol && (cut += 1)
    end
    cut == 0 && return 2
    cut == 1 && return 1
    box = Hyperrectangle(grid.lower .+ (index_vector(c) .- 0.5) .* g, fill(g / 2, N))
    return isdisjoint(H.P, box) ? 0 : 1
end

# The cells meeting the bounding box of P.
function cells_in_bounding_box(grid::Grid{N}, P) where N
    lo, hi = low(P), high(P)
    return CartesianIndices(ntuple(i -> cell_range(grid, i, lo[i], hi[i]), N))
end

# The cells some of whose states are in the guard, and those all of whose states are.
may_must_masks(grid::Grid, ::Nothing) = (trues(cellshape(grid)), trues(cellshape(grid)))
function may_must_masks(grid::Grid{N}, P) where N
    H = PolyhedronRows(P, Val(N))
    touching = falses(cellshape(grid))
    inside = falses(cellshape(grid))
    for c in cells_in_bounding_box(grid, P)
        k = cell_overlap(H, grid, c)
        touching[c] = k > 0
        inside[c] = k == 2
    end
    return touching, inside
end

# For each id v in 1:n, the lists holding it, in increasing order, as pred_pool[pred_off[v]:pred_off[v+1]-1].
function predecessor_lists(succ_off::Vector{Int}, succ_pool::Vector{Int32}, n::Int)
    pred_off = zeros(Int, n + 1)
    for v in succ_pool
        pred_off[v+1] += 1
    end
    pred_off[1] = 1
    for v in 1:n
        pred_off[v+1] += pred_off[v]
    end
    pred_pool = Vector{Int32}(undef, length(succ_pool))
    pos = pred_off[1:n]
    for b in 1:(length(succ_off)-1), i in succ_off[b]:(succ_off[b+1]-1)
        v = succ_pool[i]
        pred_pool[pos[v]] = b
        pos[v] += 1
    end
    return pred_off, pred_pool
end

# Lists as one pool: list b holds pool[off[b]:off[b+1]-1], and none[b] marks a nothing (a bad choice).
struct SuccessorLists
    off::Vector{Int}
    pool::Vector{Int32}
    none::BitVector
end
SuccessorLists() = SuccessorLists([1], Int32[], BitVector())
function push_successors!(s::SuccessorLists, list)
    list === nothing || append!(s.pool, list)
    push!(s.none, list === nothing)
    push!(s.off, length(s.pool) + 1)
    return s
end
SuccessorLists(lists) = foldl(push_successors!, lists; init=SuccessorLists())
successors(s::SuccessorLists, b::Int) = view(s.pool, s.off[b]:(s.off[b+1]-1))

allowed_choices(::Type{T}, flow::Vector{Union{Nothing,Vector{Int32}}}, acts::Vector{Vector{Union{Nothing,Vector{Int32}}}}, rest...) where T =
    allowed_choices(T, SuccessorLists(flow), SuccessorLists(Iterators.flatten(acts)), rest...)

# The choice bits of every id, a fixpoint pushing bad choices back along predecessors; acts holds action ai of id k as list (ai - 1) n + k.
function allowed_choices(::Type{T}, flow::SuccessorLists, acts::SuccessorLists, computed::BitVector, dead::BitVector, act_needs_safe_flow::Bool, flow_empty_ok::Bool, act_empty_ok::Bool) where T
    n = length(computed)
    n_acts = length(acts.none) ÷ n
    flow_off, flow_pred = predecessor_lists(flow.off, flow.pool, n)
    act_off, act_pred = predecessor_lists(acts.off, acts.pool, n)

    flow_bad = copy(dead)
    for k in findall(computed)
        succ = successors(flow, k)
        flow_bad[k] = flow.none[k] || (isempty(succ) && !flow_empty_ok) || any(v -> dead[v], succ)
    end
    ok = falses(n_acts * n)
    n_ok = zeros(Int, n)
    for ai in 1:n_acts, k in findall(computed)
        b, succ = (ai - 1) * n + k, successors(acts, (ai - 1) * n + k)
        safe = !acts.none[b] && (!isempty(succ) || act_empty_ok) && !any(v -> dead[v] || (act_needs_safe_flow && flow_bad[v]), succ)
        safe && (ok[b]=true; n_ok[k] += 1)
    end

    dead_queue, bad_queue = findall(dead), findall(flow_bad)
    die!(k) = computed[k] && !dead[k] && flow_bad[k] && n_ok[k] == 0 && (dead[k]=true; push!(dead_queue, k))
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
            for k in view(flow_pred, flow_off[v]:(flow_off[v+1]-1))
                flow_bad[k] || (flow_bad[k]=true; push!(bad_queue, k); die!(k))
            end
            foreach(unsafe!, view(act_pred, act_off[v]:(act_off[v+1]-1)))
        else
            v = pop!(bad_queue)
            act_needs_safe_flow && foreach(unsafe!, view(act_pred, act_off[v]:(act_off[v+1]-1)))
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

# Choice bits: bit 0 waits a period, bit ai takes action ai, and 0 is dead.
function choice_type(n_acts::Int)
    n_acts < 64 || throw(ArgumentError("at most 63 actions fit in the allowed matrix"))
    return n_acts < 8 ? UInt8 : n_acts < 16 ? UInt16 : n_acts < 32 ? UInt32 : UInt64
end
