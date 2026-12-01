# When a flowing set first touches a polyhedron (ReACT time stepping), and whether a set is inside one.

# -ρ(-d, Z) without negating d; bit-identical, as IEEE negation of products and sums is exact.
ρ_min(d::AbstractVector, Z::Zonotope) = dot(LazySets.center(Z), d) - LazySets.abs_sum(d, genmat(Z))
ρ_min(d::AbstractVector, X) = -ρ(-d, X)

# Outward: within MODAL_TOL of a halfspace counts as touching it, and as inside only by MODAL_TOL.
must_be_inside(set, dirs, bounds) = all(i -> ρ(dirs[i], set) <= bounds[i] - MODAL_TOL, eachindex(dirs, bounds))
may_be_inside(set, dirs, bounds) = all(i -> ρ_min(dirs[i], set) <= bounds[i] + MODAL_TOL, eachindex(dirs, bounds))
misses_polyhedron(set::Zonotope, input_min, dirs, bounds) = any(i -> ρ_min(dirs[i], set) + input_min[i] > bounds[i] + MODAL_TOL, eachindex(bounds))

# The time of the first δ⁻ step whose set may touch the polyhedron (dirs, bounds), and whether one does; dirs is overwritten.
function react_touch_time(δ⁻::Float64, δ⁺::Float64, end_time::Float64, dirs, bounds, step_Φt, disc, step_input)
    time, step, i = 0.0, δ⁺, 1
    recent_attempts = zeros(4)
    input_min = zeros(length(dirs)) # per halfspace, the least the input has moved it so far
    tmp = similar(first(dirs))
    while time < end_time
        attempts = 1
        while !misses_polyhedron(disc[step], input_min, dirs, bounds)
            step /= 2
            step >= δ⁻ || return (time, true)
            attempts += 1
        end
        time + step < end_time || return (end_time, false)
        P, Φt = step_input[step], step_Φt[step]
        for (j, d) in enumerate(dirs)
            input_min[j] += ρ_min(d, P)
            copyto!(d, mul!(tmp, Φt, d))
        end
        recent_attempts[(i%4)+1] = attempts
        i += 1
        time += step
        step < δ⁺ && all(==(1), recent_attempts) && (step *= 2)
    end
    error("react_touch_time: the time stepping passed the end of the interval")
end

# The first step of δ⁻ at which the flow of disc may touch one of sets, or steps if none does.
function first_touch_step(dyn, disc, sets, steps::Int, δ⁻::Float64, δ⁺::Float64)
    k0 = steps
    for (dirs, bounds) in sets
        time, touched = react_touch_time(δ⁻, δ⁺, steps * δ⁻, map(copy, dirs), bounds, dyn.step_Φt, disc, dyn.step_input)
        touched && (k0 = min(k0, round(Int, time / δ⁻)))
    end
    return k0
end
