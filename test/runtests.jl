# Regression tests for the shields, modal_simple and modal_simple_adaptive. Run from the repository root with
#     julia --project=. test/runtests.jl
# The reference values pin what each shield computes, so a change in them means a shield now computes something
# different. If that is intended, update the values and say why in the commit.
using Test, SHA, LazySets, LinearAlgebra, Random
include(joinpath(@__DIR__, "..", "src", "ReACTShields.jl"))
using .ReACTShields

# First 12 hex digits of the SHA-1 of the allowed bits, so a single changed cell is caught.
digest(a) = bytes2hex(sha1(reinterpret(UInt8, vec(a))))[1:12]

@testset "ReACTShields" begin
    @testset "bouncing ball, granularity 0.02" begin
        sys, p = loadBouncingBallShieldedWithInput()
        msys = ModalHybridSystem(sys)
        g, δ⁻, δ⁺ = 0.02, 0.001, 0.032
        outside = [.!ReACTShields.guard_masks(Grid(sys.statespace, g), act.guard)[1] for act in sys.Act]
        # Outward tolerances (2026-11-30) cost about 2900 cells; before, the dead counts were those of the removed Euclidean shields (732669, 231284).
        for (exits, dead, sha) in ((true, 735581, "b3e1e019f013"), (false, 234191, "9ecbe415f98a"))
            @testset "leaving the state space bad: $exits" begin
                allowed = ReACTed_reachable_cell_modal_simple(msys, p, g, δ⁻, δ⁺; exit_bad_for_flow=exits, exit_bad_for_actions=exits, verbose=false)[2]
                @test size(allowed) == (1500, 750, 1)
                @test count(==(0), allowed) == dead
                @test digest(allowed) == sha
                for ai in eachindex(sys.Act) # outside its guard an action does nothing: allowed exactly where waiting is
                    @test all(i -> isodd(allowed[i, 1]) == isodd(allowed[i, 1] >> ai), findall(outside[ai]))
                end
            end
        end
        @testset "adaptive, granularity 0.04 to 0.02, leaving allowed" begin
            run(rounds=typemax(Int)) = ReACTed_reachable_cell_modal_simple_adaptive(msys, p, 2g, 1, δ⁻, δ⁺; max_rounds=rounds, exit_bad_for_flow=false, exit_bad_for_actions=false, verbose=false)[2]
            allowed = run()
            @test count(==(0), allowed) == 523264
            @test digest(allowed) == "61a84db6e748"
            coarse = run(0)
            @test all(allowed .& coarse .== coarse) # refining only allows more
        end
    end

    @testset "oil pump: switching does nothing during the latency" begin
        sys, p = loadOilPumpModal(; period=0.2)
        allowed = ReACTed_reachable_cell_modal_simple(sys, p, 0.2, 0.1, 0.2; verbose=false)[2]
        for layer in (OILPUMP_OFF_LOCKED, OILPUMP_ON_LOCKED) # so switching is allowed exactly when waiting is
            @test all(b -> b == 0x00 || b == 0x07, allowed[:, :, :, layer])
        end
    end

    @testset "an axis narrower than a cell" begin
        # x' = y with y in [0, 0.9], one cell of g = 1. x >= 9 is unsafe, and an action resets x to 0. Over a period of 5 a
        # state moves up to 4.5, so waiting from x in [4, 5) can reach x = 9.49: unsafe.
        statespace = Hyperrectangle([5.0, 0.45], [5.0, 0.45])
        unsafe = [HPolyhedron([LazySets.HalfSpace([-1.0, 0.0], -9.0)])]
        reset = Action(1, HPolyhedron([LazySets.HalfSpace([-1.0, 0.0], 0.0)]), [0.0 0.0; 0.0 1.0], [0.0, 0.0])
        sys = ModalHybridSystem(statespace, unsafe, [ModalLocation(1, nothing, [0.0 1.0; 0.0 0.0], Zonotope([0.0, 0.0], zeros(2, 2)), Edge[], [ModalAction(reset, 1)])])
        allowed = ReACTed_reachable_cell_modal_simple(sys, 5.0, 1.0, 0.25, 0.5; act_needs_safe_flow=false, verbose=false)[2]
        @test vec(allowed[:, 1, 1]) == [0x03, 0x03, 0x03, 0x02, 0x02, 0x02, 0x02, 0x02, 0x00, 0x00]
    end

    @testset "leaving through a face a guard only partly borders" begin
        # x' = -1 on [0, 10]². The guard x <= 0, y >= 5 wraps x to 10, so below y = 5 the states leave through x = 0.
        # y >= 9.5 is unsafe, but nothing moves in y, so [8, 9) stays safe (the legacy modal shield's hull reached y = 9.5).
        guard = HPolyhedron([LazySets.HalfSpace([1.0, 0.0], 0.0), LazySets.HalfSpace([0.0, -1.0], -5.0)])
        sys = ModalHybridSystem(Hyperrectangle([5.0, 5.0], [5.0, 5.0]), [HPolyhedron([LazySets.HalfSpace([0.0, -1.0], -9.5)])],
            [ModalLocation(1, nothing, zeros(2, 2), Zonotope([-1.0, 0.0], zeros(2, 2)), [Edge(1, guard, [0.0 0.0; 0.0 1.0], [10.0, 0.0])], ModalAction[])])
        allowed = ReACTed_reachable_cell_modal_simple(sys, 0.5, 1.0, 0.25, 0.5; verbose=false)[2]
        @test vec(allowed[1, :, 1]) == [0x00, 0x00, 0x00, 0x00, 0x00, 0x01, 0x01, 0x01, 0x01, 0x00]
    end

    @testset "clock axes at cell borders" begin
        # One axis x on [0, 8] with cells of 1 (cell c is [c-1, c)) and a period of 1. Successors are (cell, layer); location 2 is layer 2.
        BE = ReACTShields.ReachabilityAnalysis.Exponentiation.BaseExp
        ge(b) = HPolyhedron([LazySets.HalfSpace([-1.0], -b)])
        rate(r) = Zonotope([r], zeros(1, 1))
        none = HPolyhedron{Float64,Vector{Float64}}[]
        space = Hyperrectangle([4.0], [4.0])
        two(r1, guard, M, j, r2) = ModalHybridSystem(space, none, [ModalLocation(1, nothing, zeros(1, 1), rate(r1), [Edge(2, guard, M, j)], ModalAction[]),
            ModalLocation(2, nothing, zeros(1, 1), rate(r2), Edge[], ModalAction[])])
        function succ(sys, c; act=0)
            ctx = ReACTShields.SimpleContext(sys, 1.0, 1.0, 0.25, 0.5, BE, 5, 5, 16, false, false, 0)
            w, a = ReACTShields.box_successors(ctx, CartesianIndices((c:c,)), ReACTShields.starting(ctx, CartesianIndex(c), 1))
            cells = CartesianIndices((ReACTShields.cellshape(ctx.grid)..., length(ctx.layers)))
            return Set(Tuple(cells[i]) for i in (act == 0 ? w : a[act]))
        end
        # x' = 1, x >= 3 resets x to 0. All of [3, 4) is inside the guard at the start, so it jumps at once and ends at x = 1.
        # From [2, 3) the states jump later and end below 1; (2, 2) too, as the first piece's end is kept closed (at_start = k == 0).
        reset = two(1.0, ge(3.0), zeros(1, 1), [0.0], 1.0)
        @test (2, 2) in succ(reset, 4)
        @test succ(reset, 3) == Set([(1, 2), (2, 2), (4, 1)])
        # x' = 0, x >= 3 jumps to location 2. The border state 3 is not in [2, 3), so that cell never jumps. [3, 4) lies on the
        # guard's border, and a set is entirely inside only by MODAL_TOL (outward), so its states are also kept in location 1.
        still = two(0.0, ge(3.0), ones(1, 1), [0.0], 0.0)
        @test succ(still, 3) == Set([(3, 1)])
        @test succ(still, 4) == Set([(4, 1), (4, 2)])
        # x' = 1, x >= 6 wraps x back by 6: a cell moves by exactly one cell, with no drift into its neighbours.
        wrap = ModalHybridSystem(space, none, [ModalLocation(1, nothing, zeros(1, 1), rate(1.0), [Edge(1, ge(6.0), ones(1, 1), [-6.0])], ModalAction[])])
        @test succ(wrap, 5) == Set([(6, 1)])
        @test succ(wrap, 6) == Set([(1, 1), (7, 1)])
        # x' = 1, an action flips x to 4 - x. [1, 2) becomes (2, 3] and ends in (3, 4]: the state from x = 1 ends at 4, in [4, 5).
        flip = ModalHybridSystem(space, none, [ModalLocation(1, nothing, zeros(1, 1), rate(1.0), Edge[], [ModalAction(Action(1, nothing, -ones(1, 1), [4.0]), 1)])])
        @test succ(flip, 2; act=1) == Set([(4, 1), (5, 1)])
    end

    @testset "an action outside its guard does nothing" begin
        # x' = 1, y' = 0 on [0, 10] × [0, 1]. x >= 9 is unsafe. Action 1 resets x to 0 and has the guard x >= 5.
        statespace = Hyperrectangle([5.0, 0.5], [5.0, 0.5])
        unsafe = [HPolyhedron([LazySets.HalfSpace([-1.0, 0.0], -9.0)])]
        U = Zonotope([1.0, 0.0], zeros(2, 2))
        reset = Action(1, HPolyhedron([LazySets.HalfSpace([-1.0, 0.0], -5.0)]), [0.0 0.0; 0.0 1.0], [0.0, 0.0])
        sys = ModalHybridSystem(statespace, unsafe, [ModalLocation(1, nothing, zeros(2, 2), U, Edge[], [ModalAction(reset, 1)])])
        grid, allowed, _, _ = ReACTed_reachable_cell_modal_simple(sys, 1.0, 0.3, 0.01, 0.04; verbose=false)
        row = allowed[:, 1, 1]
        lower(i) = grid.lower[1] + (i - 1) * grid.granularity
        @test all(i -> row[i] == 0x03, findall(i -> lower(i) < 7.5, eachindex(row)))  # outside the guard acting is the same as waiting
        @test all(i -> row[i] == 0x02, findall(i -> 7.5 <= lower(i) < 8.7, eachindex(row)))  # waiting reaches x >= 9, the reset does not
        @test all(i -> row[i] == 0x00, findall(i -> lower(i) >= 8.7, eachindex(row)))
    end

    @testset "modal simple: the ball" begin
        sys = ModalHybridSystem(loadBouncingBallShieldedWithInput()[1])
        allowed = ReACTed_reachable_cell_modal_simple(sys, 0.1, 0.03, 0.001, 0.032; exit_bad_for_flow=false, exit_bad_for_actions=false, verbose=false)[2]
        @test digest(allowed) == "995eb9e1bcc5"
    end

    @testset "modal simple: reference results, with and without fast cells" begin
        # Pinned on 2026-11-30 (outward tolerances). Fast cells only skip work, so fast_block = 0 gives the same.
        cases = (("cruise_t, range 50", (loadCruiseControlModal_t(; sensor_range=50.0)..., 1.0, 0.25, 1.0), (; act_needs_safe_flow=false), 18992, "f2802f909b8f"),
            ("oil pump 0.2", (loadOilPumpModal(; period=0.2)..., 0.2, 0.1, 0.2), (;), 57564, "656d47323567"),
            ("boost", (loadBoostConverterKaramanakos()..., 0.04, 0.5, 8.0), (;), 37713, "252f6ade489e"))
        for (name, args, kw, dead, sha) in cases
            @testset "$name" begin
                allowed = ReACTed_reachable_cell_modal_simple(args...; kw..., verbose=false)[2]
                @test count(==(0), allowed) == dead
                @test digest(allowed) == sha
                @test ReACTed_reachable_cell_modal_simple(args...; kw..., fast_block=0, verbose=false)[2] == allowed
            end
        end
    end

    @testset "modal simple adaptive: L = 0 is modal_simple, refining only allows more" begin
        sys, p = loadCruiseControlModal_t(; sensor_range=50.0)
        kw = (; act_needs_safe_flow=false, verbose=false)
        @test ReACTed_reachable_cell_modal_simple_adaptive(sys, p, 1.0, 0, 0.25, 1.0; kw...)[2] == ReACTed_reachable_cell_modal_simple(sys, p, 1.0, 0.25, 1.0; kw...)[2]
        # Reference results, one level from 2g (pinned on 2026-11-30): cruise reaches modal_simple's result exactly.
        @test digest(ReACTed_reachable_cell_modal_simple_adaptive(sys, p, 2.0, 1, 0.25, 1.0; kw...)[2]) == "f2802f909b8f"
        bsys, bp = loadBoostConverterKaramanakos()
        boost = ReACTed_reachable_cell_modal_simple_adaptive(bsys, bp, 0.08, 1, 0.5, 8.0; verbose=false)[2]
        @test (count(==(0), boost), digest(boost)) == (39446, "8dff501581bd")
        rng = MersenneTwister(13)
        for _ in 1:4 # random one-location systems as in the modal adaptive test
            A = round.(-0.4 .* I(2) .+ 0.6 .* (rand(rng, 2, 2) .- 0.5); digits=2)
            U = Zonotope(round.(rand(rng, 2) .- 0.5; digits=2), diagm(round.(0.2 .* rand(rng, 2); digits=2)))
            edge = Edge(1, HPolyhedron([LazySets.HalfSpace([0.0, 1.0], -4.0)]), [1.0 0.0; 0.0 0.0], [0.0, 4.0])
            act = Action(1, HPolyhedron([LazySets.HalfSpace([-1.0, 0.0], 0.0)]), [round(-rand(rng) - 0.2; digits=2) 0.0; 0.0 1.0], [0.0, 0.0])
            rsys = ModalHybridSystem(Hyperrectangle([0.0, 0.0], [5.0, 5.0]), [HPolyhedron([LazySets.HalfSpace([-1.0, 0.0], -4.0)])],
                [ModalLocation(1, nothing, Matrix{Float64}(A), U, [edge], [ModalAction(act, 1)])])
            run(rounds) = ReACTed_reachable_cell_modal_simple_adaptive(rsys, 0.5, 0.5, 2, 0.125, 0.5; max_rounds=rounds, verbose=false)[2]
            coarse, refined = run(0), run(typemax(Int))
            @test all(refined .& coarse .== coarse)
        end
    end

    @testset "supports, merges and discretizations" begin
        rng = MersenneTwister(5)
        BE = ReACTShields.ReachabilityAnalysis.Exponentiation.BaseExp
        # lower_ρ is -ρ(-d, Z) without negating d, bit for bit.
        @test all(1:200) do _
            n = rand(rng, 1:4)
            Z = Zonotope(randn(rng, n), randn(rng, n, rand(rng, 1:6)))
            d = randn(rng, n)
            ReACTShields.lower_ρ(d, Z) === -ρ(-d, Z)
        end
        # Exactly parallel generators merge into one, of their summed length, and zeros are dropped.
        @test ReACTShields.merge_parallel([[1.0, 2.0], [0.0, 0.0], [-2.0, -4.0], [0.0, 1.0]]) == [[3.0, 6.0], [0.0, 1.0]]
        # Merging with a box never loses part of the zonotope, even for generators only parallel up to the tolerance.
        @test all(1:200) do _
            n = rand(rng, 2:4)
            base = randn(rng, n)
            gens = [rand(rng) < 0.7 ? rand(rng, (-2.0, 0.5, 3.0)) .* base .+ 1e-14 .* randn(rng, n) : randn(rng, n) for _ in 1:rand(rng, 2:8)]
            box = zeros(n)
            merged = ReACTShields.merge_parallel(gens; box)
            Z = Zonotope(zeros(n), reduce(hcat, gens))
            M = Zonotope(zeros(n), hcat(reduce(hcat, merged), diagm(box)))
            all(_ -> (d = randn(rng, n); ρ(d, M) >= ρ(d, Z) - 1e-12 * norm(d)), 1:20)
        end
        # The one-off decomposed construction gives the sets of CellDiscretization, up to rounding.
        @test all(1:50) do _
            n = rand(rng, 2:3)
            A = round.(randn(rng, n, n) .* 0.5; digits=2)
            U = Zonotope(randn(rng, n), diagm(abs.(randn(rng, n)) .* 0.1))
            δ⁻, δ⁺ = 0.1, 0.1 * 2^rand(rng, 0:3)
            dyn = ReACTShields.Dynamics(A, U, 8, δ⁻, 0.8, BE, 5, 5)
            X = Zonotope(randn(rng, n), randn(rng, n, rand(rng, 1:4)))
            one = ReACTShields.decomposed_discretization(X, δ⁻, δ⁺, dyn.A, dyn.P2A_abs, dyn.step_Φ, U, dyn.step_input)
            cd = ReACTShields.discretize_cell!(ReACTShields.period_discretization(dyn, U, Matrix(genmat(X)), δ⁻, δ⁺), LazySets.center(X))
            keys(one) == keys(cd) && all(l -> all(_ -> (d = randn(rng, n); isapprox(ρ(d, one[l]), ρ(d, cd[l]); rtol=1e-12, atol=1e-12)), 1:10), keys(one))
        end
    end

end
