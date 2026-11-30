# Times the modal shields and prints dead cells and digests, to check an optimization keeps the result. From the repo root:
#     julia --project=. scripts/bench_shields.jl [shield=simple|modal|both] [models=ball,cruise50,cruise200,oil0.2,oil1.6,boost]
using SHA, Printf
include(joinpath(@__DIR__, "..", "src", "ReACTShields.jl"))
using .ReACTShields

digest(a) = bytes2hex(sha1(reinterpret(UInt8, vec(a))))[1:12] # as in test/runtests.jl

const MODELS = Dict(
    "ball" => () -> ((ModalHybridSystem(loadBouncingBallShieldedWithInput()[1]), 0.1, 0.03, 0.001, 0.032), (; exit_bad_for_flow=false, exit_bad_for_actions=false)),
    "cruise50" => () -> ((loadCruiseControlModal_t(; sensor_range=50.0)..., 1.0, 0.25, 1.0), (; act_needs_safe_flow=false)),
    "cruise200" => () -> ((loadCruiseControlModal_t(; sensor_range=200.0)..., 1.0, 0.25, 1.0), (; act_needs_safe_flow=false)),
    "oil0.2" => () -> ((loadOilPumpModal(; period=0.2)..., 0.2, 0.1, 0.2), (;)),
    "oil1.6" => () -> ((loadOilPumpModal(; period=1.6)..., 0.2, 0.1, 1.6), (;)),
    "boost" => () -> ((loadBoostConverterKaramanakos()..., 0.04, 0.5, 8.0), (;)),
)
const SHIELDS = Dict("simple" => ReACTed_reachable_cell_modal_simple, "modal" => ReACTed_reachable_cell_modal)

opts = Dict(split(a, "="; limit=2) for a in ARGS)
shields = get(opts, "shield", "simple") == "both" ? ["simple", "modal"] : [get(opts, "shield", "simple")]
models = split(get(opts, "models", "ball,cruise50,cruise200,oil0.2,oil1.6,boost"), ",")

for name in models, s in shields
    args, kw = MODELS[name]()
    shield = SHIELDS[s]
    shield(args...; kw..., verbose=false) # compile
    st = @timed shield(args...; kw..., verbose=false)
    allowed = st.value[2]
    @printf("%-7s %-10s dead %7d  %s  %6.2f s  %6.2f GiB  gc %4.1f%%\n", s, name, count(==(0), allowed), digest(allowed), st.time, st.bytes / 2^30, 100st.gctime / st.time)
    flush(stdout)
end
