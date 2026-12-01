#using SparseArrays: sparsevec
#using ReachabilityAnalysis.ReachabilityBase.Arrays: SingleEntryVector
#using ReachabilityAnalysis: add_dimension
using LazySets

function loadDC_Converter()
    d_aux = 0.0
    R_L = 0.3 # internal resistor
    R = 0.0 # load resistor

    L = 0.0 # inductance

    C_0 = 0.0

    x_1_min = 0.0
    x_1_max = 0.0
    x_2_min = 0.0
    x_2_max = 0.0


    x_1 = 1 # this is i_L(t)
    x_2 = 2 # this is v_0(t)

    dims = 2
    A = zeros(dims, dims)
    A_1 = [-R_L/L -1/L; 1/C_0 -1/(C_0*R)]
    A_2 = [0.0 1/L; -1/C_0 0.0]
    B = [1/L, 0.0]
    v_s = Zonotope(B, zeros(3, 1))

    S = Hyperrectangle([(x_1_max + x_1_min)/2, (x_2_max + x_2_min)/2], [(x_1_max - x_1_min)/2, (x_2_max - x_2_min)/2])
    locations = ModalLocation[]

    unsafe = [HPolyhedron([LazySets.HalfSpace([1.0, 0.0], x_1_min)]), HPolyhedron([LazySets.HalfSpace([-1.0, 0.0], -x_1_max)]), HPolyhedron([LazySets.HalfSpace([0.0, 1.0], x_2_min)]), HPolyhedron([LazySets.HalfSpace([0.0, -1.0], -x_2_max)])]

    ModalHybridSystem(S, unsafe, locations), period
end

# The dc-dc boost converter of Karamanakos, Geyer and Manias, "Direct Voltage Control of DC–DC Boost Converters Using
# Enumeration-Based Model Predictive Control", IEEE Trans. Power Electron. 29(2), 2014, doi:10.1109/TPEL.2013.2256370,
# as a ModalHybridSystem (modal.jl). Returns the system and the decision period.
#
# The parameters and the safety box default to those of the DC-DC converter in Brorholt et al.'s "Shielded Learning for
# Hybrid Systems" code (Shared Code/DC-DC Converter.jl, taken from the UPPAAL model of the related "Proving and Improving
# Model Predictive Control of DC-DC Boost Converters"): a decision every 50 µs, i_L in [0, 4] A, v_o in [14.5, 15.5] V.
# There the load R varies in [30, 200] Ω; here it is a constant (default 73 Ω, their initial state), since a varying R
# makes the dynamics bilinear.
#
# Continuous state x = (i_L, v_o): inductor current and output voltage. Time is in units of time_unit seconds
# (microseconds by default, so the periods and step lengths stay well above the shields' absolute tolerances).
# The switch position u is chosen at the start of every period (the MPC's sampling interval T_s):
#   - continuous conduction, switch off (u = 0): dx/dt = A₁ x + B v_s, the diode conducts
#   - continuous conduction, switch on  (u = 1): dx/dt = (A₁ + A₂) x + B v_s
#   - discontinuous conduction (switch off, i_L = 0): dx/dt = A₃ x, the diode blocks and the current stays at 0
# with A₁ = [-R_L/L  -1/L; 1/C_o  -1/(C_o R)], A₂ = [0  1/L; -1/C_o  0], B = [1/L; 0], A₃ = [0  0; 0  -1/(C_o R)].
# Layers: switch off (BOOST_OFF) and on (BOOST_ON). Waiting keeps the switch where it is, the action turns it over.
# The off layer has the conduction modes as two locations: when the current reaches 0 with v_o >= v_s, an edge enters
# discontinuous conduction (the current is set to exactly 0), and once v_o drops to v_s the diode conducts again. The
# discontinuous location is only entered by that edge (starts = false), so every period starts in continuous conduction;
# with v_o >= v_s at i_L = 0 it is at the guard at once. The face i_L >= 0 of the state space is bordered by that guard.
#
# Safety: the current stays below i_max and the output voltage inside [v_min, v_max]. v_s_spread makes the input voltage
# an interval v_s ± v_s_spread.
const BOOST_OFF, BOOST_ON = 1, 2

function loadBoostConverterKaramanakos(; v_s=10.0, L=450e-6, R_L=0.3, C_o=220e-6, R=73.0, T_s=50e-6, time_unit=1e-6,
    i_max=4.0, v_min=14.5, v_max=15.5, v_s_spread=0.0)
    i_L, v_o = 1, 2
    n = 2
    e(i) = [j == i ? 1.0 : 0.0 for j in 1:n]
    keep_all = Matrix{Float64}(I, n, n)
    reset_current = diagm([0.0, 1.0])

    # The paper's matrices, in time units of time_unit
    A₁ = time_unit .* [-R_L/L -1/L; 1/C_o -1/(C_o*R)]
    A₂ = time_unit .* [0.0 1/L; -1/C_o 0.0]
    A₃ = time_unit .* [0.0 0.0; 0.0 -1/(C_o*R)]
    B = time_unit .* [1/L, 0.0]
    period = T_s / time_unit

    supply = Zonotope(B .* v_s, reshape(B .* v_s_spread, n, 1))
    no_input = Zonotope(zeros(n), zeros(n, 1))

    off_ccm, on, off_dcm = 1, 2, 3
    # The current reaches 0 while the diode would be reverse biased
    to_dcm = Edge(off_dcm, HPolyhedron([LazySets.HalfSpace(e(i_L), 0.0), LazySets.HalfSpace(-e(v_o), -v_s)]), reset_current, zeros(n))
    # The diode is forward biased again (with an interval v_s, as soon as it can be)
    to_ccm = Edge(off_ccm, HPolyhedron([LazySets.HalfSpace(e(v_o), v_s + v_s_spread)]), keep_all, zeros(n))
    turn_on = ModalAction(Action(1, nothing, keep_all, zeros(n)), on)
    turn_off = ModalAction(Action(2, nothing, keep_all, zeros(n)), off_ccm)

    locations = [
        ModalLocation(BOOST_OFF, nothing, A₁, supply, [to_dcm], [turn_on]),
        ModalLocation(BOOST_ON, nothing, A₁ + A₂, supply, Edge[], [turn_off]),
        ModalLocation(BOOST_OFF, nothing, A₃, no_input, [to_ccm], ModalAction[]; starts=false),
    ]

    unsafe = [HPolyhedron([LazySets.HalfSpace(-e(i_L), -i_max)]),
        HPolyhedron([LazySets.HalfSpace(e(v_o), v_min)]), HPolyhedron([LazySets.HalfSpace(-e(v_o), -v_max)])]

    # A margin around the safe box of more than a period's change, so the reach sets of safe cells stay on the grid
    v_high = v_s + v_s_spread
    di = (v_high + R_L * i_max) / L * T_s
    dv = (i_max + v_max / R) / C_o * T_s
    margin = 2 .* [di, dv]
    low_corner = [0.0, v_min - margin[2]]
    high_corner = [i_max + margin[1], v_max + margin[2]]
    S = Hyperrectangle((low_corner .+ high_corner) ./ 2, (high_corner .- low_corner) ./ 2)
    return ModalHybridSystem(S, unsafe, locations), period
end

# The same converter with a load that changes between periods and is tracked as a third state.
#
# The load R stays in [R_min, R_max]. It is constant within a control period and changes by at most R_spread at the
# start of each period. The other parameters are those of loadBoostConverterKaramanakos.
#
# Continuous state x = (i_L, v_o, z), where z is the load's conductance 1/R, shifted and scaled so that the grid has
# n_load_cells cells on it: pass the shield's granularity, so that z's cells line up with the load bands below.
#
# Load bands: the load current v_o / R is bilinear in the state, so every conduction mode has one location per z cell
# (a band of conductances, half-width h). A period starts in the band of its cell, and since R is constant within the
# period, it stays there: the band's location uses the conductance G_b at the cell's middle, and the rest of the load
# current, v_o (1/R - G_b), is an input on v_o of at most v_max h. That bound needs v_o in [0, v_max], which holds until
# a state is unsafe, and the shield stops there anyway. z does not enter the flow of the other axes.
#
# The change at the start of the next period is an input on z: over the period, z moves by at most the scaled ΔG_j, the
# largest change of 1/R that a change of R_spread can make from the cell's conductances. That is at the cell's smallest R,
# R_lo, going down to max(R_lo - R_spread, R_min), or up to R_lo + R_spread if that is larger (at R_lo = R_min), so it
# is much smaller for large loads. The period's end set then holds every conductance the
# next period can start with.
#
# The real conductance never leaves [1/R_max, 1/R_min], so the z faces of the state space are not real exits:
# synthesize with exit_bad_for_flow = exit_bad_for_actions = false. Leaving through another face passes an unsafe set or
# the guard at i_L = 0 first.
#
# Returns the system, the decision period and the map from z to R.
function loadBoostConverterKaramanakosVaryingLoad(; v_s=10.0, L=450e-6, R_L=0.3, C_o=220e-6, R_min=30.0, R_max=200.0,
    R_spread=2.0, n_load_cells=25, granularity=0.02, T_s=50e-6, time_unit=1e-6, i_max=4.0, v_min=14.5, v_max=15.5)
    0 < R_min < R_max || throw(ArgumentError("need 0 < R_min < R_max"))
    R_spread >= 0 || throw(ArgumentError("R_spread must be at least 0"))
    n_load_cells >= 1 || throw(ArgumentError("need at least one load cell"))
    i_L, v_o, z = 1, 2, 3
    n = 3
    e(i) = [j == i ? 1.0 : 0.0 for j in 1:n]
    keep_all = Matrix{Float64}(I, n, n)
    reset_current = diagm([0.0, 1.0, 1.0])
    period = T_s / time_unit

    # z = k (G - G_min) on [0, width): n_load_cells cells of the granularity (a hair narrower, so the grid does not
    # round up to one more cell), covering [G_min, G_max]
    G_min, G_max = 1 / R_max, 1 / R_min
    width = n_load_cells * granularity * (1 - 1e-9)
    k = width / (G_max - G_min)
    h = granularity / (2k) # half a cell, in conductance
    G_b = [G_min + (j - 0.5) * granularity / k for j in 1:n_load_cells]
    function largest_change(j)
        R_lo = 1 / min(G_b[j] + h, G_max)
        return min(max(1 / max(R_lo - R_spread, R_min) - 1 / R_lo, 1 / R_lo - 1 / (R_lo + R_spread)), G_max - G_min)
    end
    ΔG = [largest_change(j) for j in 1:n_load_cells]

    # The matrices with G_b for 1/R, in time units of time_unit
    B = time_unit .* [1/L, 0.0, 0.0]
    load(j) = time_unit .* [0.0 0.0 0.0; 0.0 -G_b[j]/C_o 0.0; 0.0 0.0 0.0]
    A₁(j) = time_unit .* [-R_L/L -1/L 0.0; 1/C_o 0.0 0.0; 0.0 0.0 0.0] .+ load(j)
    A₂ = time_unit .* [0.0 1/L 0.0; -1/C_o 0.0 0.0; 0.0 0.0 0.0]
    A₃(j) = load(j)

    # Inputs: the load current's error on v_o and the change of z
    variation(j) = [0.0 0.0; time_unit * v_max * h / C_o 0.0; 0.0 k * ΔG[j] / period]
    supply(j) = Zonotope(B .* v_s, variation(j))
    no_supply(j) = Zonotope(zeros(n), variation(j))

    # Locations: per load cell, continuous conduction with the switch off and on, and discontinuous conduction
    off_ccm(j) = 3j - 2
    on(j) = 3j - 1
    off_dcm(j) = 3j
    to_dcm(j) = Edge(off_dcm(j), HPolyhedron([LazySets.HalfSpace(e(i_L), 0.0), LazySets.HalfSpace(-e(v_o), -v_s)]), reset_current, zeros(n))
    to_ccm(j) = Edge(off_ccm(j), HPolyhedron([LazySets.HalfSpace(e(v_o), v_s)]), keep_all, zeros(n))
    function region(j) # the z cell; the outer cells also take whatever lies beyond the grid
        hs = LazySets.HalfSpace{Float64,Vector{Float64}}[]
        j < n_load_cells && push!(hs, LazySets.HalfSpace(e(z), j * granularity))
        j > 1 && push!(hs, LazySets.HalfSpace(-e(z), -(j - 1) * granularity))
        return isempty(hs) ? nothing : HPolyhedron(hs)
    end
    turn_on(j) = ModalAction(Action(1, nothing, keep_all, zeros(n)), on(j))
    turn_off(j) = ModalAction(Action(2, nothing, keep_all, zeros(n)), off_ccm(j))

    locations = ModalLocation[]
    for j in 1:n_load_cells
        push!(locations,
            ModalLocation(BOOST_OFF, region(j), A₁(j), supply(j), [to_dcm(j)], [turn_on(j)]),
            ModalLocation(BOOST_ON, region(j), A₁(j) + A₂, supply(j), Edge[], [turn_off(j)]),
            ModalLocation(BOOST_OFF, region(j), A₃(j), no_supply(j), [to_ccm(j)], ModalAction[]; starts=false))
    end

    unsafe = [HPolyhedron([LazySets.HalfSpace(-e(i_L), -i_max)]),
        HPolyhedron([LazySets.HalfSpace(e(v_o), v_min)]), HPolyhedron([LazySets.HalfSpace(-e(v_o), -v_max)])]

    # A margin around the safe box of more than a period's change, so the reach sets of safe cells stay on the grid
    di = (v_s + R_L * i_max) / L * T_s
    dv = (i_max + v_max * G_max) / C_o * T_s
    margin = 2 .* [di, dv]
    low_corner = [0.0, v_min - margin[2], 0.0]
    high_corner = [i_max + margin[1], v_max + margin[2], width]
    S = Hyperrectangle((low_corner .+ high_corner) ./ 2, (high_corner .- low_corner) ./ 2)
    resistance(zv) = 1 / (G_min + zv / k)
    return ModalHybridSystem(S, unsafe, locations), period, resistance
end
