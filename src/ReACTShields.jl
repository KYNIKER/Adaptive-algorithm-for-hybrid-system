"""
    ReACTShields

Shield synthesis for hybrid systems on a grid, built on the ReACT reachability analysis.

`synthesize_shield` (shields/shield.jl) returns `grid, allowed, lost, info`; see choice_type in shields/choices.jl for the bits of allowed.
A system without discrete modes (an `EuclideanHybridSystem`, such as the bouncing ball) runs through it as
`ModalHybridSystem(system)`.

Use it from a script with

    include("src/ReACTShields.jl"); using .ReACTShields

or, to have edits picked up without restarting Julia, `using Revise; includet("src/ReACTShields.jl"); using .ReACTShields`.
"""
module ReACTShields

using LazySets, LinearAlgebra, ReachabilityAnalysis, Dates, Plots
using SparseArrays: sparsevec

# Shared with the reachability benchmarks in reachability/
include("core/discretize.jl")
include("core/utilities.jl")
include("core/partition.jl")

# Order matters: later files use the types and helpers of earlier ones.
include("shields/touch.jl")
include("shields/dynamics.jl")
include("shields/choices.jl")
include("shields/system.jl")
include("shields/period.jl")
include("shields/shield.jl")

include("../models/bouncingBall.jl")
include("../models/oilpump.jl")
include("../models/cruise.jl")
include("../models/DC_converter.jl")

export synthesize_shield
export Grid, Edge, Action, EuclideanHybridSystem, ModalHybridSystem, ModalLocation, ModalAction
export loadBouncingBallShielded, loadBouncingBallShieldedWithInput, loadBouncingBallNoEdges
export loadOilPumpModal, plot_oil_pump, OILPUMP_OFF_FREE, OILPUMP_OFF_LOCKED, OILPUMP_ON_FREE, OILPUMP_ON_LOCKED, OILPUMP_PIECES
export loadCruiseControl, loadCruiseControlModal, loadCruiseControlModal_t, plot_cruise, CRUISE_DECELERATE, CRUISE_NEUTRAL, CRUISE_ACCELERATE
export loadBoostConverterKaramanakos, loadBoostConverterKaramanakosVaryingLoad, BOOST_OFF, BOOST_ON

end
