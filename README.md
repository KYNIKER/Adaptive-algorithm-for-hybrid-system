# Adaptive-algorithm-for-hybrid-system

ReACT, an adaptive reachability analysis for hybrid systems, and shield synthesis built on it.

## Layout

```
src/ReACTShields.jl      the shield module: include("src/ReACTShields.jl"); using .ReACTShields
src/core/                shared by both parts: hybrid system types, discretization, the grid and cell covers
src/shields/             the shields and their building blocks
models/                  shield models: bouncing ball, oil pump, cruise control, dc-dc boost converter
scripts/                 shield_sandbox.jl for experiments, setup.jl to install the packages
test/runtests.jl         regression tests for the shields
reachability/            the reachability benchmarks: ReACTed.jl, testsuite.jl, JuliaReach/, plotFuncs/ and their models
```

| Shield | File | For |
|---|---|---|
| `synthesize_shield` | shields/shield.jl | systems with several locations and discrete modes, on leaves of cells refined on the boundary of the safe region; `levels = 0` computes every cell once |
| `synthesize_shield_per_cell` | shields/legacy_shields.jl | the old shield, every cell computed once |
| `synthesize_shield_legacy` | shields/legacy_shields.jl | the old refining shield |

A system without discrete modes, such as the bouncing ball (an `EuclideanHybridSystem`), runs through them as
`ModalHybridSystem(system)`. Leaving the state space is bad unless `exit_bad_for_flow` or `exit_bad_for_actions` is false.
It is checked at the end of each period, so a state that leaves and comes
back within a period is not caught: whatever must never happen belongs in the unsafe sets.
The shield is sound up to floating-point rounding within MODAL_TOL = 1e-9, which can be changed as fit.
Cells are assumed to be half-open by flooring, giving states unique containment in cells.

Cells are half-open, `[l, l + g)` per axis, as a floor lookup sees them; regions of locations are read the same way. 
Floating point is governed by one tolerance, `MODAL_TOL = 1e-9` (src/core/partition.jl): decisions about sets use it outward (a point within it of a guard or unsafe set is in that set, a set is entirely inside only by it), 
and at cell borders and state-space faces it snaps a value onto the border, where the half-open cells decide. 
The shields are sound up to rounding within that tolerance.

Every shield returns `grid, allowed, lost, info`. `allowed` holds a bit per choice for each cell: bit 0 is waiting a
period, bit `i` the `i`-th action. A cell where nothing is allowed is dead. See `allowed_choices` in src/shields/choices.jl.
In every shield, trying an action outside its guard does nothing, so there it is allowed exactly when waiting is. In a
cell partly inside the guard, the states outside it wait, so the action's successors include the waiting ones.
Each prints its progress and a short summary; pass `verbose=false` to keep it quiet.

## Usage

Run everything from the repository root.

```
julia scripts/setup.jl                       # once, installs the packages
julia --project=. test/runtests.jl           # about a minute
julia --project=. reachability/testsuite.jl  # the reachability benchmarks, writes results/
```

The reachability side is not a module: `reachability/ReACTed.jl` and `reachability/ReACTedReachability.jl` define
helpers with the same names, and the benchmarks rely on including both in order.
