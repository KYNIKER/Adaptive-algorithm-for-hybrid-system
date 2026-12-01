# Experiment: exact cell borders in modal_simple (approach 3)

Tried on 2026-11-30 on top of commit `3424320`, then reverted. The full change is in
[exact-bounds-experiment.patch](exact-bounds-experiment.patch). It touches `src/shields/modal_shared.jl`,
`src/shields/modal_simple.jl` and `test/runtests.jl`. Reapply it with `git apply notes/exact-bounds-experiment.patch`.

## Goal

Decide cell borders soundly under an **exact** cell lookup by the controller (cell `k` is `[L + (k−1)g, L + kg)`), without
the tolerance conventions `open_margin` and `+MODAL_TOL` in `cell_bounds`. Those conventions drop states within about
1e-9 of a border, which is not sound when the lookup is exact.

## What was implemented

- **`ExactBounds`.** An exact rational `lo` and `hi` per axis, plus a flag for an upper end that is not attained. This is
  UPPAAL's pair of a bound and its strictness.
- **`ExactMap` per transition.** The end value is computed exactly where it is a polynomial in the model's constants:
  - `A` nilpotent: `Φ(p) = Σ Aᵏpᵏ/k!` and `∫Φ` are finite (oil pump, cruise and the ball);
  - otherwise, the axes the location only translates (a zero row in `A` and constant input).

  The other axes (boost) keep float bounds, widened outward, rounded outward to 2⁻²⁰ of a cell, and closed.
- **Exact `jumped_bounds` and `cell_bounds`.** An open upper end that lies exactly on a border drops the cell above it.
- **Model constants are read as written.** `q(x) = rationalize(x)` is the simplest rational within an ulp of the float,
  so `0.2` is `1/5`. Read literally, the floats make oil pump's guards at `t = 2.0` and its cycle reset by `−20` miss the
  grid borders `k · 0.2f` by about 1e-16, which was 59621 dead cells instead of 57535. That is correct for the binary
  model, but not what the model means.
- **Arithmetic: checked `Rational{Int64}`.** An overflow throws, it never rounds. A transition axis whose exact map
  overflows falls back to float bounds. Powers of `p` are built by plain products, because `^` squares even for `p^1` and
  overflowed needlessly.
- **Three border tests:** three steps of 0.1 move exactly three cells of 0.1; a shift of `0.25 + 2⁻⁴⁰` reaches one cell
  further; moving down by exactly one cell does not reach the cell below.

## Results

`allowed` was identical to the float version on all six models, digests included, and all 81 tests passed.

| Model | Float bounds (`3424320`) | Exact, `BigInt` | Exact, `Int64` |
|---|---|---|---|
| ball | 1.83 s | 6.3 s | 2.34 s |
| cruise, range 50 | 1.43 s | 5.4 s | 1.48 s |
| cruise, range 200 | 3.17 s | 18.5 s | 3.56 s |
| oil pump 0.2 | 1.03 s | 4.7 s | 1.14 s |
| oil pump 1.6 | 10.5 s | 41 s | 11.5 s |
| boost | 0.18 s | 0.22 s | 0.15 s |

Drift check on cruise, range 50 (42000 cells):
- exact bounds: 18992 dead;
- bounds dropped at jumps only: all 42000 dead;
- no bounds at all, plain closed cells: all 42000 dead.

Without exact speed bounds, the speeds widen by a cell on each side every period. The front car then appears able to
outbrake the ego, and every cell dies.

## Open points it left

- An overflow while computing a single cell stopped the run. That is sound but not graceful; a per-cell fallback to
  unbounded axes would fix it.
- Two inward tolerances remained on `modal_simple`'s path: `leaves` (`ρ(a, set) > b + MODAL_TOL`) and
  `box_overlaps_region`.
- The float decisions about guards and unsafe sets were not addressed. Those need approach 1, 2 or 4.
- `at_start` in `modal_simple` stayed the conservative `k == 0`.
- The convention "constants as written, exact lookup" has to hold in the controller and the simulator too.
