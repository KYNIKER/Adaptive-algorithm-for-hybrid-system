# Experiment: which leaves modal_simple_adaptive splits

Run on 2026-11-30. The setup:
- **Adaptive:** `L = 1`, starting from the granularity `g` each model is tested at, so the finest grid is `g/2`.
- **Reference:** `modal_simple` on that finest grid `g/2`.
- **Models:** the ball (g = 0.03), cruise_t at range 50 (g = 1), oil pump 0.2 (g = 0.2) and boost (g = 0.04), with the settings of
  `scripts/bench_shields.jl`.
- **Harness:** compares dead cells, allowed choices (count of set bits) and time, and checks that the fine result is a subset of the adaptive one.

## Methods tried

| Method | Splits | Outcome |
|---|---|---|
| `boundary` (the old rule) | leaves that lost a choice and border a leaf with other choices | 37 rounds on the ball (15–20 s) |
| `lost` | every leaf that lost a choice, in one round | good on the ball and oil pump; on cruise it splits 3× more than needed |
| `full` | every leaf | slower than the fine grid on every model |
| `boundary_unsafe` | `boundary` plus leaves touching an unsafe set | like `boundary` |
| `targets` | `boundary` plus the bad leaves that live leaves reach through a lost choice | like `boundary` |
| `culprits` | the same as `targets`, from every imperfect leaf | close to `lost` |
| `mixed` | `culprits` plus a leaf whose lost choice reaches both good and bad leaves | close to `lost` |
| `dilate r` | `boundary` grown by `r` rings of imperfect leaves | the best `r` depends on the model: 1 for cruise, 16 for the ball |
| `preds` | `boundary` plus imperfect leaves whose lost choice reaches a leaf that improved | 94 rounds on the ball (39 s) |
| **`grow` (kept)** | `boundary` grown by `2^round` rings | faster than the fine grid on all four models |

## Flawed assumptions found and fixed

1. **"A refinement round is cheap."** Each round remaps every leaf and reruns the whole shield. `boundary` moves the frontier one
   ring per round (37 rounds on the ball, 9 s of shield). Growing rings follow the frontier in a few rounds.
2. **Boxed captured variables.** `bits`, `lflow`, `lacts` and `to_check` were reassigned while captured by closures, so every use
   was dynamically dispatched. Updating them in place, scanning only the leaves whose choices changed, and a function barrier
   for the per-cell output took oil pump's `lost` from 8.0 s to 5.4 s.
3. **The ring search kept duplicates,** so the rings grew exponentially (`dilate8` took 292 s on oil pump). Deduplicating
   each ring fixed it.
4. **"Predecessors of improved leaves need splitting."** They mostly improve without a split, through the shield's
   fixpoint, so `preds` only made more rounds.
5. **"A boundary-based stop isn't confluent."** This one was wrong. Differences of up to 10 dead cells between methods came from
   the discretization cache. A shape's first use runs the one-off construction, and later uses run `CellDiscretization`.
   The two agree only up to rounding (about 1e-15), so the order in which leaves are computed flips a few decisions near a
   tolerance threshold. With the discretization made order-independent, `grow`, `boundary`, `dilate1` and `lost` all equal
   `full` exactly on oil pump.

## Result (`grow`)

| Model | `modal_simple` at g/2 | Adaptive | Dead cells | Rounds |
|---|---|---|---|---|
| ball | 6.84 s | 5.94 s (1.15×) | equal | 6 |
| cruise_t, range 50 | 9.71 s | 3.76 s (2.6×) | equal | 1 |
| oil pump 0.2 | 8.27 s | 5.66 s (1.5×) | equal (one more choice allowed) | 3 |
| boost | 0.51 s | 0.43 s (1.2×) | equal | 2 |

In every case the fine grid's choices are a subset of the adaptive ones.
