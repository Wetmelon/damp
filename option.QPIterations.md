# QPIterations

Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time.

Header <damp/design/qp_types.hpp>, Kind design::kind::QPIterations, Category MPC terminal set and solver

## Description

`QPIterations{40}` limits each tick's QP solve to 40 iterations (changes of the active set, with the default solver), which bounds the tick's worst-case time. Left out, the budget is the design's own default.

A solve that runs out of iterations reports `QPStatus::MaxIterations` through `last_qp_status()`. An MPC then applies that solve's first move, clamped into the input limits, when its output and state limits are all soft. With a hard one, or an `InvariantSet`, it applies the move only when the plan is feasible, and otherwise holds its input. An MHE takes the estimate the solve reached, clamped into its hard limits.

A budget of 0 is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::QPIterations{.budget = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.budget` | `size_t` | Maximum QP solver iterations per tick (≥ 1; default 0 is refused). |

## Designs

- `design::mhe`

Left out, the budget is ten times the sum of the QP's variables and the ends of its rows.

- `design::mpc`

The QP's iteration budget each tick. Left out, it is ten times the sum of the moves, both ends of every limit over the horizon, the terminal rows, and two for the slack where there are output or state limits.
