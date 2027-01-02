# QPIterations

Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time.

Header <damp/design/qp.hpp>, Kind design::kind::QPIterations, Category Model predictive control

## Description

`QPIterations{40}` limits each tick's QP solve to 40 iterations (changes of the active set, with the default solver), which bounds the tick's worst-case time. Left out, the budget is the design's own default.

A solve that runs out of iterations reports `QPStatus::MaxIterations` through `last_qp_status()`. An MPC then applies that solve's first move, clamped into the input limits, when its output and state limits are all soft. With a hard one, or an `InvariantSet`, it applies the move only when the plan is feasible, and otherwise holds its input. An MHE takes the estimate the solve reached, clamped into its hard limits.

With an `IntegerInputs`, an iteration is a step of the search, and a search that runs out of them applies the best integer plan it found. Where every input is an integer, a step is a node of the sphere decoder, a few products. Beside a continuous input it is a relaxation of the branch and bound, a whole QP: with `n` variables (the moves, and the slack of soft limits) and `m` rows, it changes the active set at most `10·(3n + 2m)` times, so the tick's worst case is `max_iterations` times that.

A budget of 0 is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::QPIterations{.max_iterations = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.max_iterations` | `size_t` | Maximum QP solver iterations per tick (≥ 1; default 0 is refused). |

## Designs

- `design::control_allocation`

12 for each actuator when left out. None of 450,000 random forces on machines of 4 to 14 actuators took that many. A tick that runs out still returns commands inside the limits, and not the nearest ones.

- `design::mhe`

Left out, the budget is ten times the sum of the QP's variables and the ends of its rows.

- `design::mpc`

The QP's iteration budget each tick. Left out, it is ten times the sum of the moves, both ends of every limit over the horizon, the terminal rows, and two for the slack where there are output, state, or coupled limits. With an `IntegerInputs` it counts what the search visits, and is 16 relaxations for each integer move, or with every input an integer 256 nodes.

- `design::nmpc`

4 for each of the plan's NP·NU inputs when left out. A tick that runs out applies the best plan that it has, inside the limits on the command.
