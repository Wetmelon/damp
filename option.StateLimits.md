# StateLimits

Constrains the listed states over an MPC's horizon or an MHE's window, as soft constraints by default.

Header <damp/design/state_limits.hpp>, Kind design::kind::StateLimits, Category Limits

## Description

`StateLimits{.states = {2}, .lower = {-0.26}, .upper = {0.26}}` bounds state 2 of the design's model. The indices are zero-based, and a delayed model's delay states come after the plant's states. `NXC` is deduced from `.states`, which lists at least one state (`StateLimits<0>` does not compile). An end left out is unbounded, and a state not listed adds no rows to the QP.

The limits are soft by default, as with MATLAB®'s equal concern for relaxation. One slack $\varepsilon \ge 0$, shared by every soft row of the QP, relaxes each row to $x_i \le \bar x_i + V_i\,\varepsilon$ at the cost $\rho_\varepsilon \varepsilon^2$. A violation $v$, in the state's own units, then costs $\rho_\varepsilon (v / V_i)^2$ whatever the distance between the limits. $V_i$ is the end's `Softness`, finite and ≥ 0: `softness.lower(i)` for the lower end and `softness.upper(i)` for the upper one. `0` makes that end hard, and a larger value relaxes it more readily than the others. $\rho_\varepsilon$ is the design's slack penalty: `MPCCost::slack_weight` in `design::mpc` (10⁵ by default), and 10⁵ in `design::mhe`. At the default slack weight, a softness of 0.001 to 10 times the signal's range `upper − lower` works, and the range itself is a good first value: the default `1` suits a range between 0.1 and 1000 (`Softness` gives the reasons).

A listed state with both ends left out still has its rows, so `set_limits()` can bound it at run time, in the order of `.states`. An index out of range or listed twice is refused with `DesignStatus::bad_index_lists`, and an end that is not finite, or a lower end above its upper one, with `DesignStatus::invalid_parameter`. A negative or non-finite softness is refused with `DesignStatus::bad_weights`.

## Fields

```cpp
design::StateLimits{.states = {…}, .lower = …, .upper = …, .softness = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.states` | `size_t[NXC]` | Zero-based indices of the model states it bounds, each once. |
| `.lower` | `ColVec<NXC, T>` | Lower bound per listed state [units of x], relaxed by softness.lower (default: unbounded). |
| `.upper` | `ColVec<NXC, T>` | Upper bound per listed state [units of x], relaxed by softness.upper (default: unbounded). |
| `.softness` | `Softness<NXC, T>` | Softness per end [units of x], finite and ≥ 0, sized near upper − lower (0 = hard; default 1). |

## Designs

- `design::mhe`

Without `Ts`: Bounds the listed plant states, never d, at every window state. The bounds are soft by default; `.softness = {.lower = {0.0}}` makes a lower end hard, and the estimate then never leaves it. The slack's weight is 10⁵, the default of `MPCCost::slack_weight`, against a window cost whose residuals are counted in standard deviations of their noise. A violation of V/100 in the state's units, with V the end's softness, costs about as much as one reading 3σ off. A soft limit therefore holds against noise, but gives way to a run of readings that disagree with it (a sensor offset, or a limit set wrong). `MHE::set_limits()` moves the bounds at run time (`MHELimits::state`, in the order of `states`). Left out, the QP has no rows on the states.

With `Ts`: Indexes the plant's states only. The delay states are commands already sent or readings already taken, with no physical limits, and an index past the plant's states is refused (`invalid_parameter`).

- `design::mpc`

Limits on the listed predicted states over the whole prediction horizon, soft by default: a lean, a speed, or a temperature the law must keep within bounds without tracking it. A soft limit gives by its softness times `ε`, in the state's own units. They share the slack of the output limits and its penalty, `MPCCost::slack_weight`, and `set_limits()` moves them at run time (`MPCLimits::state`). Beside an `InvariantSet`, whose rows do not cover the states, they do not compile.
