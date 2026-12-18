# Handover

Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

Header <damp/controllers/state_feedback_types.hpp>, Kind design::kind::Handover, Category Reference and handover

## Description

While another source drives the plant (an operator, another law), call `track(u, …)` in place of `step(…)`, with `u` the input applied. An LQI or LQGI then preloads its integrators so that its first command is `u`. An LQG with a disturbance model has learned the load into `d̂` once the plant is at a steady state, and needs no preload there. An LQR or a plain LQG has nothing to preload, and an LQG with a disturbance model has a transient away from a steady state.

With this option, the first `step()` after a `track()` stores the mismatch `e = u − u_law` and adds it to the command, and `e` then decays by `exp(−Ts / fade_time)` each tick. The sum is clamped into the actuator limits, and the integrators take `e` as a feedforward, not as saturation. An LQI or LQGI takes the option too, for what its preload leaves: the least-squares remainder with fewer integrators than inputs, or a `ξ` held at its limit.

Without it, the first `step()` returns the law's own command, at no cost: no storage and no work per tick. With it, the law holds `NU` values, the decay factor and a flag. The gain is the same either way. `design::mpc` does not take it, since an offset added outside the QP would break its constraints. An MPC hands over from its held input, the base of its first move.

A `fade_time` that is not finite and positive is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::Handover{.fade_time = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.fade_time` | `double` | Decay time constant [s] for the handover mismatch e (decays by exp(−Ts/`fade_time`) per tick); finite and > 0 (default 0 is refused). |

## Designs

- `design::state_feedback`
