# Handover

Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

Header <damp/design/handover.hpp>, Kind design::kind::Handover, Category Reference and handover

## Description

While another source drives the plant (an operator, another law), call `track(u, …)` in place of `step(…)`, with `u` the input applied. An LQI or LQGI then preloads its integrators so that its first command is `u`, and a PI or a PID its integral. An LQG with a disturbance model has learned the load into `d̂` once the plant is at a steady state, and needs no preload there. An LQR, a plain LQG, a P, and a PD have nothing to preload, and an LQG with a disturbance model has a transient away from a steady state. A PR shifts its first resonator, which holds no constant: a constant `u` comes back short by about $(\omega_0 T_s)^2 u$. A lead-lag preloads its last section, except where that section's pole is at `z = 0`, which holds no memory of its output.

With this option, the first `step()` after a `track()` stores the mismatch `e = u − u_law` and adds it to the command, and `e` then decays by `exp(−Ts / fade_time)` each tick (by `exp(−dt / fade_time)` on a PID's `step(r, y, dt)`). The sum is clamped into the actuator limits, and the integrators take `e` as a feedforward, not as saturation. An LQI, an LQGI, a PI, and a PID take the option too, for what their preload leaves: the least-squares remainder with fewer integrators than inputs, or an integral held at its limit. A Smith predictor gives it to its primary PID. A PR takes it for what its resonators cannot hold. A lead-lag design takes it only where its last section's pole is at `z = 0`, and refuses it elsewhere with `DesignStatus::invalid_parameter`, since the preload leaves nothing.

Without it, the first `step()` returns the law's own command, at no cost: no storage and no work per tick. With it, the law holds `NU` values, the decay factor and a flag. The gain is the same either way.

Of the laws with a `track()`, these do not take it:

- `design::mpc`, since an offset added outside the QP would break its constraints. An MPC hands over from its held input, the base of its first move;

- `design::stsmc`, whose integral holds all of `u`;

- `design::smc`, to which the offset is a disturbance. An `ActuatorRateLimits` ramps its command from `u`;

- `design::esc`, whose estimate of the optimum follows `u`;

- `design::repetitive`, which adds a correction to a law: give the `Handover` to that law.

A `fade_time` that is not finite and positive is refused with `DesignStatus::invalid_parameter`.

```cpp
// A heater handed from an operator's duty cycle to its PI without a bump
constexpr double kTs = 1.0; // [s]
constexpr auto kHeat = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
                                   design::ActuatorLimits{.lower = 0.0, .upper = 1.0},
                                   design::Handover{.fade_time = 20.0});
static constinit Law<kHeat, float> heater;
float heater_tick(bool manual, float duty, float r, float y) {
    if (manual) {
        heater.track(duty, r, y); // the operator drives the plant, the law follows
        return duty;
    }
    return heater.step(r, y); // starts at the operator's last duty, fades to the law's own in about 20 s
}
```

The guide's section on handing over covers every law (Guide: Bumpless transfer).

## Fields

```cpp
design::Handover{.fade_time = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.fade_time` | `double` | Decay time constant [s] for the handover mismatch e (decays by exp(−Ts/`fade_time`) per tick); finite and > 0 (default 0 is refused). |

## Designs

- `design::adrc`

Fades the difference between the input given to `track()` and the law's own command.

- `design::lag`

Only where the last section's pole is at `p = 2/Ts`, which Tustin maps to the origin of the z-plane, and which holds no memory of its output for `track()` to preload. After a `track(u, e)` the first output is then `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design refuses the option there.

- `design::lead`

Only where the last section's pole is at `p = 2/Ts`, which Tustin maps to the origin of the z-plane, and which holds no memory of its output for `track()` to preload. After a `track(u, e)` the first output is then `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design refuses the option there.

- `design::lead_lag`

Only where the last section's pole is at `p = 2/Ts`, which Tustin maps to the origin of the z-plane, and which holds no memory of its output for `track()` to preload. After a `track(u, e)` the first output is then `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design refuses the option there.

- `design::pid`

After a `track(u, r, y)`, the first command is `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. A P or a PD has nothing else to hand over from; a PI or a PID preloads its integral first, and the fade takes what an integral limit leaves.

- `design::pr`

After a `track(u, r, y)`, the first command is `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. A resonator holds no constant, so without it a constant `u` comes back short by about $(\omega_0 T_s)^2 u$. With a `u` at the resonance, the first command is the last sample tracked, and the fade takes the step to the next one.

- `design::smith_predictor`

The primary's, as on `design::pid`: the first command after a `track(u, r, y)` is `u`, clamped into the actuator limits, and what the primary's integral does not hold of it fades. A P or a PD holds none of it.

- `design::state_feedback`

Fades the difference between the input given to `track()` and the law's own command, after the integrators of an LQI or LQGI have taken what they can. An LQR, or an LQG without a disturbance model, has nothing to preload, and starts from the input applied this way alone (Guide: Bumpless transfer).
