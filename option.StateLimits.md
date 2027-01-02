# StateLimits

Keeps the listed states inside limits: in the plan of an MPC, in the window of an MHE, and through the state's reference on an LQ law.

Header <damp/design/state_limits.hpp>, Kind design::kind::StateLimits, Category Limits

## Description

`StateLimits{.states = {2}, .lower = -0.26, .upper = 0.26}` bounds state 2 of the design's model. The indices are zero-based, and `NXC` is deduced from `.states`, which lists at least one state (`StateLimits<0>` does not compile). An end on one state may be a bare number, and an end left out is unbounded. About an operating point the ends are absolute, as every limit is.

|  | `design::state_feedback` | `design::mpc`, `design::mhe` |
| --- | --- | --- |
| What is held | the state's reference, which the gain's outer terms ask for | the state, over the horizon or the window |
| `.states` | one plant state | one or more, a delayed model's delay states after the plant's |
| `.outer` | the terms that ask, needed | refused |
| `.softness` | refused | how readily each end gives way, 1 by default |
| `set_limits` changes | the state, the outer terms, and the ends | the ends |

#### On an LQ law

```cpp
// A balancing robot, x = [p, v, θ, ω, ξ]: the position, the speed, and the integrator ask for a lean of at most 0.26 rad
design::state_feedback(plant, kTs, cost, design::IntegralAction{.Q = 80.0},
                       design::StateLimits{.states = {2}, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26});
```

The law $u = u^* - K z$, with $z = [x - x^*;\; \xi]$, is read as a cascade on the listed state $s$. The terms in `.outer` make the outer loop. On each input that acts on $s$ ($k_s = K_{is} \ne 0$) they ask for the reference

$$
r = x_s^* - \frac{1}{k_s} \sum_{j \in \mathrm{outer}} K_{ij}\, z_j,
$$

and the law clamps $r$ into the limits, as an outer loop's limit does in a cascade: the command moves by $k_s (\operatorname{clamp}(r) - r)$. The gain is as designed, and the terms not listed keep their full stiffness.

- The law never asks for more than the limits. The state itself can overshoot its reference and pass them, and a disturbance can carry it past. For a limit on the state itself, use this option on `design::mpc`, or put an `ActionGovernor` around the law.

- The whole reference counts. $x_s^*$ is the state's own reference: a `TrackedOutputs` or a disturbance model's target, and the `x_ref` given to the tick. At limits of ±0.26 and a commanded 0.1, the outer terms add at most 0.16 upward. An $x_s^*$ outside the limits is clamped into them too.

- `.outer` lists the plant's states `0 ... NX - 1`, then the integrators `NX ... NX + NI - 1`. The delay states of an `InputDelay` are never outer terms, nor is the state itself. It is not deduced from the model, and a design without it does not compile.

- The integrators hold against this clamp as against the `ActuatorLimits`, or unwind by the `AntiWindup::tracking_time`. At a steady state the outer terms ask for what holds the plant there, so limits too small for that hold the plant short of its reference.

- While it binds, the loop holds a saturation that the Riccati equation did not see. Nothing certifies that loop, and outer terms that stabilize an unstable mode may not bring it back. `docs/lq_state_limits.md` derives the loop.

- An input whose gain on $s$ is only rounding ($|K_{is}| \le 4\varepsilon$ times the largest in its row) is left as it is.

- At run time, `set_limits()` of a `::Dense`, or of a `::Tunable` whose design gave the option, may change the state and the outer terms too. `StateLimits{.states = {2}}`, with the outer terms and both ends left out, turns the limit off. `state_limits()` returns the one in force, its `.outer` with a place for every term of the gain and `size_t(-1)` in those left over. For a limit that is off, `.states` holds `size_t(-1)` too.

The design refuses with `DesignStatus::invalid_parameter` a state that is not the plant's, an outer term out of range, listed twice, or the state itself, an end that is not finite, a lower end above its upper one, and a `.softness` other than 1. More than one state does not compile.

#### On an MPC and an MHE

The limits are soft by default, as with MATLAB®'s equal concern for relaxation. One slack $\varepsilon \ge 0$, shared by every soft row of the QP, relaxes each row to $x_i \le \bar x_i + V_i\,\varepsilon$ at the cost $\rho_\varepsilon \varepsilon^2$. A violation $v$, in the state's own units, then costs $\rho_\varepsilon (v / V_i)^2$ whatever the distance between the limits. $V_i$ is the end's `Softness`, finite and ≥ 0: `softness.lower(i)` for the lower end and `softness.upper(i)` for the upper one. `0` makes that end hard, and a larger value relaxes it more readily than the others. $\rho_\varepsilon$ is the design's slack penalty: a `SlackWeight` in `design::mpc` (10⁵ by default), and 10⁵ in `design::mhe`. At the default slack weight, a softness of 0.001 to 10 times the signal's range `upper − lower` works, and the range itself is a good first value: the default `1` suits a range between 0.1 and 1000 (`Softness` gives the reasons).

A state not listed adds no rows to the QP, and a listed one with both ends left out still has its rows, so its limits can be given at run time. `set_limits()` moves the ends, and an option with other states or another softness than the design's is refused. An `.outer` does not compile, or where it has as many terms as there are states is refused with `DesignStatus::bad_index_lists`, as an index out of range or listed twice is. An end that is not finite, or a lower end above its upper one, is refused with `DesignStatus::invalid_parameter`. A negative or non-finite softness is refused with `DesignStatus::bad_weights`.

## Fields

```cpp
design::StateLimits{.states = {…}, .outer = …, .lower = …, .upper = …, .softness = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.states` | `size_t[NXC]` | Zero-based indices of the model states it bounds, each once (one on an LQ law). |
| `.outer` | `detail::OuterTerms<NO>` | Lists the gain's terms that ask for the state, on an LQ law alone: indices of the plant's states 0 … NX − 1, then of the integrators. |
| `.lower` | `ColVec<NXC, T>` | Lower bound per listed state [units of x], relaxed by softness.lower in a QP (default: unbounded). |
| `.upper` | `ColVec<NXC, T>` | Upper bound per listed state [units of x], relaxed by softness.upper in a QP (default: unbounded). |
| `.softness` | `Softness<NXC, T>` | Softness per end [units of x], finite and ≥ 0, sized near upper − lower (0 = hard; default 1): an MPC's and an MHE's. |

## Designs

- `design::mhe`

Without `Ts`: Bounds the listed plant states, never d, at every window state. The bounds are soft by default; `.softness = {.lower = {0.0}}` makes a lower end hard, and the estimate then never leaves it. The slack's weight is 10⁵, the default of an MPC's `SlackWeight`, against a window cost whose residuals are counted in standard deviations of their noise. A violation of V/100 in the state's units, with V the end's softness, costs about as much as one reading 3σ off. A soft limit therefore holds against noise, but gives way to a run of readings that disagree with it (a sensor offset, or a limit set wrong). `MHE::set_limits()` moves the bounds at run time. Left out, the QP has no rows on the states.

With `Ts`: Indexes the plant's states only. The delay states are commands already sent or readings already taken, with no physical limits, and an index past the plant's states is refused (`invalid_parameter`).

- `design::mpc`

Limits on the listed predicted states over the whole prediction horizon, soft by default: a lean, a speed, or a temperature the law must keep within bounds without tracking it. A soft limit gives by its softness times `ε`, in the state's own units. They share the slack of the output limits and its price, a `SlackWeight`, and `set_limits()` moves them at run time. Beside an `InvariantSet`, whose rows do not cover the states, they do not compile.

- `design::nmpc`

Hold all along the plan. They are soft by default: see `.softness`.

- `design::state_feedback`

Clamps the reference of one state, `x*` and what the gain's outer terms ask for on top of it. `.outer` lists those terms by index, the plant states and then the integrators, and is needed. The state can overshoot its reference and pass the limits. The gain is the same without it.

## References

- "Antiwindup and override control for exponentially unstable systems with actuator constraints" (Glattfelder & Schaufelberger, 2005), 16th IFAC World Congress, §4: a state feedback read as a cascade
- "Fixed-dynamics antiwindup design: application to pitch-limited position control of multirotor unmanned aerial vehicles" (Ghignoni, Invernizzi & Lovera, 2021), IEEE Trans. Control Systems Technology: a saturated setpoint from an outer loop
