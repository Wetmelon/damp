# DemandLimit

Caps what the outer terms of a state-feedback law may ask of one of its states, as an outer loop's limit does in a cascade.

Header <damp/toolbox/bounds.hpp>, Kind design::kind::DemandLimit, Category Limits

## Description

Read the law $u = u^* - K z$, with $z = [x - x^*;\; \xi]$, as a cascade on the state $s$: $u = -K_s (z_s - z_c) - (\text{the other terms})$. The outer terms are the plant states and integrators listed in `outer`. They ask for the setpoint $z_c = -(\sum_{j \in \text{outer}} K_j z_j) / K_s$, and the law clamps $z_c$ into `[lower, upper]` for each input that acts on $s$ ($K_s \ne 0$). For example, the position, speed, and integral terms of a balancing robot ask for a lean angle. This option bounds the lean they may ask for. It does not bound the lean itself, which no law without a prediction can do.

The integrators hold against this clamp as they do against the `ActuatorLimits`, or unwind with a `tracking_time`. At a steady state, the outer terms carry the input that holds the plant there. That input is 0 for a robot balanced upright, and the spring's force for a plant held against a spring. A limit too small for it holds the plant short of its reference.

On each tick the law first computes $u = u^* - K z$, and then corrects it. For each input $i$ that acts on $s$, it forms the outer terms' share $o_i = -\sum_{j \in \text{outer}} K_{ij} z_j$. Where $o_i / K_{is}$ falls outside the limits, that share is replaced by $K_{is}\operatorname{clamp}(o_i / K_{is})$. The gain $K$ itself never changes. Split $K$ by columns into the outer terms $K_{\mathrm{out}}$ and $K_{\mathrm{in}} = K - K_{\mathrm{out}}$, with $k_s$ the column on $s$. The law is then piecewise linear,

$$
u = u^* - K_{\mathrm{in}}\, z + k_s \circ \operatorname{sat}_{\mathrm{lim}}\!\left(\frac{-K_{\mathrm{out}}\, z}{k_s}\right),
$$

entry by entry over the inputs. Inside the limits this is $u^* - K z$. Outside them only the outer terms are bounded, and the gain on $s$ and the other terms keep their full stiffness. An input whose gain on $s$ is only rounding ($|K_{is}| \le 4\varepsilon$ times the largest in its row) is left as it is. When the limit is off, it costs one comparison. When it is on, it costs a second pass over `K` (`NU * (NX + NI)` multiply-adds) and `NU` divisions.

What it does not promise: the split is a reading of the gain, not part of its design. The gain is optimal while the clamp is not active. While it is active, the loop holds a saturation that the Riccati equation did not see (a Lur'e system), and nothing certifies that loop. The outer terms then act through a bounded demand. Where they must stabilize a mode that is unstable on its own, the bounded demand may not bring it back. A disturbance can still carry the state itself past the limits. For a bound on the state with a guarantee, use `StateLimits` on `design::mpc`, or an `ActionGovernor` around the law.

Published work covers each part of this method: pole-placed state feedback read as an equivalent cascade, to protect the actuator with an override; a saturated pitch setpoint from an outer position loop, with an anti-windup compensator from sector conditions; and nested saturations that keep a chain of integrators provably stable. The combination used here is not published: the setpoint is read out of one finished optimal gain and clamped per input, with the integrators held against it. `docs/demand_lim.md` derives the construction and the loop it makes, and a regional certificate that Damp does not compute.

Give it among a design's trailing options, with the outer terms listed by index in `outer`: the plant states `0 ... NX - 1`, then the integrators `NX ... NX + NI - 1`. The delay states of an `InputDelay` are never outer terms. For example, `DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}` lets the position, the speed, and the integrator (index 4) ask for a lean, state 2, of at most 0.26 either way. The count `M` comes from `outer`. The ends are scalars, and one left out is unbounded. The design refuses, with `DesignStatus::invalid_parameter`, a `state` that is not a plant state, an `outer` index that is out of range or listed twice, the state among its own outer terms, an end that is NaN or ±Inf, and a lower end above the upper one.

The ends are values of $x_s$, in the units the law reads `x` in. About an operating point they are absolute, as the law's other limits are: for a speed whose point is 0.3, `.lower = 0.1, .upper = 0.5` lets the outer terms ask for a speed from 0.1 to 0.5. The law holds the limits less the point's value. It forms them where the limit or the point is set (the design, `set_limits()`, `set_operating_point()`, `set_gains(res)`), never on the tick, and `limits()` returns the ends as you gave them. The limits are relative to a reference that holds $x_s$ at the point's value (0 without a point). A reference that moves the target of $x_s$ itself moves the limits by the same amount.

To cap part of the outer terms as well, the integrator's share of the lean for example, give `DemandLimits` in its place: nested caps on the same state.

A runtime that holds its matrices in members holds this limit with the others, in `StateFeedbackLimits::demand`. Read it with `limits()` and change it with `set_limits()`, with `l.demand = design::DemandLimit{...}`, or `l.demand = {}` to turn it off. The `Law` of a `constexpr` design holds it as a constant of the type, which takes no RAM, and has no `set_limits()`. Its `::Tunable` holds it as a member, and refuses to add one the design left out.

## Fields

```cpp
design::DemandLimit{.state = …, .outer = {…}, .lower = …, .upper = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.state` | `size_t` | s, the state the outer terms ask for: an index of the plant state x (required). |
| `.outer` | `size_t[M]` | Indices of the outer terms, which ask: plant states 0 … NX − 1, then the integrators (the list's length gives M). |
| `.lower` | `T` | Lowest value they may ask of x_s [units of x_s], absolute about an operating point; unbounded by default. |
| `.upper` | `T` | Highest value they may ask of x_s [units of x_s], as for the lowest; unbounded by default. |

## Designs

- `design::state_feedback`

Limits what the outer terms ask of one state. `.outer` lists those terms by index, the plant states and then the integrators. The ends are values of that state, absolute about an operating point as the `ActuatorLimits` are. The gain is the same without it. `DemandLimits` in its place nests several caps on one state, the smallest clamped first.

## References

- "Antiwindup and override control for exponentially unstable systems with actuator constraints" (Glattfelder & Schaufelberger, 2005), 16th IFAC World Congress, §4: a state feedback read as a cascade
- "Fixed-dynamics antiwindup design: application to pitch-limited position control of multirotor unmanned aerial vehicles" (Ghignoni, Invernizzi & Lovera, 2021), IEEE Trans. Control Systems Technology: a saturated setpoint from an outer loop
- "Global stabilization and restricted tracking for multiple integrators with bounded controls" (Teel, 1992), Systems & Control Letters 18(3): nested saturations
