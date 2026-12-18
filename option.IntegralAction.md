# IntegralAction

Adds integral action on `y_ref` − y, with its own cost, limits, and anti-windup.

Header <damp/controllers/state_feedback_types.hpp>, Kind design::kind::IntegralAction, Category Reference and handover

## Description

`IntegralAction` carries the cost on its integrators, so the design's `LQRCost` is the same with or without it: `state_feedback(plant, kTs, LQRCost{.Q = Q, .R = 1.0}, IntegralAction{.Q = 80.0})`. `.Q` is a floating-point scalar for one integrator, or an `NI × NI` `Matrix` for `NI` of them. The fields it sizes take braces.

`.outputs` lists the integrated outputs by zero-based index, one integrator each: `IntegralAction{.Q = 80.0, .outputs = {1}}` integrates output 1. Left out, every tracked output is integrated, in order: those of a `TrackedOutputs` beside it, else every output of the plant. A `.Q` whose size is not the number of integrated outputs does not compile.

Inside a template, Clang (18 to 23 at least) deduces nothing from a `.Q` set to a literal or a constant (llvm/llvm-project#114870). `IntegralAction{.Q = 80.0}` is then an `IntegralAction<>`, and the design does not compile. Name the type there, `IntegralAction<double>{.Q = 80.0}` or `IntegralAction<Matrix<2, 2>>{…}`, and with a list its length too: `IntegralAction<double, double, 1>{.Q = 80.0, .outputs = {1}}`. Other options deduced from their fields have the same limitation (Known limitations).

`.Q` weights the Euler-integrated error $\xi \approx \int e\,dt$, and means the same on a continuous plant and on a discrete one. It is not a block of a generic augmented `Q`: `LQRCost`'s `Q`, `R`, and `N` stay the plant's cost, and there is no cross term between `x` and `ξ`. The closed loop still couples the two, so raising `.Q` speeds up the integral action and also moves the regulator's poles. A `.Q` that is not positive definite is refused with `DesignStatus::bad_weights`, and an output out of range or listed twice with `DesignStatus::bad_output_lists`.

The integrators hold against the `ActuatorLimits` and the `ActuatorRateLimits` with no call to `back_calculate()`. `.limits` bounds `ξ` itself, in the units of $\int e\,dt$ (the error's units times seconds). Integrator `i` moves input `j` by `−integral_gain()(j, i)·ξᵢ`. Limits that are not a box (an end that is not finite, or a lower end above its upper one) are refused with `DesignStatus::invalid_parameter`. At run time `set_limits()` moves them (`StateFeedbackLimits::integral`). It refuses limits that are not a box by returning `false`, with nothing changed.

`.tracking_time` picks what the integrators do when a clamp cuts the command, as `PIDGains::tracking_time` does. At 0, the default, it is conditional integration: the integrators take only the part of their step that leaves each command at its clamp. Above 0 it is back-calculation: the integrators take their whole step, and are pulled toward the value that would have asked for the input applied.

Conditional integration decides per input. The step of the integrators pushes the inputs by $(\partial u / \partial \xi)\, T_s e$. Where that push drives an input further past its clamp, it is cut by the amount the command was already past it, down to nothing. A push away from the clamp, or on an input that no clamp cut, is kept whole, so a limit on one input does not hold a channel whose input is free. What the inputs keep goes back to the integrators through $(\partial u / \partial \xi)^{+}$, and a direction of `ξ` that no input sees keeps its whole step.

A command that the error holds on its limit then rests there, and what the integrators already hold is never given up. With every push cut to nothing, `ξ` does not move. With one integrator and one input, the integrator never moves against its error. With several, one may, to keep the push on the free inputs whole. An input held on its limit for good leaves an error on a free channel, the gain's own coupling of the held channel's error: with two channels, $e_1 = -(J_{10}/J_{11})\, e_0$ for $J = \partial u / \partial \xi$. Back-calculation leaves the same error.

Back-calculation moves the integrators by

$$
\xi \leftarrow \xi + T_s\, e + \min\!\left(\tfrac{T_s}{T_t}, 1\right)
   \left(\tfrac{\partial u}{\partial \xi}\right)^{+} \left(u_{\text{applied}} - u_{\text{asked}}\right),
$$

where $T_t$ is the tracking time. The pseudo-inverse spreads the excess over the integrators by least squares, which for one integrator is the PID's back-calculation. A tracking time up to $T_s$ takes back the whole excess each tick, so the integrators track the clamp. A longer one takes back a share of it. The share is capped at 1: a larger one would overshoot the command the actuator can reach, and above 2 it would diverge.

The law also tracks `y_ref` in feedforward: `u = u* − K·[x − x*; ξ]`, where `(x*, u*)` is the steady state that holds the integrated outputs at `.reference_weight` times `y_ref`. The integrators then carry the loads and what the model misses, not the reference. The feedforward is outside the loop, so the poles, the margins, and the rejection of a load are the same at any weight, and the outputs settle at `y_ref` at any weight. A step in `y_ref` steps the command at once by the weight times the feedforward gain. A weight below 1 softens that step and leaves the rest to the integrators, and 0 is MATLAB®'s `lqi`. The weight is folded into the target's map, so it adds no multiplication to the tick, and an exact 0 in a `constexpr` design costs its `Law` no code and no RAM. A weight that is not finite is refused with `DesignStatus::invalid_parameter`.

Beside a `TrackedOutputs`, the integrators are on every tracked output, in the order of `y_ref`, or on the ones `.outputs` lists. `TrackedOutputs{{0, 1}}, IntegralAction{.Q = 5.0, .outputs = {0}}` integrates output 0 and tracks output 1 in feedforward alone, where a load leaves an offset. A `.reference_weight` below 1 then leaves out only the part of the feedforward that the integrators can supply, so output 1 also settles at `y_ref` at any weight. That part depends on the designed gain. With a weight other than 1, retune such a law with a redesign, `set_gains(res)`, since `set_gains(K)` alone leaves an offset on output 1.

A disturbance model can take the offset off the other tracked outputs. It then lists its own outputs, none of them listed here. An output listed here that is not tracked, or that the model lists too, is refused with `DesignStatus::bad_output_lists`. So is a list of every tracked output in another order than that of `y_ref`, since integrator `i` then reads `y_ref(i)`. With no `TrackedOutputs` and no disturbance model, `.outputs` is itself the list of tracked outputs.

Which anti-windup to use depends on what the integrators carry. Back-calculation recovers from a long clamp without the overshoot of conditional integration: on a cart-pole with its force limited, a step that overshot by 55% with conditional integration settles without overshoot at a tracking time of `Ts` to 0.2 s. But back-calculation also unwinds what the integrators carry against a constant load, and they integrate it back once the clamp lets go, which takes seconds with slow integrators. It takes back each excursion of noise that reaches the clamp too, from that side only: an LQI at 96% of its limit, with noise on its reading, settles with an offset about 13 times that of conditional integration. Conditional integration keeps what the integrators carry, so it is the default, as it is on a PID.

The tracking time is a member of the result. The runtime reads it with `law.tracking_time()` and takes a new one from the redesign that `set_gains(res)` installs. A negative or non-finite one is refused: the design returns `DesignStatus::invalid_parameter`, and `set_gains()` returns `false` with nothing changed. A gain whose $(\partial u / \partial \xi)^{+}$ cannot be formed (its SVD does not converge) is refused with `DesignStatus::not_converged`, whatever the tracking time.

## Fields

```cpp
design::IntegralAction{.Q = …, .limits = …, .tracking_time = …, .reference_weight = …, .outputs = {…}}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.Q` | `TQ` | Cost weight on discrete integral state ξ ≈ ∫(`y_ref` − y) dt (NI × NI, positive definite; required). |
| `.limits` | `Bounds<NI, T>` | Per-integrator bounds on ξ in units of ∫e dt (default: unbounded). |
| `.tracking_time` | `T` | Back-calculation tracking time T_t [s], ≥ 0 (default 0: conditional integration). |
| `.reference_weight` | `T` | Share of `y_ref`'s steady-state feedforward in the command, finite: 1 (default) all of it, 0 none, the integrators alone (as MATLAB®'s lqi); like a PID's setpoint weight b. |
| `.outputs` | `size_t[NL]` | Zero-based indices of the integrated outputs of y = C·x + D·u, one per integrator: some of a `TrackedOutputs`' beside it, else the tracked outputs themselves, `y_ref` in that order (left out: every tracked output). |

## Designs

- `design::state_feedback`

Adds an integrator on each output it lists, `ξ += Ts·(y_ref − Ci·y)` with `y = C·x + D·u`. The law is then an LQI, or an LQGI with a filter. Its list is some of the tracked outputs, or every one when left out. Without a `TrackedOutputs` or a disturbance model, its list is itself the tracked outputs, with `y_ref` in that order (every output when left out). A tracked output that it leaves out gets no integrator, and settles at `y_ref` at any `.reference_weight` when there is no load. It carries the integrators' cost `.Q` (`NI × NI`, or a scalar for one), their limits, and their tracking time, so the `LQRCost` is the same with or without it. With `Poles` or a `Gain`, `.Q` is not read: it only sizes the integrators.

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation and conditional integration
