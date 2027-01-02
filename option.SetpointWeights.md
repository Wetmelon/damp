# SetpointWeights

Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward.

Header <damp/design/setpoint_weights.hpp>, Kind design::kind::SetpointWeights, Category Reference and handover

## Description

The weights shape the response to the reference and leave the feedback loop as it is: the poles, the margins, and the rejection of a load are the same at any weight, and with an integral the output settles at the reference at any weight. (`LoopShape` on a plant raises the crossover for them.) A weight that is not finite is refused with `DesignStatus::invalid_parameter`.

#### On a PID

The law is $u = K_p (b\,r - y) + I + K_d \tfrac{d}{dt}(c\,r - y)$. `b = 0` is an I-P (no proportional kick), and `c = 0` a PI-D (no derivative kick). When you give this option, both weights replace the rule's, and one you leave out is 1. `design::smith_predictor` takes them for its primary PID.

#### On an LQ law with integrators

On `design::state_feedback` beside an `IntegralAction`, the law also tracks `y_ref` in feedforward: `u = u* − K·[x − x*; ξ]`, where `(x*, u*)` is the steady state that holds the integrated outputs at `b` times `y_ref`. At 1, the default, the integrators carry the loads and what the model misses, not the reference, and a step in `y_ref` steps the command at once. A `b` below 1 softens that step and leaves the rest to the integrators, and 0 is MATLAB®'s `lqi`, whose integrators carry all of it.

It is the PID's `b`. With one integrator on a plant that is itself an integrator, `u*` is 0 and the two laws are the same at any `b`: `K·(b·r − y)` beside the integral. On a plant that needs an input to hold its output, they are the same at `b = 0`. Above it the LQ law also adds `b` times the input that holds `y_ref`, which a PID leaves to its integral.

The weight is folded into the target's map, so it adds no multiplication to the tick, and an exact 0 in a `constexpr` design costs its `Law` no code and no RAM. Every tracked output that the integrators integrate has the one weight. An output in feedforward alone, a `TrackedOutputs` entry that the `IntegralAction` does not list, settles at `y_ref` at any weight: a `b` below 1 leaves out only the part of the feedforward that the integrators can supply. That part depends on the designed gain, so retune such a law with a redesign, `set_gains(res)`: `set_gains(K)` alone leaves an offset on that output.

An LQ law has no derivative of the reference, so a `.c` other than 1 is refused with `DesignStatus::invalid_parameter`. Without an `IntegralAction` the option does not compile: nothing would make up for what the weight leaves out.

## Fields

```cpp
design::SetpointWeights{.b = …, .c = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.b` | `T` | Weight on r beside the integral: a PID's proportional term, or an LQ law's feedforward; 1 (default) all of it, 0 none. |
| `.c` | `T` | Derivative term's weight on r; 1 (default) acts on r − y, and 0 puts the derivative on the measurement alone. A PID's alone. |

## Designs

- `design::pid`

Both weights replace the rule's, so `PolePlacement`'s `c = 0` becomes the `c` you give, or 1 if you leave it out. On a plant, `LoopShape` raises the crossover so that the reference response keeps the bandwidth of the 1-DOF design. On an `Ultimate` the weights do not move the crossover.

- `design::smith_predictor`

The primary PID's, as on `design::pid` with `SIMC`, `Parallel`, or `Standard`.

- `design::state_feedback`

`.b` is the share of `y_ref`'s steady-state feedforward in the command, beside an `IntegralAction`. The integrators supply the rest. A `.c` other than 1 is refused, since the law has no derivative of `y_ref`.

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §4.4 (setpoint weighting)
