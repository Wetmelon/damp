# Gain

Gives the state-feedback gain K directly, in place of an LQ cost or poles.

Header <damp/controllers/state_feedback_types.hpp>, Kind design::kind::GainSpec, Category State feedback

## Description

`design::state_feedback(plant, kTs, Gain{.K = K}, opts…)` runs `K` as the law's gain, `u = −K·[x; v; ξ]` about the target. The design builds the rest from the plant and the options as it does for an LQ cost: the target, the filter, the integrators and their anti-windup map (from `K`), the limits, the delays, and a disturbance model. The result and its runtime have the types of an LQ design, with `S` zero. Use it for a gain tuned by hand, or one from another tool or method (H∞, loop shaping).

`K` has one row per input and one column per state of the law's model: the plant's states, then the `N·NU` delay states of an `InputDelay<N>` (`[v(k−1); …; v(k−N)]`, the commands still on their way), then the integrators of an `IntegralAction`. An LQ design's `K` has the same columns (`state_gain()`, `delay_gain()`, and `integral_gain()` of the `StateFeedbackResult`), and so does the one `set_gains(K)` takes. The states of a disturbance model and of an `OutputDelay` have no column. A `K` of another size does not compile.

`K` is in the time domain of the call. On `state_feedback(plant, Ts, Gain{…}, …)` it is the discrete gain at `Ts`, on the ZOH model. On a discrete plant it is that plant's gain. On a continuous plant without `Ts` it is the continuous gain, for analysis. The design checks it as `design::observer` checks an `ObserverGain`. An entry that is not finite is refused with `DesignStatus::invalid_parameter`. A closed loop `A − B·K`, delay states and integrators included, that is not Schur stable (Hurwitz for the continuous gain) is refused with `DesignStatus::not_stabilizable`. Its eigenvalues are the result's closed-loop poles `e`.

The sizes and the scalar type are deduced from `K`: a `Matrix` gives its own, and a scalar is `1 × 1`.

## Fields

```cpp
design::Gain{.K = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.K` | `Matrix<NU, NK, T>` | The law's gain, one row per input and one column per state of its model (NU × NK): u = −K·[x; v; ξ]. |

## Example call

```cpp
constexpr auto kRes = design::state_feedback(sys, kTs, design::Gain{.K = …});
```

## Designs

- `design::state_feedback` its `spec` argument
