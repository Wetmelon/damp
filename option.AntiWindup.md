# AntiWindup

Sets how fast a law's integral term unwinds after a clamp.

Header <damp/design/anti_windup.hpp>, Kind design::kind::AntiWindup, Category Single-loop control

## Description

It acts on what the law integrates: a PID's I term, a PR's resonant terms, or the integrators $\xi$ that an `IntegralAction` adds to an LQ law. `design::pid`, `pr`, and `state_feedback` take it, and `design::smith_predictor` for its primary PID.

Without an `AntiWindup`, or with `.tracking_time = 0`, the law uses conditional integration: the integral takes only the part of its step that leaves a clamped command at its limit, and holds what it had. A `.tracking_time` $T_t > 0$ uses back-calculation instead: the integral takes its whole step, and gives back $\min(T_s / T_t, 1)$ of the clamp's excess each tick. A tracking time up to the period takes back the whole excess.

Which to use depends on what the integral carries. Back-calculation recovers from a long clamp without the overshoot of conditional integration: on a cart-pole with its force limited, a step that overshot by 55% with conditional integration settles without overshoot at a tracking time of `Ts` to 0.2 s. But back-calculation also unwinds what the integral carries against a constant load, and the law integrates it back once the clamp lets go, which takes seconds with a slow integral. It takes back each excursion of noise that reaches the clamp too, from that side only: an LQI at 96% of its limit, with noise on its reading, settles with an offset about 13 times that of conditional integration. Conditional integration keeps what the integral carries, so it is the default.

The linear law is the same at any tracking time, so this is an option and not one of the gains. On a PID and a PR the runtime keeps the tracking time beside the gains, and `set_gains(g)` retunes it. An LQ law reads it with `tracking_time()` and takes another from a redesign, `set_gains(res)`. A tracking time that is negative or not finite is refused with `DesignStatus::invalid_parameter`, and `set_gains()` returns false. On `design::state_feedback` without an `IntegralAction` the option has nothing to act on, and does not compile.

The same tracking time applies to the law's own limits (`ActuatorLimits` and `ActuatorRateLimits`) and to a clamp after the law, reported with `back_calculate(u_sat, u_ff)`. An input from another source, such as an operator or another law, is not a clamp: call `track(u, …)` while that source drives the plant. `IntegralLimits` bounds the integral term itself.

```cpp
// A heater at its limit for minutes: the integral gives the excess back over 5 s
constexpr double kTs = 1.0; // [s]
constexpr auto kHeat = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
                                   design::ActuatorLimits{.lower = 0.0, .upper = 1.0}, design::AntiWindup{.tracking_time = 5.0});
```

Note

Compare with MATLAB®'s PID Controller block, where back-calculation gain Kb (internal saturation) and tracking gain Kt (external TR input, corresponding to `back_calculate`) are both ≈ 1/T_t. Damp uses one T_t for both, with T_t = 0 corresponding to the block's clamping method.

## Fields

```cpp
design::AntiWindup{.tracking_time = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.tracking_time` | `T` | Back-calculation tracking time T_t [s], ≥ 0; 0 (default) uses conditional integration (clamping). |

## Designs

- `design::pid`

Acts on the integral term I. Its tracking time is `PIDGains::tracking_time`, which `set_gains()` retunes.

- `design::pr`

Acts on the resonant terms. Its tracking time is `PRGains::tracking_time`, which `set_gains()` retunes.

- `design::smith_predictor`

The primary PID's, as on `design::pid` with `SIMC`, `Parallel`, or `Standard`.

- `design::state_feedback`

Sets the tracking time the integrators unwind over after a clamp, beside an `IntegralAction`. Without it they hold against the clamp by conditional integration.

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation and conditional integration
