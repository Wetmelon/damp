# design::relay_test

Designs Åström and Hägglund's relay-feedback experiment, which finds a plant's ultimate point. A relay with hysteresis drives the plant into a sustained limit cycle, and the test estimates the ultimate gain `Kᵤ` and period `Tᵤ` from the cycle's amplitude and period. The pair is a `design::Ultimate`, a model `design::pid` tunes on: with `LoopShape` (the phase-margin design at that point) or, if you also have the static gain `Kₛ`, with `AMIGO`. Build a `RelayAutotuner` from the result and run it in place of the loop's controller during the experiment. An option of another kind does not compile.

Header <damp/estimation/relay_autotune.hpp>, Category Identification

## Description

- `design::relay_test(spec, Ts, opts...);`: Designs a relay-feedback test that measures a plant's ultimate gain and period, and checks its relay, operating point, limit cycle, timeout, and actuator limits.

```cpp
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr RelayTestResult<T> design::relay_test(const RelayTestSpec<T>& spec,
                                                T Ts,
                                                const Opts&... opts);
```

By default (`amplitude_neg == 0`) the relay is symmetric, `u = u_bias ± d`. With a negative half-amplitude `d⁻` other than `d⁺`, the mean command is not zero and the test also estimates the static gain `Kₛ` that `AMIGO` needs. The hysteresis `ε` around the setpoint rejects measurement noise: the relay switches only when `|y − r|` exceeds it.

```cpp
constexpr double kTs = 0.02;
constexpr auto kTest = design::relay_test({.amplitude = 1.0, .hysteresis = 0.05}, kTs, design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}});
static constinit RelayAutotuner<float> tuner{kTest.as<float>()};
// About a setpoint of 1.0, with the relay's levels about a bias of 0.25:
constexpr auto kBiased = design::relay_test({.amplitude = 0.2}, kTs, design::OperatingPoint{.x = {}, .u = {0.25}, .y = {1.0}});
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `RelayTestSpec<T>` | The relay: its half-amplitudes d⁺ and d⁻ and its hysteresis ε. |
| `Ts` | `T` | Sample period the experiment ticks at [s], finite and positive. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::relay_test

The relay's command is clamped into them. Both relay levels, `u_bias + d⁺` and `u_bias − d⁻`, must lie inside the box or on its ends, because a clipped level is not the `d` that `Kᵤ = 4d/(πa)` uses. The autotuner's `set_limits()` moves the box at run time (`RelayLimits::actuator`).

Read more about ActuatorLimits →

### Plant

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::relay_test

The loop's point. Give the bias `u_bias` in `.u`, the setpoint `r` in `.y` (each 0 if left out), and no state, `.x = {}`. The relay switches to `u_bias + d⁺` when `y < r − ε` and to `u_bias − d⁻` when `y > r + ε`. A point with an `.x`, or with more than one entry in `.u` or `.y`, does not compile.

Read more about OperatingPoint →

### More

- `LimitCycle`: Configures how many half-periods a relay test discards and averages, and the period-spread tolerance used to declare the oscillation settled.
Read more about LimitCycle →

- `Timeout`: Sets the maximum duration a relay-feedback experiment may run before failing.
Read more about Timeout →

## Output arguments

Design result (`RelayTestResult`) holding the relay spec, operating point, limit-cycle settings, timeout, actuator limits, and sample period Ts.

| Member | Meaning |
| --- | --- |
| `relay` | Relay amplitudes d⁺, d⁻, and hysteresis ε. |
| `operating_point` | Loop operating point: bias `u_bias` in .u and setpoint r in .y. |
| `cycle` | Warm-up count, measurement count, and period-spread tolerance. |
| `timeout` | Maximum experiment duration before failure [s]. |
| `limits` | Command clamp box (from `ActuatorLimits`; unbounded if omitted). |
| `Ts` | Experiment tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `RelayAutotuner`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | The relay, `OperatingPoint`, `LimitCycle`, or `Timeout` is out of its domain, or `ActuatorLimits` is not a box or clips a relay level. |

## Algorithm

The relay has hysteresis ε around the setpoint r. Its command is `u_bias` + d⁺ while y − r < −ε and `u_bias` − d⁻ while y − r > ε, and it holds its last level in between. Once the limit cycle settles, Tᵤ = 2·mean(half-period) and Kᵤ = 4d/(π·√(a² − ε²)), where a is half the peak-to-peak excursion of y about the setpoint. At ε = 0 this is 4d/(πa). For an asymmetric relay, d = √(d⁺·d⁻).

Kᵤ relies on the relay's first-harmonic describing function, N(a) = 4d/(πa). It is typically accurate to 15–25% on low-order plants, which do not fully filter the higher harmonics. Tᵤ is a zero-crossing measurement, accurate to a few percent. The test gives a single Nyquist point, so any tuning rule that uses it works on limited information.

## References

- "Automatic tuning of simple regulators with specifications on phase and amplitude margins" (Åström & Hägglund, 1984), Automatica 20(5). https://doi.org/10.1016/0005-1098(84)90014-1
- "Advanced PID Control" (Åström & Hägglund, 2006), Chapter 8.
- "Tuning PI Controllers for Integrator/Dead Time Processes" (Tyreus & Luyben, 1992), Ind. Eng. Chem. Res. 31(11). https://doi.org/10.1021/ie00011a019
