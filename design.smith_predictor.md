# design::smith_predictor

Designs a Smith predictor, the dead-time compensator for a single loop whose delay spans many samples.

Header <damp/controllers/smith_predictor.hpp>, Category Single-loop control

## Overview

Use it on a stable plant whose dead time is as long as its lag or longer, where a PID tuned on the delay would be slow. It wraps a primary controller, designed for the delay-free plant, with a parallel model path. The feedback the primary sees is then free of the delay when the model matches the plant. The classic structure is not internally stable for an open-loop unstable plant: the model path runs open loop, so the plant's unstable pole stays in the map from a load disturbance to the output. Deploy as `Law<kRes, T>`, or construct a `SmithPredictor` with the result's PID or another SISO law as its primary. The state-space laws (`LQR`, `LQI`, `LQG`, `LQGI`, `MPC`) take an `InputDelay` in their own model instead, at the cost of one state per delay state.

## Example

```cpp
constexpr double kTs = 0.1;
constexpr auto sp = design::smith_predictor(
    design::FOPDT{.K = 1.0, .tau = 5.0}, kTs, design::InputDelay<20>{2.0}, design::SIMC{.tau_c = 2.0},
    design::ActuatorLimits{.lower = 0.0, .upper = 10.0});

static constinit Law<sp, float> smith; // each tick: u = smith.step(r, y);
// A PI you have in place of the SIMC rule
constexpr auto sp_pi = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 4.0}, kTs, design::InputDelay<10>{1.0},
                                               design::Parallel{.Kp = 2.0, .Ki = 0.4});
```

## Description

- `design::smith_predictor(model, Ts, delay, primary, opts...);`: Designs a Smith predictor for a first-order plant with input dead time, its primary a PID tuned on the delay-free model or given by its gains.

```cpp
template<typename T, size_t N, typename S, typename Primary, typename... Opts>
constexpr auto design::smith_predictor(const FOPDT<T>& model,
                                       T Ts,
                                       const InputDelay<N, S>& delay,
                                       const Primary& primary,
                                       const Opts&... opts);
```

Give the delay-free plant $K / (\tau s + 1)$ as `FOPDT{.K, .tau}`, with `L = 0`. The dead time goes in the `InputDelay<N>{theta}`, with $\theta \le N T_s$, and the model is exact for a fraction of a sample. `N` is the number of delay states the runtime holds, and `SmithPredictor` deduces it. A step test's `FOPDT{.K, .L, .tau}` moves its dead time into the delay: `FOPDT{.K, .tau}` and `InputDelay<N>{L}`, with $N \ge L / T_s$.

The primary is `design::pid` on the delay-free model at `Ts`: the rule `SIMC`, or the gains you have, `Parallel` or `Standard`. Each takes the PID's options after it. `SIMC`'s `.tau_c` left out is the plant's dead time, θ and the hold's half period, Ts/2, as on `design::pid`. A smaller one is faster, as the predictor takes θ out of the loop, and tolerates less error in the modeled delay. Anything else in the primary's place does not compile: `AMIGO`, which needs a dead time `L > 0`, another rule, or an option given without a primary. The message says what the place takes.

Note

Compare with the textbook Smith structure: the primary controller is designed for $G(s)$ alone, and the dead time is compensated by the parallel model path.

- `design::smith_predictor(model, Ts, delay);`: Designs a Smith predictor for a first-order plant with input dead time, its primary a `SIMC` PI on the delay-free model with τc = τ.

```cpp
template<typename T, size_t N, typename S>
constexpr SmithPredictorResult<T, N> design::smith_predictor(
    const FOPDT<T>& model,
    T Ts,
    const InputDelay<N, S>& delay);
```

Shorthand for `smith_predictor(model, Ts, delay, design::SIMC{.tau_c = model.tau})`. It takes no options: to give some, name the primary first, `smith_predictor(model, Ts, delay, primary, opts...)`. It is refused with the same statuses as that overload.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `model` | `FOPDT<T>` | Delay-free first-order plant K/(τs + 1), requiring L = 0. |
| `Ts` | `T` | Controller sample period [s], finite and positive, converted to the model's scalar type. |
| `delay` | `InputDelay<N, S>` | Input delay θ [s], 0 ≤ θ ≤ N·Ts, in N delay states: a scalar, as there is one input (a `ColVec` does not compile). |
| `primary` | `SIMC`, `Parallel`, or `Standard` | PID tuning rule on the delay-free model (`SIMC`), or the PID's gains (Parallel, Standard). |
| `opts` | `Opts...` | Trailing options for the primary PID, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

`IntegralLimits`, `DerivativeFilter`, `SetpointWeights`, and `AntiWindup`: the primary PID's, as on `design::pid` with `SIMC`, `Parallel`, or `Standard`.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::smith_predictor

The primary's. The command `step()` returns is the primary's, clamped into them, and the primary's memory holds against that clamp. Both models run on the clamped command.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::smith_predictor

The primary's. The primary holds against that clamp, and both models run on the clamped command.

Read more about ActuatorRateLimits →

- `IntegralLimits`: Bounds the integral's own share of the command, per input, in the command's units.
Read more about IntegralLimits →

### Plant

- `MeasurementFilter`: Puts the filter that runs on the reading in the loop the design tunes and checks.

#### On design::smith_predictor

The filter on the reading, ahead of `step(r, y)`. The predictor compares the reading with its delayed model, so that model takes the filter as `design::pid`'s rules do, a dead time: its low-frequency delay, 1/(2π·fc) for a first-order low-pass, added to θ, and its gain at DC on `K`. The predictor then takes the filter's lag out of the feedback with the delay, and the runtime is the same. `SIMC`'s `.tau_c` left out has the lag in it. The `N` delay states hold both: give `InputDelay<N>` an `N` of at least the two over `Ts`. A `Require` measures the loop with the filter itself.

Read more about MeasurementFilter →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::smith_predictor

The loop's point where the step test ran, `{.x = {}, .u = {u_op}, .y = {y_op}}`, which the `FOPDT` is a deviation model about: `.u` 0 where left out, `.y` required, and an `.x` refused at compile time. The primary PID is about it, as on `design::pid`, with gains you have too, and the models run on the command less `u_op`: `step(r, y)`, the limits, `model_output()`, and `operating_point()` are absolute, and at rest at the point the command is `u_op`.

Read more about OperatingPoint →

### More

- `DerivativeFilter`: Filters a PID's derivative term with a first-order lag, K_d·s/(1 + T_f·s).
Read more about DerivativeFilter →

- `SetpointWeights`: Weights the reference in the terms beside the integral: a PID's proportional and derivative terms, or an LQ law's feedforward.
Read more about SetpointWeights →

- `AntiWindup`: Sets how fast a law's integral term unwinds after a clamp.
Read more about AntiWindup →

- `Handover`: Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

#### On design::smith_predictor

The primary's, as on `design::pid`: the first command after a `track(u, r, y)` is `u`, clamped into the actuator limits, and what the primary's integral does not hold of it fades. A P or a PD holds none of it.

Read more about Handover →

- `Require`: Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`.

#### On design::smith_predictor

The predictor's own, never its primary's: on the loop it runs, the model K/(τs + 1) sampled at `Ts` behind the delay, exact, and read through the `MeasurementFilter`, closed with the primary and both models, as `design::loop_margins` on an `FOPDT` measures it. It can hold less than the primary's loop on the delay-free model, as the predictor takes the delay out of the feedback only where its model's matches the plant's.

Read more about Require →

## Output arguments

Design result (`SmithPredictorResult`) holding the primary PID's design, the sampled model's coefficients, and the delay in whole samples.

- `SmithPredictorResult`: Holds a Smith predictor design: the primary PID at Ts, the discretized first-order plant model, and the input delay.

Produced by `design::smith_predictor`. Its `PIDResult` is the primary, designed on the delay-free model. Construct `SmithPredictor` from this result alone (its primary is then a `PIController`), or from another primary and this result, which then gives the model alone.

| Member | Meaning |
| --- | --- |
| `pid` | Primary PID, designed on the delay-free model at Ts, about the design's operating point where it took one. |
| `a` | Discrete first-order model pole a = exp(−Ts/τ). |
| `b` | Delay-free model's gain on u[k], K(1 − a) (ZOH). |
| `b_fresh` | Delayed model's gain on u[k−d], the input held from τf to the end of the period. |
| `b_stale` | Delayed model's gain on u[k−d−1], the input held before τf (0 for a delay of whole samples). |
| `delay_samples` | Whole-sample delay count d (≤ N). |
| `Ts` | Fixed-rate tick sample period [s]. |
| `K` | Continuous plant static gain K, times a `MeasurementFilter`'s gain at DC. |
| `tau` | Continuous plant time constant τ [s]. |
| `delay` | The delayed model's delay θ = d·Ts + τf [s]: the `InputDelay`'s, and a `MeasurementFilter`'s low-frequency delay. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Convert all scalar fields to another precision.

```cpp
template<typename U>
constexpr SmithPredictorResult<U, N, Parts> as() const;
```

- `primary_pid();`: Returns the continuous primary C(s): the packed PID's gains.

```cpp
constexpr PIDGains<T> primary_pid() const;
```

The delay is not in this rational map (Smith hides θ from C): C(s) is `primary_pid().to_continuous_transfer_function()`. Failed designs, and a result whose Ts is not finite and positive, return a zero PID.

- `to_state_space();`: The law as a discrete state-space block from [r; y] to u, what `design::close_loop` and the margins close on the plant.

```cpp
constexpr StateSpace<N + 4, 2, 1, T> to_state_space() const;
```

The runtime's tick with the packed PID as the primary, which reads y + ŷ − ŷ_d. States: the PID's two (`PIDResult::to_state_space`), the model's ŷ, the delayed model's ŷ_d, then the last N commands, the newest first. The limits are not part of it. A failed design is the zero system.

- `plant_tf();`: Delay-free FO model Ĝ(s) = K / (τ s + 1).

```cpp
constexpr TransferFunction<1, 2, T> plant_tf() const;
```

The result runs as `SmithPredictor`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive, or a `MeasurementFilter` is designed at another period. |
| `invalid_parameter` | `K` is zero or not finite, `tau` is not finite and positive, `L` is not 0, the delay is outside `[0, N * Ts]`, or a gain of the sampled model is not finite or `b` is 0. Also an operating point with an entry that is not finite, a `Handover` whose `fade_time` is not finite and positive, or a `MeasurementFilter` whose delay with θ is longer than `N * Ts`. |
| `bad_filter` | A `MeasurementFilter` that is not stable, blocks DC, or leads at low frequency, which no dead time stands for. One whose own design failed gives its status. |
| `margins_not_met` | With a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a `Require` field out of its domain is `invalid_parameter`. |

## Algorithm

The plant is the delay-free plant G behind the input delay θ:

$$
G_p(s) = G(s)\,e^{-s\theta},\qquad \theta = d\,T_s + \tau_f,\quad 0 \le \tau_f < T_s .
$$

The internal model is the first-order $\hat{G}(s) = K/(\tau s + 1)$ under ZOH at $T_s$. The predictor runs it twice, without the delay and with it:

$$
\hat{y}^{+} = a\hat{y} + b\,u_k,\qquad
   \hat{y}_d^{+} = a\hat{y}_d + b_{\mathrm{fresh}}\,u_{k-d} + b_{\mathrm{stale}}\,u_{k-d-1} .
$$

The delayed model is exact for a fraction of a sample, as `discretize`'s `InputDelay` is. Each tick takes the delay out of the feedback and runs the primary controller $C$ on it,

$$
y_{\mathrm{pred}} = y + \hat{y} - \hat{y}_d,\qquad
   u_k = C(r,\, y_{\mathrm{pred}}),
$$

then steps both models on the command $u_k$. Here $a = e^{-T_s/\tau}$ and $b = b_{\mathrm{fresh}} + b_{\mathrm{stale}} = K(1 - a)$, so the two models settle on the same output, and $b_{\mathrm{stale}} = 0$ for a delay of whole samples.

With a `MeasurementFilter` $F(s)$ on y, the reading of an exact plant is $F G\,e^{-s\theta}u$, and the delayed model runs at the gain $K F(0)$ and the delay $\theta + \theta_f$, with

$$
F(s) \approx F(0)\,e^{-\theta_f s},\qquad \theta_f = -F'(0)/F(0),
$$

as on `design::pid`. What the predictor leaves in the feedback is of second order in $\omega\theta_f$, where a model without the filter leaves the lag itself.

## References

- "Closer control of loops with dead time" (Smith, 1957), Chem. Eng. Prog. 53(5)
- "Advanced PID Control" (Åström & Hägglund, 2006), §7.5 (Smith predictor)
- "Control of Dead-time Processes" (Normey-Rico & Camacho, 2007): internal stability of the Smith structure on unstable plants

## See also

- `design::SIMC` — delay-free `SIMC` tuning (the hold's half period its only dead time)
