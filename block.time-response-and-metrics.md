# Time response and metrics

Simulates step, impulse, and arbitrary-input (lsim) responses, and measures them with `step_info` and `response_info`. Measures a simulation's run: a response on a channel and a window, its error, and the command. Builds sample axes for host analysis: linspace, geomspace, and arange.

Header <damp/analysis/time_response.hpp>, Header <damp/analysis/run_metrics.hpp>, Header <damp/analysis/linspace.hpp>, Category Analysis and simulation

## Overview

Use these to see how a linear model answers a step, an impulse, a starting state, or an input of your own, and to read its rise time, overshoot, and settling time. They run the model alone, with no law's tick and no limit: the response of a closed loop's model, or of a plant. To measure a simulation of the law itself (the deployed tick, its limits, its delay), run it with `sim::simulate_sampled` and measure the run with `analysis::step_info(run, channel, window, y_final)`, `analysis::error_info`, and `analysis::command_info`, which take a window of the run, so one run holds a step, then a load. Which call for which response:

- a unit step or an impulse on each input in turn: `analysis::step` and `analysis::impulse`;

- the free response from a state: `analysis::initial`;

- an input of your own, sampled on the grid: `analysis::lsim`;

- the numbers of a response: `analysis::step_info` for a step, `analysis::response_info` for any response that settles;

- the grid itself: `analysis::linspace`, `analysis::geomspace` for frequencies, and `analysis::arange`.

#### Example

```cpp
// A closed loop's model: ωn = 10 rad/s, ζ = 0.5, unit DC gain
constexpr StateSpace kLoop{.A = {{0.0, 1.0}, {-100.0, -10.0}}, .B = {{0.0}, {100.0}}, .C = {{1.0, 0.0}}};
const auto t = analysis::linspace(0.0, 2.0, 2001); // [s], 1 ms apart

const auto response = analysis::step(kLoop, t);  // response.y[k](0, 0): the output at t[k]
const auto info = analysis::step_info(kLoop, t); // info.overshoot is 16 %, info.settling_time 0.8 s

// The same model under a ramp of its input, from rest
std::vector<double> ramp(t.size());
for (std::size_t k = 0; k < t.size(); ++k) {
    ramp[k] = t[k];
}
const auto tracked = analysis::lsim(kLoop, ramp, t); // tracked.y[k][0] lags the ramp by 2ζ/ωn = 0.1 s
```

These run on the host: `#include <damp/workbench.hpp>`, with `std::vector` results. The grid must be uniform. A continuous model is sampled with a zero-order hold at the grid's spacing, exact at the samples for an input held between them. A discrete model steps at its own sample time, and the grid's spacing must match it to a relative √ε, or the response is empty. The measures read the samples as they are, with no interpolation between them, so a 1 % rise time needs a grid finer than 1 % of it.

Each takes the run, the channel, and a window, so a SIL reads a second step or a disturbance without copying a trace out: `step_info(sim, 0, {1.0, 3.0}, r)`. The channel is an output's index, or `StateIndex{i}` for a state. A window holds the samples with t₀ ≤ t ≤ t₁, and every time returned counts from t₀. One with no sample returns the measure's defaults, not recovered.

A logarithmic frequency grid takes endpoint values, geomspace(0.01, 100.0, n); `matlab::logspace` takes decade exponents, as MATLAB®'s.

Note

Compare with NumPy's numpy.linspace / geomspace / arange.

## analysis::OutputRun

Matches a run with a time vector and output vectors: a `SimulationResult`, an `LsimResult`, a hybrid, or a two-rate run.

## analysis::RunChannel

Matches a channel of a run: an output's index, or a `StateIndex`.

## analysis::TimeResponse

Holds a MIMO model's response on a time grid, one input at a time.

For a system with NU inputs and NY outputs, entry (i, j) of `y[k]` is output i at time step k in response to a canonical input (unit step / unit impulse) applied to input channel j alone. This mirrors MATLAB®'s (Nt × Ny × Nu) response array.

| Field | Type | Meaning |
| --- | --- | --- |
| `t` | `std::vector<T>` | Time points (s). |
| `y` | `std::vector<Matrix<NY, NU, T>>` | y[k], entry (i, j): output i from a canonical input on channel j. |

## analysis::LsimResult

Holds one response on a time grid: its outputs and its states.

Used by `lsim` (forced response to a given input) and `initial` (free response). `y[k]` is the NY-vector output and `x[k]` the full state at step k.

| Field | Type | Meaning |
| --- | --- | --- |
| `t` | `std::vector<T>` | Time points (s). |
| `y` | `std::vector<ColVec<NY, T>>` | Output vector at each time point. |
| `x` | `std::vector<ColVec<NX, T>>` | State vector at each time point. |

## analysis::SettlingBand

Sets the band a response settles into, about its final value, in the measures that take one: `{.fraction = 0.05}`.

| Field | Type | Meaning |
| --- | --- | --- |
| `fraction` | `T` | Its half-width, a fraction of the change (`step_info`) or of the peak error (`response_info`) (default 0.02: ±2 %). |

## analysis::StepInfo

Holds the numbers of a step response: rise time, overshoot, settling time, and peak.

Sample-resolution metrics (no sub-sample interpolation) measured against the initial value y(0) and the supplied steady-state value.

| Field | Type | Meaning |
| --- | --- | --- |
| `risen` | `bool` | true if the response reached 90% of the change (`rise_time` valid). |
| `rise_time` | `T` | Time to go from 10% to 90% of the total change (0 unless risen). |
| `settling_time` | `T` | Last time the response stays within the settling band of `y_final`. |
| `settling_min` | `T` | Minimum value once the response first enters the settling band. |
| `settling_max` | `T` | Maximum value once the response first enters the settling band. |
| `overshoot` | `T` | Percent overshoot beyond `y_final` (0 if none). |
| `undershoot` | `T` | Percent undershoot below the initial value (0 if none). |
| `peak` | `T` | Peak absolute value of the response. |
| `peak_time` | `T` | Time of the peak absolute value. |

## analysis::ResponseInfo

Holds the numbers of a response that settles: its extremes and its settling time.

Like `StepInfo` but makes no step assumption: reports settling relative to a given final value plus the signal's extremes.

| Field | Type | Meaning |
| --- | --- | --- |
| `settling_time` | `T` | Last time the response leaves the settling band of `y_final`. |
| `settling_min` | `T` | Minimum after first entering the band. |
| `settling_max` | `T` | Maximum after first entering the band. |
| `min` | `T` | Global minimum of the signal. |
| `max` | `T` | Global maximum of the signal. |
| `min_time` | `T` | Time of the global minimum. |
| `max_time` | `T` | Time of the global maximum. |

## analysis::StateIndex

Names a state of a run, in place of an output's index, in the measures of a run: `StateIndex{1}`.

| Field | Type | Meaning |
| --- | --- | --- |
| `index` | `std::size_t` | The state's index. |

## analysis::RecoveryBand

Sets the error a response counts as recovered within, in `error_info`: `{.error = 0.5}`.

| Field | Type | Meaning |
| --- | --- | --- |
| `error` | `T` | The largest \|y − r\| inside the band, in y's units (default 0). |

## analysis::ErrorInfo

Holds a response's error against a constant reference over a window, e = y − r.

| Field | Type | Meaning |
| --- | --- | --- |
| `worst` | `T` | The largest \|e\|. |
| `worst_time` | `T` | [s] When it came. |
| `recovery_time` | `T` | [s] When \|e\| came back inside the band for good: 0 if it never left it, the window's length if not recovered. |
| `recovered` | `bool` | The window ends inside the band. |
| `integral` | `T` | ∫\|e\| dt over the window [units·s]. |
| `rms` | `T` | The time-weighted RMS of e (0 where the samples span no time). |
| `last` | `T` | e at the window's last sample, signed. |

## analysis::CommandInfo

Holds what an actuator sees of a command over a window: its peak, travel, reversals, and time on its limits.

| Field | Type | Meaning |
| --- | --- | --- |
| `peak` | `T` | The largest \|u\|. |
| `min` | `T` | The lowest u. |
| `max` | `T` | The highest u. |
| `travel` | `T` | Σ\|Δu\|, the distance the command moved. |
| `reversals` | `std::size_t` | Times the command changed direction. |
| `landings` | `std::size_t` | Times it came onto a limit from off it, the window's first value included. |
| `time_at_lower` | `T` | [s] Time on its lower limit. |
| `time_at_upper` | `T` | [s] Time on its upper limit. |

## Functions

- `analysis::step(sys, time);`: Computes the step response of a state-space model, a unit step on each input in turn.

```cpp
template<StateSpaceModel Sys>
TimeResponse<Sys::outputs, Sys::inputs, Sys::scalar> step(
    const Sys& sys,
    const std::vector<Sys::scalar>& time);
```

Applies a unit step to each input channel in turn (others held at zero) from zero initial state and records every output, so entry (i, j) of `y[k]` is output i at step k due to a step on input j. Continuous systems are ZOH-discretized on the (uniform) time grid; discrete systems are iterated directly.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (continuous or discrete). |
| `time` | Uniformly spaced time vector (e.g. `analysis::linspace`(0, tf, n)). |

Returns: `TimeResponse` with per-channel output history; empty if grid/Ts invalid.

Note

Compare with MATLAB®'s step(sys, t).

- `analysis::impulse(sys, time);`: Computes the impulse response of a state-space model, an impulse on each input in turn.

```cpp
template<StateSpaceModel Sys>
TimeResponse<Sys::outputs, Sys::inputs, Sys::scalar> impulse(
    const Sys& sys,
    const std::vector<Sys::scalar>& time);
```

On a continuous model, for each input j, the free response from the state $x_0 = b_j$, the input's column of B: $y(t) = C e^{At} b_j$, the strictly proper part (the feedthrough $D\,\delta(t)$ is left out). On a discrete model, the response to the unit pulse $u[0] = 1$: $y[0] = d_j$ and $y[k] = C A^{k-1} b_j$.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system. |
| `time` | Uniformly spaced time vector. |

Returns: `TimeResponse` with per-channel output history; empty if grid/Ts invalid.

Note

Compare with MATLAB®'s impulse(sys, t), which scales the discrete pulse by 1/Ts.

- `analysis::initial(sys, x0, time);`: Computes the free response of a state-space model from a starting state, its input at zero.

```cpp
template<StateSpaceModel Sys>
LsimResult<Sys::states, Sys::outputs, Sys::scalar> initial(
    const Sys& sys,
    const ColVec<Sys::states, Sys::scalar>& x0,
    const std::vector<Sys::scalar>& time);
```

Computes $y(t) = C e^{At} x_0$ with u = 0.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system. |
| `x0` | Initial state. |
| `time` | Uniformly spaced time vector. |

Returns: `LsimResult` with time, output, and state history; empty if grid/Ts invalid.

Note

Compare with MATLAB®'s initial(sys, x0, t).

- `analysis::lsim(StateSpace sys, vector<ColVec<Sys::inputs, Sys::scalar>> u, vector<Sys::scalar> time, ColVec<Sys::states, Sys::scalar> x0);`: Computes the response of a state-space model to an input signal of your own, sampled on the grid.

```cpp
template<StateSpaceModel Sys>
LsimResult<Sys::states, Sys::outputs, Sys::scalar> lsim(
    const Sys& sys,
    const std::vector<ColVec<Sys::inputs, Sys::scalar>>& u,
    const std::vector<Sys::scalar>& time,
    const ColVec<Sys::states, Sys::scalar>& x0 = {});
```

Simulates ẋ = Ax + Bu, y = Cx + Du driven by the supplied input samples, from initial state x₀. Continuous systems are ZOH-discretized on the (uniform) time grid — exact at the sample points for piecewise-constant input — and discrete systems are iterated directly.

| Argument | Meaning |
| --- | --- |
| `sys` | State-space system (continuous or discrete). |
| `u` | Input samples, a `ColVec` of the inputs at each time of the grid (as many as `time`). |
| `time` | Uniformly spaced time vector. |
| `x0` | Initial state (defaults to zero). |

Returns: `LsimResult` with time, output, and state history; empty on length/Ts mismatch.

Note

Compare with MATLAB®'s lsim(sys, u, t, x0).

- `analysis::lsim(StateSpace sys, vector<Sys::scalar> u, vector<Sys::scalar> time, ColVec<Sys::states, Sys::scalar> x0);`: Computes the response of a single-input state-space model to an input signal given as numbers.

```cpp
template<StateSpaceModel Sys>
    requires(Sys::inputs == 1)
LsimResult<Sys::states, Sys::outputs, Sys::scalar> lsim(
    const Sys& sys,
    const std::vector<Sys::scalar>& u,
    const std::vector<Sys::scalar>& time,
    const ColVec<Sys::states, Sys::scalar>& x0 = {});
```

As MATLAB®'s lsim(sys, u, t) with a plain vector u.

- `analysis::step(tf, time);`: Computes the step response of a continuous SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
TimeResponse<1, 1, T> step(const TransferFunction<Nnum, Nden, T>& tf, const std::vector<T>& time);
```

Empty if companion realization fails or the time grid is invalid.

Note

Compare with MATLAB®'s step(tf, t).

- `analysis::impulse(tf, time);`: Computes the impulse response of a continuous SISO transfer function.

```cpp
template<size_t Nnum, size_t Nden, typename T>
TimeResponse<1, 1, T> impulse(const TransferFunction<Nnum, Nden, T>& tf,
                              const std::vector<T>& time);
```

Empty if companion realization fails or the time grid is invalid.

Note

Compare with MATLAB®'s impulse(tf, t).

- `analysis::step_info(y, t, y_final, band);`: Measures a step response given as samples: its rise time, overshoot, settling time, and peak.

```cpp
template<typename T = double>
StepInfo<T> step_info(const std::vector<T>& y,
                      const std::vector<T>& t,
                      T y_final,
                      const SettlingBand<T>& band = {});
```

A response with a sample that is not finite has diverged: not risen, its overshoot, undershoot and peak the scalar's largest value, its settling time the last sample's.

| Argument | Meaning |
| --- | --- |
| `y` | Output samples. |
| `t` | Matching time samples (same length as y; else empty result). |
| `y_final` | Steady-state value the response settles to. |
| `band` | Settling band, its fraction of \|`y_final` − y(0)\| (default ±2 %). |

Note

Compare with MATLAB®'s stepinfo(y, t, yfinal, y(1)): `matlab::stepinfo` has MATLAB®'s own definitions.

- `analysis::step_info(sys, time);`: Measures the step response of a SISO state-space model on a time grid.

```cpp
template<SISOModel Sys>
StepInfo<Sys::scalar> step_info(const Sys& sys, const std::vector<Sys::scalar>& time);
```

Runs `step(sys, time)` and summarizes the single output. The steady-state value is taken as the last sample. For MIMO systems, extract the desired channel, entry (i, j) of each `y[k]`, and call the signal overload.

Note

Compare with MATLAB®'s stepinfo(sys): `matlab::stepinfo`.

- `analysis::response_info(y, t, y_final, band);`: Measures a response given as samples: its extremes and its settling to a final value.

```cpp
template<typename T = double>
ResponseInfo<T> response_info(const std::vector<T>& y,
                              const std::vector<T>& t,
                              T y_final,
                              const SettlingBand<T>& band = {});
```

A signal with a sample that is not finite has diverged: its extremes are the scalar's, its settling time the last sample's.

| Argument | Meaning |
| --- | --- |
| `y` | Output samples. |
| `t` | Matching time samples (same length as y; else empty result). |
| `y_final` | The value it settles to. |
| `band` | Settling band, its fraction of the peak error max\|y − `y_final`\| (default 2 %). |

Note

Compare with MATLAB®'s lsiminfo(y, t, yfinal): `matlab::lsiminfo`.

- `analysis::step_info(run, channel, window, y_final, band);`: Measures a step in a run: the rise time, overshoot, and settling time of a channel over a window, the step at its start.

```cpp
template<OutputRun Run, RunChannel Channel>
StepInfo<run_scalar_t<Run>> step_info(const Run& run,
                                      Channel channel,
                                      const run_window_t<Run>& window,
                                      run_scalar_t<Run> y_final,
                                      const SettlingBand<run_scalar_t<Run>>& band = {});
```

A run that failed inside the window, or a channel with a sample that is not finite, has diverged: not risen, its overshoot and peak the scalar's largest value and its settling time the window's length.

| Argument | Meaning |
| --- | --- |
| `run` | The run. |
| `channel` | An output's index, or `StateIndex`{i}. |
| `window` | {t₀, t₁} [s]: the step at t₀, the change measured from the value there. |
| `y_final` | The value the response settles to. |
| `band` | Settling band, its fraction of \|`y_final` − y(t₀)\| (default ±2 %). |

Returns: `StepInfo`, its times from t₀.

- `analysis::response_info(run, channel, window, y_final, band);`: Measures a response in a run: a channel's extremes over a window, and its settling to `y_final`.

```cpp
template<OutputRun Run, RunChannel Channel>
ResponseInfo<run_scalar_t<Run>> response_info(const Run& run,
                                              Channel channel,
                                              const run_window_t<Run>& window,
                                              run_scalar_t<Run> y_final,
                                              const SettlingBand<run_scalar_t<Run>>& band = {});
```

| Argument | Meaning |
| --- | --- |
| `run` | The run. |
| `channel` | An output's index, or `StateIndex`{i}. |
| `window` | {t₀, t₁} [s]. |
| `y_final` | The value it settles to. |
| `band` | Settling band, its fraction of the window's peak error (default 2 %). |

Returns: `ResponseInfo`, its times from t₀.

- `analysis::error_info(run, channel, window, r, band);`: Measures how far a run's channel strays from `r` over a window, and when it is back: a disturbance's rejection.

```cpp
template<OutputRun Run, RunChannel Channel>
ErrorInfo<run_scalar_t<Run>> error_info(const Run& run,
                                        Channel channel,
                                        const run_window_t<Run>& window,
                                        run_scalar_t<Run> r,
                                        const RecoveryBand<run_scalar_t<Run>>& band = {});
```

With a disturbance at t₀, `worst` is the deviation it causes and `recovery_time` how long until |y − r| stays within `band`, the window's length where it ends outside it, so a sweep ranks the run that never recovers as the slowest. On a window at the end of a run, `worst` is what the law leaves. A run that failed inside the window, or a channel with a sample that is not finite, has diverged: not recovered, its errors the scalar's largest value.

| Argument | Meaning |
| --- | --- |
| `run` | The run. |
| `channel` | An output's index, or `StateIndex`{i}. |
| `window` | {t₀, t₁} [s]. |
| `r` | The reference. |
| `band` | The \|y − r\| that counts as recovered, `{.error = …}` (default 0). |

Returns: `ErrorInfo`, its times from t₀.

- `analysis::command_info(run, input, window, limits);`: Measures what the actuator sees of a run's command over a window: its peak, travel, reversals, and time on its limits.

```cpp
template<typename Run, typename Input = std::size_t>
    requires requires(const Run& run) { run.t.front(); run.u.front()[0]; }
CommandInfo<run_scalar_t<Run>> command_info(const Run& run,
                                            Input input,
                                            const run_window_t<Run>& window,
                                            const Bounds<decltype(run.u)::value_type::rows(), run_scalar_t<Run>>& limits = {});
```

The plant filters a command that chatters, so a response alone does not show it. On a sampled simulation the command is what the law returned at each tick in the window, held to the next; on any other run it is the input recorded. It is on a limit within a few float roundings of it, so a float law and a limit written in double agree.

| Argument | Meaning |
| --- | --- |
| `run` | The run. |
| `input` | The input's index. |
| `window` | {t₀, t₁} [s]. |
| `limits` | The inputs' limits, one entry per input (default unbounded). |

Returns: `CommandInfo`, its times in seconds.

- `analysis::linspace(start, end, num);`: Returns `num` evenly spaced values from `start` to `end`, both included: a time grid.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> linspace(T start, T end, size_t num);
```

`num` = 1 returns {start}; `num` = 0 returns an empty vector.

Note

Compare with NumPy's numpy.linspace(start, stop, num).

- `analysis::linspace(span, num);`: Returns `num` evenly spaced values over a span {start, end}, both ends included.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> linspace(const damp::pair<T, T>& span, size_t num);
```

- `analysis::geomspace(start, end, num);`: Returns `num` values spaced evenly on a log scale from `start` to `end`, both included: a frequency grid.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> geomspace(T start, T end, size_t num);
```

$x_i = \mathrm{start}\cdot (\mathrm{end}/\mathrm{start})^{i/(n-1)}$ for `num` ≥ 2. Both endpoints must be strictly positive or both strictly negative. Invalid inputs (including a zero endpoint or mixed signs) return an empty vector.

Note

Compare with NumPy's numpy.geomspace(start, stop, num).

- `analysis::geomspace(span, num);`: Returns `num` values spaced evenly on a log scale over a span {start, end}, both ends included.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> geomspace(const damp::pair<T, T>& span, size_t num);
```

- `analysis::arange(start, stop, step);`: Returns the values from `start` up to `stop`, `stop` left out, `step` apart.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> arange(T start, T stop, T step);
```

Returns values $\mathrm{start} + k\cdot\mathrm{step}$ for integer $k \ge 0$ while the result stays strictly before `stop` when `step` > 0 (strictly after when `step` < 0). Zero step yields an empty vector.

Note

Compare with NumPy's numpy.arange(start, stop, step). Floating-point accumulation can differ slightly from NumPy's length formula on long ranges.

- `analysis::arange(start, stop);`: Returns the values from `start` up to `stop`, `stop` left out, 1 apart.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> arange(T start, T stop);
```

- `analysis::arange(stop);`: Returns the values from 0 up to `stop`, `stop` left out, 1 apart.

```cpp
template<typename T = double>
    requires std::is_floating_point_v<T>
constexpr std::vector<T> arange(T stop);
```

## Other names

| Name | What it is |
| --- | --- |
| `analysis::run_scalar_t` | Names the scalar of a run, the type of its times. |
| `analysis::run_window_t` | Holds a window of a run's time, {t₀, t₁} [s], both ends included: `{1.0, 3.0}`. |
