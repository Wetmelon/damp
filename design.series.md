# design::series

Puts a filter on a law's command, ahead of the actuator's limits, and keeps the law from winding up behind both.

Header <damp/controllers/series.hpp>, Category Cascade control

## Overview

Use it for a notch at a resonance of the plant, as servo drives place one, for a low-pass that keeps noise off the actuator, or for a lead section. The plant's input is the filtered command, clamped: a clamp ahead of the filter would let the filter's overshoot past the actuator's limit.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kNotch = design::notch({.center = 80.0, .Q = 1.0}, kTs);
constexpr auto   kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 30.0}, kTs);
constexpr auto   kDrive = design::series(kSpeed, kNotch, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});

static constinit Law<kDrive, float> drive; // both designs and the limits are constants of the type
float u = drive.step(r, y);                // each period: the PID, the notch, the clamp

// An LQI of a plant with two inputs: the notch on the first command alone
constexpr auto kBoth = design::series(kLqi, design::per_channel(kNotch, design::Through{}), design::ActuatorLimits{.lower = {-12.0, -5.0}, .upper = {12.0, 5.0}});
```

## Description

- `design::series(law, filter, opts...);`: Designs a law whose command goes through a filter, then through the actuator's limits.

```cpp
template<typename LawDesign, typename FilterDesign, typename... Opts>
constexpr auto design::series(const LawDesign& law,
                              const FilterDesign& filter,
                              const Opts&... opts);
```

The filter is a notch, a low-pass, a biquad, a cascade of them, a first-order section, or an FIR filter, with any positive gain at DC. The law is any SISO law, an LQ law, an MPC, or another composite law. On one with several commands, list a filter for each with `design::per_channel`, and `design::Through{}` for a command that needs none. Each command then has its filter and its limits, and the tick returns a `ColVec`.

The filter is inside the feedback loop, so its lag takes phase from the law's margins, and those of the law's own design are not the ones of the loop that runs. Give the same filter to the law's design as a `MeasurementFilter`, which `design::pid` and the lead-lag designs take: on a loop with one input and one output a filter on the command and one on the reading have the same margins.

#### Tracking time

The filter's own state is not corrected, so behind a filter that rings, a law with a short tracking time unwinds and winds up again with each swing of the filter's output, and the input leaves the limit at the filter's frequency for as long as the clamp lasts. The input holds the limit:

- at any tracking time, behind a filter that does not ring: a second-order low-pass with a Q of 1 or less, a first-order one, a notch, a lead section, an equalizer, or an FIR filter;

- behind a low-pass with a higher Q at its cutoff $f_c$, at a tracking time of $Q/(\pi f_c)$ or more, the time constant its ringing decays with. The loop of the correction through the filter is stable from half of that on. In a low-pass of a high order the sharpest section counts: `design::lowpass<8>`'s has a Q of 2.6;

- behind any filter, for a law without a tracking time, which holds its integral.

The lowest input, once the filter has settled, of a PI with Kp = 3 and Ki = 4 on 1/(s + 1) at 100 Hz, behind a low-pass at 3 Hz and a limit of 1, with the reference out of reach:

| Q | Tracking time Ts, 0.01 s | Tracking time Q/(π·f_c) |
| --- | --- | --- |
| 1 | 1.00 | 1.00, at 0.11 s |
| 2 | 0.84 | 1.00, at 0.21 s |
| 3 | 0.41 | 1.00, at 0.32 s |

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `law` | `LawDesign` | The design of the law. |
| `filter` | `FilterDesign` | The design of the filter, at the law's sample period, or with several commands a `design::per_channel` of one for each. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::series

The actuator's, on the filter's output. Give them here and not to the law: the law's own limits bound what it asks of the filter, and hold it before the actuator is at its limit.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::series

The actuator's, on the filter's output.

Read more about ActuatorRateLimits →

It takes no `Require`, as it has no plant to close the loop on, and one on the law's design alone does not cover the filter. Give that design `MeasurementFilter{filter}` beside its `Require`, or, for any law that reads the plant's output, measure the loop with `design::loop_margins(plant, res.law, MeasurementFilter{res.filter})`.

## Output arguments

A `SeriesResult`, which holds both designs and the limits.

- `SeriesResult`: Holds a law's design, the filter's on its command, and the limits after the filter, checked together.

It deploys as a `Law`, as each of its parts does. `law` is without the margins of a `Require`, as they do not count the filter.

| Member | Meaning |
| --- | --- |
| `law` | The law's design. |
| `filter` | The filter's design, or a `per_channel` of them. |
| `limits` | The limits after the filter, on the input the plant gets. |
| `dc_gain` | The filter's gain at DC, g₀. |
| `direct` | The filter's direct term, d₀: what a tick's output takes of the same tick's input. |
| `Ts` | [s] The sample period of both. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `part<I>();`: The law's design, part 0, or the filter's, part 1.

```cpp
template<size_t I>
    requires(I < parts)
constexpr auto& part() const;
```

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr auto as() const;
```

The result runs as `Series`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `bad_filter` | The filter is not stable, or its gain at DC is not above 0. Behind a high-pass, a constant command would not reach the plant, and behind a negative gain the loop's sign would change. |
| `invalid_sample_time` | The filter is designed at another sample period than the law. |
| `invalid_parameter` | A limit is not a box. |

## Algorithm

The law is told of the clamp by back-calculation. With $y$ the filter's output, $v$ the clamped one, $g_0$ the filter's gain at DC, and $d_0$ its direct term, the law's command $u$ is taken as cut by

$$
e = \frac{v - y}{\max(g_0, |d_0|)},
$$

and by no more than takes it to $v / g_0$, the command that holds the filter at the limit. The first bound needs no inverse of the filter, so a small direct term, or none, does not amplify the correction. The second one bounds the correction behind the filter's lag: without it, a short tracking time behind a second-order low-pass unwinds the law on an output that answers later, and the integral oscillates and grows.

With several commands each one's cut is found so, from its own filter, and the law is told of them all at once. What a cut on one input does to an integrator that several inputs share is the law's own (`design::IntegralAction`), as it is without the filters.

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation
- "Modern Anti-windup Synthesis" (Zaccarian & Teel, 2011): the correction as a feedback loop of its own
