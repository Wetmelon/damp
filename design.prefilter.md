# design::prefilter

Puts a filter on a law's reference, so that a step of the setpoint reaches the law smoothed.

Header <damp/controllers/prefilter.hpp>, Category Cascade control

## Overview

The filter is outside the feedback loop: the law answers a disturbance as it does alone, and its margins stay the ones of its own design. Use it to take the overshoot off a step of the reference, or to keep the step from driving the command into its limit, without a slower loop.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass_2nd({.cutoff = 5.0}, kTs);
constexpr auto   kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 30.0}, kTs, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
constexpr auto   kLoop = design::prefilter(kSpeed, kSmooth);

static constinit Law<kLoop, float> loop; // both designs are constants of the type
float u = loop.step(r, y);               // each period: the PID takes the filtered r

// A law with two references, and as many inputs as the plant has
constexpr auto kBoth = design::prefilter(kLqi, design::per_channel(kSmooth, kSmooth));
static constinit Law<kBoth, float> both;
const ColVec<2, float> v = both.step({r0, r1}, x);
```

## Description

- `design::prefilter(law, filter);`: Designs a law whose reference goes through a filter first.

```cpp
template<typename LawDesign, typename FilterDesign>
constexpr auto design::prefilter(const LawDesign& law, const FilterDesign& filter);
```

The filter is a low-pass (`design::lowpass_1st`, `design::lowpass_2nd`, `design::lowpass<N>`), an FIR filter, or a model of your own (`design::to_coeffs`, `design::second_order_sections`), such as the response you want of the loop. The law is any SISO law, an LQ law or an MPC with a tracked output, or another composite law. On one with several references, list a filter for each with `design::per_channel`, and `design::Through{}` for a reference that goes to the law as it is.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `law` | `LawDesign` | The design of the law, with a reference or several. |
| `filter` | `FilterDesign` | The design of the filter, at the law's sample period, or with several references a `design::per_channel` of one for each. |

## Output arguments

A `PrefilterResult`, which holds both designs.

- `PrefilterResult`: Holds a law's design and the filter's on its reference, checked together.

It deploys as a `Law`, as each of its parts does. A loop that reads the law alone, such as `design::loop_margins(plant, res.law)`, takes `law`: the filter is outside the feedback loop.

| Member | Meaning |
| --- | --- |
| `law` | The law's design. |
| `filter` | The filter's design, or a `per_channel` of them. |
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

The result runs as `Prefilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `bad_filter` | The filter is not stable, or its gain at DC is not 1, to √ε of its scalar. Another gain would scale the setpoint: at 0.9 the output would settle at 0.9·r. A high-pass has a gain of 0. Scale the numerator of a filter of your own, and use a low-pass with a ripple of 0 dB at DC. |
| `invalid_sample_time` | The filter is designed at another sample period than the law. |

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §5.3: setpoint filtering
