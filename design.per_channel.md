# design::per_channel

Lists a filter, an actuator curve, or a dead zone for each channel of a controller with several commands or references.

Header <damp/controllers/per_channel.hpp>, Category Cascade control

## Overview

It goes where one part goes on a controller with one: `design::series` takes a filter for each command, `design::prefilter` a filter for each reference, and `design::actuator_map` a curve, a dead zone, or both for each command. `design::Through{}` leaves a channel as it is.

## Example

```cpp
constexpr auto kLqg = design::state_feedback(kPlant, kTs, kCost, kNoise, design::TrackedOutputs{0, 1}); // two inputs, two references

// a notch on the first command, none on the second, and a clamp on each
constexpr auto kDrive = design::series(kLqg, design::per_channel(kNotch, design::Through{}), design::ActuatorLimits{.lower = {-12.0, -5.0}, .upper = {12.0, 5.0}});
// a low-pass on each reference
constexpr auto kLoop = design::prefilter(kDrive, design::per_channel(kSmooth, kSmooth));

static constinit Law<kLoop, float> loop;
const ColVec<2, float> u = loop.step({r0, r1}, y); // each period
```

## Description

- `design::per_channel(parts...);`: Lists one part for each channel of a law with several commands or references, in the channels' order.

```cpp
template<typename... Parts>
constexpr auto design::per_channel(const Parts&... parts);
```

One part alone is refused on such a law, and so is a list of another length than the law's channels. To put the same filter on every channel, list it once for each.

The parts are of one kind: filters, curves, or dead zones. On `design::actuator_map` the curves go in one list and the dead zones in another.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `parts` | `Through` | The parts, two at least: the designs of filters, `ActuatorCurve`s, or `DeadZone`s, and `Through`. |

## Output arguments

A `PerChannelResult`, which holds the parts.

- `PerChannelResult`: Holds one part for each channel of a law, in the channels' order.

One of filters deploys as a `Law`, as each of them does, and runs without a law too.

| Member | Meaning |
| --- | --- |
| `channels` | The parts, in the channels' order. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the first part that failed did. |

#### Functions

- `part<I>();`: The I-th channel's part.

```cpp
template<size_t I>
    requires(I < parts)
constexpr auto& part() const;
```

- `as<U>();`: The same parts in another scalar.

```cpp
template<typename U>
constexpr auto as() const;
```

The result runs as `PerChannel`, or by name with `Law<kRes, T>`.
