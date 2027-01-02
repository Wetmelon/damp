# design::damping_ratio_from_overshoot_percent

Converts the overshoot you allow in a step response to a damping ratio, for a rule that takes one, such as `design::PolePlacement`.

Header <damp/design/pid_design.hpp>, Category Single-loop control

## Overview

It is the ratio of a second-order response with that overshoot. A loop of higher order overshoots somewhat differently.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr double zeta = design::damping_ratio_from_overshoot_percent(5.0); // 0.69
// plant: a continuous first- or second-order SISO StateSpace
constexpr auto kPid = design::pid(plant, kTs, design::PolePlacement{.omega_n = 40.0, .damping_ratio = zeta});
```

## Description

- `design::damping_ratio_from_overshoot_percent(overshoot_percent);`: Converts a percent overshoot to the damping ratio of the second-order response that has it.

```cpp
template<typename T = double>
constexpr T design::damping_ratio_from_overshoot_percent(T overshoot_percent);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `overshoot_percent` | `T` | Overshoot of a step response in percent, at least 0 and below 100: 10 for 10 %. |

## Output arguments

Damping ratio ζ: 1 for an overshoot of 0 or less, and the value at 99.9 % for one of 100 % or more. An overshoot that is not finite gives 0, which the rules refuse.

## Algorithm

With the overshoot $M$ as a fraction,

$$
M = e^{-\pi\zeta/\sqrt{1 - \zeta^2}}
   \quad\Longleftrightarrow\quad
   \zeta = \frac{-\ln M}{\sqrt{\pi^2 + \ln^2 M}} .
$$
