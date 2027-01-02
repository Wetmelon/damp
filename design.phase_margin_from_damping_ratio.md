# design::phase_margin_from_damping_ratio

Converts the damping ratio you want of the closed loop to a phase margin, for a rule that takes one, such as `design::LoopShape`.

Header <damp/design/pid_design.hpp>, Category Single-loop control

## Overview

It is exact for the standard second-order loop, and an approximation for a loop dominated by one pair of poles.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr double zeta = design::damping_ratio_from_overshoot_percent(10.0); // 0.59
constexpr double pm = design::phase_margin_from_damping_ratio(zeta);        // 58.6 degrees
// plant: a continuous SISO StateSpace, its loop crossing at 40 rad/s with that margin
constexpr auto kPid = design::pid(plant, kTs, design::LoopShape{.crossover = 40.0, .phase_margin = pm});
```

## Description

- `design::phase_margin_from_damping_ratio(damping_ratio);`: Converts a damping ratio to the phase margin of the second-order loop that has it.

```cpp
template<typename T = double>
constexpr T design::phase_margin_from_damping_ratio(T damping_ratio);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `damping_ratio` | `T` | Damping ratio ζ, finite and positive. |

## Output arguments

Phase margin [degrees], below 90. A ζ that is not finite and positive gives 0, which the rules refuse.

## Algorithm

For the open loop $L(s) = \omega_n^2 / (s(s + 2\zeta\omega_n))$,

$$
\mathrm{PM} = \arctan \frac{2\zeta}{\sqrt{\sqrt{1 + 4\zeta^4} - 2\zeta^2}} .
$$

The difference under the root is computed as $1/(\sqrt{1 + 4\zeta^4} + 2\zeta^2)$, which loses no digits at a large $\zeta$.
