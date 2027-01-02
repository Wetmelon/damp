# design::actuator_map

Puts the inverse of an actuator's dead zone, of its curve, or of both after a law.

Header <damp/controllers/actuator_map.hpp>, Category Cascade control

## Overview

The law asks in its own unit, such as a flow or a force, and the tick returns the actuator's command, such as a coil current or a duty, so the law sees an actuator with a gain of 1. The limits are the actuator's, in its own unit. When one holds the command, the law is told what the actuator gives there, in the law's unit, so its integral does not wind up.

## Example

```cpp
constexpr double kTs = 1e-2;
constexpr auto   kFlow = design::pid(design::Parallel{.Kp = 4.0, .Ki = 10.0}, kTs); // asks for a flow [L/min]
constexpr auto   kValve = design::actuator_map(kFlow,
                                               design::ActuatorCurve{.command = {-1.0, -0.5, 0.0, 0.5, 1.0}, .output = {-30.0, -10.0, 0.0, 10.0, 30.0}},
                                               design::DeadZone{.lower = -0.2, .upper = 0.2},
                                               design::ActuatorLimits{.lower = -1.1, .upper = 1.1}); // the coil's current [A]

static constinit Law<kValve, float> valve; // the law, the curve, and the limits are constants of the type
float amps = valve.step(r, y);             // each period: the PID, the inverse, the clamp

// An LQI of two actuators: a curve and a dead zone on the first, a dead zone alone on the second
constexpr auto kValves = design::actuator_map(kLqi, design::per_channel(kCurve, design::Through{}), design::per_channel(kZone, kOtherZone),
                                              design::ActuatorLimits{.lower = {-1.1, -2.0}, .upper = {1.1, 2.0}});
```

## Description

- `design::actuator_map(law, opts...);`: Designs a law that commands an actuator through the inverse of its dead zone and its gain curve, inside the actuator's own limits.

```cpp
template<typename LawDesign, typename... Opts>
constexpr auto design::actuator_map(const LawDesign& law, const Opts&... opts);
```

The law is any SISO law, an LQ law, an MPC, or a law with a filter, a feedforward, or terms beside it. On one with several commands, list a curve, a dead zone, or both for each with `design::per_channel`, and `design::Through{}` where an actuator has none. Put the map last: a filter or an added term after it would work in the actuator's unit, across the curve, and `design::series`, `design::augment`, and `design::feedforward` refuse such a law.

The design of the law does not see the actuator. Where the curve and the edges are exact there is nothing to see. Where they are off, the loop gain is off by the ratio of the slopes, the real curve's over the given one's, at the point the actuator works at: leave that much gain margin. A plant whose own gain varies over its range takes `design::schedule`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `law` | `LawDesign` | The design of the law. |
| `opts` | `Opts...` | Trailing options, under Options, and a curve or a dead zone among them. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::actuator_map

The actuator's, in its own unit, dead zone included. Give them here and not to the law. An MPC plans over limits of its own, in its unit, so give it both.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::actuator_map

The actuator's, in its own unit per second. A step across a dead zone takes time under them.

Read more about ActuatorRateLimits →

### Actuator

- `ActuatorCurve`: Gives the curve of an actuator whose gain varies: what it does, in the law's unit, at each of its own commands.

#### On design::actuator_map

Give it, a `DeadZone`, or both. With both, the curve's commands are counted from the dead zone's edges: a valve that opens at 0.2 A and is fully open at 1.2 A has a curve that ends at 1.0 A. On a law with several commands, give a `design::per_channel` of them, one for each.

Read more about ActuatorCurve →

- `DeadZone`: Gives the edges of an actuator's dead zone, the commands around 0 that do not move it.

#### On design::actuator_map

Without a curve, the law asks in the actuator's unit already, past the dead zone. On a law with several commands, give a `design::per_channel` of them, one for each.

Read more about DeadZone →

It takes no `Require`: one on the law's own design covers the loop that runs, where the curve and the edges are the actuator's. Ask it for a `.gain_margin_db` that covers what they are off by.

## Output arguments

An `ActuatorMapResult`, which holds the law's design, the inverse, and the limits.

- `ActuatorMapResult`: Holds a law's design, the actuator's inverse after it, and the actuator's limits, checked together.

It deploys as a `Law`, as the law's design does. A loop that reads the law alone, such as `design::loop_margins(plant, res.law)`, takes `law`.

| Member | Meaning |
| --- | --- |
| `law` | The law's design. |
| `map` | The actuator: `command_for`(v), its inverse, and `output_at`(u), itself, or one for each command. |
| `limits` | The actuator's limits, in its own unit. |
| `Ts` | [s] The sample period. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `part<I>();`: The law's design, part 0.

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

The result runs as `ActuatorMap`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | The curve's commands do not increase strictly, its outputs are not strictly monotonic, a limit is past the curve's ends, a dead zone does not hold 0, a limit is not a box, or a number is not finite. |

## Algorithm

With $g$ the curve and $d$ the dead zone, the actuator gives $g(d(u))$. For the law's $v$, held inside the curve's outputs, the command is $u = d^{-1}(g^{-1}(v))$: the points are read with their columns exchanged, so $g(g^{-1}(v)) = v$ to rounding, and the dead zone's edge is added. Where the command that went out, $u_s$, is another one, the law is told that the plant received $g(d(u_s))$.

## References

- "Adaptive Control of Systems with Actuator and Sensor Nonlinearities" (Tao & Kokotović, 1996): the inverse of a dead zone ahead of the actuator

## Examples

proportional_valve

Hydraulic cylinder on a proportional valve — an LQGI that asks for a flow, then the inverse of the valve's dead zone and curve, within the coil's current limit
