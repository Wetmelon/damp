# ActuatorCurve

Gives the curve of an actuator whose gain varies: what it does, in the law's unit, at each of its own commands.

Header <damp/controllers/actuator_map.hpp>, Kind design::kind::ActuatorCurve, Category Actuators

## Description

Use it on `design::actuator_map` for a valve's flow against its coil current, a fan's thrust against its duty, or a heater's power against its firing angle. Take the points from the data sheet or a bench test. Between them the curve is a straight line, and past its ends the actuator is not commanded.

The commands increase strictly. The outputs increase strictly too, or decrease strictly, as those of a normally open valve do: the law then asks for a flow as before, and the command falls as it rises. A flat piece has no inverse. Where it is a dead zone around 0, leave it out of the curve, count `.command` from its edges, and give the edges as a `DeadZone`.

The number of points comes from the braces, the same in both, two at least. A law with several commands takes a `design::per_channel` of curves, one for each actuator.

```cpp
constexpr design::ActuatorCurve kValve{.command = {0.0, 0.4, 0.8, 1.2}, .output = {0.0, 8.0, 21.0, 30.0}}; // [A], [L/min]
```

## Fields

```cpp
design::ActuatorCurve{.command = {…}, .output = {…}}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.command` | `T[N]` | The actuator's commands, in its own unit, strictly increasing. |
| `.output` | `T[N]` | What it gives at each, in the law's unit, strictly increasing or strictly decreasing. |

## Designs

- `design::actuator_map`

Give it, a `DeadZone`, or both. With both, the curve's commands are counted from the dead zone's edges: a valve that opens at 0.2 A and is fully open at 1.2 A has a curve that ends at 1.0 A. On a law with several commands, give a `design::per_channel` of them, one for each.
