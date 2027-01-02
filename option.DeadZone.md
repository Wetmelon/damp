# DeadZone

Gives the edges of an actuator's dead zone, the commands around 0 that do not move it.

Header <damp/controllers/actuator_map.hpp>, Kind design::kind::DeadZone, Category Actuators

## Description

Use it on `design::actuator_map` for the overlap of a valve's spool, or a motor's voltage below its static friction. A positive command goes out raised by `.upper`, a negative one lowered by `.lower`, and 0 goes out as 0.

The command then jumps across the zone each time the law's changes sign, which wears an actuator that rests near 0 under a noisy law. A `.step_width` above 0 makes the jump a smooth step, about that wide: within it the actuator gives less than the law asks for. Far from 0 the command comes short of the edge's whole step by about w²/(2x²) of it at x past the edge, w the width: at the end of a curve to 1.0 past an edge at 0.2, with a width of 0.05, 1.19975. The limits are the actuator's all the same, 1.2.

A law with several commands takes a `design::per_channel` of dead zones, one for each actuator.

## Fields

```cpp
design::DeadZone{.lower = …, .upper = …, .step_width = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `T` | The lower edge, in the actuator's unit, ≤ 0 (0 when left out). |
| `.upper` | `T` | The upper edge, in the actuator's unit, ≥ 0 (0 when left out). |
| `.step_width` | `T` | How wide the step across it is, in the actuator's unit (0: a jump). |

## Designs

- `design::actuator_map`

Without a curve, the law asks in the actuator's unit already, past the dead zone. On a law with several commands, give a `design::per_channel` of them, one for each.
