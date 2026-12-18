# SetpointWeights

Weights the setpoint in a 2-DOF PID's proportional and derivative terms, u = Kp(b·r − y) + I + K_d·d/dt(c·r − y).

Header <damp/design/pid_design.hpp>, Kind design::kind::SetpointWeights, Category Reference and handover

## Description

The weights shape the response to the reference and leave the feedback loop as it is, except with `LoopShape` on a plant, which raises the crossover for them. `b = 0` is an I-P (no proportional kick), and `c = 0` a PI-D (no derivative kick). When you give this option, both weights replace the rule's, and one you leave out is 1. A weight that is not finite is refused with `DesignStatus::invalid_parameter`.

## Fields

```cpp
design::SetpointWeights{.b = …, .c = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.b` | `T` | Proportional term's weight on r; 1 (default) acts on r − y, and 0 is an I-P. |
| `.c` | `T` | Derivative term's weight on r; 1 (default) acts on r − y, and 0 puts the derivative on the measurement alone. |

## Designs

- `design::pid`

Both weights replace the rule's, so `PolePlacement`'s `c = 0` becomes the `c` you give, or 1 if you leave it out. On a plant, `LoopShape` raises the crossover so that the reference response keeps the bandwidth of the 1-DOF design. On an `Ultimate` the weights do not move the crossover.

- `design::smith_predictor`

The primary PID's, as on `design::pid` with `SIMC`, `Parallel`, or `Standard`.

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §4.4 (setpoint weighting)
