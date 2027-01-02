# LoopShape

Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin.

Header <damp/design/pid_design.hpp>, Kind design::kind::Rule, Category Single-loop control

## Description

The fit is on the loop the firmware runs: the plant sampled at `Ts` by a zero-order hold, with the states of an `InputDelay`, closed with the law as its tick computes it, the filter of a `DerivativeFilter` in it. So `.crossover` and `.phase_margin` come out as asked at any `Ts`. A crossover so near the Nyquist frequency that the hold and the delay leave no margin to give is refused with `not_placeable`, and one at or above 0.99 of it with `invalid_parameter`. The closed loop is then certified: every pole that the plant's output shows must be inside the unit circle, and a mode it does not show must not grow. Otherwise the design returns `not_stabilizable`.

With `SetpointWeights` other than 1, the crossover is raised so that the reference response keeps the bandwidth of the 1-DOF design. A PID has $T_i = 4 T_d$.

On a relay test's `Ultimate`, measured through the hold, the crossover is the ultimate frequency. Leave `.crossover` at 0: another value is refused with `invalid_parameter`. The design moves the measured point onto the unit circle at the phase margin, and the setpoint weights do not move the crossover. The loop is not certified, because one point is all of the plant the design has. Use a PD or a PID there: a PI cannot add the lead the point needs, and a P is K_u itself, on the stability boundary.

On a measured frequency response, the table of a `FrequencyResponseEstimator`, `.crossover` lies between two of the measured frequencies, and the setpoint weights do not move it. The loop is not certified there either, because the design knows the plant at those points alone.

Note

Compare with MATLAB®'s pidtune(sys, type, wc, pidtuneOptions('PhaseMargin', pm)).

## Fields

```cpp
design::LoopShape{.crossover = …, .phase_margin = …, .mode = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.crossover` | `T` | Crossover ωc [rad/s], > 0; leave it at 0 (default) on an Ultimate, whose crossover is its ultimate frequency. |
| `.phase_margin` | `T` | Phase margin at the crossover [deg], in (0, 180); default 60. |
| `.mode` | `PIDMode` | Controller mode: P, PI, PD, or PID (default). |

## Example call

```cpp
constexpr auto kRes = design::pid(plant, kTs, design::LoopShape{.crossover = …, .phase_margin = …, .mode = …});
```

## Designs

- `design::pid` its `rule` argument
