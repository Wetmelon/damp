# LoopShape

Shapes the open loop C·P to cross the unit circle at ωc with a given phase margin.

Header <damp/design/pid_design.hpp>, Kind design::kind::Rule, Category PID rules, gains and models

## Description

On a continuous `StateSpace` or `TransferFunction`, the controller is fitted to the plant's frequency response at `.wc`, with the filter of a `DerivativeFilter` inside the fit, and the loop's delay of an `InputDelay` too, as its exact phase. The loop the firmware runs is then certified: the plant sampled at `Ts` with the delay, closed with the law as its tick computes it. Every pole that the plant's output shows must be inside the unit circle, and a mode it does not show must not grow. Otherwise the design returns `not_stabilizable`, so a crossover near the Nyquist frequency, where the hold and the delay take the margin, is refused.

On a discrete plant, the fit and the certificate are on the sampled law itself, so `.wc` and `.phase_margin` are the sampled loop's.

With `SetpointWeights` other than 1, the crossover is raised so that the reference response keeps the bandwidth of the 1-DOF design. A PID has $T_i = 4 T_d$.

On a relay test's `Ultimate`, the crossover is the ultimate frequency. Leave `.wc` at 0: another value is refused with `invalid_parameter`. The design moves the measured point onto the unit circle at the phase margin, and the setpoint weights do not move the crossover. The loop is not certified, because one point is all of the plant the design has. Use a PD or a PID there: a PI cannot add the lead the point needs, and a P is K_u itself, on the stability boundary.

Note

Compare with MATLAB®'s pidtune(sys, type, wc, pidtuneOptions('PhaseMargin', pm)).

## Fields

```cpp
design::LoopShape{.wc = …, .phase_margin = …, .mode = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.wc` | `T` | Crossover frequency ωc [rad/s], > 0; leave it at 0 (default) on an Ultimate, whose crossover is its ultimate frequency. |
| `.phase_margin` | `T` | Phase margin at the crossover [deg], in (0, 180); default 60. |
| `.mode` | `PIDMode` | Controller mode: P, PI, PD, or PID (default). |

## Designs

- `design::pid` its `rule` argument
