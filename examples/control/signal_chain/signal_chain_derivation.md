# Pressure loop — from ADC counts to a valve command

Teaching notes for [`signal_chain_controller.hpp`](signal_chain_controller.hpp) / [`signal_chain_sil.cpp`](signal_chain_sil.cpp). Code numbers match the equations here.

A law is one block of a control tick. This example shows the ones around it: `PressureLoop::step(r, counts)` takes the ADC's reading and returns the valve's command, and the sketch and the SIL call that one function.

```mermaid
flowchart LR
    A[ADC counts] --> B[AnalogInput: bar, wire fault]
    B --> C[LowPass, 5 Hz]
    C --> D[PI, clamp and slew limit inside]
    D --> E[inverse_deadband, 10 %]
    E --> F[valve command, %]
```

| Block | Type | What it does here |
| ----- | ---- | ----------------- |
| Scaling and fault bands | `io::AnalogInput` | 0.5 to 4.5 V is 0 to 10 bar; under 0.25 V or over 4.75 V is a broken or a shorted wire |
| Filter | `Law<kSmooth, float>` | First-order low-pass at `kCutoff` |
| Law | `Law<kPressurePi, float>` | PI, with the valve's range and slew rate as its own limits |
| Dead zone | `inverse_deadband` | Adds the valve's overlap in the command's direction |

---

## The filter is part of the plant

A first-order low-pass at $`f_c`$ lags by $`1/(2\pi f_c) = 32`$ ms at frequencies well under $`f_c`$. The plant's time constant is 0.5 s, so the PI sees that lag as dead time:

```math
L' = L + \frac{1}{2\pi f_c} = 0.02 + 0.032 = 0.052 \text{ s}
```

The design adds it to the `FOPDT`'s `.L`: `design::MeasurementFilter{kSmooth}` gives it the low-pass that the tick runs, so a change of `kCutoff` changes the filter and the gains together. SIMC then gives, with $`\theta = T_s/2`$ for the hold, which the design adds too,

```math
K_p = \frac{\tau}{K(\tau_c + L' + \theta)} = \frac{0.5}{0.1 \cdot 0.207} = 24.2 \text{ \%/bar}, \qquad T_i = \tau
```

## The limits belong to the law

The clamp and the slew limit are the design's `ActuatorLimits` and `ActuatorRateLimits`. The law's integral holds against both, so no `SlewLimiter` or clamp follows it. The overlap is the one block after the law. It moves the command by up to 10 % away from 0, so the law's limits are ±90 % and the valve's command stays within ±100 %.

## A broken wire

While the reading is in a fault band, the tick centers the valve and calls `law_.track(0, r, y)`, which tells the law that 0 is what the plant received. The integral then does not wind up on a reading that is not the pressure, and the law starts again from 0 when the wire is repaired.

---

## What the SIL checks

- The pressure holds within 50 mbar of the reference, with 3 counts (9 mbar) of noise on the reading.
- Taking the overlap's compensation off makes the integral of the error at least 5 % larger. The PI's integral has to cross the overlap by itself at each step.
- The command moves no faster than 400 %/s.
- The fault is reported on every tick with the wire open and on no other, and the valve is centered on each.
- The pressure overshoots by less than 10 % after the repair.
