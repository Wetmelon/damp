# Boost converter — model note

Teaching notes for [`boost_controller.hpp`](boost_controller.hpp) and [`boost_sil.cpp`](boost_sil.cpp): a converter from a 12 V battery to 24 V, with a voltage loop that commands the inductor's current and a current loop that commands the voltage across it.

---

## Nameplate (as in the example)

| Quantity | Code | Value |
| -------- | ---- | ----- |
| Output $`v_o`$ | `kVout` | 24 V, 5 A at full load (4.8 Ω) |
| Input $`V_{in}`$ | `kVinLeast`, `kConverter.v_in`, `kVinMost` | 9 V, 12 V, and 16 V |
| Inductance $`L`$, output capacitance $`C`$ | `kConverter` | 10 µH, 470 µF |
| Current limit | `kAmps` | 18 A, average in the inductor |
| PWM and sample period $`T_s`$ | `kTs` | 5 µs (200 kHz) |
| Duty limits | `kMap` | 0 to 0.85 |

---

## The current loop

The switch ties the inductor's other end to ground for $`d`$ of the period, and the rectifier ties it to the output for the rest. Averaged over a period,

```math
L\,\dot i_L = V_{in} - (1-d)\,v_o, \qquad C\,\dot v_o = (1-d)\,i_L - v_o/R .
```

The duty multiplies a state, so the plant changes with the input, the output, and the load. `power::BoostMap` takes that out. The law commands the average voltage $`v`$ across the inductor, and the map gives the duty that applies it, from the two voltages it reads in the same tick:

```math
d = 1 - \frac{V_{in} - v}{v_o}.
```

What is left for the current loop is $`\dot i_L = v/L`$ at every input, output, and load. `kCurrent` is a PI on it with a crossover of 80 000 rad/s, a sixteenth of the switching frequency. The timer loads each duty a period after its sample, and `design::InputDelay{kTs}` counts that wait.

## The voltage loop

Its command is the current, so its `ActuatorLimits` are the current's limits. Its plant is the whole converter behind the map, with the current loop closed: `design::close_loop` on the linearization gives it. `current_controlled(converter)` does both for an input and a load.

More current needs a longer duty, which first takes current away from the output. So this plant has a right-half-plane zero, at

```math
\omega_z = (1-d)^2\,\frac{R}{L},
```

which is lowest at the least input and at full load: 67 500 rad/s at 9 V. The loop's gain goes with $`1-d = V_{in}/v_o`$, so it is highest at 16 V, where the zero is at 213 000 rad/s. `kVoltage` is designed at 9 V and full load, and the SIL checks it at the corners:

| Input | Load | Phase margin | Gain margin | Crossover |
| ----- | ---- | ------------ | ----------- | --------- |
| 9 V | 100 % | 60° | 15.0 dB | 8 000 rad/s |
| 9 V | 10 % | 60° | 21.5 dB | 7 990 rad/s |
| 12 V | 100 % | 64° | 15.3 dB | 10 400 rad/s |
| 12 V | 10 % | 64° | 19.5 dB | 10 400 rad/s |
| 16 V | 100 % | 66° | 14.7 dB | 13 600 rad/s |
| 16 V | 10 % | 66° | 17.2 dB | 13 600 rad/s |

## The limits

Two limits can hold the converter, and no integral winds up at either.

- **The current's limit** is the voltage loop's own. In an overload the converter gives the power that 18 A carries, and the output goes to where the load takes it: $`v_o = \sqrt{R\,(V_{in} I - r I^2)}`$, with $`r`$ the resistance in the current's way.
- **The duty's limit** is the map's. At 3 V and a duty of 0.85 the converter cannot hold more than 20 V, so while the output comes down the current does not follow its command. `pwm.v_sat` is the voltage that the duty does apply, and `loops.back_calculate(pwm.v_sat)` tells both loops. Without that line the current goes to 31 A when the input is back, in place of 22.5 A.

A step of the input is across the inductor until the duty follows it, a period later: 9 V over 5 µs put 4.5 A into 10 µH. No loop can prevent that. A filter at the input can, and the SIL has none.

An output below the input is charged through the rectifier, which no duty controls. Limit that inrush another way.

---

## The SIL

The circuit is integrated from one edge of the PWM to the next (`sim::simulate_pwm_period`), with 10 mΩ and a dead time of 50 ns that the design leaves out. Each period samples the current and the voltages at its start, through a 12-bit ADC, and runs the duty that the tick before gave. The start of a period is the middle of the rectifier's interval, where the ripple of 3 A crosses its average: `boost_ripple.html` shows it.

| Time | Event |
| ---- | ----- |
| 0 | The output at 12 V, through the rectifier, into full load |
| 4 and 7 ms | The load to 10 %, and back |
| 10 to 13 ms | An overload, 1.8 Ω |
| 16 to 24 ms | The input at 3 V |
| 28 ms | End |

Output of a run:

```text
from 12 V into full load: within 2 % after 0.73 ms, 24.28 V at most
full load to 10 %: 0.72 V off at most, back within 2 % after 345 us
10 % to full load: 0.72 V off at most, back within 2 % after 325 us
overload, 1.8 ohm: 19.56 V at the current limit (power balance: 19.57 V), 24.17 V at most after it
input down to 3 V: the duty at its limit for 1.21 ms, then 15.60 V at the current limit (power balance: 15.61 V), 24.14 V at most after it, and within 2 % after 0.58 ms
average current: within 0.04 A of its limit in both, and 22.5 A at most, as the input comes back
```

## Other DC-DC converters

The same two designs serve a buck, a buck-boost, a four-switch buck-boost, a Ćuk, a SEPIC, and a Zeta. Change `power::BoostModel` and `power::BoostMap` for the converter's own, from the table of [DC-DC converters](https://wetmelon.github.io/damp/topic.dc-dc-converters.html), and run the current loop on the first inductor's current where there are two.

## Files

| File | What it holds |
| ---- | ------------- |
| `inc/damp/power/boost.hpp` | `BoostModel`, `BoostMap` |
| `inc/damp/design/pid_design.hpp`, `inc/damp/design/close_loop.hpp`, `inc/damp/controllers/cascade.hpp` | `design::pid`, `design::close_loop`, `design::cascade` |
| `inc/damp/simulation/pwm_period.hpp` | `sim::simulate_pwm_period` |
