# Totem-pole power-factor corrector — model note

Teaching notes for [`totem_pole_pfc_controller.hpp`](totem_pole_pfc_controller.hpp) and [`totem_pole_pfc_sil.cpp`](totem_pole_pfc_sil.cpp): a converter that draws a sine in phase with a 230 V line, and holds a 400 V bus for the converter after it.

---

## Nameplate (as in the example)

| Quantity | Code | Value |
| -------- | ---- | ----- |
| Line | `kLineHz` | 230 V, 50 Hz |
| Bus voltage $`V`$, capacitance $`C`$ | `kVbus`, `kC` | 400 V, 1.2 mF |
| Power | | 3 kW, also from 70 % of the line |
| Inductance $`L`$ | `kL` | 300 µH |
| Current limit, peak | `kAmps` | 28 A |
| PWM and sample period $`T_s`$ | `kTs` | 10 µs (100 kHz) |
| Bus loop's period | `kTb` | 1 ms |

---

## The current loop

The inductor runs from the line to the middle of a fast leg, which switches at 100 kHz. The neutral goes to a slow leg, which switches with the line. So each half-cycle is a boost converter, without the two diodes of a bridge in the current's way. `power::TotemPoleMap` turns the average voltage across the inductor into the duties of both legs, and keeps every sign over the whole cycle. The current loop's plant is then $`\dot i = v/L`$ all along, and `kCurrent` is a PI on it, with the period that the timer waits to load a duty.

## The current's reference

The bus loop commands a power $`P`$. With $`\hat V`$ the line's peak, the current that carries it is

```math
i_{ref} = \frac{2P}{\hat V}\,\cos\hat\theta,
```

where $`\hat\theta`$ is the phase of `kPll`, a `design::pll` with a `design::SinglePhase`. Multiplying by the line's own reading, $`i_{ref} = P\,v_{ac}/V_{rms}^2`$, is simpler, and puts the line's harmonics into the current. The simulated line has 3 % of fifth harmonic, and the current has 0.6 % of everything.

$`\hat V`$ comes from the mean square of the line over a half-cycle. In a sag it falls, and the same power then asks for more current.

## The bus loop

The energy in the bus changes with the power in, less the power out:

```math
C\,V\,\dot v = P - P_{load} \quad\Rightarrow\quad \frac{v}{P} = \frac{1}{C V s}.
```

With a power as the command this plant is the same at every line voltage. If the command is the current's peak, or a conductance, the line's voltage is in the plant as well, and a loop tuned without it has a gain that is wrong by that factor.

The power of a single phase pulses, $`P\,(1 + \cos 2\omega t)`$, and the bus with it, by $`P/(2\omega C V) = 10`$ V at 3 kW. In the command this ripple would become a third harmonic of the current. So the bus is read through `kNotch` at 100 Hz, and `kBus` is designed with the notch in its loop (`design::MeasurementFilter`). It crosses over at 100 rad/s, with 55° of phase margin and 24 dB of gain margin. Without the notch in the tick, the SIL fails its bands for the power factor and the distortion.

The bus loop's upper limit is the power that the largest current carries at the line's present voltage, $`\hat V \hat I/2`$, and moves with it.

## The crossing

At a crossing the fast leg's duty goes from one end of its range to the other, and the slow leg changes over. If the two are not at the same time, the whole bus is across the inductor. So all four switches are off while the line, as the PLL has it, is within 10 V of 0, 0.1 ms on each side. The current loop starts from 0 in each half-cycle. This is the largest error of the current, 0.6 A of 18.5 A, and `totem_pole_pfc_line.html` shows it.

The boost switch's duty is close to 1 there, and the map's upper limit is 0.99: below 1 % of the bus, 4 V of the line, nothing drives the current up.

## The start-up

With every switch off, the diodes of the two legs are a bridge rectifier, and the bus charges to the line's peak whatever the firmware does. A resistor of 22 Ω holds that current to 13 A. `Corrector` closes the relay across it when two things hold:

- the bus is at 98 % of the line's peak;
- the PLL's line and the line itself agree to 10 % for a half-cycle.

Then it waits 20 ms for the contact, starts to switch, and ramps the bus's reference to 400 V at 1 V/ms. The last 2 % and the line's harmonic pass through the diodes as the relay closes: 27 A for a moment. A bus that is charged already, as after a short loss of the line, waits for the PLL alone.

The load has to stay off until `ready()`. A converter that takes its power from a bus at 50 V takes a large current.

---

## The SIL

The circuit is integrated from one edge of the PWM to the next (`sim::simulate_pwm_period`): both legs with their diodes, a dead time of 80 ns, 60 mΩ, and a load of constant power. The line is at 49.8 Hz, where the design has 50 Hz. Each period samples at its start, through a 12-bit ADC, and runs the duties that the tick before gave.

Output of a run:

```text
from an empty bus: 13 A at most through the charging resistor, 27 A as the relay closes after 0.35 s, at 400 V after 0.43 s, 7 V past it
from a bus at 380 V: at 400 V after 0.12 s, 5 V past it, 3 A at most

   line   | power factor | current's distortion | its phase | largest error of the current
   3010 W |       0.9995 |                0.6 % |  0.08 deg | 0.59 A, of 18.5 A peak
   1499 W |       0.9994 |                0.9 % |  0.10 deg | 0.31 A, of 9.2 A peak
    300 W |       0.9989 |                3.6 % |  0.29 deg | 0.18 A, of 1.8 A peak

load 1.5 to 3 kW: the bus 36 V off at most, within 20 V after 38 ms
line down to 70 %, at 3 kW: the bus 17 V off at most, the current 28.0 A at most, and the bus 16 V off as the line is back
load 3 to 0.3 kW: the bus 45 V off at most, within 20 V after 58 ms
```

The distortion is of each PWM period's average, so without the switching ripple, which the line's filter takes. Most of what the power factor is short of 1 is the line's own fifth harmonic, which the current does not follow: $`1/\sqrt{1 + 0.03^2} = 0.9996`$.

The simulation has no line filter and no line impedance. The switches are ideal apart from their dead time and a resistance: the charge of the slow leg's switches, which makes a spike at the crossing of a real one, is not in it.

## Files

| File | What it holds |
| ---- | ------------- |
| `inc/damp/power/totem_pole.hpp` | `TotemPoleMap` |
| `inc/damp/filters/pll.hpp` | `design::pll`, `SinglePhase` |
| `inc/damp/design/pid_design.hpp`, `inc/damp/filters/filters.hpp` | `design::pid`, `design::notch` |
| `inc/damp/simulation/pwm_period.hpp` | `sim::simulate_pwm_period` |
