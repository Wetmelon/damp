# Grid-tied converter — model note

Teaching notes for [`grid_sync_controller.hpp`](grid_sync_controller.hpp): a three-phase converter that puts a current into the grid in phase with the grid's voltage. A PLL gives the grid's phase, the Park transform puts the currents in the grid's frame, where they are constants, and a PI on each axis holds them.

---

## Nameplate (as in the example)

| Quantity | Code | Value |
| -------- | ---- | ----- |
| Grid frequency, nominal | `kGridHz` | 50 Hz |
| Phase voltage peak $`V`$ | `kGridPeak` | 325 V (230 V rms) |
| Filter inductance $`L`$ | `kL` | 5 mH a phase |
| Filter resistance $`R`$ | `kR` | 0.1 Ω |
| Sample time $`T_s`$ | `kTs` | 0.1 ms (10 kHz) |
| Command delay | `kCommandDelay` | $`1.5\,T_s`$ |
| PLL natural frequency $`\omega_n`$, damping $`\zeta`$ | `kPllWn`, 0.707 | $`2\pi\cdot 10`$ rad/s |
| Current loop bandwidth $`\omega_c`$ | `kWc` | $`2\pi\cdot 300`$ rad/s |

Objects:

- `kPll = design::pll({.frequency, .omega_n, .damping_ratio}, kTs, design::FrequencyLimits{.lower = 45, .upper = 55})`, deployed as `Law<kPll, float>`, a `ThreePhasePLL` on the design's constants.
- `kCurrentPi = design::pid(TransferFunction{.num = {1}, .den = {L, R}}, kTs, design::Poles{−ωc, −R/L}, design::ActuatorLimits{.lower = -100, .upper = 100})`, deployed as `Law<kCurrentPi, float>` on each axis.
- `GridCurrentLoop::step(v_abc, i_abc, i_ref)`, the tick, in float.

---

## The plant

Each phase's inductor sits between the bridge's voltage $`v`$ and the grid's $`e`$. In the stationary frame,

```math
L\,\frac{d i_{\alpha\beta}}{dt} = v_{\alpha\beta} - e_{\alpha\beta} - R\,i_{\alpha\beta}.
```

In the frame of the grid's voltage, turning at $`\omega`$, the same equations couple the axes:

```math
L\,\frac{d i_d}{dt} = v_d - e_d - R\,i_d + \omega L\,i_q, \qquad
L\,\frac{d i_q}{dt} = v_q - e_q - R\,i_q - \omega L\,i_d.
```

Locked, $`e_d = V`$ and $`e_q = 0`$, and a current with $`i_q = 0`$ is in phase with the voltage: it carries active power alone.

## The PLL

`design::pll` sets the loop filter's PI from $`\omega_n`$ and $`\zeta`$. The loop settles in about $`4.6/(\zeta\omega_n) = 0.1`$ s, slow enough to pass over the grid's harmonics. A step returns the phase of the sample it takes, a `TurnPhase`, which `clarke_park_transform` takes as it is. The tick turns the voltages and the currents of that sample into the grid's frame with it.

## The current loop

Each axis is $`1/(Ls + R)`$ once the tick feeds forward the grid's voltage $`e_{dq}`$, measured in the same frame, and the coupling $`\mp\omega L\,i`$. A PI with its closed-loop poles at $`-\omega_c`$ and $`-R/L`$ cancels the pole at $`-R/L`$. Its gains are about $`K_p = \omega_c L`$ and $`K_i = \omega_c R`$, and `Poles` computes them on the filter held over $`T_s`$:

```math
\frac{i}{i_\mathrm{ref}} = \frac{\omega_c}{s + \omega_c},
```

which reaches 98 % in $`\ln 50/\omega_c = 2.1`$ ms. The PI's own share of the command is held to ±100 V, and its integral with it.

## The command delay

The tick samples at $`t_k`$, and its command is loaded into the PWM for the next period, $`[t_{k+1}, t_{k+2})`$. The bridge makes it there, on average at the period's middle, $`1.5\,T_s`$ after the sample. In that time the grid's frame turns by $`1.5\,\omega T_s`$, 2.7° at 50 Hz and 10 kHz. The tick rotates its command back into phase voltages at `pll.phase_after(kCommandDelay)`, the phase there, so the voltage it asks for is the voltage the inductors see. At $`\omega_c`$ the delay still costs $`1.5\,\omega_c T_s`$ = 16° of phase margin, which the choice of $`\omega_c`$ leaves room for.

A PLL whose step returned the next sample's phase, one period's turn ahead (1.8° at 50.3 Hz), would put the currents in a frame that far off: 0.32 A of reactive current at 10 A, which the SIL's power-factor check would catch.

---

## The SIL

The simulated plant is the model above, integrated exactly over 20 steps a period, the bridge's voltage held over the period and the grid's evaluated at each step. The scenario:

| Time | Event |
| ---- | ----- |
| 0 | The grid at 50.3 Hz, 40° from where the PLL starts; no current asked |
| 0.2 s | $`i_{d,\mathrm{ref}}`$ steps from 0 to 10 A |
| 0.4 s | The grid's phase jumps by 20° |
| 0.7 s | End |

The SIL measures the current in the grid's own frame, from the true phase, and fails when:

- the PLL's frequency is more than 1 mHz off the grid's at the end;
- locked (from 0.2 s, and from 0.2 s after the jump), the PLL's phase is more than 1e-3 rad off the sample's;
- the current takes more than 3 ms to reach 98 % of its step, or overshoots it by more than 5 %;
- before the jump and at the end, the current is more than 0.02 A off 10 A in phase with the voltage;
- the jump moves the current to twice its size or more.

Output of a run:

```text
  PLL: phase error 1.50e-04 rad when the current steps, worst 1.49e-04 rad while locked; f = 50.3000 Hz at the end
  Current step to 10 A: 98 % in 1.50 ms, peak 10.00 A
  Before the jump: id = 10.000 A, iq = 0.000 A (power factor 1.00000)
  After a 20 deg jump: peak |i| = 10.59 A; at the end id = 10.000 A, iq = -0.000 A
```

The sampled loop with its delay rises a little faster than the continuous one, 1.5 ms against 2.1 ms, and does not overshoot at this $`\omega_c`$.

## Files

| File | What it holds |
| ---- | ------------- |
| `inc/damp/filters/pll.hpp` | `design::pll`, `ThreePhasePLL`, `phase_after` |
| `inc/damp/math/transforms.hpp` | `clarke_park_transform`, `inverse_park_clarke_transform` |
| `inc/damp/math/turns.hpp` | `TurnPhase` |
| `inc/damp/design/pid_design.hpp` | `design::pid`, `Poles` |
