# Relay autotune into a PID — the test and the design

Teaching notes for [`relay_autotune_controller.hpp`](relay_autotune_controller.hpp) / [`relay_autotune_sil.cpp`](relay_autotune_sil.cpp).

A process held at its operating point, a relay test in place of its controller there, and a PID designed on the point the test measured, installed in the running loop with `pid.set_gains(res)`.

---

## Nameplate

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`T_s`$ | `kTs` | $`0.05`$ s | Loop period (20 Hz) |
| $`r_{op}`$ | `kSetpoint` | $`40`$ °C | The operating point: where the loop holds the process, and the relay oscillates about |
| $`u_{op}`$ | `kBias` | $`10`$ % | The heater's command that holds it there |
| $`d`$ | `kRelay` | $`2`$ % | The relay's step above and below the bias |
| $`\varepsilon`$ | `kHysteresis` | $`0.02`$ °C | The band about the setpoint the relay ignores |

The test is `design::relay_test({.amplitude = kRelay, .hysteresis = kHysteresis}, kTs, …)` with the operating point, the heater's range, and a timeout of 90 s among its options.

---

## The relay test

The relay commands $`u_{op} + d`$ while the reading is below $`r_{op} - \varepsilon`$ and $`u_{op} - d`$ while it is above $`r_{op} + \varepsilon`$. A process whose phase reaches $`-180°`$ settles into a limit cycle at about that frequency, the ultimate frequency $`\omega_u`$. Its period is the ultimate period, and the describing function of the relay gives the ultimate gain from the cycle's amplitude $`a`$:

```math
T_u = \frac{2\pi}{\omega_u}, \qquad K_u = \frac{4d}{\pi\sqrt{a^2 - \varepsilon^2}}
```

$`K_u`$ reads the relay's first harmonic alone; the harmonics the process lets through make it 15 to 25 % off on a low-order process, and the hysteresis delays each switch a little, which lengthens $`T_u`$.

---

## The process (SIL)

Three equal lags from the heater to the reading, above the ambient:

```math
P(s) = \frac{K}{(\tau s + 1)^3}, \qquad K = 2 \text{ °C per \%}, \quad \tau = 2 \text{ s}
```

Its phase is $`-180°`$ at $`\omega_u = \sqrt 3/\tau = 0.866`$ rad/s, where $`|P| = K/8`$:

```math
T_u = \frac{2\pi\tau}{\sqrt 3} = 7.26 \text{ s}, \qquad K_u = \frac{8}{K} = 4 \text{ \% per °C}
```

The SIL starts it at rest at the operating point, $`x = K u_{op}`$ in each lag. The test measures $`T_u = 7.60`$ s and $`K_u = 3.63`$, within the bands the SIL checks (10 % and 20 %).

---

## The PID

`design::pid(design::Ultimate{.Ku, .Tu}, kTs, design::LoopShape{.phase_margin = 45.0f}, …)` moves the measured point $`P(j\omega_u) = -1/K_u`$ onto the unit circle at $`-180° + 45°`$ with a PID whose $`T_i = 4T_d`$ (Åström and Hägglund's phase-margin design). The options:

- `ActuatorLimits` keeps the heater in 0 to 100 %;
- `SetpointWeights{.b = 1, .c = 0}` puts the derivative on the reading alone, so a setpoint step gives it no kick;
- `OperatingPoint{.u = {kBias}, .y = {kSetpoint}}` is the point the test ran at, so the law's command and limits are absolute and it commands $`u_{op}`$ at the point.

The sketch's `TunedPid` starts with no gains; `pid.set_gains(tuned_pid(out))` installs the design, its limits and its period with it, on the tick the test is done. The SIL then steps the setpoint by 5 °C: the response overshoots about 19 % and settles to 2 % in about 16 s, two ultimate periods.
