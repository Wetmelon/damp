# Relay autotune into a PI — the test, the design, and its cost

Teaching notes for [`relay_autotune_controller.hpp`](relay_autotune_controller.hpp) / [`relay_autotune_sil.cpp`](relay_autotune_sil.cpp).

A process held at its operating point on a PI designed at compile time from the datasheet, a relay test in place of the PI at commissioning, and the same design call on the point the test measured, installed in the running loop with `set_gains(res)`.

---

## Nameplate

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`T_s`$ | `kTs` | $`0.05`$ s | Loop period (20 Hz) |
| $`r_{op}`$ | `kSetpoint` | $`40`$ °C | The operating point: where the loop holds the process, and the relay oscillates about |
| $`u_{op}`$ | `kBias` | $`10`$ % | The heater's command that holds it there |
| $`d^+`$, $`d^-`$ | `kRelayUp`, `kRelayDown` | $`3`$ %, $`2`$ % | The relay's steps above and below the bias |
| $`\varepsilon`$ | `kHysteresis` | $`0.02`$ °C | The band about the setpoint the relay ignores |
| $`K_u`$, $`T_u`$, $`K_s`$ | `kDatasheet` | $`4`$ % per °C, $`10.88`$ s, $`2`$ °C per % | The datasheet's process |
| | `kMargins` | $`45°`$, $`6`$ s, $`1.6`$ | The smallest phase margin and delay margin, and the largest $`M_s`$, of every unit's loop |

---

## The relay test

The relay commands $`u_{op} + d^+`$ while the reading is below $`r_{op} - \varepsilon`$ and $`u_{op} - d^-`$ while it is above $`r_{op} + \varepsilon`$. A process whose phase reaches $`-180°`$ settles into a limit cycle at about that frequency, the ultimate frequency $`\omega_u`$. Its period is the ultimate period, and the describing function of the relay gives the ultimate gain from the cycle's amplitude $`a`$, with $`d = \sqrt{d^+ d^-}`$:

```math
T_u = \frac{2\pi}{\omega_u}, \qquad K_u = \frac{4d}{\pi\sqrt{a^2 - \varepsilon^2}}
```

$`K_u`$ reads the relay's first harmonic alone; the harmonics the process lets through make it 15 to 25 % off on a low-order process, and the hysteresis delays each switch a little, which lengthens $`T_u`$.

The two steps are unequal, so the heater's mean command over a cycle is off the bias, and so is the mean reading. Their ratio is the static gain $`K_s`$, which `AMIGO` needs. The test keeps running sums, and no record of samples.

---

## The process (SIL)

Three equal lags from the heater to the reading, above the ambient:

```math
P(s) = \frac{K}{(\tau s + 1)^3}, \qquad K = 2 \text{ °C per \%}
```

Its phase is $`-180°`$ at $`\omega_u = \sqrt 3/\tau`$, where $`|P| = K/8`$:

```math
T_u = \frac{2\pi\tau}{\sqrt 3}, \qquad K_u = \frac{8}{K} = 4 \text{ \% per °C}
```

The datasheet says $`\tau = 3`$ s. The SIL runs two units, each at rest at the operating point:

| Unit | $`T_u`$ | $`T_u`$ measured | $`K_u`$ measured | $`K_s`$ measured |
| ---- | ------- | ---------------- | ---------------- | ---------------- |
| $`\tau = 2`$ s | $`7.26`$ s | $`7.70`$ s | $`3.50`$ | $`1.92`$ |
| $`\tau = 1`$ s | $`3.63`$ s | $`3.90`$ s | $`3.45`$ | $`1.98`$ |

---

## The PI

`tuned_pi` is the one design call, `design::pid(process, kTs, design::AMIGO{}, …)`. The compiler runs it on `kDatasheet`, and the unit runs it on what its relay test measured. `AMIGO` finds the first-order-plus-dead-time process with that static gain and ultimate point:

```math
\tau_1 = \frac{\sqrt{(K_s K_u)^2 - 1}}{\omega_u}, \qquad L = \frac{\pi - \arctan(\omega_u \tau_1)}{\omega_u}
```

It then tunes a PI on it by Åström and Hägglund's rule. The options:

- `kHeater` keeps the heater in 0 to 100 %.
- `kPoint` is the point the test ran at, so the law's command and limits are absolute and it commands $`u_{op}`$ at the point.
- `kMargins`, a `Require`, refuses a PI whose loop on that process has less than the margins given. On the device a refusal is a status, `margins_not_met`. For the datasheet's design it is a `static_assert` in the SIL, which fails the build. It is not in the header, because the check takes 4 to 6 million of clang's constexpr steps, and its default limit is 1 million.

`HeaterLoop::step` calls `pi_.set_gains(res)` on the tick the test is done, then `pi_.track(out.u, r, y)`. A refused design changes nothing, and the PI keeps the gains it had. `track` comes after the gains, so the first command continues from the relay's last one on whichever gains the PI has.

| | Phase margin | Delay margin | $`M_s`$ | Runs on | 2 % settling of a 5 °C step |
| - | ----------- | ------------ | ------- | ------- | --------------------------- |
| Datasheet's design | $`68°`$ | $`13.2`$ s | $`1.26`$ | | |
| Unit of $`\tau = 2`$ s | $`70°`$ | $`10.3`$ s | $`1.25`$ | its own gains | $`35`$ s ($`55`$ s on the datasheet's) |
| Unit of $`\tau = 1`$ s | $`70°`$ | $`5.1`$ s, refused | $`1.25`$ | the datasheet's gains | $`61`$ s |

The margins are those of the process the rule assumes, not of the unit itself. In both runs the PI takes the heater back within 0.05 % of the relay's last command.

---

## What it costs on the device

These are estimates from the compiled code, not measurements on a board. Each row is the design and `set_gains` in `float`, for a Cortex-M4F with `arm-none-eabi-g++` 14.2.1.

| Design on the device | Level | Flash | Instructions in flash | Stack | Instructions executed |
| -------------------- | ----- | ----- | --------------------- | ----- | --------------------- |
| This example's PI, `tuned_pi(process)` | `-O2` | 3.3 kB | 981 | 0.43 kB | 1,300 |
| | `-Os` | 3.6 kB | 1,085 | 0.59 kB | 1,800 |
| With the `Require`, `tuned_pi(process, kMargins)` | `-O2` | 24.6 kB | 7,017 | 2.2 kB | 0.98 million |
| | `-Os` | 21.1 kB | 6,197 | 2.1 kB | 1.31 million |
| A PID by `LoopShape` on a second-order plant | `-O2` | 39.1 kB | 11,533 | 1.9 kB | 146,000 |
| | `-Os` | 32.7 kB | 10,099 | 2.0 kB | 151,000 |
| The same PID with a `Require` | `-O2` | 51.0 kB | 15,012 | 2.5 kB | 0.72 million |
| | `-Os` | 40.5 kB | 12,554 | 2.3 kB | 0.89 million |

- **Flash** is the code and constants of a program with only that call in it and no start-up code, the C library's math included, linked with `-Wl,--gc-sections` and newlib-nano (the text column of `arm-none-eabi-size`). An application that already uses some of that code pays less.
- **Stack** is the deepest the stack went in that run.
- **Instructions executed** is a count from one run in an emulator (Unicorn's Cortex-M4): the PI's on the datasheet's process, and the PID's on 5/(s² + 6s + 5) at 10 ms, a crossover of 2 rad/s, and a `Require` of 45°. It is not a cycle count: a division or a square root takes 14 cycles, and flash wait states add to every row.
- The flags are `-mcpu=cortex-m4 -mthumb -mfloat-abi=hard -mfpu=fpv4-sp-d16 -std=c++20 -ffast-math -fno-exceptions -fno-rtti -fno-threadsafe-statics -ffunction-sections -fdata-sections`.

What to take from it:

- The rule alone is a few hundred instructions. It fits in a control tick.
- The margins are most of the cost: the loop is evaluated over a frequency grid, and its stability is counted from the encirclements of −1. About a million instructions is several milliseconds at least on a 168 MHz part. That fits this loop's 50 ms period. In a faster loop, run the design in a background task and hand the result to the tick ([Who owns a law](../../../docs/guide.md#who-owns-a-law)).
- On a small part, leave the `Require` out of the device's call, and check the margins of the gains on the host that commissions the unit.
