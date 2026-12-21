# Motor speed PI — the model and the rule

Teaching notes for [`pid_controller.hpp`](pid_controller.hpp) / [`pid_sil.cpp`](pid_sil.cpp).
Code numbers match the equations here.

A DC motor's speed from its drive voltage, fitted by a bump test as a first-order-plus-dead-time model, tuned by Skogestad's SIMC rule at compile time, deployed as `static constinit Law<speed_pi, float> law;` and ticked with `law.step(r, y)`.

---

## Nameplate

| Symbol | Code | Value | Meaning |
| ------ | ---- | ----- | ------- |
| $`K`$ | `Motor::K` | $`20`$ rad/s per V | Static gain: the speed a volt holds |
| $`\tau`$ | `Motor::tau` | $`0.2`$ s | Time constant: the rotor's inertia against its back-EMF |
| $`L`$ | `Motor::L` | $`0.02`$ s | Apparent dead time: the driver and the speed estimate |
| $`V_{max}`$ | `Motor::v_max` | $`12`$ V | The supply: the driver's limit either way |
| $`T_s`$ | `Ts` | $`0.01`$ s | Control period (100 Hz) |
| $`\tau_c`$ | `closed_loop_time` | $`0.05`$ s | SIMC's closed-loop time constant |

These are the first row of `kMotors`, the table of hardware variants, and `speed_pi` is the design of the row `kVariant` names. Each row gets its own gains, `speed_pi_of<V>`, from the same call, with $`\tau_c = 2.5 L`$ (`closed_loop_time`).

Replace $`K`$, $`\tau`$ and $`L`$ with your own bump test's: step the voltage, read the speed, and fit the curve (the dead time is where it starts to move, $`\tau`$ the time from there to 63 % of the change, $`K`$ the change over the voltage step).

---

## Model

```math
P(s) = \frac{K\,e^{-Ls}}{\tau s + 1}
```

`design::FOPDT{.K = m.K, .L = m.L, .tau = m.tau}` for a row `m`. The SIL integrates the same model: $`\tau\dot y = K u(t - L) - y`$.

The bump test does not see the loop's own delay $`\theta`$, which the design takes as `design::InputDelay{kLoopDelay}`, written from the sample time. Here it is the hold's half period, $`\theta = T_s/2 = 5`$ ms, as the sketch writes its voltage in the tick that reads the speed. A loop ticked in a PWM interrupt, whose command takes effect at the next period, waits for its computation too: about $`1.5\,T_s`$, `design::InputDelay<2>{1.5 * Ts}`. SIMC adds $`\theta`$ to $`L`$.

---

## SIMC

`speed_pi_for(m)` is `design::pid` on that model at `Ts` with `design::SIMC{.tau_c = closed_loop_time(m)}`, `design::InputDelay{kLoopDelay}`, and `design::ActuatorLimits{.lower = {-m.v_max}, .upper = {m.v_max}}`, with $`L + \theta`$ in place of $`L`$:

```math
K_p = \frac{\tau}{K(\tau_c + L)}, \qquad
T_i = \min\bigl(\tau,\; 4(\tau_c + L)\bigr), \qquad
K_i = \frac{K_p}{T_i}
```

With the nameplate, $`K_p = 0.2/(20 \cdot 0.075) = 0.133`$ V per rad/s and $`T_i = \min(0.2, 0.3) = 0.2`$ s, so $`K_i = 0.667`$ V/rad.

$`\tau_c`$ is the one number: the closed loop's time constant. With $`T_i = \tau`$ the PI's zero cancels the motor's pole, the loop is $`e^{-(L + \theta)s}/((\tau_c + L + \theta)s)`$, and the setpoint response is about

```math
\frac{y}{r} \approx \frac{e^{-(L + \theta)s}}{\tau_c s + 1}
```

so a step reaches 63 % at $`L + \theta + \tau_c = 75`$ ms, with no overshoot to speak of (the loop's phase margin is about 70°). $`\tau_c = L`$ is SIMC's own choice, tight control; $`\tau_c = 2.5 L`$ here is more robust to the motor's tolerances, and still four times faster than the motor on its own.

The law clamps the voltage into the `ActuatorLimits` and holds its integral while the clamp is against it (conditional integration), so there is no clamp after it and no `back_calculate`.

---

## SIL

[`pid_sil.cpp`](pid_sil.cpp) integrates the model with RK4 at 1 kHz under `sim::simulate_sampled`; every 10 ms the sketch's `Law<speed_pi, float>` reads the speed, and its voltage reaches the motor $`L`$ later, the simulation's `design::InputDelay<4>{m.L}`. Two steps:

1. **0 → 50 rad/s.** $`K_p \cdot 50 = 6.7`$ V, inside the supply: the linear response. It reaches 63 % at 71 ms and does not overshoot. The SIL checks 63 % within two periods of $`L + \theta + \tau_c`$ (the sample adds up to one) and under 5 % overshoot.
2. **50 → 200 rad/s at 1 s.** $`K_p \cdot 150 = 20`$ V asked of 12 V, 10 V to hold. The law holds 12 V, the motor slews toward $`K V_{max} = 240`$ rad/s, and the integral holds at the first step's 2.5 V: no windup, no overshoot. When the law leaves the clamp the integral is still short of 10 V, an offset at the motor's input that this loop recovers at the motor's own $`\tau`$ (the cancelled pole), so the last 2 % takes 0.7 s. The SIL checks the voltage reaches its limit and stays inside it, under 5 % overshoot, and 2 % settling before the full-voltage slew ($`\tau \ln\frac{K V_{max} - 50}{K V_{max} - 200} = 0.31`$ s) plus $`L`$ plus $`\tau \ln 50`$, the time the loop takes to bring an input offset of the whole step to 2 %.

It fails `make` when any of those leaves its band, or when the speed misses 200 rad/s by 0.1 % at 3 s.

Then the same law on the 8 corners of the motor's tolerances (`sim::corners`: $`K`$ ±20 %, $`\tau`$ ±30 %, $`L`$ ±50 %), a step to 50 rad/s each. `sim::sweep` keeps each corner's response and names the worst:

| Worst of the 8 | Value | Corner | Band |
| -------------- | ----- | ------ | ---- |
| Overshoot | 22 % | $`K`$ +20 %, $`\tau`$ −30 %, $`L`$ +50 % | 35 % |
| 2 % settling | 0.58 s | $`K`$ −20 %, $`\tau`$ +30 %, $`L`$ +50 % | $`\tau \ln 50 = 0.78`$ s, the motor on its own |

At the first, the crossover rises to $`\frac{1.2}{0.7}/(\tau_c + L + \theta) = 23`$ rad/s, where $`1.5 L`$ and the hold's half period leave about 45° of phase margin.

Last, each row of `kMotors` under its own law: every one reaches 63 % at its own $`L + \theta + \tau_c`$. The 12 V motor's law on the 24 V motor has not settled after 1 s, where that motor's own law takes 0.1 s.

Faster recovery: `design::AntiWindup{.tracking_time = tau}` tracks the integral toward the clamped voltage while the clamp holds (back-calculation with $`T_t = T_i`$), and the second step settles in 0.35 s. A smaller $`T_i`$ does it for load steps too: SIMC picks $`4(\tau_c + L)`$ when that is shorter than $`\tau`$.

---

## Deploy

```cpp
static constinit Law<speed_pi, float> law; // gains and limits constants of the type
write_voltage(law.step(speed_target, read_speed()));
```

`Law<speed_pi, float>` is a PI because the design's $`K_d`$ is 0: no derivative term in the code. `Law<speed_pi, float>::Tunable` holds the gains and limits as members, which `set_gains` and `set_limits` retune at run time.

---

## Files

| File | Role |
| ---- | ---- |
| [`pid_derivation.md`](pid_derivation.md) | This note |
| [`pid_controller.hpp`](pid_controller.hpp) | The variants' nameplates, the FOPDT, the SIMC design |
| [`pid_sketch.cpp`](pid_sketch.cpp) | Flashable sketch: the speed in, the voltage out |
| [`pid_sil.cpp`](pid_sil.cpp) | The FOPDT under the sketch's law, its tolerance corners and the variants, checked |

Related examples with plants: [`../cart_pole/`](../cart_pole/), [`../lqi/`](../lqi/), [`../adrc/`](../adrc/).
