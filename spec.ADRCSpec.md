# ADRCSpec

Specifies a linear ADRC law by its controller bandwidth ωc, observer bandwidth ωo, and plant input gain b₀.

Header <damp/controllers/adrc.hpp>, Kind design::kind::ADRCSpec, Category Single-loop control

## Description

Passed to `design::adrc`, for example `design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, kTs)`, or on a plant, `design::adrc(plant, kTs, ADRCSpec{.bandwidth = 10.0, .observer_bandwidth = 50.0})`, where the order and a `b0` left at 0 are the plant's. A law retunes with `set_gains(design::adrc(…))` at new bandwidths.

Choose $\omega_c$ as the closed loop's bandwidth, and $\omega_o$ 3 to 10 times faster, so that the estimate settles before the law acts on it; a faster observer passes more of the sensor's noise to the command. The sampled loop's poles are at $e^{-\omega_c T_s}$ and the observer's at $e^{-\omega_o T_s}$, the exact images of $-\omega_c$ and $-\omega_o$. $b_0$ is the gain from the input to the n-th derivative of the output: $K_t / J$ for a motor's speed (n = 1) or angle (n = 2) from its current, with torque constant $K_t$ and inertia $J$. Where $b_0$ differs from the plant's, the rest of $b u$ is part of $f$, which the observer estimates: check how far it may differ in a SIL.

## Fields

```cpp
design::ADRCSpec{.bandwidth = …, .observer_bandwidth = …, .b0 = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.bandwidth` | `T` | Controller bandwidth ωc [rad/s], > 0: every pole of the sampled loop at e^(−ωc·Ts). |
| `.observer_bandwidth` | `T` | Observer bandwidth ωo [rad/s], > 0: every pole of the observer at e^(−ωo·Ts), as in `design::eso`. |
| `.b0` | `T` | Plant input gain b₀ in y⁽ⁿ⁾ = f + b₀u, finite and nonzero (< 0 for a reverse-acting plant, as in `design::eso`); on a plant, left at 0 it is the plant's. |

## Example call

```cpp
constexpr auto kRes = design::adrc(plant, kTs, design::ADRCSpec{.bandwidth = …, .observer_bandwidth = …, .b0 = …});
```

## Designs

- `design::adrc` its `spec` argument
