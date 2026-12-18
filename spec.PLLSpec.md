# PLLSpec

Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio.

Header <damp/filters/pll.hpp>, Category PLL and differentiator specs

## Description

Pass it to `design::pll`: `design::pll({.frequency = 50.0, .bandwidth = 60.0}, kTs)`. Each PLL's `gains()` and `set_gains()` read and retune it at run time. The input's frequency is in Hz. The loop's `bandwidth`, its natural frequency, is in rad/s, as every closed loop's.

The loop filter is a PI from the per-unit phase error $e = \sin(\theta - \hat\theta) \approx \theta - \hat\theta$ to the frequency offset $\Delta f$ about nominal, in Hz. The phase integrates $2\pi(f + \Delta f)$. The linearized phase loop is $2\pi(K_p s + K_i) / (s^2 + 2\pi K_p s + 2\pi K_i)$, so its natural frequency $\omega_n$ and damping $\zeta$ set $K_p = 2\zeta\omega_n / (2\pi)$ and $K_i = \omega_n^2 / (2\pi)$.

## Fields

```cpp
design::PLLSpec{.frequency = …, .bandwidth = …, .damping = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frequency` | `T` | Nominal frequency f [Hz], finite and > 0: the loop starts at it, and Δf is the offset from it. |
| `.bandwidth` | `T` | Linearized phase-loop natural frequency ωn [rad/s], finite and > 0. |
| `.damping` | `T` | Linearized phase-loop damping ratio ζ, finite and > 0 (default 1). |

## Designs

- `design::pll` its `spec` argument
