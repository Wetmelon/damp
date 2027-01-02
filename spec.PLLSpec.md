# PLLSpec

Sets a PLL's nominal frequency, and its phase loop's natural frequency and damping ratio.

Header <damp/filters/pll.hpp>, Category PLLs and tones

## Description

Pass it to `design::pll`. Each PLL's `gains()` and `set_gains()` read and retune it at run time. The input's frequency is in Hz, and the loop's natural frequency ωn in rad/s, as every closed loop's. ωn is not the loop's −3 dB bandwidth, which is about 2.06·ωn at ζ = 0.707. The loop settles in about 4.6/(ζ·ωn): ωn = 2π·10 rad/s and ζ = 0.707 settle in about 0.1 s, a usual choice on a 50 or 60 Hz grid.

```cpp
constexpr double kTs = 1e-4;
constexpr double kWn = 2.0 * damp::numbers::pi_v<double> * 10.0; // ωn [rad/s]: settles in about 0.1 s
constexpr auto   kPll = design::pll({.frequency = 50.0, .omega_n = kWn, .damping_ratio = 0.707}, kTs);
```

The loop filter is a PI from the per-unit phase error $e = \sin(\theta - \hat\theta) \approx \theta - \hat\theta$ to the frequency offset $\Delta f$ about nominal, in Hz. The phase integrates $2\pi(f + \Delta f)$. The linearized phase loop is $2\pi(K_p s + K_i) / (s^2 + 2\pi K_p s + 2\pi K_i)$, so its natural frequency $\omega_n$ and damping $\zeta$ set $K_p = 2\zeta\omega_n / (2\pi)$ and $K_i = \omega_n^2 / (2\pi)$.

## Fields

```cpp
design::PLLSpec{.frequency = …, .omega_n = …, .damping_ratio = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frequency` | `T` | Nominal frequency f [Hz], finite and > 0: the loop starts at it, and Δf is the offset from it. |
| `.omega_n` | `T` | Linearized phase-loop natural frequency ωn [rad/s], finite and > 0. |
| `.damping_ratio` | `T` | Linearized phase-loop damping ratio ζ, finite and > 0 (default 1). |

## Designs

- `design::pll` its `spec` argument

## Runtimes

- `DSOGIPLL` its `set_gains`

- `SinglePhasePLL` its `set_gains`

- `ThreePhasePLL` its `set_gains`
