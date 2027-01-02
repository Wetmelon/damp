# design::chirp

Designs a chirp, a sine whose frequency sweeps from one value to another over a set time.

Header <damp/identification/excitation/chirp.hpp>, Category Test signals

## Overview

Use it to excite a plant over a band of frequencies while you identify it, with a `FirstOrderPlantEstimator` for example. To measure a frequency response, excite the plant with a `design::stepped_sine` or a `design::multi_sine` instead, whose spec designs a `FrequencyResponseEstimator`. The sweep is linear or logarithmic in time. Deploy the result as `Chirp excitation{res.as<float>()}`, and call `step()` once per tick until `done()`.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto kChirp = design::chirp({.amplitude = 0.5, .start_frequency = 1.0, .end_frequency = 100.0, .duration = 10.0}, kTs);
static constinit Chirp excitation{kChirp.as<float>()}; // Chirp<float>
// each tick, until excitation.done(): u = u_op + excitation.step();
```

## Description

- `design::chirp(spec, Ts);`: Designs a chirp from its amplitude, its two frequencies, and its duration, at the sample period Ts.

```cpp
template<typename T = double>
constexpr ChirpResult<T> design::chirp(const ChirpSpec<T>& spec, T Ts = T{0});
```

The signal is about 0: add it to the command that holds the plant at its operating point, `u = u_op + excitation.step()`, and keep the sum inside the actuator's limits.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ChirpSpec<T>` | Amplitude, start and end frequencies, duration, and sweep law. |
| `Ts` | `T` | Sample period of `step()` [s], finite and ≥ 0. At 0 (the default) `step()` does not advance: evaluate the signal with `step(t)`. |

## Output arguments

Design result (`ChirpResult`) holding the spec, Ts, and the status.

| Member | Meaning |
| --- | --- |
| `spec` | The spec it runs. |
| `success` | True when status == `DesignStatus::ok`. |
| `Ts` | Sample period of `step()` [s]; 0 is for step(t) alone. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr ChirpResult<U> as() const;
```

The result runs as `Chirp`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is negative or not finite. |
| `invalid_parameter` | `amplitude` or `duration` is not finite and positive, or a frequency is negative or not finite, is 0 with `ChirpMode::Log`, or, when `Ts` is above 0, is not below the Nyquist frequency 1/(2·Ts). |

## Algorithm

The signal is $u(t) = A \sin\varphi(t)$ for $0 \le t < T$ and 0 after that. With the start frequency $f_0$ and the end frequency $f_1$, the phase of the linear sweep is

$$
\varphi(t) = 2\pi\left(f_0 t + \frac{f_1 - f_0}{2T}\,t^2\right),
$$

and that of the logarithmic sweep is

$$
\varphi(t) = \frac{2\pi f_0}{\beta}\left(e^{\beta t} - 1\right), \qquad
   \beta = \frac{\ln(f_1/f_0)}{T}.
$$
