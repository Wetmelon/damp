# design::fit_ring_down

Measures how a machine vibrates on its own: a load that swings on a cable, or an arm that shakes after a stop.

Header <damp/identification/ring_down_fit.hpp>, Category System identification

## Overview

Start it moving, with a quick move or a push, hold the input still, and record the position, the angle, or the acceleration while it dies down. It is the test for a machine that cannot run a sine sweep. The result's `.mode` goes to `design::input_shaper` as it is, and `design::notch` takes its frequency in Hz, `omega_n` / 2π.

## Example

```cpp
constexpr float kTs = 0.02f;
// angle: damp::array<float, 1000> recorded every kTs, from after the trolley has stopped
const auto fit = design::fit_ring_down(angle, kTs);
if (fit) {
    const auto shaper = design::input_shaper(fit.mode, kTs, design::ZVD{});
}
```

## Description

- `design::fit_ring_down(y, Ts);`: Fits a mode's natural frequency and damping ratio to a recorded free vibration.

```cpp
template<typename T, size_t N>
constexpr RingDownFitResult<T> design::fit_ring_down(const damp::array<T, N>& y, T Ts);
```

Record at least one whole period, and better ten. The record may start anywhere in a swing, its level need not be 0, and it need not last until the vibration is gone. It holds one mode: where two of similar size ring together, `rms_residual` is large beside `amplitude`, and a sweep with a `FrequencyResponseEstimator` tells them apart.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `y` | `damp::array<T, N>` | The vibration at each sample, in any unit. |
| `Ts` | `T` | Time between two samples [s], finite and positive. |

## Output arguments

The fit (`RingDownFitResult`) the mode, the level, the size of the swing, and the RMS residual.

| Member | Meaning |
| --- | --- |
| `mode` | ωn and ζ fitted: `design::input_shaper`'s mode. ωn is 0 when the fit failed. |
| `offset` | The level the record swings about, in y's units. |
| `amplitude` | The swing's size at the first sample, in y's units; it decays as e^(−ζωn·t). |
| `rms_residual` | RMS of what the mode does not explain, in y's units. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the fit failed. |

#### Functions

- `as<U>();`: Returns the same fit in another scalar.

```cpp
template<typename U>
constexpr RingDownFitResult<U> as() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | A sample is not finite, the record shows no vibration (fewer than two extremes on opposite sides of its level, or a mode that explains less than half of what moves), or the vibration grows. |
| `not_converged` | The search for the frequency and the decay did not settle within its 20 steps, as on a mode damped so well (ζ above about 0.3) that few swings stand out of the noise. |

## Algorithm

The fit is least squares on every sample of

$$
y(t) = y_0 + e^{-\sigma t}\,(a\cos\omega_d t + b\sin\omega_d t), \qquad
   \omega_n = \sqrt{\omega_d^2 + \sigma^2}, \quad \zeta = \sigma/\omega_n .
$$

It starts from the record's extremes: the time between them gives $\omega_d$, and the logarithmic decrement from the first to the last gives $\sigma$. Gauss-Newton steps then refine both, with $y_0$, $a$, and $b$ solved for at each step, as they enter linearly. The decrement alone reads a few samples and takes the level as given, so the noise and an error in the level both move it. It makes at most 27 passes over the record, and on most records about 12.

## References

- "The Differentiation of Pseudo-Inverses and Nonlinear Least Squares Problems Whose Variables Separate" (Golub & Pereyra, 1973), SIAM J. Numer. Anal. 10(2): the linear parameters solved for at each step
