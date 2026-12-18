# design::notch

Designs a notch, which removes a narrow band around one frequency. Use it on a mechanical resonance or on mains interference at 50 or 60 Hz. The gain is 0 at the center and 1 at DC and at high frequencies, and the −3 dB bandwidth is center/Q.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::notch(spec[, Ts]);`: Designs the sampled notch, which `Biquad` runs.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::notch(const ResonanceSpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> design::notch(const ResonanceSpec<T>& spec);
```

With `Ts`, the center and the −3 dB bandwidth center/Q are exact, however close the center is to Nyquist. To follow a resonance that moves, design again and give the result to `Biquad::set_gains`.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kNotch = design::notch({.center = 50.0, .Q = 5.0}, kTs); // 50 Hz, 10 Hz wide
static constinit Law<kNotch, float> notch; // each tick: y = notch.step(x);
```

#### Without `Ts`

Designs the continuous notch, for an analysis in s.

The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ResonanceSpec<T>` | Without `Ts`: The center [Hz] and Q, each finite and positive. With `Ts`: The center [Hz] and Q. The center and the bandwidth center/Q are each inside (0, Nyquist). |
| `Ts` | `T` | The sample time [s], finite and positive. |

## Output arguments

### Without `Ts`

The filter as a transfer function in s, in `tf` (`TransferFunctionResult`). With `Ts`, the coefficients of the sampled filter, in a `BiquadResult`.

| Member | Meaning |
| --- | --- |
| `tf` | The designed transfer function (zero when refused). |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

### With `Ts`

The coefficients of the section and its sample time (`BiquadResult`).

| Member | Meaning |
| --- | --- |
| `a1` | Coefficient of z⁻¹ in the denominator 1 + a1·z⁻¹ + a2·z⁻²: the tick subtracts a1·y[n−1]. |
| `a2` | Coefficient of z⁻² in the denominator: the tick subtracts a2·y[n−2]. |
| `b0` | Coefficient of x[n]. |
| `b1` | Coefficient of x[n−1]. |
| `b2` | Coefficient of x[n−2]. |
| `Ts` | [s] The sample time the coefficients are for, > 0. |
| `success` | status == `DesignStatus::ok` (a hand-built set is a valid design). |
| `status` | ok, or why the design failed. |

The result runs as `Biquad` or `BiquadCascade`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | The center or Q is not finite and positive. With `Ts`: The center or the bandwidth center/Q is not inside (0, Nyquist), Q is not finite and positive, or `T` does not hold the poles inside the unit circle. In float that is a center below about 5e-5 of the sample rate, or a bandwidth below about 1e-8 of it. |
| `invalid_sample_time` | With `Ts`: `Ts` is not finite and positive. |

## Algorithm

The continuous filter is

$$
H(s) = \frac{s^2 + \omega_0^2}{s^2 + (\omega_0/Q)\,s + \omega_0^2},\qquad \omega_0 = 2 \pi f_0.
$$

The sampled filter is

$$
H(z) = \frac{1 - 2\cos\omega\, z^{-1} + z^{-2}}{(1 + \alpha) - 2\cos\omega\, z^{-1} + (1 - \alpha)\, z^{-2}},\qquad
   \omega = 2 \pi f_0 T_s,\qquad \alpha = \tan\frac{\pi f_0 T_s}{Q}.
$$

The cookbook's $\alpha = \sin\omega/(2Q)$ gives the bandwidth only far below Nyquist. This $\alpha$ gives it exactly at any center.

## Compare with MATLAB®

Compare with MATLAB®'s `tf([1 0 w0^2], [1 w0/Q w0^2])`.

Compare with MATLAB®'s `iirnotch(w0, bw)`, with `w0 = 2 * f0 * Ts` and `bw = w0/Q`.

## References

- "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
