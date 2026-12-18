# design::allpass

Designs a second-order all-pass, which shifts the phase around one frequency and leaves the gain at 1. The phase falls from 0 at DC to −360° at high frequencies and is −180° at the center. A higher Q makes it fall more steeply there.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::allpass(spec[, Ts]);`: Designs the sampled second-order all-pass, which `Biquad` runs.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::allpass(const ResonanceSpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> design::allpass(const ResonanceSpec<T>& spec);
```

With `Ts`, the phase is −180° at the center exactly, and it reaches −360° at Nyquist.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kShift = design::allpass({.center = 50.0, .Q = 1.0}, kTs);
static constinit Law<kShift, float> shift; // each tick: y = shift.step(x);
```

#### Without `Ts`

Designs the continuous second-order all-pass, for an analysis in s.

The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ResonanceSpec<T>` | Without `Ts`: The center [Hz] and Q, each finite and positive. With `Ts`: The center [Hz], inside (0, Nyquist), and Q, finite and positive. |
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
| `invalid_parameter` | The center or Q is not finite and positive. With `Ts`: The center is not inside (0, Nyquist), Q is not finite and positive, or `T` does not hold the poles inside the unit circle, as at a center below about 5e-5 of the sample rate in float. |
| `invalid_sample_time` | With `Ts`: `Ts` is not finite and positive. |

## Algorithm

The continuous filter is

$$
H(s) = \frac{s^2 - (\omega_0/Q)\,s + \omega_0^2}{s^2 + (\omega_0/Q)\,s + \omega_0^2},\qquad \omega_0 = 2 \pi f_0.
$$

The sampled filter is the all-pass of the audio EQ cookbook, which is the bilinear transform of $H(s)$ prewarped at the center:

$$
a_1 = \frac{-2\cos\omega}{1 + \alpha},\qquad a_2 = \frac{1 - \alpha}{1 + \alpha},\qquad
   \omega = 2 \pi f_0 T_s,\qquad \alpha = \frac{\sin\omega}{2 Q}.
$$

The numerator is the denominator in reverse order, $b_0 = a_2$, $b_1 = a_1$, and $b_2 = 1$, so the gain is 1 at every frequency for the rounded coefficients too.

## Compare with MATLAB®

Compare with MATLAB®'s `tf([1 -w0/Q w0^2], [1 w0/Q w0^2])`.

## References

- "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
