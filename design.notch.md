# design::notch

Designs a notch, which removes a narrow band around one frequency.

Header <damp/filters/iir_design.hpp>, Category Biquads and cascades

## Overview

Use it on a mechanical resonance or on mains hum at 50 or 60 Hz. The gain is 0 at the center and 1 at DC and at high frequencies, and the −3 dB bandwidth is center/$Q$.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kNotch = design::notch({.center = 50.0, .Q = 5.0}, kTs); // 50 Hz, 10 Hz wide
static constinit Law<kNotch, float> notch; // each tick: y = notch.step(x);
```

## Description

- `design::notch(spec[, Ts]);`: Designs the sampled notch, which `Biquad` runs.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::notch(const ResonanceSpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> design::notch(const ResonanceSpec<T>& spec);
```

With `Ts`, the center and the −3 dB bandwidth center/Q are exact, however close the center is to Nyquist. To follow a resonance that moves, design again and give the result to `Biquad::set_gains`.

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

The filter as a transfer function in s, in `tf` (`TransferFunctionResult`).

| Member | Meaning |
| --- | --- |
| `tf` | The designed transfer function (zero when refused). |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: The same model in the scalar `U`.

```cpp
template<typename U>
constexpr TransferFunctionResult<Nnum, Nden, U> as() const;
```

### With `Ts`

The coefficients of the section and its sample time (`BiquadResult`).

- `BiquadResult`: Holds the coefficients of a second-order section, which Biquad runs.

The section is

$$
y[n] = b_0\,x[n] + b_1\,x[n-1] + b_2\,x[n-2] - a_1\,y[n-1] - a_2\,y[n-2],\qquad
   H(z) = \frac{b_0 + b_1 z^{-1} + b_2 z^{-2}}{1 + a_1 z^{-1} + a_2 z^{-2}}.
$$

a1 and a2 are the coefficients of the denominator, as in MATLAB®, and the recursion subtracts them. Some filter libraries store the negated values: negate a1 and a2 for them.

Beside the taps it carries three sums, which Biquad runs on: the numerator and the denominator at z = 1, `b_dc` = b0 + b1 + b2 and `a_dc` = 1 + a1 + a2, and 1 − a2, the poles' distance in radius from the unit circle (1 − r² for a pair). Far below the sample rate the taps are near 1 and 2, and hold these small sums only to ε. The designs form them without the taps' rounding, and `as<U>()` rounds each once, so the section keeps its gain at DC and its poles in float.

Taps of your own need no sums: leave all three out, and the section forms them from the taps. It does the same where a sum disagrees with its taps by more than rounding, as after you change a tap of a design.

```cpp
constexpr double kTs = 1e-3;
constexpr design::BiquadResult<double> kMine{.b0 = 0.1, .b1 = 0.2, .b2 = 0.1, .a1 = -1.0, .a2 = 0.4, .Ts = kTs};
static constinit Law<kMine, float> mine; // each tick: y = mine.step(x);
```

| Member | Meaning |
| --- | --- |
| `b0` | Coefficient of x[n]. |
| `b1` | Coefficient of x[n−1]. |
| `b2` | Coefficient of x[n−2]. |
| `a1` | Coefficient of z⁻¹ in the denominator 1 + a1·z⁻¹ + a2·z⁻²: the recursion subtracts a1·y[n−1]. |
| `a2` | Coefficient of z⁻² in the denominator: the recursion subtracts a2·y[n−2]. |
| `b_dc` | b0 + b1 + b2, the numerator at z = 1: filled by the design, without the taps' rounding. Leave it out with taps of your own. |
| `a_dc` | 1 + a1 + a2, the denominator at z = 1: filled by the design, without the taps' rounding. Leave it out with taps of your own. |
| `one_minus_a2` | 1 − a2: filled by the design, without a2's rounding. Leave it out with taps of your own. |
| `Ts` | [s] The sample time the coefficients are for, > 0. |
| `success` | status == `DesignStatus::ok`: true by default, so taps you fill in run as given. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: Converts the coefficients to the scalar U.

```cpp
template<typename U>
constexpr BiquadResult<U> as() const;
```

Refused (`invalid_parameter`) where U loses the poles next to the unit circle, as of a filter far below the sample rate or of a very high Q: 1 + a1 + a2, 1 − a1 + a2, or 1 − a2 is off by half or more. The sums at z = 1, `b_dc` and `a_dc`, and 1 − a2 are rounded once, so the section keeps its gain at DC in U where the rounded taps alone lose it.

Returns: The same design in U.

- `to_state_space();`: Returns the section as a discrete state-space model, in controllable canonical form.

```cpp
constexpr StateSpace<2, 1, 1, T> to_state_space() const;
```

The model is H(z) = (b0 + b1·z⁻¹ + b2·z⁻²)/(1 + a1·z⁻¹ + a2·z⁻²) at the design's Ts, for an analysis or a simulation in discrete time. `design::to_coeffs` is the inverse.

The result runs as `Biquad` or `BiquadCascade`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_parameter` | Without `Ts` | The center or Q is not finite and positive. |
| `invalid_parameter` | With `Ts` | The center or the bandwidth center/Q is not inside (0, Nyquist), Q is not finite and positive, or `T` does not hold the poles inside the unit circle. In float that is a center below about 5e-5 of the sample rate, or a bandwidth below about 1e-8 of it. |
| `invalid_sample_time` | With `Ts` | `Ts` is not finite and positive. |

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

## Examples

resonance_notch

A notch from a measured resonance — the nameplate, the stepped sine and its estimator, and the notch (single source of truth)
