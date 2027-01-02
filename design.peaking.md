# design::peaking

Designs a peaking section, which boosts or cuts a band around one frequency.

Header <damp/filters/iir_design.hpp>, Category Biquads and cascades

## Overview

The gain is `gain_db` at the center and 0 dB at DC and at Nyquist. A cut undoes a boost of the same size, center, and $Q$.

## Example

```cpp
constexpr double kTs = 1.0 / 48000.0;
constexpr auto   kPeak = design::peaking({.frequency = 1000.0, .gain_db = 6.0, .Q = 2.0}, kTs);
static constinit Law<kPeak, float> peak; // each tick: y = peak.step(x);
```

## Description

- `design::peaking(spec, Ts);`: Designs a peaking section from its center, its gain, and its Q, which `Biquad` runs.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::peaking(const EqualizerSpec<T>& spec, T Ts);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `EqualizerSpec<T>` | The frequency [Hz], inside (0, Nyquist), the gain there [dB], and Q, finite and positive. |
| `Ts` | `T` | The sample time [s], finite and positive. |

## Output arguments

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

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | The frequency is not inside (0, Nyquist), Q is not finite and positive, the gain is not finite or too extreme for `T`, or `T` does not hold the poles inside the unit circle, as at a frequency below about 5e-5 of the sample rate in float. |

## Algorithm

The section is the bilinear transform of the cookbook's prototype, prewarped at the spec's frequency $f_0$. With $s$ in units of $2 \pi f_0$ the prototype is

$$
H(s) = \frac{s^2 + (A/Q)\,s + 1}{s^2 + s/(A\,Q) + 1},\qquad A = 10^{g/40},
$$

where $g$ is the gain in dB.

## Compare with MATLAB®

Compare with MATLAB®'s `designParamEQ` (Audio Toolbox) at order 2, given the bandwidth frequency/Q.

## References

- "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
