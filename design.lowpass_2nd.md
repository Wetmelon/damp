# design::lowpass_2nd

Designs a second-order low-pass with a quality factor you set, which rolls off at 40 dB per decade above its cutoff.

Header <damp/filters/iir_design.hpp>, Category Biquads and cascades

## Overview

The default $Q$ is the Butterworth response, the flattest passband. The DC gain is 1. For a Butterworth low-pass of another order, use `design::lowpass`.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass_2nd({.cutoff = 50.0}, kTs);
static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
```

## Description

- `design::lowpass_2nd(spec[, Ts]);`: Designs the sampled second-order low-pass, which `Biquad` runs.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::lowpass_2nd(const SecondOrderSpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> design::lowpass_2nd(const SecondOrderSpec<T>& spec);
```

With `Ts`, the gain at the cutoff is the continuous filter's exactly, −3 dB for the default Q.

In float, a cutoff far below the sample rate keeps its place and the DC gain stays 1: the result carries its sums at z = 1 and 1 − a2, formed without the rounding of the taps, and `Biquad` runs on them. That holds for a design made in float and for one made in double and run in float, down to about fc·Ts = 5e-5. Below that, float no longer holds the poles inside the unit circle, and the design is refused, made in float or converted with `.as<float>()`.

#### Without `Ts`

Designs the continuous second-order low-pass, for an analysis in s.

The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `SecondOrderSpec<T>` | Without `Ts`: The cutoff [Hz] and Q, each finite and positive. With `Ts`: The cutoff [Hz], inside (0, Nyquist), and Q, finite and positive. |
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
| `invalid_parameter` | Without `Ts` | The cutoff or Q is not finite and positive. |
| `invalid_parameter` | With `Ts` | The cutoff is not inside (0, Nyquist), Q is not finite and positive, or `T` does not hold the poles inside the unit circle, as below about fc·Ts = 5e-5 in float. |
| `invalid_sample_time` | With `Ts` | `Ts` is not finite and positive. |

## Algorithm

The continuous filter is

$$
H(s) = \frac{\omega_0^2}{s^2 + (\omega_0/Q)\,s + \omega_0^2},\qquad \omega_0 = 2 \pi f_c.
$$

The sampled filter is the bilinear (Tustin) transform of $H(s)$, prewarped at the cutoff:

$$
s \leftarrow k\,\frac{1 - z^{-1}}{1 + z^{-1}},\qquad k = \frac{\omega_0}{\tan(\omega_0 T_s / 2)}.
$$

It is the same filter as the low-pass of the audio EQ cookbook. The numerator is $g\,(1 + z^{-1})^2$ with $g = (1 + a_1 + a_2)/4$ from the rounded denominator, so the DC gain is 1 on the rounded coefficients too.

## Compare with MATLAB®

Compare with MATLAB®'s `butter(2, 2 * pi * fc, 's')`, at Q = 1/√2.

Compare with MATLAB®'s `butter(2, 2 * fc * Ts)`, at Q = 1/√2.

## References

- "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
