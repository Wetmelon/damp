# design::lowpass_1st

Designs a first-order low-pass, which smooths a signal and rolls off at 20 dB per decade above its cutoff.

Header <damp/filters/iir_design.hpp>, Category First order

## Overview

The DC gain is 1, and the step response rises without overshoot with the time constant 1/(2π·cutoff). It is the RC filter of an analog front end, and the one-pole smoother an exponential moving average (EMA) is: give the cutoff $1/(2\pi\tau)$ for a time constant $\tau$.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass_1st({.cutoff = 20.0}, kTs);
static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
```

## Description

- `design::lowpass_1st(spec[, Ts]);`: Designs the sampled first-order low-pass, which `FirstOrderSection` runs.

```cpp
template<typename T = float>
constexpr FirstOrderSectionResult<T> design::lowpass_1st(const CutoffSpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<2, 2, T> design::lowpass_1st(const CutoffSpec<T>& spec);
```

With `Ts`, the gain at the cutoff is −3 dB exactly, however close the cutoff is to Nyquist.

#### Without `Ts`

Designs the continuous first-order low-pass, for an analysis in s.

The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `CutoffSpec<T>` | Without `Ts`: The cutoff [Hz], finite and positive. With `Ts`: The cutoff [Hz], inside (0, Nyquist). |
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

The coefficients of the section and its sample time (`FirstOrderSectionResult`).

- `FirstOrderSectionResult`: Holds the coefficients of a first-order section, which `FirstOrderSection` runs.

The section is

$$
y[n] = b_0\,x[n] + b_1\,x[n-1] - a_1\,y[n-1],\qquad H(z) = \frac{b_0 + b_1 z^{-1}}{1 + a_1 z^{-1}}.
$$

a1 is the coefficient of the denominator, as in MATLAB®, and the recursion subtracts it. Some filter libraries store the negated value: negate a1 for them.

Beside the taps it carries the numerator and the denominator at z = 1, `b_dc` = b0 + b1 and `a_dc` = 1 + a1, which `FirstOrderSection` runs on; the filter's gain at DC is `b_dc`/`a_dc`. Far below the sample rate 1 + a1 is small and a1 near −1, so the rounded a1 holds 1 + a1 only to ε/(1 + a1); the designs form both sums without that rounding.

Taps of your own need no sums: leave both out, and the section forms them from the taps. It does the same where a sum disagrees with its taps by more than rounding, as after you change a tap of a design.

| Member | Meaning |
| --- | --- |
| `a1` | Coefficient of z⁻¹ in the denominator 1 + a1·z⁻¹: the tick subtracts a1·y[n−1]. |
| `b0` | Coefficient of x[n]. |
| `b1` | Coefficient of x[n−1]. |
| `b_dc` | b0 + b1, the numerator at z = 1: filled by the design, without the taps' rounding. Leave it out with taps of your own. |
| `a_dc` | 1 + a1, the denominator at z = 1: filled by the design, without the taps' rounding. Leave it out with taps of your own. |
| `Ts` | [s] The sample time the coefficients are for, > 0. |
| `success` | status == `DesignStatus::ok`: true by default, so taps you fill in run as given. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: Converts the coefficients to the scalar U.

```cpp
template<typename U>
constexpr FirstOrderSectionResult<U> as() const;
```

Refused (`invalid_parameter`) where U loses a pole next to the unit circle, as of a filter far below the sample rate: 1 + a1 or 1 − a1 is off by half or more.

Returns: The same design in U.

- `to_state_space();`: Returns the section as a discrete state-space model, in controllable canonical form.

```cpp
constexpr StateSpace<1, 1, 1, T> to_state_space() const;
```

The model is H(z) = (b0 + b1·z⁻¹)/(1 + a1·z⁻¹) at the design's Ts, for an analysis or a simulation in discrete time. `design::to_coeffs` is the inverse.

The result runs as `FirstOrderSection`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_parameter` | Without `Ts` | The cutoff is not finite and positive. |
| `invalid_parameter` | With `Ts` | The cutoff is not inside (0, Nyquist), or is so far below the sample rate that `T` does not hold the pole off z = 1. |
| `invalid_sample_time` | With `Ts` | `Ts` is not finite and positive. |

## Algorithm

The continuous filter is

$$
H(s) = \frac{1}{\tau s + 1},\qquad \tau = \frac{1}{2 \pi f_c}.
$$

The sampled filter is the bilinear (Tustin) transform of $H(s)$, prewarped at the cutoff $\omega_c = 2 \pi f_c$:

$$
s \leftarrow k\,\frac{1 - z^{-1}}{1 + z^{-1}},\qquad k = \frac{\omega_c}{\tan(\omega_c T_s / 2)}.
$$

The numerator is set from the rounded denominator, $b_0 = b_1 = (1 + a_1)/2$, so the DC gain is 1 on the rounded coefficients too.

## Compare with MATLAB®

Compare with MATLAB®'s `butter(1, 2 * pi * fc, 's')`.

Compare with MATLAB®'s `butter(1, 2 * fc * Ts)`.
