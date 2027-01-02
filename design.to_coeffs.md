# design::to_coeffs

Converts a first-order or second-order model to the coefficients of the section that runs it.

Header <damp/filters/iir_design.hpp>, Category First order

## Overview

Use it for a filter or a compensator that you have as a state-space model or as a transfer function in s. A first-order model runs as a `FirstOrderSection`, a second-order one as a `Biquad`.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr TransferFunction<2, 2> lead{.num = {0.02, 1.0}, .den = {0.002, 1.0}}; // (0.02 s + 1)/(0.002 s + 1)
constexpr auto kLead = design::to_coeffs(lead, kTs);
static constinit Law<kLead, float> section; // each tick: y = section.step(x);

// A notch 20 dB deep at 40 Hz, its zeros damped a tenth as much as its poles: a second-order model, a Biquad
constexpr double w0 = 2.0 * damp::numbers::pi_v<double> * 40.0;
constexpr TransferFunction<3, 3> shallow{.num = {1.0, 0.1 * w0, w0 * w0}, .den = {1.0, w0, w0 * w0}};
constexpr auto kShallow = design::to_coeffs(shallow, kTs);
static constinit Law<kShallow, float> notch; // each tick: y = notch.step(x);
```

## Description

- `design::to_coeffs(StateSpace<1, 1, 1, T> sys, T Ts);`: Converts a model with one state to the coefficients of a first-order section.

```cpp
template<typename T = float>
constexpr FirstOrderSectionResult<T> design::to_coeffs(
    const StateSpace<1, 1, 1, T>& sys,
    T Ts = T{0});
```

A continuous model is discretized with the bilinear (Tustin) transform at `Ts`, without prewarping. A corner or a notch then lands below its frequency in s, by 3 % at a tenth of the sample rate. The filter designs that take `Ts`, such as `design::notch`, prewarp theirs. A discrete model is converted as it is, and `Ts` is not read.

- `design::to_coeffs(TransferFunction<1, 2, T> tf, T Ts);`: Converts a transfer function with a constant numerator and a first-order denominator.

```cpp
template<typename T = float>
constexpr FirstOrderSectionResult<T> design::to_coeffs(const TransferFunction<1, 2, T>& tf, T Ts);
```

The transfer function is in s. It is refused as the state-space form is. For one in z, use `design::second_order_sections`.

- `design::to_coeffs(TransferFunction<2, 2, T> tf, T Ts);`: Converts a transfer function with a first-order numerator and denominator.

```cpp
template<typename T = float>
constexpr FirstOrderSectionResult<T> design::to_coeffs(const TransferFunction<2, 2, T>& tf, T Ts);
```

The transfer function is in s, and it is refused as the state-space form is.

- `design::to_coeffs(StateSpace<2, 1, 1, T> sys, T Ts);`: Converts a model with two states to the coefficients of a second-order section.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::to_coeffs(const StateSpace<2, 1, 1, T>& sys, T Ts = T{0});
```

It is discretized and refused as the model with one state is.

- `design::to_coeffs(TransferFunction<3, 3, T> tf, T Ts);`: Converts a second-order transfer function to the coefficients of a second-order section.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::to_coeffs(const TransferFunction<3, 3, T>& tf, T Ts);
```

The transfer function is in s, and it is refused as the state-space form is. Pad a shorter numerator with leading zeros, `{0.0, 0.0, w0 * w0}`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `StateSpace<1, 1, 1, T>` or `StateSpace<2, 1, 1, T>` | `to_coeffs(StateSpace<1, 1, 1, T> sys, T Ts)`: The model, with one state: discrete, or continuous with `Ts` given. `to_coeffs(StateSpace<2, 1, 1, T> sys, T Ts)`: The model, with two states: discrete, or continuous with `Ts` given. |
| `tf` | `TransferFunction<1, 2, T>`, `TransferFunction<2, 2, T>`, or `TransferFunction<3, 3, T>` | `to_coeffs(TransferFunction<1, 2, T> tf, T Ts)`, `to_coeffs(TransferFunction<2, 2, T> tf, T Ts)`: The transfer function in s, highest power first. `to_coeffs(TransferFunction<3, 3, T> tf, T Ts)`: The transfer function in s, highest power first, with three coefficients in each polynomial. |
| `Ts` | `T` | `to_coeffs(StateSpace<1, 1, 1, T> sys, T Ts)`, `to_coeffs(StateSpace<2, 1, 1, T> sys, T Ts)`: The sample time [s] of a continuous model, finite and positive. A discrete model keeps its own. `to_coeffs(TransferFunction<1, 2, T> tf, T Ts)`, `to_coeffs(TransferFunction<2, 2, T> tf, T Ts)`, `to_coeffs(TransferFunction<3, 3, T> tf, T Ts)`: The sample time [s], finite and positive. |

## Output arguments

### `to_coeffs(StateSpace<1, 1, 1, T> sys, T Ts)`, `to_coeffs(TransferFunction<1, 2, T> tf, T Ts)`, `to_coeffs(TransferFunction<2, 2, T> tf, T Ts)`

The coefficients of the section and its sample time (`FirstOrderSectionResult`). The second-order forms return a `BiquadResult`, which adds b2 and a2.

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

### `to_coeffs(StateSpace<2, 1, 1, T> sys, T Ts)`, `to_coeffs(TransferFunction<3, 3, T> tf, T Ts)`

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

The result runs as `FirstOrderSection`, `Biquad`, or `BiquadCascade`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | The model is continuous and `Ts` is not finite and positive, or the model has a sample time of its own that is negative or not finite. |
| `singular` | The leading denominator coefficient of a transfer function is 0, an entry of the model is not finite, or the transform does not exist at `Ts`: the model has a pole at s = 2/Ts. |

## Algorithm

The first-order section $H(z) = D + C (z - A)^{-1} B$ has

$$
b_0 = D,\qquad b_1 = C B - D A,\qquad a_1 = -A.
$$

The second-order section $H(z) = D + C\,\mathrm{adj}(z I - A)\,B / \det(z I - A)$ has

$$
a_1 = -\mathrm{tr}\,A,\qquad a_2 = \det A,
$$

and its numerator is the full expansion of $D \det(z I - A) + C\,\mathrm{adj}(z I - A)\,B$.

## Compare with MATLAB®

Compare with MATLAB®'s `[b, a] = tfdata(c2d(sys, Ts, 'tustin'), 'v')`.
