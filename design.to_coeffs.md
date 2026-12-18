# design::to_coeffs

Converts a first-order or second-order model to the coefficients of the section that runs it. Use it for a filter or a compensator that you have as a state-space model or as a transfer function in s. A first-order model runs as a `FirstOrderSection`, a second-order one as a `Biquad`.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::to_coeffs(StateSpace<1, 1, 1, T> sys, T Ts);`: Converts a model with one state to the coefficients of a first-order section.

```cpp
template<typename T = float>
constexpr FirstOrderSectionResult<T> design::to_coeffs(
    const StateSpace<1, 1, 1, T>& sys,
    T Ts = T{0});
```

A continuous model is discretized with the bilinear (Tustin) transform at `Ts`, without prewarping. A corner or a notch then lands below its frequency in s, by 3 % at a tenth of the sample rate. The filter designs that take `Ts`, such as `design::notch`, prewarp theirs. A discrete model is converted as it is, and `Ts` is not read.

```cpp
constexpr double kTs = 1e-3;
constexpr TransferFunction<2, 2> lead{.num = {0.02, 1.0}, .den = {0.002, 1.0}}; // (0.02 s + 1)/(0.002 s + 1)
constexpr auto kLead = design::to_coeffs(lead, kTs);
static constinit Law<kLead, float> section; // each tick: y = section.step(x);
```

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

| Member | Meaning |
| --- | --- |
| `a1` | Coefficient of z⁻¹ in the denominator 1 + a1·z⁻¹: the tick subtracts a1·y[n−1]. |
| `b0` | Coefficient of x[n]. |
| `b1` | Coefficient of x[n−1]. |
| `Ts` | [s] The sample time the coefficients are for, > 0. |
| `success` | status == `DesignStatus::ok` (a hand-built set is a valid design). |
| `status` | ok, or why the design failed. |

### `to_coeffs(StateSpace<2, 1, 1, T> sys, T Ts)`, `to_coeffs(TransferFunction<3, 3, T> tf, T Ts)`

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

The result runs as `Biquad`, `BiquadCascade`, or `FirstOrderSection`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | The model is continuous and `Ts` is not finite and positive, or the model has a sample time of its own that is negative or not finite. |
| `singular` | The leading denominator coefficient of a transfer function is 0, an entry of the model is not finite, or the transform does not exist at `Ts`, which needs a pole at s = 2/Ts. |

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
