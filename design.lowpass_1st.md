# design::lowpass_1st

Designs a first-order low-pass, which smooths a signal and rolls off at 20 dB per decade above its cutoff. The DC gain is 1, and the step response rises without overshoot with the time constant 1/(2π·cutoff).

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::lowpass_1st(spec[, Ts]);`: Designs the sampled first-order low-pass, which `FirstOrderSection` runs.

```cpp
template<typename T = float>
constexpr FirstOrderSectionResult<T> design::lowpass_1st(const CutoffSpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<2, 2, T> design::lowpass_1st(const CutoffSpec<T>& spec);
```

With `Ts`, the gain at the cutoff is −3 dB exactly, however close the cutoff is to Nyquist.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass_1st({.cutoff = 20.0}, kTs);
static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
```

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

The filter as a transfer function in s, in `tf` (`TransferFunctionResult`). With `Ts`, the coefficients of the sampled filter, in a `FirstOrderSectionResult`.

| Member | Meaning |
| --- | --- |
| `tf` | The designed transfer function (zero when refused). |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

### With `Ts`

The coefficients of the section and its sample time (`FirstOrderSectionResult`).

| Member | Meaning |
| --- | --- |
| `a1` | Coefficient of z⁻¹ in the denominator 1 + a1·z⁻¹: the tick subtracts a1·y[n−1]. |
| `b0` | Coefficient of x[n]. |
| `b1` | Coefficient of x[n−1]. |
| `Ts` | [s] The sample time the coefficients are for, > 0. |
| `success` | status == `DesignStatus::ok` (a hand-built set is a valid design). |
| `status` | ok, or why the design failed. |

The result runs as `FirstOrderSection`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | The cutoff is not finite and positive. With `Ts`: The cutoff is not inside (0, Nyquist), or is so far below the sample rate that `T` does not hold the pole off z = 1. |
| `invalid_sample_time` | With `Ts`: `Ts` is not finite and positive. |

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
