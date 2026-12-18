# design::highpass_1st

Designs a first-order high-pass (a washout), which removes the DC part and the slow drift of a signal and passes its fast changes. The gain is 0 at DC and 1 far above the cutoff.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::highpass_1st(spec[, Ts]);`: Designs the sampled first-order high-pass, which `FirstOrderSection` runs.

```cpp
template<typename T = float>
constexpr FirstOrderSectionResult<T> design::highpass_1st(const CutoffSpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<2, 2, T> design::highpass_1st(const CutoffSpec<T>& spec);
```

With `Ts`, the gain at the cutoff is −3 dB exactly, however close the cutoff is to Nyquist.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kWashout = design::highpass_1st({.cutoff = 2.0}, kTs);
static constinit Law<kWashout, float> washout; // each tick: y = washout.step(x);
```

#### Without `Ts`

Designs the continuous first-order high-pass, for an analysis in s.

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
H(s) = \frac{s}{s + \omega_c},\qquad \omega_c = 2 \pi f_c.
$$

The sampled filter is the bilinear (Tustin) transform of $H(s)$, prewarped at the cutoff:

$$
s \leftarrow k\,\frac{1 - z^{-1}}{1 + z^{-1}},\qquad k = \frac{\omega_c}{\tan(\omega_c T_s / 2)}.
$$

The numerator is set from the rounded denominator, $b_0 = -b_1 = (1 - a_1)/2$, so the gain is 0 at DC and 1 at Nyquist on the rounded coefficients too.

## Compare with MATLAB®

Compare with MATLAB®'s `butter(1, 2 * pi * fc, 'high', 's')`.

Compare with MATLAB®'s `butter(1, 2 * fc * Ts, 'high')`.
