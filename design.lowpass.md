# design::lowpass

Designs a Butterworth low-pass of order 1 to 4, the filter with the flattest passband for its order. The DC gain is 1, the gain at the cutoff is −3 dB, and above it the filter rolls off at 20·N dB per decade. For a higher order, or a low cutoff in float, use `design::lowpass_sections`.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::lowpass<N>(spec[, Ts]);`: Designs the sampled Butterworth low-pass of order N as one difference equation, which `LowPass` runs.

```cpp
template<size_t N, typename T = double>
    requires(N >= 1 && N <= 4)
constexpr LowPassResult<N, T> design::lowpass(const CutoffSpec<T>& spec, T Ts);

template<size_t N, typename T = double>
    requires(N >= 1 && N <= 4)
constexpr TransferFunctionResult<N + 1, N + 1, T> design::lowpass(const CutoffSpec<T>& spec);
```

With `Ts`, the gain at the cutoff is −3 dB exactly, however close the cutoff is to Nyquist.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass<2>({.cutoff = 20.0}, kTs);
static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
```

`design::lowpass_sections` designs the same filter as a cascade of sections. Choose it for an order above 4, and for order 3 or 4 in float with a cutoff below about a hundredth of the sample rate. The rounding of one difference equation moves poles near z = 1 far more than it moves them in a section. In float, an order-3 design can be refused below about fc·Ts = 1e-3, and an order-4 design below about 4e-3.

#### Without `Ts`

Designs the continuous Butterworth low-pass of order N, for an analysis in s.

The result is a transfer function in s, to analyze a loop with. Give `Ts` for a filter to run.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `N` | template argument, `size_t` | The order of the filter, 1 to 4. |
| `spec` | `CutoffSpec<T>` | Without `Ts`: The cutoff [Hz], finite and positive. With `Ts`: The cutoff [Hz], inside (0, Nyquist). |
| `Ts` | `T` | The sample time [s], finite and positive. |

## Output arguments

### Without `Ts`

The filter as a transfer function in s, in `tf` (`TransferFunctionResult`). With `Ts`, the coefficients of the sampled filter, in a `LowPassResult`.

| Member | Meaning |
| --- | --- |
| `tf` | The designed transfer function (zero when refused). |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

### With `Ts`

The coefficients of the difference equation and its sample time (`LowPassResult`).

| Member | Meaning |
| --- | --- |
| `b` | The numerator b₀ to b_N: b[i] multiplies x[k−i]. |
| `a` | The denominator a₁ to a_N, with a₀ = 1: the tick subtracts a[i]·y[k−i−1]. |
| `Ts` | [s] The sample time, > 0. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

The result runs as `LowPass`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | The cutoff is not finite and positive. With `Ts`: The cutoff is not inside (0, Nyquist), or is so close to 0 or to Nyquist that the coefficients rounded to `T` do not give a stable filter. |
| `invalid_sample_time` | With `Ts`: `Ts` is not finite and positive. |

## Algorithm

The continuous filter is

$$
H(s) = \frac{\omega_c^N}{(s + \omega_c)^{N \bmod 2}\, \prod_{k=1}^{\lfloor N/2 \rfloor} \left(s^2 + (\omega_c/Q_k)\,s + \omega_c^2\right)},\qquad
   Q_k = \frac{1}{2 \sin\left(\frac{(2k - 1)\,\pi}{2N}\right)},
$$

with $\omega_c = 2 \pi f_c$.

The sampled filter is the cascade of `design::lowpass_sections` with its denominators multiplied out. The bilinear transform puts every zero at $z = -1$, so the numerator is $g\,(1 + z^{-1})^N$, and $g$ is set from the rounded denominator for a DC gain of 1. The design then checks that the rounded denominator has every root inside the unit circle.

## Compare with MATLAB®

Compare with MATLAB®'s `butter(N, 2 * pi * fc, 's')`.

Compare with MATLAB®'s `butter(N, 2 * fc * Ts)`.
