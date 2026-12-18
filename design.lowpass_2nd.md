# design::lowpass_2nd

Designs a second-order low-pass with a quality factor you set, which rolls off at 40 dB per decade above its cutoff. The default Q is the Butterworth response, the flattest passband. The DC gain is 1. For a Butterworth low-pass of another order, use `design::lowpass` or `design::lowpass_sections`.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::lowpass_2nd(spec[, Ts]);`: Designs the sampled second-order low-pass, which `Biquad` runs.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::lowpass_2nd(const SecondOrderSpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> design::lowpass_2nd(const SecondOrderSpec<T>& spec);
```

With `Ts`, the gain at the cutoff is the continuous filter's exactly, −3 dB for the default Q.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass_2nd({.cutoff = 50.0}, kTs);
static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
```

A cutoff far below the sample rate needs care in float. The denominator at DC, 1 + a1 + a2, is about (2π·fc·Ts)², the small remainder of terms of size 2. At fc·Ts = 1e-4 float holds it to about 15 %, which moves the cutoff by up to 7 %. Below about 5e-5 half of it can be lost, and the design is refused, made in float or converted with `.as<float>()`. A section designed in double and converted has a DC gain as far off as that remainder. A design made in float keeps the DC gain at 1, and so does `design::lowpass`, which rescales its numerator when it is converted. Run a cutoff that low in double.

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
| `invalid_parameter` | The cutoff or Q is not finite and positive. With `Ts`: The cutoff is not inside (0, Nyquist), Q is not finite and positive, or `T` does not hold the poles inside the unit circle, as below about fc·Ts = 5e-5 in float. |
| `invalid_sample_time` | With `Ts`: `Ts` is not finite and positive. |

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
