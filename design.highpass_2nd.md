# design::highpass_2nd

Designs a second-order high-pass with a quality factor you set, which removes the DC part and the slow drift of a signal. Below its cutoff it rolls off at 40 dB per decade. The default Q is the Butterworth response, the flattest passband. The gain is 1 far above the cutoff. For a Butterworth high-pass of another order, use `design::highpass_sections`.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::highpass_2nd(spec[, Ts]);`: Designs the sampled second-order high-pass, which `Biquad` runs.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::highpass_2nd(const SecondOrderSpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> design::highpass_2nd(const SecondOrderSpec<T>& spec);
```

With `Ts`, the gain at the cutoff is the continuous filter's exactly, −3 dB for the default Q.

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kWashout = design::highpass_2nd({.cutoff = 2.0}, kTs);
static constinit Law<kWashout, float> washout; // each tick: y = washout.step(x);
```

In float, a cutoff far below the sample rate moves by up to 7 % at fc·Ts = 1e-4, and below about 5e-5 the design is refused, as `design::lowpass_2nd` explains.

#### Without `Ts`

Designs the continuous second-order high-pass, for an analysis in s.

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
H(s) = \frac{s^2}{s^2 + (\omega_0/Q)\,s + \omega_0^2},\qquad \omega_0 = 2 \pi f_c.
$$

The sampled filter is the high-pass of the audio EQ cookbook, which is the bilinear transform of $H(s)$ prewarped at the cutoff:

$$
H(z) = \frac{\tfrac{1 + \cos\omega}{2}\,(1 - z^{-1})^2}{(1 + \alpha) - 2\cos\omega\, z^{-1} + (1 - \alpha)\, z^{-2}},\qquad
   \omega = 2 \pi f_c T_s,\qquad \alpha = \frac{\sin\omega}{2 Q}.
$$

## Compare with MATLAB®

Compare with MATLAB®'s `butter(2, 2 * pi * fc, 'high', 's')`, at Q = 1/√2.

Compare with MATLAB®'s `butter(2, 2 * fc * Ts, 'high')`, at Q = 1/√2.

## References

- "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
