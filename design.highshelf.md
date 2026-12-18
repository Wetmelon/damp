# design::highshelf

Designs a high shelf, which boosts or cuts every frequency above a corner. The gain is 0 dB at DC, half of `gain_db` (in dB) at the corner, and `gain_db` at Nyquist.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::highshelf(spec, Ts);`: Designs a high shelf from its corner, its gain, and its Q, which `Biquad` runs.

```cpp
template<typename T = float>
constexpr BiquadResult<T> design::highshelf(const EqualizerSpec<T>& spec, T Ts);
```

```cpp
constexpr double kTs = 1.0 / 48000.0;
constexpr auto   kTreble = design::highshelf({.frequency = 5000.0, .gain_db = -6.0}, kTs);
static constinit Law<kTreble, float> treble; // each tick: y = treble.step(x);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `EqualizerSpec<T>` | The frequency [Hz], inside (0, Nyquist), the gain there [dB], and Q, finite and positive. |
| `Ts` | `T` | The sample time [s], finite and positive. |

## Output arguments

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
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | The frequency is not inside (0, Nyquist), Q is not finite and positive, the gain is not finite or too extreme for `T`, or `T` does not hold the poles inside the unit circle, as at a frequency below about 5e-5 of the sample rate in float. |

## Algorithm

The section is the bilinear transform of the cookbook's prototype, prewarped at the spec's frequency $f_0$. With $s$ in units of $2 \pi f_0$ the prototype is

$$
H(s) = A\,\frac{A\,s^2 + (\sqrt{A}/Q)\,s + 1}{s^2 + (\sqrt{A}/Q)\,s + A},\qquad A = 10^{g/40},
$$

where $g$ is the gain in dB.

## References

- "Cookbook formulae for audio EQ biquad filter coefficients" (Bristow-Johnson)
