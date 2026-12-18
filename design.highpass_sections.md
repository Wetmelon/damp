# design::highpass_sections

Designs a Butterworth high-pass of any order as a cascade of second-order sections. The gain is 0 at DC, −3 dB at the cutoff exactly, and 1 at Nyquist. Below the cutoff the filter rolls off at 20·N dB per decade.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::highpass_sections<N>(spec, Ts);`: Designs a Butterworth high-pass of order N as a cascade of sections, which `BiquadCascade` runs.

```cpp
template<size_t N, typename T = double>
    requires(N >= 1)
constexpr SecondOrderSectionsResult<(N + 1) / 2, T> design::highpass_sections(
    const CutoffSpec<T>& spec,
    T Ts);
```

```cpp
constexpr double kTs = 1e-4;
constexpr auto   kWashout = design::highpass_sections<4>({.cutoff = 20.0}, kTs); // 2 sections
static constinit Law<kWashout, float> washout; // each tick: y = washout.step(x);
```

In float, a cutoff far below the sample rate moves by up to 7 % at fc·Ts = 1e-4, and below about 5e-5 the design is refused, as `design::lowpass_2nd` explains.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `N` | template argument, `size_t` | The order of the filter, 1 or more. |
| `spec` | `CutoffSpec<T>` | The cutoff [Hz], inside (0, Nyquist). |
| `Ts` | `T` | The sample time [s], finite and positive. |

## Output arguments

The sections, (N + 1) / 2 of them, and their sample time (`SecondOrderSectionsResult`).

| Member | Meaning |
| --- | --- |
| `sections` | In cascade order, the gain in sections[0], each at Ts. |
| `Ts` | [s] The sample time, > 0. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

The result runs as `BiquadCascade`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | The cutoff is not inside (0, Nyquist), or is so far below the sample rate that `T` does not hold the poles of a section (`design::lowpass_2nd` gives the limit). |

## Algorithm

Section $k$ is the design of `design::highpass_2nd` at the same cutoff, with

$$
Q_k = \frac{1}{2 \sin\left(\frac{(2k - 1)\,\pi}{2N}\right)},\qquad k = 1 \dots \lfloor N/2 \rfloor.
$$

An odd order adds a `design::highpass_1st` section, which comes first. The others run from the lowest Q to the highest.

## Compare with MATLAB®

Compare with MATLAB®'s `[z, p, k] = butter(N, 2 * fc * Ts, 'high'); sos = zp2sos(z, p, k)`.
