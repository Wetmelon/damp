# design::lowpass_sections

Designs a Butterworth low-pass of any order as a cascade of second-order sections. The passband is flat, the gain at the cutoff is −3 dB exactly, and above it the filter rolls off at 20·N dB per decade. The DC gain of each section is 1.

Header <damp/filters/iir_design.hpp>, Category Filters

## Description

- `design::lowpass_sections<N>(spec, Ts);`: Designs a Butterworth low-pass of order N as a cascade of sections, which `BiquadCascade` runs.

```cpp
template<size_t N, typename T = double>
    requires(N >= 1)
constexpr SecondOrderSectionsResult<(N + 1) / 2, T> design::lowpass_sections(
    const CutoffSpec<T>& spec,
    T Ts);
```

`design::lowpass` designs the same filter for orders 1 to 4 as one difference equation. Choose the sections instead in two cases:

- The order is above 4.

- The order is 3 or 4, the filter runs in float, and the cutoff is below about a hundredth of the sample rate. The rounding of one difference equation then moves its poles far enough to distort the filter or make it unstable. Each section holds only its own pole pair, which the rounding moves little.

```cpp
constexpr double kTs = 1e-4;
constexpr auto   kSmooth = design::lowpass_sections<6>({.cutoff = 200.0}, kTs); // 3 sections
static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
```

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

Section $k$ is the prewarped Tustin design of `design::lowpass_2nd` at the same cutoff, with

$$
Q_k = \frac{1}{2 \sin\left(\frac{(2k - 1)\,\pi}{2N}\right)},\qquad k = 1 \dots \lfloor N/2 \rfloor.
$$

An odd order adds a `design::lowpass_1st` section, which comes first. The others run from the lowest Q to the highest.

## Compare with MATLAB®

Compare with MATLAB®'s `[z, p, k] = butter(N, 2 * fc * Ts); sos = zp2sos(z, p, k)`.
