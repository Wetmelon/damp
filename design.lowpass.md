# design::lowpass

Designs a Butterworth low-pass, the filter with the flattest passband for its order.

Header <damp/filters/iir_design.hpp>, Category Biquads and cascades

## Overview

The DC gain is 1, the gain at the cutoff is −3 dB, and above it the filter rolls off at $20N$ dB per decade.

## Example

```cpp
constexpr double kTs = 1e-3;
constexpr auto   kSmooth = design::lowpass<2>({.cutoff = 20.0}, kTs);
static constinit Law<kSmooth, float> smooth; // each tick: y = smooth.step(x);
```

## Description

- `design::lowpass<N>(spec[, Ts]);`: Designs the sampled Butterworth low-pass of order N, which `LowPass` runs in sections.

```cpp
template<size_t N, typename T = double>
    requires(N >= 1)
constexpr LowPassResult<N, T> design::lowpass(const CutoffSpec<T>& spec, T Ts);

template<size_t N, typename T = double>
    requires(N >= 1 && N <= 4)
constexpr TransferFunctionResult<N + 1, N + 1, T> design::lowpass(const CutoffSpec<T>& spec);
```

With `Ts`, the gain at the cutoff is −3 dB exactly, however close the cutoff is to Nyquist. The filter is (N + 1)/2 second-order sections, which `LowPass` runs as Biquad sections, at any order: in float, far below the sample rate too.

To retune the sections one at a time or run some of them, run the same result on a `BiquadCascade`, which takes it as it takes any `SecondOrderSectionsResult`: `BiquadCascade cascade{design::lowpass<6>({.cutoff = 200.0}, kTs)};` deduces a cascade of 3 sections, and `cascade.set_section(i, c)` retunes one.

#### Without `Ts`

Designs the continuous Butterworth low-pass of order N, for an analysis in s.

The result is a transfer function in s, of order 1 to 4, to analyze a loop with. Give `Ts` for a filter to run, of any order.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `N` | template argument, `size_t` | Without `Ts`: The order of the filter, 1 to 4. With `Ts`: The order of the filter, 1 or more. |
| `spec` | `CutoffSpec<T>` | Without `Ts`: The cutoff [Hz], finite and positive. With `Ts`: The cutoff [Hz], inside (0, Nyquist). |
| `Ts` | `T` | The sample time [s], finite and positive. |

## Output arguments

### Without `Ts`

The filter as a transfer function in s, in `tf` (`TransferFunctionResult`).

| Member | Meaning |
| --- | --- |
| `tf` | The designed transfer function (zero when refused). |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: The same model in the scalar `U`.

```cpp
template<typename U>
constexpr TransferFunctionResult<Nnum, Nden, U> as() const;
```

### With `Ts`

The sections, (N + 1)/2 of them, and their sample time (`LowPassResult`).

- `LowPassResult`: Holds a Butterworth low-pass of order N as its second-order sections, which `LowPass` runs.

It is a `SecondOrderSectionsResult` with the order in its type: (N + 1)/2 sections, the first a first-order section (b2 = a2 = 0) where N is odd. A `BiquadCascade` runs it too, to retune its sections one at a time: `BiquadCascade cascade{design::lowpass<N>(spec, Ts)}`.

| Member | Meaning |
| --- | --- |
| `sections` | In cascade order, the gain in sections[0], each at Ts. |
| `Ts` | [s] The sample time, > 0. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: Converts the design to the scalar U.

```cpp
template<typename U>
constexpr LowPassResult<N, U> as() const;
```

Each section is rounded as `BiquadResult::as` rounds it, its sums at z = 1 once, so it keeps its gain at DC. Refused (`invalid_parameter`) where U loses the poles of a section.

Returns: The same design in U.

- `law_values();`: Its sections, for `law_crc` (damp/law_crc.hpp), which binds no member of a base.

```cpp
constexpr const SecondOrderSectionsResult<(N + 1) / 2, T>& law_values() const;
```

- `to_state_space();`: Returns the filter as a discrete state-space model of order N: the sections in series, one state for a first-order section.

```cpp
constexpr StateSpace<N, 1, 1, T> to_state_space() const;
```

The result runs as `LowPass`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_parameter` | Without `Ts` | The cutoff is not finite and positive. |
| `invalid_parameter` | With `Ts` | The cutoff is not inside (0, Nyquist), or is so far below the sample rate that `T` does not hold the poles of a section (below about fc·Ts = 5e-5 in float). |
| `invalid_sample_time` | With `Ts` | `Ts` is not finite and positive. |

## Algorithm

The continuous filter is

$$
H(s) = \frac{\omega_c^N}{(s + \omega_c)^{N \bmod 2}\, \prod_{k=1}^{\lfloor N/2 \rfloor} \left(s^2 + (\omega_c/Q_k)\,s + \omega_c^2\right)},\qquad
   Q_k = \frac{1}{2 \sin\left(\frac{(2k - 1)\,\pi}{2N}\right)},
$$

with $\omega_c = 2 \pi f_c$.

Section $k$ is the prewarped Tustin design of `design::lowpass_2nd` at the same cutoff, with

$$
Q_k = \frac{1}{2 \sin\left(\frac{(2k - 1)\,\pi}{2N}\right)},\qquad k = 1 \dots \lfloor N/2 \rfloor,
$$

each with a DC gain of 1. An odd order adds a `design::lowpass_1st` section, which comes first. The others run from the lowest Q to the highest.

## Compare with MATLAB®

Compare with MATLAB®'s `butter(N, 2 * pi * fc, 's')`.

Compare with MATLAB®'s `[z, p, k] = butter(N, 2 * fc * Ts)`, then `zp2sos(z, p, k)`.

## Examples

lpf

Low-pass filter design — the cutoff, the sample time and the designs the firmware deploys

signal_chain

Pressure loop from ADC counts to a valve command — scaling and wire-break detection, a low-pass, a PI, its slew limit, and the valve's dead zone
