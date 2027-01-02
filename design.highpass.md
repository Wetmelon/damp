# design::highpass

Designs a Butterworth high-pass of any order as a cascade of second-order sections.

Header <damp/filters/iir_design.hpp>, Category Biquads and cascades

## Overview

The gain is 0 at DC, −3 dB at the cutoff exactly, and 1 at Nyquist. Below the cutoff the filter rolls off at $20N$ dB per decade.

## Example

```cpp
constexpr double kTs = 1e-4;
constexpr auto   kWashout = design::highpass<4>({.cutoff = 20.0}, kTs); // 2 sections
static constinit Law<kWashout, float> washout; // each tick: y = washout.step(x);
```

## Description

- `design::highpass<N>(spec, Ts);`: Designs a Butterworth high-pass of order N in sections, which `BiquadCascade` runs.

```cpp
template<size_t N, typename T = double>
    requires(N >= 1)
constexpr SecondOrderSectionsResult<(N + 1) / 2, T> design::highpass(
    const CutoffSpec<T>& spec,
    T Ts);
```

In float, a cutoff far below the sample rate keeps its place, as `design::lowpass_2nd` explains, down to about fc·Ts = 5e-5 at low orders, below which the design is refused; a higher order refuses sooner (order 8 at about 8e-5).

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `N` | template argument, `size_t` | The order of the filter, 1 or more. |
| `spec` | `CutoffSpec<T>` | The cutoff [Hz], inside (0, Nyquist). |
| `Ts` | `T` | The sample time [s], finite and positive. |

## Output arguments

The sections, (N + 1) / 2 of them, and their sample time (`SecondOrderSectionsResult`).

- `SecondOrderSectionsResult`: Holds an IIR filter as a cascade of second-order sections, which `BiquadCascade` runs.

$$
H(z) = \prod_{k=1}^{NS} \frac{b_{0k} + b_{1k} z^{-1} + b_{2k} z^{-2}}{1 + a_{1k} z^{-1} + a_{2k} z^{-2}}
$$

with the sections in cascade order and the overall gain in sections[0]. A first-order section has b₂ = a₂ = 0; a section past the filter's order is the identity {1, 0, 0, 0, 0}.

| Member | Meaning |
| --- | --- |
| `sections` | In cascade order, the gain in sections[0], each at Ts. |
| `Ts` | [s] The sample time, > 0. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: The same sections in scalar U; refused where U loses the poles of one (`BiquadResult::as`).

```cpp
template<typename U>
constexpr SecondOrderSectionsResult<NS, U> as() const;
```

- `to_state_space();`: Returns the filter as a discrete state-space block: the sections in series, two states each.

```cpp
constexpr StateSpace<2 * NS, 1, 1, T> to_state_space() const;
```

The result runs as `BiquadCascade`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive. |
| `invalid_parameter` | The cutoff is not inside (0, Nyquist), or is so far below the sample rate that `T` does not hold the poles of a section (below about fc·Ts = 5e-5 in float). |

## Algorithm

Section $k$ is the design of `design::highpass_2nd` at the same cutoff, with

$$
Q_k = \frac{1}{2 \sin\left(\frac{(2k - 1)\,\pi}{2N}\right)},\qquad k = 1 \dots \lfloor N/2 \rfloor.
$$

An odd order adds a `design::highpass_1st` section, which comes first. The others run from the lowest Q to the highest.

## Compare with MATLAB®

Compare with MATLAB®'s `[z, p, k] = butter(N, 2 * fc * Ts, 'high')`, then `zp2sos(z, p, k)`.
