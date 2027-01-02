# design::second_order_sections

Factors a discrete filter of any order into second-order sections (SOS), which run it accurately in float.

Header <damp/filters/second_order_sections.hpp>, Category Biquads and cascades

## Overview

Use it for a filter you have as coefficients in z, from MATLAB®, SciPy, or a filter tool. A filter of order 3 or more that runs as one difference equation loses accuracy as its poles crowd near z = 1, because the rounding of the coefficients moves the poles by much more than the rounding itself. A cascade keeps each pole pair in two coefficients of its own, which the rounding moves little.

## Example

```cpp
constexpr double kTs = 1e-3;

// [b, a] = ellip(4, 0.5, 40, 0.1) in MATLAB® or SciPy: an elliptic low-pass at 50 Hz, 40 dB down above it
constexpr TransferFunction<5, 5> kEllip{
    .num = {0.01196187489325914, -0.03146443376776552, 0.04266176992658215, -0.03146443376776552, 0.01196187489325914},
    .den = {1.0, -3.5322204076143677, 4.786936473809313, -2.941562293596817, 0.6907195498426387},
};
constexpr auto kSos = design::second_order_sections(kEllip, kTs); // 2 sections
static constinit Law<kSos, float> ellip;                           // each tick: y = ellip.step(x);

// A fractional delay of 4.6 samples, an all-pass of order 5: 3 sections
constexpr auto kDelay = fractional_delay<5>(4.6e-3, kTs);
constexpr auto kLine = design::second_order_sections(*kDelay, kTs);
static constinit Law<kLine, float> line; // each tick: y = line.step(x);
```

## Description

- `design::second_order_sections(tf, Ts);`: Factors a transfer function in z into sections, which `BiquadCascade` runs.

```cpp
template<size_t Nnum, size_t Nden, typename T>
    requires(Nnum >= 1 && Nnum <= Nden && Nden >= 2)
constexpr SecondOrderSectionsResult<Nden / 2, T> design::second_order_sections(
    const TransferFunction<Nnum, Nden, T>& tf,
    T Ts);
```

The transfer function is in z. Discretize a model in s first, or convert one of first or second order with `design::to_coeffs`. A numerator of lower degree than the denominator is a delay, and the sections with fewer zeros than poles carry it: a section with two poles and no zero has b = {0, 0, 1}. Leading coefficients that are exactly 0 lower the degree of a polynomial.

- `design::second_order_sections(sys, Ts);`: Factors a discrete filter given by its zeros, poles, and gain into sections, which `BiquadCascade` runs.

```cpp
template<size_t Nz, size_t Np, typename T>
    requires(Nz <= Np && Np >= 1)
constexpr SecondOrderSectionsResult<(Np + 1) / 2, T> design::second_order_sections(
    const ZPK<Nz, Np, T>& sys,
    T Ts);
```

The filter is $H(z) = k \prod_i (z - z_i) / \prod_j (z - p_j)$, with its roots given, so there is none to search for. Fewer zeros than poles is a delay, and a bad `Ts` is refused, as in the form above.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `tf` | `TransferFunction<Nnum, Nden, T>` | The transfer function in z, highest power first, of order 1 or more. Its numerator has no more coefficients than its denominator. |
| `sys` | `ZPK<Nz, Np, T>` | The zeros, the poles, and the gain in z, with one pole or more and no more zeros than poles. |
| `Ts` | `T` | `second_order_sections(tf, Ts)`: The sample time [s] that the transfer function is for, finite and positive. `second_order_sections(sys, Ts)`: The sample time [s] that the zeros and poles are for, finite and positive. |

## Output arguments

The sections, one for each two poles, and their sample time (`SecondOrderSectionsResult`).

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

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` |  | `Ts` is not finite and positive. |
| `non_finite_model` | `second_order_sections(tf, Ts)` | A coefficient is not finite. |
| `non_finite_model` | `second_order_sections(sys, Ts)` | A zero, a pole, or the gain is not finite. |
| `invalid_parameter` |  | The denominator is 0, or the numerator is of higher degree than the denominator (not causal). |
| `not_converged` | `second_order_sections(tf, Ts)` | The search for the roots failed, or a complex root has no conjugate. |
| `not_converged` | `second_order_sections(sys, Ts)` | A complex root has no conjugate. |

## Algorithm

The pairing and the order are the defaults of MATLAB®'s `zp2sos`. The poles closest to the unit circle take the zeros closest to them. The sections run from the poles farthest from the unit circle to the closest, and the first one holds the overall gain.

## Compare with MATLAB®

Compare with MATLAB®'s `tf2sos`. `matlab::tf2sos` takes MATLAB®'s vectors in powers of 1/z.

Compare with MATLAB®'s `zp2sos(z, p, k)`.

## References

- "Discrete-Time Signal Processing" (Oppenheim & Schafer, 3rd ed., 2010), §6.3.2 (cascade form)
