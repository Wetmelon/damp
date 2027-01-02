# design::pade_delay_2nd

Approximates a time delay by a second-order rational transfer function (Padé).

Header <damp/filters/pade.hpp>, Category LTI models

## Overview

The gain is exactly 1 at every frequency. The phase is within 2° of the delay's up to $\omega$·delay = 2 rad. `design::pade_delay_1st` has one state less.

## Example

```cpp
constexpr auto kDelay = design::pade_delay_2nd(design::DelaySpec{.delay = 2e-3}); // kDelay.tf is H(s)
```

## Description

- `design::pade_delay_2nd(spec[, Ts]);`: Approximates a time delay by a second-order transfer function in z.

```cpp
template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> design::pade_delay_2nd(const DelaySpec<T>& spec, T Ts);

template<typename T = double>
constexpr TransferFunctionResult<3, 3, T> design::pade_delay_2nd(const DelaySpec<T>& spec);
```

With `Ts`, the approximation in s is discretized with the bilinear (Tustin) transform, without prewarping. For a delay in the firmware, use a `Delay`, or `fractional_delay` for a fraction of a sample.

#### Without `Ts`

Approximates a time delay by a second-order transfer function in s.

Use it to analyze a loop with a delay in s, where the delay itself is not a rational function. A design at a sample time takes a delay of the plant exactly, as an `InputDelay` or an `OutputDelay`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `DelaySpec<T>` | The delay [s], finite and positive. |
| `Ts` | `T` | The sample time [s], finite and positive. |

## Output arguments

The approximation in `tf`, a transfer function in s, or in z with `Ts` (`TransferFunctionResult`).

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

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_parameter` |  | The delay is not finite and positive, or its square is out of the range of `T`. |
| `invalid_sample_time` | With `Ts` | `Ts` is not finite and positive. |
| `singular` | With `Ts` | The delay and `Ts` are so extreme that the bilinear transform leaves the range of `T`. |

## Algorithm

For a delay $\theta$,

$$
e^{-s\theta} \approx \frac{1 - s\theta/2 + (s\theta)^2/12}{1 + s\theta/2 + (s\theta)^2/12}.
$$

## Compare with MATLAB®

Compare with MATLAB®'s `pade(theta, 2)`.
