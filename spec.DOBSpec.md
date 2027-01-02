# DOBSpec

Sets the Q filter of a disturbance observer, as in `DOBSpec{.bandwidth = 200.0}`.

Header <damp/estimation/dob.hpp>, Kind design::kind::DOBSpec, Category Kalman filters and observers

## Description

Q is NQ first-order low-pass sections in series, each with its pole at $p = e^{-\omega_q T_s}$ and unity DC gain: $Q(z) = \left(\frac{1 - p}{1 - p z^{-1}}\right)^{NQ}$. NQ is the template argument of `design::dob<NQ>`. The scalar is deduced from `bandwidth`, and the design converts it to the plant's.

## Fields

```cpp
design::DOBSpec{.bandwidth = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.bandwidth` | `T` | Corner frequency ωq of each Q-filter section [rad/s], finite and > 0. |

## Example call

```cpp
constexpr auto kRes = design::dob(sys, kTs, design::DOBSpec{.bandwidth = …});
```

## Designs

- `design::dob` its `spec` argument

## Runtimes

- `DOB` its `set_gains`
