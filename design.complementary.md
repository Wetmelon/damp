# design::complementary

Designs a complementary filter, which fuses a rate with a reading of the same quantity. It trusts the rate above the crossover $1/\tau$ and the reading below it. Each tick propagates the estimate with the rate, then blends it toward the reading by $1 - \alpha$, where $\alpha = \tau / (\tau + dt)$. The crossover is therefore $1/\tau$ at any sample rate. `design::complementary({.tau = 0.5})` deploys as `ComplementaryFilter<T>`, which estimates an orientation. With `ScalarEstimate` the design deploys as `ComplementaryFilter<T, T>`, which estimates one scalar.

Header <damp/estimation/sensor_fusion.hpp>, Category Attitude and navigation

## Description

- `design::complementary(spec, opts...);`: Designs a complementary filter from its crossover time constant τ.

```cpp
template<typename T = double, typename... Opts>
constexpr auto design::complementary(const ComplementarySpec<T>& spec, const Opts&... opts);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spec` | `ComplementarySpec<T>` | Crossover time constant τ [s]. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimatepick one

- `ScalarEstimate`: Makes a complementary filter blend one measurement with its rate, in place of an orientation from an accelerometer and a gyroscope.
Read more about ScalarEstimate →

- `OrientationEstimate`: Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope.
Read more about OrientationEstimate →

## Output arguments

Design result (`ComplementaryResult`) holding τ and status.

| Member | Meaning |
| --- | --- |
| `gains` | Crossover time constant τ. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

The result runs as `ComplementaryFilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | `tau` is not finite and positive. |

## References

- "A Comparison of Complementary and Kalman Filtering" (Higgins, 1975), IEEE Trans. Aerospace and Electronic Systems 11(3)
