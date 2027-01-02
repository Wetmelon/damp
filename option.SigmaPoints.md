# SigmaPoints

Sets where an `UnscentedKalmanFilter`'s sigma points lie, and how they are weighted.

Header <damp/estimation/ukf.hpp>, Kind design::kind::SigmaPoints, Category Kalman filters and observers

## Description

The points lie at the estimate and at $\sqrt{n + \lambda}$ times the columns of the covariance's factor on each side of it, with n the states and $\lambda = \alpha^2 (n + \kappa) - n$. Each field left out has its default. The defaults suit a Gaussian. Widen `.alpha` where the nonlinearity should be sampled further from the estimate.

If one of the three is not finite, or α²·(n + κ) is not positive, the points lie at √n times the columns.

```cpp
UnscentedKalmanFilter ukf{f, kTs, {.Q = Qc}, design::SigmaPoints{.alpha = 1.0}};
```

Note

Compare with the Alpha, Beta, and Kappa of MATLAB®'s unscentedKalmanFilter, whose Alpha is 10⁻³ by default.

## Fields

```cpp
design::SigmaPoints{.alpha = …, .beta = …, .kappa = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.alpha` | `T` | Spread α of the points about the estimate. Left out, it is 0.5 on a filter in float and 10⁻³ on one in double: in float 10⁻³ would leave n + λ near 10⁻⁶·n, and lose the points' differences to rounding. |
| `.beta` | `T` | Weight β of what is known of the prior's distribution (default 2, for a Gaussian). |
| `.kappa` | `T` | Second spread κ, usually 0 or 3 − n (default 0). |

## Runtimes

- `UnscentedKalmanFilter` its constructor

## References

- "The scaled unscented transformation" (Julier, 2002), ACC
