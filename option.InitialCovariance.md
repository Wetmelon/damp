# InitialCovariance

Starts the recursive Kalman filter from the error covariance given.

Header <damp/estimation/kalman_filter.hpp>, Kind design::kind::InitialCovariance, Category Estimators

## Description

`KalmanFilter` (`Law<kRes, T>::Recursive`) starts from P₀, and its `reset()` returns to it, with the estimate an `InitialEstimate` gives. Write it as `InitialCovariance{.P0 = diag(1.0, 0.1)}`: the size comes from the matrix, one row per state of the filter's model, its delay and disturbance states included, and a P₀ of another size does not compile. A P₀ that is not positive semidefinite and finite is refused with `DesignStatus::invalid_parameter`. Left out, P₀ is the design's steady-state P.

Only the recursive filter reads it. The fixed-gain observer (`FixedGainObserver`, an observer's `Law<kRes, T>`, and the filter of an LQG or an MPC) runs the steady-state gain and holds no covariance, so P₀ costs it nothing. The recursive filter on members holds P₀'s factor for `reset()`, NX × NX entries; on a `constexpr` design's `Law<kRes, T>::Recursive` it is a constant of the type.

Note

Compare with the P0 of MATLAB®'s Kalman Filter block, its initial estimate error covariance.

## Fields

```cpp
design::InitialCovariance{.P0 = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.P0` | `Matrix<N, N, T>` | The covariance of the initial estimate's error, N × N, positive semidefinite (required), in the states' units squared. |

## Designs

- `design::kalman`

P₀ of the recursive `KalmanFilter`, the result's `P0`, in place of P. The fixed-gain observer has no covariance and ignores it.

- `design::observer`

With a `KalmanNoise` only, P₀ of the recursive `KalmanFilter` in place of P. A gain placed or given has no covariance, and it does not compile.
