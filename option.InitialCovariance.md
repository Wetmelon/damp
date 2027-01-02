# InitialCovariance

Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given.

Header <damp/estimation/kalman_filter.hpp>, Kind design::kind::InitialCovariance, Category Kalman filters and observers

## Description

`KalmanFilter` (`Law<kRes, T>::Recursive`) starts from P₀, and its `reset()` returns to it, with the estimate an `InitialEstimate` gives. Write it as `InitialCovariance{.P0 = diag(1.0, 0.1)}`: the size comes from the matrix, or is 1 for a number, with one row per state of the filter's model, its delay and disturbance states included, and a P₀ of another size does not compile. A P₀ that is not positive semidefinite and finite is refused with `DesignStatus::invalid_parameter`. Left out, P₀ is the design's steady-state P.

A filter built from its model takes it in its constructor: a `KalmanFilter`, an `ExtendedKalmanFilter`, and an `UnscentedKalmanFilter`, and an `ErrorStateKalmanFilter` built from its noise, whose P₀ is that of the error state. Left out there, P₀ is the identity. One that is not a covariance does not compile there when constant-evaluated, and at run time the filter is not `valid()`.

On `design::mhe` it goes with a `RecursiveArrival`, whose covariance starts from P₀ in place of P∞, and `MHE::reset()` returns to it. Without a `RecursiveArrival` it does not compile. The size is the same, one row per state of the design's model. A P₀ too large for the scalar to weigh beside the first reading is refused too, with `DesignStatus::singular`. P₀'s factor takes the place of P∞'s in the design, so it costs no RAM.

Only an estimator that propagates its covariance reads it. The fixed-gain observer (`FixedGainObserver`, an observer's `Law<kRes, T>`, and the filter of an LQG or an MPC) runs the steady-state gain and holds no covariance, so P₀ costs it nothing. The recursive filter on members holds P₀'s factor for `reset()`, NX × NX entries; on a `constexpr` design's `Law<kRes, T>::Recursive` it is a constant of the type.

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

- `design::mhe`

The covariance the arrival starts from in place of P∞, and `MHE::reset()` returns to: the `P0` of `reset(x0, P0)`, one row per state of the design's model, as in `InitialEstimate`. It needs a `RecursiveArrival`, else it does not compile: without one P∞ weights the arrival on every tick. With no limit active the estimate is then that of a `KalmanFilter` started from the same P₀. The rows of an `InputDelay`'s states are not read, since the inputs applied are known. √ε of each variance is added to it, as to the noise. A P₀ so large that its weight is lost in the rounding of what the first reading says (above about 1/ε of that reading's variance, 10¹⁵ in `double` and 10⁷ in `float`, where it reads a mix of states) is refused in the scalar that loses it: a `double` design can succeed and its `.as<float>()` fail.

- `design::observer`

With a `KalmanNoise` only, P₀ of the recursive `KalmanFilter` in place of P. A gain placed or given has no covariance, and it does not compile.

- `design::parameter_estimator`

The covariance of the start's error on [x; d; θ], NX + ND + NP rows, or NX + NP without a disturbance model. Left out, it is 1 on each state and on each disturbance, and a 1σ of half of its nominal value on each parameter. A nominal of 0 has no size, so it needs one.

## Runtimes

- `ErrorStateKalmanFilter` its constructor

- `ExtendedKalmanFilter` its constructor

- `KalmanFilter` its constructor

- `UnscentedKalmanFilter` its constructor
