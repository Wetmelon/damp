# ObserverPoles

Places a filter's error poles, as a Luenberger observer's, in place of a `KalmanNoise`'s Kalman gain.

Header <damp/estimation/observer.hpp>, Kind design::kind::ObserverPoles, Category Kalman filters and observers

## Description

`design::observer` takes it as its spec, the argument after the plant (and Ts): `design::observer(plant, kTs, ObserverPoles{-30.0, -35.0, -40.0}, InputDisturbance{})`. `design::state_feedback` and `design::mpc` take it among their trailing options in place of a `KalmanNoise`, with any spec of the law's own gain (an `LQRCost`, Poles, or a Gain): `design::state_feedback(plant, kTs, LQRCost{.Q = Q, .R = R}, ObserverPoles{-40.0, -40.0, -40.0}, InputDisturbance{})`. Either way the filter is the `FixedGainObserver` in the current form, $\hat x[k|k] = \hat x[k|k-1] + M(y - C\hat x[k|k-1] - D u)$, on the model the Kalman design would use, and the result is the `ObserverResult` of the placed kind. The poles are the eigenvalues of its error dynamics, $e[k|k] = (I - M C) A\, e[k-1|k-1]$. They are also those of the predictor error (A − L·C), with L = A·M.

List one pole per plant state and one per state of the disturbance model. Another count does not compile. The delay states of an `InputDelay` and an `OutputDelay` take theirs at 0. A pole that is not finite is refused (`DesignStatus::invalid_parameter`).

The poles are in the plant's own time domain: s-plane poles [rad/s] on a continuous plant, mapped to $z = e^{s T_s}$, and z-plane poles on a discrete one. Complex poles come as adjacent conjugate pairs, `ObserverPoles{damp::complex{-30.0, 20.0}, damp::complex{-30.0, -20.0}}`, and a real entry converts. The count is deduced from the list, and the scalar from its first entry.

## Fields

```cpp
design::ObserverPoles{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.poles` | `damp::complex<T>[N]` | The filter's error poles, complex ones as adjacent conjugate pairs: s-plane [rad/s] on a continuous plant, z-plane on a discrete one. |

## Example call

```cpp
constexpr auto kRes = design::observer(sys, kTs, design::ObserverPoles{…});
```

## Designs

- `design::mpc`

In place of a `KalmanNoise`, the same filter on the same model with its gain placed. List one error pole per plant state and per disturbance state. The delay states take theirs at 0. A disturbance model's `.walk` is not read, only checked for its size.

- `design::observer` its `spec` argument

- `design::state_feedback`

In place of a `KalmanNoise`, the same filter on the same model with its gain placed. The poles are those of its error dynamics `(I − M·C)·A`, the same as those of `A − L·C` with `L = A·M`. List one per plant state and per disturbance state. The delay states take theirs at 0. It goes with any spec of the law's gain.
