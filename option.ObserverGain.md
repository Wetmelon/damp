# ObserverGain

Gives a filter's innovation gain M directly, in place of a noise or poles.

Header <damp/estimation/observer.hpp>, Kind design::kind::ObserverGain, Category Kalman filters and observers

## Description

`design::observer` takes it as its spec, the argument after the plant (and Ts). `design::state_feedback` and `design::mpc` take it among their trailing options in place of a `KalmanNoise`. `design::observer(plant, Ts, ObserverGain{.M = M}, opts…)` runs M as the innovation gain of the `FixedGainObserver`, in the current form $\hat x[k|k] = \hat x[k|k-1] + M(y - C\hat x[k|k-1] - D u)$, on the model the options build, which is the one `design::kalman` would use.

M has one row per state of that model (the plant's, then the delay states of an `InputDelay` and an `OutputDelay`, then the disturbance model's) and one column per reading. Another size does not compile. The design checks the gain, and the eigenvalues of its error dynamics (I − M·C)·A are the result's error poles `e`. It refuses an entry that is not finite (`DesignStatus::invalid_parameter`), error dynamics that are not Schur stable on the whole model (`not_stabilizable`), and eigenvalues that do not converge (`not_converged`).

Use it for a gain tuned by hand, carried over from another tool, or designed elsewhere (an H∞ or a loop-shaping filter). It deploys with the same runtime, `Law`, and options as the others. The size and the scalar are deduced from M, and a scalar is 1 × 1.

It also serves a sensor read every N control ticks, such as an encoder. Call `predict()` each tick and `update()` only when a reading arrives. On [θ, ω], and on a load with an `InputDisturbance`, each predict moves θ̂ by ω̂·Ts, and a reading corrects θ̂, ω̂, and the load together. Between readings the model runs N ticks, $A_{T_s}^N = A_{N T_s}$, so the error from one reading to the next contracts as $(I - M C) A_{N T_s}$. Place the poles in a design at the period N·Ts, then give its M to a design at Ts. A gain designed at Ts and updated every N ticks contracts as $(I - M C) A_{T_s}^N$ instead, and its poles are not where they were placed.

With a reading every tick (N = 1) and two poles at $-\omega_{bw}$ on [θ, ω], M/Ts gives the gains of an encoder PLL, $k_p \approx 2\omega_{bw}$ and $k_i \approx \omega_{bw}^2$ while $\omega_{bw} T_s$ is small (see `EncoderTracker`).

Readings at no fixed interval need a gain that depends on the time since the last one. Use a `KalmanNoise`, and run it as `Law<kRes, T>::Recursive`, the `KalmanFilter`: its P grows on each tick without a reading, and sizes the next update's gain to match.

```cpp
constexpr double kTs = 1e-4;          // control tick
constexpr double kTsRead = 4.0 * kTs; // reading every 4 ticks
constexpr auto at_reading = design::observer(
    axis, kTsRead, design::ObserverPoles{-40.0, -45.0, -50.0}, design::InputDisturbance{});

constexpr auto encoder = design::observer(
    axis, kTs, design::ObserverGain{.M = at_reading.M}, design::InputDisturbance{});

static constinit Law<encoder, float> enc;
// each tick: if (reading) { enc.update(ColVec{theta}); } u = law(enc.state_estimate()); enc.predict(ColVec{u});
```

## Fields

```cpp
design::ObserverGain{.M = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.M` | `Matrix<NX, NY, T>` | Gives the innovation gain of the current form (MATLAB®'s Mx), one row per state of the filter's model and one column per reading: x̂ ← x̂ + M(y − C·x̂ − D·u). |

## Designs

- `design::mpc`

In place of a `KalmanNoise`, the same filter on the same model with its gain `M` given, one row per state of the filter's model and one column per reading. The design checks it as `design::observer` does: finite, with Schur stable error dynamics. A disturbance model's `.walk` is not read, only checked for its size.

- `design::observer` its `spec` argument

- `design::state_feedback`

In place of a `KalmanNoise`, the same filter on the same model with its innovation gain `M` given. `M` has one row per state of the filter's model (the plant's, the delay states, the disturbance's) and one column per reading.
