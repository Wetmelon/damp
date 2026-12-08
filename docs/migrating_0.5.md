# Migrating to 0.5

Some of the 0.5 API breaks. This page lists the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry; [design_calls.md](design_calls.md) has each design's options. From 0.3, start with [migrating_0.4.md](migrating_0.4.md).

## The spec names its type

A design's spec, the argument after the plant (or `pll`'s `f_nom`) and `Ts`, names its type, one of the kinds its slot takes, with no default ([#343](https://github.com/Wetmelon/damp/issues/343)). Bare braces in its place don't compile, and the message names the kinds. The spec still takes its sizes and scalar from its fields, so it names no size, and the design converts the scalar to the plant's. The costs are named for what they are. A design that takes its spec first, before `Ts` (`design::dob({.bandwidth = 50.0}, kTs)`, `adrc`, `pr` and the like), keeps its bare braces.

| 0.4 | 0.5 |
| --- | --- |
| `design::state_feedback(plant, kTs, {.Q = Q, .R = R}, opts...)` | `design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, opts...)` |
| `design::LQRWeights{.Q, .R, .N}`, `LQRWeights<NX, NU, T>` | `design::LQRCost{.Q, .R, .N}`, `LQRCost<NX, NU, T>`: the same fields, and the type `design::discretize_lqr_cost` returns |
| `design::observer(plant, kTs, {.Q = Qc, .R = R}, opts...)` | `design::observer(plant, kTs, design::KalmanNoise{.Q = Qc, .R = R}, opts...)` |
| `design::observer(plant, kTs, {p1, p2, ...}, opts...)` | `design::observer(plant, kTs, design::ObserverPoles{p1, p2, ...}, opts...)` |
| `design::kalman(plant, kTs, {.Q, .R}, opts...)`, `design::mhe<NH>(plant, kTs, {.Q, .R}, opts...)` | `design::kalman(plant, kTs, design::KalmanNoise{.Q, .R}, opts...)`, and the same for `mhe` |
| A `KalmanNoise` in another scalar than the plant's, refused | converted to the plant's, its sizes still the plant's |
| `design::mpc<NP, NC>(plant, kTs, {.Qy = 1.0, .Rdu = 0.1}, opts...)`, `{}` for the defaults | `design::mpc<NP, NC>(plant, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, opts...)`, `design::MPCCost{}` |
| `design::MPCWeights<NU, NY, T>{.Qy = {1.0}, .Rdu = {0.1}}` | `design::MPCCost{.Qy = 1.0, .Rdu = 0.1}`: no sizes, each weight a `Matrix`, a scalar for one, or left out (`Qy` and `Rdu` the identity, `Ru` zero); a weight in braces doesn't compile |
| `design::TerminalWeight{.Qy = ...}` | `design::TerminalCost{.Qy = ...}` |
| `design::classical_dob<NQ>(plant, kTs, {.q_bandwidth = w}, opts...)` | `design::classical_dob<NQ>(plant, kTs, design::ClassicalDobSpec{.q_bandwidth = w}, opts...)` |
| `design::pll(f_nom, kTs, {.bandwidth = w, .damping = z}, opts...)` | `design::pll(f_nom, kTs, design::PLLSpec{.bandwidth = w, .damping = z}, opts...)` |
| `design::kind::Weights` | `design::kind::GainSpec`, `state_feedback`'s slot; `MPCCost`, `ClassicalDobSpec` and `PLLSpec` have kinds of their own |

## An estimator's ticks

Every estimator's `predict` and `update` return nothing, and `last_status()` says what the last update did ([#294](https://github.com/Wetmelon/damp/issues/294)). Its `step` returns the estimate it holds.

| 0.4 | 0.5 |
| --- | --- |
| `if (!kf.update(y)) { ... }`, and the same on `ExtendedKalmanFilter`, `UnscentedKalmanFilter`, `MHE`, `RLS`, `DOB`, `EncoderTracker` and `FirstOrderPlantEstimator` | `kf.update(y); if (kf.last_status() != UpdateStatus::ok) { ... }`; on `MHE`, `last_status()` is its QP's `design::QPStatus` |
| `(void)kf.update(y);` | `kf.update(y);` |
| `eskf.update_innovation(nu, H, R)`, `nav.update_position(p)` and the other aiding updates, each a `bool` | the same calls, returning nothing; `last_status()` |
| `rls.predict(phi)`, the model's output φᵀθ | `rls.output(phi)` |
| `ComplementaryFilter`, `MadgwickFilter`, `MahonyFilter` and `ESKFOrientationFilter`'s `step(...)`, returning nothing | the same, returning q̂ (`ComplementaryFilter<T, T>` its scalar estimate) |
| `SinglePhasePLL`, `ThreePhasePLL` and `DsogiPll`'s `step(...)`, `SogiFll::step(in)` and `StateVariableFilter::step(u)`, returning nothing | the same, returning θ̂ [rad], ω̂ [rad/s] and the filtered signals |
| `ParameterDriftMonitor<T> m{fast_alpha, slow_alpha, threshold}`, weights per sample | `ParameterDriftMonitor m{design::parameter_drift_monitor({.fast_time = τ_f, .slow_time = τ_s, .threshold = 3.0}, kTs)}`, time constants in seconds; a weight α is the time constant −Ts / ln(1 − α) |
| `bool drifted = m.update(r);` | `m.update(r); bool drifted = m.drift_detected();` |

## Every filter keeps its innovation

`design::InnovationRecord` is gone: a filter's `Law<kRes, T>` and `::Tunable` keep their last innovation, as `::Dense` did, and `innovation()` compiles on every store ([#295](https://github.com/Wetmelon/damp/issues/295)).

| 0.4 | 0.5 |
| --- | --- |
| `design::kalman(plant, kTs, noise, design::InnovationRecord{})`, and on `observer`, `state_feedback` and `mpc` | `design::kalman(plant, kTs, noise)`: drop the option |
| `ObserverResult::innovation_record`, `design::kind::InnovationRecord` | none |
